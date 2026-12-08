//
//  Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDKitBase.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/Rings.h>
#include <RDGeneral/types.h>
#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <set>
#include <unordered_set>
#include <vector>

#include "MolAccess.h"

// introduced for the sake of efficiency
// this is the maximum ring size that will be considered
// as a candidate for fused-ring aromaticity. This is picked to
// be a bit bigger than the outer ring in a porphyrin
// This came up while fixing sf.net issue249
const unsigned int maxFusedAromaticRingSize = 24;

/****************************************************************
Here are some molecules that have troubled us aromaticity wise

1. We get 2 aromatic rings for this molecule, but daylight says none. Also
   if we replace [O+] with the N daylight says we have two aromatic rings
   [O-][N+]1=CC2=CC=C[O+]2[Cu]13[O+]4C=CC=C4C=[N+]3[O-]

2. We the fused ring system with all the rings in it is considered aroamtic by
our code.
   This is because we count electrons from buried atoms as well when
   we are dealing with fused rings

3. Here's a weird fused ring case, Pattern NAN, A overall
   O=C3C2=CC1=CC=COC1=CC2=CC=C3
 ************************************************************/
namespace RingUtils {
using namespace RDKit;

void pickFusedRings(int curr, const INT_INT_VECT_MAP &neighMap, INT_VECT &res,
                    boost::dynamic_bitset<> &done, int /* depth */) {
  // Use an explicit DFS stack instead of recursion. Large fused systems can
  // contain thousands of rings, which overflows the comparatively small
  // default thread stack on Windows.
  auto pos = neighMap.find(curr);
  PRECONDITION(pos != neighMap.end(), "bad argument");
  done[curr] = 1;
  res.push_back(curr);

  // Each entry stores a ring index and the next neighbor to visit. Advancing
  // neighbors one at a time preserves the preorder traversal of the old
  // recursive implementation.
  std::vector<std::pair<int, unsigned>> stack;
  stack.emplace_back(curr, 0);
  while (!stack.empty()) {
    auto &[ringIdx, nextNeighbor] = stack.back();
    const auto &neighs = neighMap.find(ringIdx)->second;
    if (nextNeighbor == neighs.size()) {
      // No more neighbors to visit for this ring
      stack.pop_back();
      continue;
    }

    const auto neigh = neighs[nextNeighbor];

    // this advances the "neighbor to visit" index in the current
    // element in the stack (note that nextNeighbor is a reference,
    // and that we haven't popped the stack!)
    ++nextNeighbor;

    if (done[neigh]) {
      continue;
    }

    // We haven't seen this ring yet, so add it to the stack
    pos = neighMap.find(neigh);
    CHECK_INVARIANT(pos != neighMap.end(), "neighboring ring not found");
    done[neigh] = 1;
    res.push_back(neigh);
    stack.emplace_back(neigh, 0);
  }
}

void makeRingNeighborMap(const VECT_INT_VECT &brings,
                         INT_INT_VECT_MAP &neighMap, unsigned int maxSize,
                         unsigned int maxOverlapSize) {
  auto nrings = rdcast<int>(brings.size());
  int i, j;
  INT_VECT ring1;

  for (i = 0; i < nrings; ++i) {
    // create an empty INT_VECT at neighMap[i] if it does not yet exist
    neighMap[i];
    if (maxSize && brings[i].size() > maxSize) {
      continue;
    }
    ring1 = brings[i];
    for (j = i + 1; j < nrings; ++j) {
      if (maxSize && brings[j].size() > maxSize) {
        continue;
      }
      INT_VECT inter;
      Intersect(ring1, brings[j], inter);
      if (inter.size() > 0 &&
          (!maxOverlapSize || inter.size() <= maxOverlapSize)) {
        neighMap[i].push_back(j);
        neighMap[j].push_back(i);
      }
    }
  }
}

VECT_INT_VECT findFusedRingSystems(const VECT_INT_VECT &rings) {
  const auto nRings = rdcast<int>(rings.size());

  // Union-find over ring indices. Each set is labeled by its lowest ring
  // index, so systems come out ordered by their first ring.
  INT_VECT parent(nRings);
  std::iota(parent.begin(), parent.end(), 0);
  auto findRoot = [&parent](int ringIdx) {
    while (parent[ringIdx] != ringIdx) {
      parent[ringIdx] = parent[parent[ringIdx]];
      ringIdx = parent[ringIdx];
    }
    return ringIdx;
  };

  // for each atom/bond, the first ring containing it
  INT_VECT firstRingWith;
  for (int ringIdx = 0; ringIdx < nRings; ++ringIdx) {
    for (auto idx : rings[ringIdx]) {
      if (idx >= rdcast<int>(firstRingWith.size())) {
        firstRingWith.resize(idx + 1, -1);
      }
      if (firstRingWith[idx] < 0) {
        firstRingWith[idx] = ringIdx;
      } else {
        const auto root1 = findRoot(ringIdx);
        const auto root2 = findRoot(firstRingWith[idx]);
        parent[std::max(root1, root2)] = std::min(root1, root2);
      }
    }
  }

  VECT_INT_VECT res;
  INT_VECT systemIdx(nRings, -1);
  for (int ringIdx = 0; ringIdx < nRings; ++ringIdx) {
    auto &sysIdx = systemIdx[findRoot(ringIdx)];
    if (sysIdx < 0) {
      sysIdx = rdcast<int>(res.size());
      res.emplace_back();
    }
    res[sysIdx].push_back(ringIdx);
  }
  return res;
}

}  // end of namespace RingUtils

namespace RDKit {
// local utility namespace
namespace {
using namespace MolAccess;
using v2::AtomEnums::HybridizationType;
using v2::BondEnums::BondType;

typedef enum {
  VacantElectronDonorType,
  OneElectronDonorType,
  TwoElectronDonorType,
  OneOrTwoElectronDonorType,
  AnyElectronDonorType,
  NoElectronDonorType
} ElectronDonorType;  // used in setting aromaticity
typedef std::vector<ElectronDonorType> VECT_EDON_TYPE;
typedef VECT_EDON_TYPE::iterator VECT_EDON_TYPE_I;
typedef VECT_EDON_TYPE::const_iterator VECT_EDON_TYPE_CI;

bool isBondOrderQuery(const ROMol &, const Bond *bond) {
  if (bond->hasQuery()) {
    auto q = dynamic_cast<const QueryBond *>(bond)->getQuery();
    // complex bond type queries are also bond order queries!
    if (q->getTypeLabel() == "BondOrder" ||
        QueryOps::hasComplexBondTypeQuery(*q)) {
      return true;
    }
  }
  return false;
}
bool isBondOrderQuery(const v2::RDMol &mol, std::uint32_t bondIdx) {
  if (const auto q = mol.getBondQuery(bondIdx)) {
    // complex bond type queries are also bond order queries!
    if (q->getTypeLabel() == "BondOrder" ||
        v2::QueryOps::hasComplexBondTypeQuery(q)) {
      return true;
    }
  }
  return false;
}

// What setMMFFAromaticity does with the hydrogens that a heteroatom in an
// aromatic ring computed before the ring's bonds became aromatic: v1 makes
// them explicit; an RDMol fixes its count at them, which leaves a count that
// was already fixed as it is.
void fixHydrogenCount(ROMol &, Atom *atom, unsigned int numHs) {
  atom->setNumExplicitHs(numHs);
  atom->calcImplicitValence(false);
}
void fixHydrogenCount(v2::RDMol &mol, atomindex_t atomIdx, unsigned int numHs) {
  mol.getAtom(atomIdx).setNumImplicitHs(numHs);
  mol.calcAtomExplicitValence(atomIdx, false);
}

// Returns whether the rings in ringIds are connected to each other. For
// aromaticity, two rings only count as fused if they share exactly one bond.
bool areRingsFused(const VECT_INT_VECT &brings, const INT_VECT &ringIds) {
  INT_VECT reached{ringIds.front()};
  for (size_t i = 0; i < reached.size(); ++i) {
    for (auto ringIdx : ringIds) {
      if (std::ranges::find(reached, ringIdx) != reached.end()) {
        continue;
      }
      INT_VECT shared;
      Intersect(brings[reached[i]], brings[ringIdx], shared);
      if (shared.size() == 1) {
        reached.push_back(ringIdx);
      }
    }
  }
  return reached.size() == ringIds.size();
}

// Fused ring systems as used for aromaticity: rings are fused as defined by
// areRingsFused(). Rings larger than maxFusedAromaticRingSize are never fused;
// without this, macrocycles would merge everything around them into one huge
// system and the Huckel subset search would explode.
VECT_INT_VECT findAromaticFusedSystems(const VECT_INT_VECT &brings) {
  // give each pair of fused rings a shared id, then group the rings by them
  VECT_INT_VECT ringsWithBond;
  VECT_INT_VECT links(brings.size());
  int nLinks = 0;
  for (int ringIdx = 0; ringIdx < rdcast<int>(brings.size()); ++ringIdx) {
    if (brings[ringIdx].size() > maxFusedAromaticRingSize) {
      continue;
    }
    for (auto bondIdx : brings[ringIdx]) {
      if (bondIdx >= rdcast<int>(ringsWithBond.size())) {
        ringsWithBond.resize(bondIdx + 1);
      }
      for (auto other : ringsWithBond[bondIdx]) {
        if (areRingsFused(brings, {ringIdx, other})) {
          links[ringIdx].push_back(nLinks);
          links[other].push_back(nLinks++);
        }
      }
      ringsWithBond[bondIdx].push_back(ringIdx);
    }
  }
  return RingUtils::findFusedRingSystems(links);
}

template <class Mol, class BondRef>
void markAtomsBondsArom(Mol &mol, const VECT_INT_VECT &brings,
                        const INT_VECT &ringIds,
                        std::set<unsigned int> &doneBonds,
                        const std::vector<BondRef> &bondsByIdx) {
  // mark the bonds
  // here we want to be careful. We don't want to mark the fusing bonds
  // as aromatic - only the outside bonds in a fused system are marked aromatic.
  // - loop through the rings and count the number of times each bond appears in
  //   all the fused rings.
  // - bonds that appears only once are marked aromatic
  INT_MAP_INT bndCntr;

  for (auto ri : ringIds) {
    const auto &bring = brings[ri];
    for (auto bi : bring) {
      ++bndCntr[bi];
    }
  }
  // now mark single or double bonds that have a count of 1 and the atoms they
  // connect as aromatic
  for (const auto &bci : bndCntr) {
    if (bci.second == 1) {
      auto bond = bondsByIdx[bci.first];
      setBondIsAromatic(mol, bond, true);
      switch (bondType(mol, bond)) {
        case BondType::SINGLE:
        case BondType::DOUBLE:
          setBondType(mol, bond, BondType::AROMATIC);
          setAtomIsAromatic(mol, atomWithIndex(mol, beginAtomIndex(mol, bond)),
                            true);
          setAtomIsAromatic(mol, atomWithIndex(mol, endAtomIndex(mol, bond)),
                            true);
          break;
        default:
          break;
      }
      doneBonds.insert(bondIndex(mol, bond));
    }
  }
}

void getMinMaxAtomElecs(ElectronDonorType dtype, int &atlw, int &atup) {
  switch (dtype) {
    case AnyElectronDonorType:
      atlw = 1;
      atup = 2;
      break;
    case OneOrTwoElectronDonorType:
      atlw = 1;
      atup = 2;
      break;
    case OneElectronDonorType:
      atlw = atup = 1;
      break;
    case TwoElectronDonorType:
      atlw = atup = 2;
      break;
    case NoElectronDonorType:
    case VacantElectronDonorType:
    default:
      atlw = atup = 0;
      break;
  }
}

template <class Mol, class AtomRef>
bool incidentNonCyclicMultipleBond(const Mol &mol, AtomRef at, int &who) {
  // check if "at" has an non-cyclic multiple bond on it
  // if yes check which atom this bond goes to
  // and record the atomID in who
  for (const auto bond : atomBonds(mol, at)) {
    if (!ringInfo(mol)->numBondRings(bondIndex(mol, bond))) {
      if (valenceContrib(mol, bond, at) >= 2.0) {
        who = otherAtomIndex(mol, bond, atomIndex(mol, at));
        return true;
      }
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool incidentCyclicMultipleBond(const Mol &mol, AtomRef at) {
  for (const auto bond : atomBonds(mol, at)) {
    if (ringInfo(mol)->numBondRings(bondIndex(mol, bond))) {
      if (valenceContrib(mol, bond, at) >= 2.0) {
        return true;
      }
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool incidentMultipleBond(const Mol &mol, AtomRef at) {
  auto deg = degree(mol, at) + numExplicitHs(mol, at);
  for (const auto bond : atomBonds(mol, at)) {
    if (!std::lround(valenceContrib(mol, bond, at))) {
      --deg;
    }
  }
  return explicitValence(mol, at) != deg;
}

/******************************************************************************
 * SUMMARY:
 *  Apply Huckel rule to the specified ring and mark the bonds and atoms in the
 *  ring accordingly.
 *
 * ARGUMENTS:
 *  ring - list of atoms that form the simple ring
 *  edon - list of electron donor type of the atoms in the molecule
 *
 * RETURN :
 *  none
 *
 * ASSUMPTIONS:
 *  the ring has to a simple ring and the electron donor type of each atom
 *  in the ring have been computed
 ******************************************************************************/
bool applyHuckel(const INT_VECT &ring, const VECT_EDON_TYPE &edon,
                 unsigned int minRingSize) {
  if (ring.size() < minRingSize) {
    return false;
  }
  int atlw, atup, rlw, rup, rie;
  bool aromatic = false;
  rlw = 0;
  rup = 0;
  unsigned int nAnyElectronDonorType = 0;
  for (auto idx : ring) {
    ElectronDonorType edonType = edon[idx];
    if (edonType == AnyElectronDonorType) {
      ++nAnyElectronDonorType;
      if (nAnyElectronDonorType > 1) {
        return false;
      }
    }
    getMinMaxAtomElecs(edonType, atlw, atup);
    rlw += atlw;
    rup += atup;
  }
  if (rup >= 6) {
    for (rie = rlw; rie <= rup; ++rie) {
      if ((rie - 2) % 4 == 0) {
        aromatic = true;
        break;
      }
    }
  } else if (rup == 2) {
    aromatic = true;
  }
  return aromatic;
}

template <class Mol, class BondRef>
void applyHuckelToFused(
    Mol &mol,                     // molecule of interest
    const VECT_INT_VECT &srings,  // list of all ring as atom IDS
    const VECT_INT_VECT &brings,  // list of all rings as bond ids
    const INT_VECT &fused,       // list of ring ids in the current fused system
    const VECT_EDON_TYPE &edon,  // electron donor state for each atom
    int &narom,                  // number of aromatic ring so far
    unsigned int maxNumFusedRings, const std::vector<BondRef> &bondsByIdx,
    unsigned int minRingSize = 0) {
  // this function check huckel rule on a fused system it starts
  // with the individual rings in the system and then proceeds to
  // check for larger system i.e. if we have a 3 ring fused system,
  // huckel rule checked first on all the 1 ring subsystems then 2
  // rung subsystems etc.

  std::unordered_set<int> aromRings;
  auto nrings = rdcast<unsigned int>(fused.size());
  INT_VECT curRs;
  curRs.push_back(fused.front());
  int pos = -1;
  unsigned int i;
  unsigned int curSize = 0;
  INT_VECT comb;

  size_t nRingBonds;
  {
    boost::dynamic_bitset<> fusedBonds(mol.getNumBonds());
    for (auto ridx : fused) {
      for (auto bidx : brings[ridx]) {
        fusedBonds[bidx] = true;
      }
    }
    nRingBonds = rdcast<unsigned int>(fusedBonds.count());
  }
  std::set<unsigned int> doneBonds;
  while (1) {
    if (pos == -1) {
      // If a ring system has more than 300 rings and a ring combination search
      // larger than 2 is reached, the calculation becomes exponentially longer,
      // in some case it never completes.
      if ((curSize == 2) && (nrings > 300)) {
        BOOST_LOG(rdWarningLog)
            << "Aromaticity detection halted on some rings due to ring system size."
            << std::endl;
        break;
      }

      ++curSize;
      // check if we are done with all the atoms in the fused
      // system, if so quit. This is a fix for Issue252 REVIEW: is
      // this check sufficient or should we add an additional
      // constraint on the number of combinations of rings in a
      // fused system that we will try. The number of combinations
      // can obviously be quite large when the number of rings in
      // the fused system is large
      if (curSize > std::min(nrings, maxNumFusedRings) ||
          doneBonds.size() >= nRingBonds) {
        break;
      }
      comb.resize(curSize);
      std::iota(comb.begin(), comb.end(), 0);
      pos = 0;
    } else {
      pos = nextCombination(comb, nrings);
    }

    if (pos == -1) {
      continue;
    }

    curRs.clear();
    std::transform(comb.begin(), comb.end(), std::back_inserter(curRs),
                   [&fused](const int i) { return fused[i]; });

    // check if the picked subsystem is fused
    if (!areRingsFused(brings, curRs)) {
      continue;
    }

    // check aromaticity on the current fused system
    INT_VECT atsInRingSystem(mol.getNumAtoms(), 0);
    for (auto ridx : curRs) {
      for (auto rid : srings[ridx]) {
        ++atsInRingSystem[rid];
      }
    }
    INT_VECT unon;
    for (i = 0; i < atsInRingSystem.size(); ++i) {
      // condition for inclusion of an atom in the aromaticity of a fused ring
      // system is that it's present in one or two of the rings. this was #2895:
      // the central atom in acepentalene was being included in the count of
      // aromatic atoms
      if (atsInRingSystem[i] == 1 || atsInRingSystem[i] == 2) {
        unon.push_back(i);
      }
    }
    if (applyHuckel(unon, edon, minRingSize)) {
      // mark the atoms and bonds in these rings to be aromatic
      markAtomsBondsArom(mol, brings, curRs, doneBonds, bondsByIdx);

      // add the ring IDs to the aromatic rings found so far
      // avoid duplicates
      std::copy(curRs.begin(), curRs.end(),
                std::inserter(aromRings, aromRings.begin()));
    }  // end check huckel rule
  }    // end while(1)
  narom += rdcast<int>(aromRings.size());
}

template <class Mol, class AtomRef>
bool isAtomCandForArom(const Mol &mol, AtomRef at, const ElectronDonorType edon,
                       bool allowThirdRow = true, bool allowTripleBonds = true,
                       bool allowHigherExceptions = true, bool onlyCorN = false,
                       bool allowExocyclicMultipleBonds = true) {
  if (onlyCorN && atomicNum(mol, at) != 6 && atomicNum(mol, at) != 7) {
    return false;
  }
  if (!allowThirdRow && atomicNum(mol, at) > 10) {
    return false;
  }

  // limit aromaticity to:
  //   - the first two rows of the periodic table
  //   - Se and Te
  if (atomicNum(mol, at) > 18 &&
      (!allowHigherExceptions ||
       (atomicNum(mol, at) != 34 && atomicNum(mol, at) != 52))) {
    return false;
  }
  switch (edon) {
    case VacantElectronDonorType:
    case OneElectronDonorType:
    case TwoElectronDonorType:
    case OneOrTwoElectronDonorType:
    case AnyElectronDonorType:
      break;
    default:
      return (false);
  }

  // atoms that aren't in their default valence state also get shut out
  auto defVal = PeriodicTable::getTable()->getDefaultValence(atomicNum(mol, at));
  if (defVal > 0 && rdcast<int>(totalValence(mol, at)) >
                        (PeriodicTable::getTable()->getDefaultValence(
                            atomicNum(mol, at) - formalCharge(mol, at)))) {
    return false;
  }

  // heteroatoms or charged carbons with radicals also disqualify us from being
  // considered. This was github issue 432 (heteroatoms) and 1936 (charged
  // carbons)
  if (numRadicalElectrons(mol, at) &&
      (atomicNum(mol, at) != 6 || formalCharge(mol, at))) {
    return false;
  }

  // We are going to explicitly disallow atoms that have more
  // than one double or triple bond. This is to handle
  // the situation:
  //   C1=C=NC=N1 (sf.net bug 1934360)
  int nUnsaturations = explicitValence(mol, at) - degree(mol, at);
  if (nUnsaturations > 1) {
    unsigned int nMult = 0;
    for (const auto bond : atomBonds(mol, at)) {
      switch (bondType(mol, bond)) {
        case BondType::SINGLE:
        case BondType::AROMATIC:
          break;
        case BondType::DOUBLE:
          ++nMult;
          break;
        case BondType::TRIPLE:
          if (!allowTripleBonds) {
            return false;
          }
          ++nMult;
          break;
        default:
          // hopefully we had enough sense that we don't even
          // get here with these bonds... If we do land here,
          // just bail... I have no good answer for them.
          break;
      }
      if (nMult > 1) {
        break;
      }
    }
    if (nMult > 1) {
      return (false);
    }
  }

  if (!allowExocyclicMultipleBonds) {
    for (const auto bond : atomBonds(mol, at)) {
      if ((bondType(mol, bond) == BondType::DOUBLE ||
           bondType(mol, bond) == BondType::TRIPLE) &&
          !ringInfo(mol)->numBondRings(bondIndex(mol, bond))) {
        return false;
      }
    }
  }

  return (true);
}

template <class Mol, class AtomRef>
ElectronDonorType getAtomDonorTypeArom(
    const Mol &mol, AtomRef at, bool exocyclicBondsStealElectrons = true) {
  if (atomicNum(mol, at) == 0) {
    return incidentCyclicMultipleBond(mol, at) ? OneElectronDonorType
                                               : AnyElectronDonorType;
  }

  ElectronDonorType res = NoElectronDonorType;
  auto nelec = countAtomElec(mol, at);
  int who = -1;
  if (nelec < 0) {
    res = NoElectronDonorType;
  } else if (nelec == 0) {
    if (incidentNonCyclicMultipleBond(mol, at, who)) {
      // This is borderline:  no electron to spare but may have an empty
      // p-orbital
      // Not sure if this should return vacantElectronDonorType
      // FIX: explicitly doing this as a note for potential problems
      //
      res = VacantElectronDonorType;
    } else if (incidentCyclicMultipleBond(mol, at)) {
      // no electron but has one in a in cycle multiple bond
      res = OneElectronDonorType;
    } else {
      // no multiple bonds no electrons
      res = NoElectronDonorType;
    }
  } else if (nelec == 1) {
    if (incidentNonCyclicMultipleBond(mol, at, who)) {
      // the only available electron is going to be from the
      // external multiple bond this electron will not be available
      // for aromaticity if this atom is bonded to a more electro
      // negative atom
      const auto at2 = atomWithIndex(mol, who);
      if (exocyclicBondsStealElectrons &&
          PeriodicTable::getTable()->moreElectroNegative(atomicNum(mol, at2),
                                                         atomicNum(mol, at))) {
        res = VacantElectronDonorType;
      } else {
        res = OneElectronDonorType;
      }
    } else {
      // require that the atom have at least one multiple bond
      if (incidentMultipleBond(mol, at)) {
        res = OneElectronDonorType;
      }
      // account for the tropylium and cyclopropenyl cation cases
      else if (formalCharge(mol, at) == 1) {
        res = VacantElectronDonorType;
      }
    }
  } else {
    if (incidentNonCyclicMultipleBond(mol, at, who)) {
      // for cases with more than one electron :
      // if there is an incident multiple bond with an element that
      // is more electronegative than the this atom, count one less
      // electron
      const auto at2 = atomWithIndex(mol, who);
      if (exocyclicBondsStealElectrons &&
          PeriodicTable::getTable()->moreElectroNegative(atomicNum(mol, at2),
                                                         atomicNum(mol, at))) {
        --nelec;
      }
    }
    if (nelec % 2 == 1) {
      res = OneElectronDonorType;
    } else {
      res = TwoElectronDonorType;
    }
  }
  return res;
}

// The body of MolOps::countAtomElec.
template <class Mol, class AtomRef>
int countDonatableElectrons(const Mol &mol, AtomRef at) {
  // default valence :
  auto dv = PeriodicTable::getTable()->getDefaultValence(atomicNum(mol, at));
  if (dv <= 1) {
    // univalent elements can't be either aromatic or conjugated
    return -1;
  }

  // total atom degree:
  int degree = MolAccess::degree(mol, at) + totalNumHs(mol, at);

  for (const auto bond : atomBonds(mol, at)) {
    // don't count bonds that aren't actually contributing to the valence here:
    // if the bond is "real" (not undefined or zero), it always contributes to
    // valence/degree, and in case the bond is a query bond with no order, we
    // still need to check if the query is a bond query
    if (!valenceContrib(mol, bond, at) && !isBondOrderQuery(mol, bond)) {
      --degree;
    }
  }

  // if we are more than 3 coordinated we should not be aromatic
  if (degree > 3) {
    return -1;
  }

  // number of lone pair electrons = (outer shell elecs) - (default valence)
  auto nlp = PeriodicTable::getTable()->getNouterElecs(atomicNum(mol, at)) - dv;

  // subtract the charge to get the true number of lone pair electrons:
  nlp = std::max(nlp - formalCharge(mol, at), 0);

  int nRadicals = numRadicalElectrons(mol, at);

  // num electrons available for donation into the pi system:
  int res = (dv - degree) + nlp - nRadicals;

  if (res > 1) {
    // if we have an incident bond with order higher than 2,
    // (e.g. triple or higher), we only want to return 1 electron
    // we detect this using the total unsaturation, because we
    // know that there aren't multiple unsaturations (detected
    // above in isAtomCandForArom())
    int nUnsaturations =
        explicitValence(mol, at) - MolAccess::degree(mol, at);
    if (nUnsaturations > 1) {
      res = 1;
    }
  }

  return res;
}

// Returns the bonds in index order, so that a bond is found by its index in
// constant time.
template <class Mol>
auto bondsByIndex(Mol &mol) {
  std::vector<decltype(bondWithIndex(mol, 0))> bondsByIdx;
  bondsByIdx.reserve(mol.getNumBonds());
  for (const auto b : bonds(mol)) {
    bondsByIdx.push_back(b);
  }
  return bondsByIdx;
}

template <class Mol>
int mdlAromaticityHelper(Mol &mol, const RingInfo::RingsView &srings) {
  int narom = 0;
  // loop over all the atoms in the rings that can be candidates
  // for aromaticity
  // Atoms are candidates if
  //   - it is part of ring
  //   - has one or more electron to donate or has empty p-orbitals
  int natoms = mol.getNumAtoms();
  boost::dynamic_bitset<> acands(natoms);
  boost::dynamic_bitset<> aseen(natoms);
  VECT_EDON_TYPE edon(natoms);

  VECT_INT_VECT cRings;  // holder for rings that are candidates for aromaticity
  for (const auto sring : srings) {
    bool allAromatic = true;
    bool allDummy = true;

    for (auto firstIdx : sring) {
      const auto at = atomWithIndex(mol, firstIdx);

      if (allDummy && atomicNum(mol, at) != 0) {
        allDummy = false;
      }

      if (aseen[firstIdx]) {
        if (!acands[firstIdx]) {
          allAromatic = false;
        }
        continue;
      }
      aseen[firstIdx] = 1;

      // now that the atom is part of ring check if it can donate
      // electron or has empty orbitals. Record the donor type
      // information in 'edon' - we will need it when we get to
      // the Huckel rule later
      edon[firstIdx] = getAtomDonorTypeArom(mol, at, false);
      // we only accept one electron donors?
      if (edon[firstIdx] != OneElectronDonorType) {
        allAromatic = false;
        continue;
      }
      const bool allowThirdRow = false;
      const bool allowTripleBonds = false;
      const bool allowHigherExceptions = false;
      const bool onlyCorN = true;
      const bool allowExocyclicMultipleBonds = false;
      acands[firstIdx] = isAtomCandForArom(
          mol, at, edon[firstIdx], allowThirdRow, allowTripleBonds,
          allowHigherExceptions, onlyCorN, allowExocyclicMultipleBonds);
      if (!acands[firstIdx]) {
        allAromatic = false;
      }
    }
    if (allAromatic && !allDummy) {
      cRings.emplace_back(sring.begin(), sring.end());
    }
  }

  // first convert all rings to bonds ids
  VECT_INT_VECT brings;
  RingUtils::convertToBonds(cRings, brings, mol);

  const auto bondsByIdx = bondsByIndex(mol);

  for (const auto &fused : findAromaticFusedSystems(brings)) {
    const unsigned int maxFused = 6;
    const unsigned int minRingSize = 6;
    applyHuckelToFused(mol, cRings, brings, fused, edon, narom, maxFused,
                       bondsByIdx, minRingSize);
  }

  setMolProp(mol, common_properties::numArom, narom, true);

  return narom;
}

// sets the aromaticity flags according to MMFF
template <class Mol>
void setMMFFAromaticity(Mol &mol) {
  bool moveToNextRing = false;
  bool isNOSinRing = false;
  bool aromRingsAllSet = false;
  bool exoDoubleBond = false;
  bool canBeAromatic = false;
  unsigned int i;
  unsigned int j;
  unsigned int nextInRing;
  unsigned int pi_e = 0;
  int nAromSet = 0;
  int old_nAromSet = -1;
  const auto atomRings = ringInfo(mol)->atomRings();
  boost::dynamic_bitset<> aromBitVect(mol.getNumAtoms());
  boost::dynamic_bitset<> aromRingBitVect(atomRings.size());

  while ((!aromRingsAllSet) && atomRings.size() && (nAromSet > old_nAromSet)) {
    // loop over all rings
    for (i = 0; i < atomRings.size(); ++i) {
      // add 2 pi electrons for each double bond in the ring
      for (j = 0, pi_e = 0, moveToNextRing = false, isNOSinRing = false,
          exoDoubleBond = false;
           (!moveToNextRing) && (j < atomRings[i].size()); ++j) {
        const auto atom = atomWithIndex(mol, atomRings[i][j]);
        // remember if this atom is nitrogen, oxygen or divalent sulfur
        if ((atomicNum(mol, atom) == 7) || (atomicNum(mol, atom) == 8) ||
            ((atomicNum(mol, atom) == 16) && (degree(mol, atom) == 2))) {
          isNOSinRing = true;
        }
        // check whether this atom is double-bonded to next one in the ring
        nextInRing = (j == (atomRings[i].size() - 1)) ? atomRings[i][0]
                                                      : atomRings[i][j + 1];
        if (bondType(mol, bondBetween(mol, atomRings[i][j], nextInRing)) ==
            BondType::DOUBLE) {
          pi_e += 2;
        }
        // if this is not a double bond, check whether this is carbon
        // or nitrogen with total bond order = 4
        else {
          // if not, move on
          if ((atomicNum(mol, atom) != 6) &&
              (!((atomicNum(mol, atom) == 7) &&
                 (totalValence(mol, atom) == 4)))) {
            continue;
          }
          // loop over neighbors
          for (const auto nbrAtom : atomNeighbors(mol, atom)) {
            const auto nbrIdx = atomIndex(mol, nbrAtom);
            // if the neighbor is one of the ring atoms, skip it
            // since we are looking for exocyclic neighbors
            if (std::find(atomRings[i].begin(), atomRings[i].end(), nbrIdx) !=
                atomRings[i].end()) {
              continue;
            }
            // it the neighbor is single-bonded, skip it
            if (bondType(mol, bondBetween(mol, atomRings[i][j], nbrIdx)) ==
                BondType::SINGLE) {
              continue;
            }
            // if the neighbor is in a ring and its aromaticity
            // bit has not yet been set, then move to the next ring
            // we'll take care of this later
            if (ringInfo(mol)->numAtomRings(nbrIdx) &&
                (!(aromBitVect[nbrIdx]))) {
              moveToNextRing = true;
              break;
            }
            // if the neighbor is in an aromatic ring and is
            // double-bonded to the current atom, add 1 pi electron
            if (bondType(mol, bondBetween(mol, atomRings[i][j], nbrIdx)) ==
                BondType::DOUBLE) {
              if (atomIsAromatic(mol, nbrAtom)) {
                ++pi_e;
              } else {
                exoDoubleBond = true;
              }
            }
          }
        }
      }
      // if we quit the loop at an early stage because aromaticity
      // had not yet been set, then move to the next ring
      if (moveToNextRing) {
        continue;
      }
      // loop again over all ring atoms
      for (j = 0, canBeAromatic = true; j < atomRings[i].size(); ++j) {
        // set aromaticity as perceived
        aromBitVect[atomRings[i][j]] = 1;
        const auto atom = atomWithIndex(mol, atomRings[i][j]);
        // if this is is a non-sp2 carbon or nitrogen
        // then this ring can't be aromatic
        if (((atomicNum(mol, atom) == 6) || (atomicNum(mol, atom) == 7)) &&
            (hybridization(mol, atom) != HybridizationType::SP2)) {
          canBeAromatic = false;
        }
      }
      // if this ring can't be aromatic, move to the next one
      if (!canBeAromatic) {
        continue;
      }
      // if there is N, O, S; no exocyclic double bonds;
      // the ring has an odd number of terms: add 2 pi electrons
      if (isNOSinRing && (!exoDoubleBond) && (atomRings[i].size() % 2)) {
        pi_e += 2;
      }
      // if this ring satisfies the 4n+2 rule,
      // then mark its atoms as aromatic
      if ((pi_e > 2) && (!((pi_e - 2) % 4))) {
        aromRingBitVect[i] = 1;
        for (j = 0; j < atomRings[i].size(); ++j) {
          setAtomIsAromatic(mol, atomWithIndex(mol, atomRings[i][j]), true);
        }
      }
    }
    // termination criterion: if we did not manage to set any more
    // aromatic atoms compared to the previous iteration, then
    // stop looping
    old_nAromSet = nAromSet;
    nAromSet = 0;
    aromRingsAllSet = true;
    for (i = 0; i < atomRings.size(); ++i) {
      for (j = 0; j < atomRings[i].size(); ++j) {
        if (aromBitVect[atomRings[i][j]]) {
          ++nAromSet;
        } else {
          aromRingsAllSet = false;
        }
      }
    }
  }
  for (i = 0; i < atomRings.size(); ++i) {
    // if the ring is not aromatic, move to the next one
    if (!aromRingBitVect[i]) {
      continue;
    }
    for (j = 0; j < atomRings[i].size(); ++j) {
      // mark all ring bonds as aromatic
      nextInRing = (j == (atomRings[i].size() - 1)) ? atomRings[i][0]
                                                    : atomRings[i][j + 1];
      const auto bond = bondBetween(mol, atomRings[i][j], nextInRing);
      setBondType(mol, bond, BondType::AROMATIC);
      setBondIsAromatic(mol, bond, true);
    }
  }
  for (i = 0; i < atomRings.size(); ++i) {
    // if the ring is not aromatic, move to the next one
    if (!aromRingBitVect[i]) {
      continue;
    }
    for (j = 0; j < atomRings[i].size(); ++j) {
      const auto atom = atomWithIndex(mol, atomRings[i][j]);
      if (atomicNum(mol, atom) != 6) {
        int iv = calcImplicitValence(mol, atom);
        calcExplicitValence(mol, atom);
        if (iv) {
          fixHydrogenCount(mol, atom, iv);
        }
      }
    }
  }
}

template <class Mol>
int mmff94AromaticityHelper(Mol &mol, const RingInfo::RingsView &srings) {
  using MolOps::Kekulize;
  using v2::MolOps::Kekulize;
  // set aromaticity as done in MMFF94 init
  if (!hasMolProp(mol, common_properties::_MMFFSanitized)) {
    bool isAromaticSet = false;
    for (const auto atom : atoms(mol)) {
      if (atomIsAromatic(mol, atom)) {
        isAromaticSet = true;
        break;
      }
    }
    if (isAromaticSet) {
      Kekulize(mol, true);
    }
    setMolProp(mol, common_properties::_MMFFSanitized, 1, true);
  }
  setMMFFAromaticity(mol);

  // count aromatic rings for return value
  int narom = 1;
  for (const auto sring : srings) {
    bool isAromRing = true;
    for (auto &aid : sring) {
      if (!atomIsAromatic(mol, atomWithIndex(mol, aid))) {
        isAromRing = false;
        break;
      }
    }
    if (isAromRing) {
      narom++;
    }
  }

  return narom;
}

// use minRingSize=0 or maxRingSize=0 to ignore these constraints
template <class Mol>
int aromaticityHelper(Mol &mol, const RingInfo::RingsView &srings,
                      unsigned int minRingSize, unsigned int maxRingSize,
                      bool includeFused) {
  int narom = 0;
  // loop over all the atoms in the rings that can be candidates
  // for aromaticity
  // Atoms are candidates if
  //   - it is part of ring
  //   - has one or more electron to donate or has empty p-orbitals
  int natoms = mol.getNumAtoms();
  boost::dynamic_bitset<> acands(natoms);
  boost::dynamic_bitset<> aseen(natoms);
  VECT_EDON_TYPE edon(natoms);

  VECT_INT_VECT cRings;  // holder for rings that are candidates for aromaticity
  for (const auto sring : srings) {
    size_t ringSz = sring.size();
    // test ring size:
    if ((minRingSize && ringSz < minRingSize) ||
        (maxRingSize && ringSz > maxRingSize)) {
      continue;
    }
    bool allAromatic = true;
    bool allDummy = true;
    for (auto firstIdx : sring) {
      const auto at = atomWithIndex(mol, firstIdx);

      if (allDummy && !isAtomDummy(mol, at)) {
        allDummy = false;
      }

      if (aseen[firstIdx]) {
        if (!acands[firstIdx]) {
          allAromatic = false;
        }
        continue;
      }
      aseen[firstIdx] = 1;

      // Check if this atom can donate electrons or has empty orbitals.
      ElectronDonorType donorType = getAtomDonorTypeArom(mol, at);

      // Fix: Prevent aliphatic ether oxygens and sulfurs in macrocycles
      // (>= 9 members, this is what we use as the definition of macrocycle
      // elsewhere) from being falsely flagged as aromatic. In these large
      // rings, they act as simple bridges, not pi donors like in small rings
      // (e.g., furan).
      if (donorType == TwoElectronDonorType && ringSz >= 9) {
        if ((atomicNum(mol, at) == 8 || atomicNum(mol, at) == 16) &&
            degree(mol, at) == 2 && formalCharge(mol, at) == 0) {
          if (std::ranges::none_of(atomBonds(mol, at), [&mol](const auto bond) {
                return bondType(mol, bond) == BondType::DOUBLE ||
                       bondType(mol, bond) == BondType::TRIPLE;
              })) {
            donorType = NoElectronDonorType;
          }
        }
      }
      edon[firstIdx] = donorType;
      acands[firstIdx] = isAtomCandForArom(mol, at, donorType);
      if (!acands[firstIdx]) {
        allAromatic = false;
        // we can't break out of the loop over the rest of the ring here because
        // we still need to set edon and acands for the other atoms in the ring.
      }
    }
    if (allAromatic && !allDummy) {
      cRings.emplace_back(sring.begin(), sring.end());
    }
  }

  // first convert all rings to bonds ids
  VECT_INT_VECT brings;
  RingUtils::convertToBonds(cRings, brings, mol);

  const auto bondsByIdx = bondsByIndex(mol);

  if (!includeFused) {
    // now loop over all the candidate rings and check the
    // huckel rule - skipping fused systems
    for (size_t ri = 0; ri < cRings.size(); ++ri) {
      INT_VECT fused;
      fused.push_back(ri);
      const unsigned int maxFused = 6;
      const unsigned int minRingSize = 0;
      applyHuckelToFused(mol, cRings, brings, fused, edon, narom, maxFused,
                         bondsByIdx, minRingSize);
    }
  } else {
    // now loop over all the candidate rings and check the
    // huckel rule - of course paying attention to fused systems.
    for (const auto &fused : findAromaticFusedSystems(brings)) {
      applyHuckelToFused(mol, cRings, brings, fused, edon, narom, 6,
                         bondsByIdx);
    }
  }

  setMolProp(mol, common_properties::numArom, narom, true);

  return narom;
}

template <class Mol>
int setAromaticity(Mol &mol, MolOps::AromaticityModel model,
                   int (*func)(Mol &)) {
  using MolOps::symmetrizeSSSR;
  using v2::MolOps::symmetrizeSSSR;
  // This function used to check if the input molecule came
  // with aromaticity information, assumed it is correct and
  // did not touch it. Now it ignores that information entirely.

  auto *rings = ringInfo(mol);
  if (!rings->isInitialized()) {
    symmetrizeSSSR(mol);
  }
  const auto srings = rings->atomRings();

  switch (model) {
    case MolOps::AROMATICITY_DEFAULT:
    case MolOps::AROMATICITY_RDKIT:
      return aromaticityHelper(mol, srings, 0, 0, true);
    case MolOps::AROMATICITY_SIMPLE:
      return aromaticityHelper(mol, srings, 5, 6, false);
    case MolOps::AROMATICITY_MDL:
      return mdlAromaticityHelper(mol, srings);
    case MolOps::AROMATICITY_MMFF94:
      return mmff94AromaticityHelper(mol, srings);
    case MolOps::AROMATICITY_CUSTOM:
      PRECONDITION(
          func,
          "function must be set when aromaticity model is AROMATICITY_CUSTOM");
      return func(mol);
    default:
      throw ValueErrorException("Bad AromaticityModel");
  }
}
}  // namespace

namespace MolOps {
int countAtomElec(const Atom *at) {
  PRECONDITION(at, "bad atom");
  return countDonatableElectrons(at->getOwningMol(), at);
}

void setMMFFAromaticity(RWMol &mol) { RDKit::setMMFFAromaticity(mol); }

int setAromaticity(RWMol &mol, AromaticityModel model, int (*func)(RWMol &)) {
  return RDKit::setAromaticity(mol, model, func);
}
}  // namespace MolOps

namespace v2 {
namespace MolOps {
int countAtomElec(const RDMol &mol, unsigned int atomIdx) {
  return countDonatableElectrons(mol, atomindex_t(atomIdx));
}

void setMMFFAromaticity(RDMol &mol) { RDKit::setMMFFAromaticity(mol); }

int setAromaticity(RDMol &mol, AromaticityModel model, int (*func)(RDMol &)) {
  return RDKit::setAromaticity(mol, model, func);
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
