//
//  Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Aromaticity.h
//! The bodies of setAromaticity, setMMFFAromaticity, and the electron count
//! behind countAtomElec, as templates over the molecule type. Aromaticity.cpp
//! builds them for RWMol and V2/Aromaticity.cpp for v2's molecule; each
//! includes its handle specializations first and specializes
//! AromaticHydrogens.
#ifndef RD_SHARED_AROMATICITY_H
#define RD_SHARED_AROMATICITY_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Rings.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/types.h>

#include <boost/container/small_vector.hpp>
#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <set>
#include <span>
#include <unordered_set>
#include <vector>

namespace RDKit::Shared::Aromaticity {
using BondType = Bond::BondType;
using HybridizationType = Atom::HybridizationType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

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

//! What setMMFFAromaticity does with the hydrogens that a heteroatom in an
//! aromatic ring computed before the ring's bonds became aromatic, for each
//! molecule type. Aromaticity.cpp and V2/Aromaticity.cpp specialize it, with
//! a static member fixCount(mol, atom, numHs).
template <class Mol>
struct AromaticHydrogens;

// Returns whether the rings in ringIds are connected to each other. For
// aromaticity, two rings only count as fused if they share exactly one bond.
bool areRingsFused(const VECT_INT_VECT &brings, const INT_VECT &ringIds) {
  boost::container::small_vector<int, 6> reached{ringIds.front()};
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
  std::vector<boost::container::small_vector<int, 2>> ringsWithBond;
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
  const MolHandle molecule(mol);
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
      auto bond = BondHandle<Mol>(mol, bondsByIdx[bci.first]);
      bond.setIsAromatic(true);
      switch (bond.getBondType()) {
        case BondType::SINGLE:
        case BondType::DOUBLE:
          bond.setBondType(BondType::AROMATIC);
          molecule.getAtomWithIdx(bond.getBeginAtomIdx()).setIsAromatic(true);
          molecule.getAtomWithIdx(bond.getEndAtomIdx()).setIsAromatic(true);
          break;
        default:
          break;
      }
      doneBonds.insert(bond.getIdx());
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
bool incidentNonCyclicMultipleBond(const Mol &mol, AtomRef atomRef, int &who) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> at(mol, atomRef);
  // check if "at" has an non-cyclic multiple bond on it
  // if yes check which atom this bond goes to
  // and record the atomID in who
  for (const auto bond : at.bonds()) {
    if (!molecule.getRingInfo()->numBondRings(bond.getIdx())) {
      if (bond.getValenceContrib(at) >= 2.0) {
        who = bond.getOtherAtomIdx(at.getIdx());
        return true;
      }
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool incidentCyclicMultipleBond(const Mol &mol, AtomRef atomRef) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> at(mol, atomRef);
  for (const auto bond : at.bonds()) {
    if (molecule.getRingInfo()->numBondRings(bond.getIdx())) {
      if (bond.getValenceContrib(at) >= 2.0) {
        return true;
      }
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool incidentMultipleBond(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> at(mol, atomRef);
  auto deg = at.getDegree() + at.getNumExplicitHs();
  for (const auto bond : at.bonds()) {
    if (!std::lround(bond.getValenceContrib(at))) {
      --deg;
    }
  }
  return at.getValence(Atom::ValenceType::EXPLICIT) != deg;
}

// Returns whether the ring's atoms satisfy the Huckel rule, given the electron
// donor type of every atom in the molecule (edon). A ring with fewer than
// minRingSize atoms, or with more than one atom of AnyElectronDonorType, never
// does.
bool applyHuckel(std::span<const int> ring, const VECT_EDON_TYPE &edon,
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
  const MolHandle molecule(mol);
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
    boost::dynamic_bitset<> fusedBonds(molecule.getNumBonds());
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
    INT_VECT atsInRingSystem(molecule.getNumAtoms(), 0);
    for (auto ridx : curRs) {
      for (auto rid : srings[ridx]) {
        ++atsInRingSystem[rid];
      }
    }
    boost::container::small_vector<int, 8> ringAtoms;
    for (i = 0; i < atsInRingSystem.size(); ++i) {
      // condition for inclusion of an atom in the aromaticity of a fused ring
      // system is that it's present in one or two of the rings. this was #2895:
      // the central atom in acepentalene was being included in the count of
      // aromatic atoms
      if (atsInRingSystem[i] == 1 || atsInRingSystem[i] == 2) {
        ringAtoms.push_back(i);
      }
    }
    if (applyHuckel(ringAtoms, edon, minRingSize)) {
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
bool isAtomCandForArom(const Mol &mol, AtomRef atomRef,
                       const ElectronDonorType edon, bool allowThirdRow = true,
                       bool allowTripleBonds = true,
                       bool allowHigherExceptions = true, bool onlyCorN = false,
                       bool allowExocyclicMultipleBonds = true) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> at(mol, atomRef);
  if (onlyCorN && at.getAtomicNum() != 6 && at.getAtomicNum() != 7) {
    return false;
  }
  if (!allowThirdRow && at.getAtomicNum() > 10) {
    return false;
  }

  // limit aromaticity to:
  //   - the first two rows of the periodic table
  //   - Se and Te
  if (at.getAtomicNum() > 18 &&
      (!allowHigherExceptions ||
       (at.getAtomicNum() != 34 && at.getAtomicNum() != 52))) {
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
  auto defVal = PeriodicTable::getTable()->getDefaultValence(at.getAtomicNum());
  if (defVal > 0 && rdcast<int>(at.getTotalValence()) >
                        (PeriodicTable::getTable()->getDefaultValence(
                            at.getAtomicNum() - at.getFormalCharge()))) {
    return false;
  }

  // heteroatoms or charged carbons with radicals also disqualify us from being
  // considered. This was github issue 432 (heteroatoms) and 1936 (charged
  // carbons)
  if (at.getNumRadicalElectrons() &&
      (at.getAtomicNum() != 6 || at.getFormalCharge())) {
    return false;
  }

  // We are going to explicitly disallow atoms that have more
  // than one double or triple bond. This is to handle
  // the situation:
  //   C1=C=NC=N1 (sf.net bug 1934360)
  int nUnsaturations =
      at.getValence(Atom::ValenceType::EXPLICIT) - at.getDegree();
  if (nUnsaturations > 1) {
    unsigned int nMult = 0;
    for (const auto bond : at.bonds()) {
      switch (bond.getBondType()) {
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
    for (const auto bond : at.bonds()) {
      if ((bond.getBondType() == BondType::DOUBLE ||
           bond.getBondType() == BondType::TRIPLE) &&
          !molecule.getRingInfo()->numBondRings(bond.getIdx())) {
        return false;
      }
    }
  }

  return (true);
}

template <class Mol, class AtomRef>
ElectronDonorType getAtomDonorTypeArom(
    const Mol &mol, AtomRef atomRef, bool exocyclicBondsStealElectrons = true) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> at(mol, atomRef);
  if (at.getAtomicNum() == 0) {
    return incidentCyclicMultipleBond(mol, at.descriptor())
               ? OneElectronDonorType
               : AnyElectronDonorType;
  }

  ElectronDonorType res = NoElectronDonorType;
  auto nelec = at.countAtomElec();
  int who = -1;
  if (nelec < 0) {
    res = NoElectronDonorType;
  } else if (nelec == 0) {
    if (incidentNonCyclicMultipleBond(mol, at.descriptor(), who)) {
      // This is borderline:  no electron to spare but may have an empty
      // p-orbital
      // Not sure if this should return vacantElectronDonorType
      // FIX: explicitly doing this as a note for potential problems
      //
      res = VacantElectronDonorType;
    } else if (incidentCyclicMultipleBond(mol, at.descriptor())) {
      // no electron but has one in a in cycle multiple bond
      res = OneElectronDonorType;
    } else {
      // no multiple bonds no electrons
      res = NoElectronDonorType;
    }
  } else if (nelec == 1) {
    if (incidentNonCyclicMultipleBond(mol, at.descriptor(), who)) {
      // the only available electron is going to be from the
      // external multiple bond this electron will not be available
      // for aromaticity if this atom is bonded to a more electro
      // negative atom
      const auto at2 = molecule.getAtomWithIdx(who);
      if (exocyclicBondsStealElectrons &&
          PeriodicTable::getTable()->moreElectroNegative(at2.getAtomicNum(),
                                                         at.getAtomicNum())) {
        res = VacantElectronDonorType;
      } else {
        res = OneElectronDonorType;
      }
    } else {
      // require that the atom have at least one multiple bond
      if (incidentMultipleBond(mol, at.descriptor())) {
        res = OneElectronDonorType;
      }
      // account for the tropylium and cyclopropenyl cation cases
      else if (at.getFormalCharge() == 1) {
        res = VacantElectronDonorType;
      }
    }
  } else {
    if (incidentNonCyclicMultipleBond(mol, at.descriptor(), who)) {
      // for cases with more than one electron :
      // if there is an incident multiple bond with an element that
      // is more electronegative than the this atom, count one less
      // electron
      const auto at2 = molecule.getAtomWithIdx(who);
      if (exocyclicBondsStealElectrons &&
          PeriodicTable::getTable()->moreElectroNegative(at2.getAtomicNum(),
                                                         at.getAtomicNum())) {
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
int countDonatableElectrons(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> at(mol, atomRef);
  // default valence :
  auto dv = PeriodicTable::getTable()->getDefaultValence(at.getAtomicNum());
  if (dv <= 1) {
    // univalent elements can't be either aromatic or conjugated
    return -1;
  }

  // total atom degree:
  int degree = at.getDegree() + at.getTotalNumHs();

  for (const auto bond : at.bonds()) {
    // don't count bonds that aren't actually contributing to the valence here:
    // if the bond is "real" (not undefined or zero), it always contributes to
    // valence/degree, and in case the bond is a query bond with no order, we
    // still need to check if the query is a bond query
    if (!bond.getValenceContrib(at) && !bond.isBondOrderQuery()) {
      --degree;
    }
  }

  // if we are more than 3 coordinated we should not be aromatic
  if (degree > 3) {
    return -1;
  }

  // number of lone pair electrons = (outer shell elecs) - (default valence)
  auto nlp = PeriodicTable::getTable()->getNouterElecs(at.getAtomicNum()) - dv;

  // subtract the charge to get the true number of lone pair electrons:
  nlp = std::max(nlp - at.getFormalCharge(), 0);

  int nRadicals = at.getNumRadicalElectrons();

  // num electrons available for donation into the pi system:
  int res = (dv - degree) + nlp - nRadicals;

  if (res > 1) {
    // if we have an incident bond with order higher than 2,
    // (e.g. triple or higher), we only want to return 1 electron
    // we detect this using the total unsaturation, because we
    // know that there aren't multiple unsaturations (detected
    // above in isAtomCandForArom())
    int nUnsaturations =
        at.getValence(Atom::ValenceType::EXPLICIT) - at.getDegree();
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
  const MolHandle molecule(mol);
  std::vector<BondDescriptor<Mol>> bondsByIdx;
  bondsByIdx.reserve(molecule.getNumBonds());
  for (const auto b : molecule.bonds()) {
    bondsByIdx.push_back(b.descriptor());
  }
  return bondsByIdx;
}

template <class Mol>
int mdlAromaticityHelper(Mol &mol, const RingInfo::RingsView &srings) {
  const MolHandle molecule(mol);
  int narom = 0;
  // loop over all the atoms in the rings that can be candidates
  // for aromaticity
  // Atoms are candidates if
  //   - it is part of ring
  //   - has one or more electron to donate or has empty p-orbitals
  int natoms = molecule.getNumAtoms();
  boost::dynamic_bitset<> acands(natoms);
  boost::dynamic_bitset<> aseen(natoms);
  VECT_EDON_TYPE edon(natoms);

  VECT_INT_VECT cRings;  // holder for rings that are candidates for aromaticity
  for (const auto sring : srings) {
    bool allAromatic = true;
    bool allDummy = true;

    for (auto firstIdx : sring) {
      const auto at = molecule.getAtomWithIdx(firstIdx);

      if (allDummy && at.getAtomicNum() != 0) {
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
      edon[firstIdx] = getAtomDonorTypeArom(mol, at.descriptor(), false);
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
          mol, at.descriptor(), edon[firstIdx], allowThirdRow, allowTripleBonds,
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
  molecule.convertToBonds(cRings, brings);

  const auto bondsByIdx = bondsByIndex(mol);

  for (const auto &fused : findAromaticFusedSystems(brings)) {
    const unsigned int maxFused = 6;
    const unsigned int minRingSize = 6;
    applyHuckelToFused(mol, cRings, brings, fused, edon, narom, maxFused,
                       bondsByIdx, minRingSize);
  }

  molecule.setProp(common_properties::numArom, narom, true);

  return narom;
}

// sets the aromaticity flags according to MMFF
template <class Mol>
void setMMFFAromaticity(Mol &mol) {
  const MolHandle molecule(mol);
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
  const auto atomRings = molecule.getRingInfo()->atomRings();
  boost::dynamic_bitset<> aromBitVect(molecule.getNumAtoms());
  boost::dynamic_bitset<> aromRingBitVect(atomRings.size());

  while ((!aromRingsAllSet) && atomRings.size() && (nAromSet > old_nAromSet)) {
    // loop over all rings
    for (i = 0; i < atomRings.size(); ++i) {
      // add 2 pi electrons for each double bond in the ring
      for (j = 0, pi_e = 0, moveToNextRing = false, isNOSinRing = false,
          exoDoubleBond = false;
           (!moveToNextRing) && (j < atomRings[i].size()); ++j) {
        const auto atom = molecule.getAtomWithIdx(atomRings[i][j]);
        // remember if this atom is nitrogen, oxygen or divalent sulfur
        if ((atom.getAtomicNum() == 7) || (atom.getAtomicNum() == 8) ||
            ((atom.getAtomicNum() == 16) && (atom.getDegree() == 2))) {
          isNOSinRing = true;
        }
        // check whether this atom is double-bonded to next one in the ring
        nextInRing = (j == (atomRings[i].size() - 1)) ? atomRings[i][0]
                                                      : atomRings[i][j + 1];
        if (molecule.getBondBetweenAtoms(atomRings[i][j], nextInRing)
                .getBondType() == BondType::DOUBLE) {
          pi_e += 2;
        }
        // if this is not a double bond, check whether this is carbon
        // or nitrogen with total bond order = 4
        else {
          // if not, move on
          if ((atom.getAtomicNum() != 6) &&
              (!((atom.getAtomicNum() == 7) &&
                 (atom.getTotalValence() == 4)))) {
            continue;
          }
          // loop over neighbors
          for (const auto nbrAtom : atom.neighbors()) {
            const auto nbrIdx = nbrAtom.getIdx();
            // if the neighbor is one of the ring atoms, skip it
            // since we are looking for exocyclic neighbors
            if (std::find(atomRings[i].begin(), atomRings[i].end(), nbrIdx) !=
                atomRings[i].end()) {
              continue;
            }
            // it the neighbor is single-bonded, skip it
            if (molecule.getBondBetweenAtoms(atomRings[i][j], nbrIdx)
                    .getBondType() == BondType::SINGLE) {
              continue;
            }
            // if the neighbor is in a ring and its aromaticity
            // bit has not yet been set, then move to the next ring
            // we'll take care of this later
            if (molecule.getRingInfo()->numAtomRings(nbrIdx) &&
                (!(aromBitVect[nbrIdx]))) {
              moveToNextRing = true;
              break;
            }
            // if the neighbor is in an aromatic ring and is
            // double-bonded to the current atom, add 1 pi electron
            if (molecule.getBondBetweenAtoms(atomRings[i][j], nbrIdx)
                    .getBondType() == BondType::DOUBLE) {
              if (nbrAtom.getIsAromatic()) {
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
        const auto atom = molecule.getAtomWithIdx(atomRings[i][j]);
        // if this is is a non-sp2 carbon or nitrogen
        // then this ring can't be aromatic
        if (((atom.getAtomicNum() == 6) || (atom.getAtomicNum() == 7)) &&
            (atom.getHybridization() != HybridizationType::SP2)) {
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
          molecule.getAtomWithIdx(atomRings[i][j]).setIsAromatic(true);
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
      const auto bond =
          molecule.getBondBetweenAtoms(atomRings[i][j], nextInRing);
      bond.setBondType(BondType::AROMATIC);
      bond.setIsAromatic(true);
    }
  }
  for (i = 0; i < atomRings.size(); ++i) {
    // if the ring is not aromatic, move to the next one
    if (!aromRingBitVect[i]) {
      continue;
    }
    for (j = 0; j < atomRings[i].size(); ++j) {
      const auto atom = molecule.getAtomWithIdx(atomRings[i][j]);
      if (atom.getAtomicNum() != 6) {
        int iv = atom.calcImplicitValence();
        atom.calcExplicitValence();
        if (iv) {
          AromaticHydrogens<Mol>::fixCount(mol, atom.descriptor(), iv);
        }
      }
    }
  }
}

template <class Mol>
int mmff94AromaticityHelper(Mol &mol, const RingInfo::RingsView &srings) {
  const MolHandle molecule(mol);
  // set aromaticity as done in MMFF94 init
  if (!molecule.hasProp(common_properties::_MMFFSanitized)) {
    bool isAromaticSet = false;
    for (const auto atom : molecule.atoms()) {
      if (atom.getIsAromatic()) {
        isAromaticSet = true;
        break;
      }
    }
    if (isAromaticSet) {
      molecule.Kekulize(true, true);
    }
    molecule.setProp(common_properties::_MMFFSanitized, 1, true);
  }
  setMMFFAromaticity(mol);

  // count aromatic rings for return value
  int narom = 1;
  for (const auto sring : srings) {
    bool isAromRing = true;
    for (auto &aid : sring) {
      if (!molecule.getAtomWithIdx(aid).getIsAromatic()) {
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
  const MolHandle molecule(mol);
  int narom = 0;
  // loop over all the atoms in the rings that can be candidates
  // for aromaticity
  // Atoms are candidates if
  //   - it is part of ring
  //   - has one or more electron to donate or has empty p-orbitals
  int natoms = molecule.getNumAtoms();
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
      const auto at = molecule.getAtomWithIdx(firstIdx);

      if (allDummy && !at.isAtomDummy()) {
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
      ElectronDonorType donorType = getAtomDonorTypeArom(mol, at.descriptor());

      // Prevent aliphatic ether oxygens and sulfurs in macrocycles
      // (>= 9 members, this is what we use as the definition of macrocycle
      // elsewhere) from being falsely flagged as aromatic. In these large
      // rings, they act as simple bridges, not pi donors like in small rings
      // (e.g., furan).
      if (donorType == TwoElectronDonorType && ringSz >= 9) {
        if ((at.getAtomicNum() == 8 || at.getAtomicNum() == 16) &&
            at.getDegree() == 2 && at.getFormalCharge() == 0) {
          if (std::ranges::none_of(at.bonds(), [](const auto bond) {
                return bond.getBondType() == BondType::DOUBLE ||
                       bond.getBondType() == BondType::TRIPLE;
              })) {
            donorType = NoElectronDonorType;
          }
        }
      }
      edon[firstIdx] = donorType;
      acands[firstIdx] = isAtomCandForArom(mol, at.descriptor(), donorType);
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
  molecule.convertToBonds(cRings, brings);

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

  molecule.setProp(common_properties::numArom, narom, true);

  return narom;
}

template <class Mol>
int setAromaticity(Mol &mol, MolOps::AromaticityModel model,
                   int (*func)(Mol &)) {
  const MolHandle molecule(mol);
  auto *rings = molecule.getRingInfo();
  if (!rings->isInitialized()) {
    molecule.symmetrizeSSSR();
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
}  // namespace RDKit::Shared::Aromaticity

#endif
