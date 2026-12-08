//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDMolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/PeriodicTable.h>

#include <algorithm>
#include <cstdint>

namespace RDKit {
namespace v2 {
namespace {
bool isBondOrderQuery(const RDMol &mol, const uint32_t bondIndex) {
  if (const auto q = mol.getBondQuery(bondIndex)) {
    // complex bond type queries are also bond order queries!
    if (q->getTypeLabel() == "BondOrder" ||
        QueryOps::hasComplexBondTypeQuery(q)) {
      return true;
    }
  }
  return false;
}
}  // namespace

namespace MolOps {
int countAtomElec(const RDMol &mol, unsigned int atomIdx) {
  const AtomData &at = mol.getAtom(atomIdx);

  // default valence :
  auto dv = PeriodicTable::getTable()->getDefaultValence(at.getAtomicNum());
  if (dv <= 1) {
    // univalent elements can't be either aromatic or conjugated
    return -1;
  }

  // total atom degree:
  int degree = mol.getAtomDegree(atomIdx);

  auto [bondBegin, bondEnd] = mol.getAtomBonds(atomIdx);
  for (auto bondIt = bondBegin; bondIt != bondEnd; ++bondIt) {
    // don't count bonds that aren't actually contributing to the valence here:
    // if the bond is "real" (not undefined or zero), it always contributes to
    // valence/degree, and in case the bond is a query bond with no order, we
    // still need to check if the query is a bond query
    if (!mol.getBond(*bondIt).getTwiceValenceContrib(atomIdx) &&
        !isBondOrderQuery(mol, *bondIt)) {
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
        int(details::explicitValenceWithFixedHs(mol, atomIdx)) -
        int(mol.getAtomDegree(atomIdx, AtomEnums::NeighborType::EXPLICIT));
    if (nUnsaturations > 1) {
      res = 1;
    }
  }

  return res;
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit

// introduced for the sake of efficiency
// this is the maximum ring size that will be considered
// as a candidate for fused-ring aromaticity. This is picked to
// be a bit bigger than the outer ring in a porphyrin
// This came up while fixing sf.net issue249
const unsigned int maxFusedAromaticRingSize = 24;

// local utility namespace
namespace {
using namespace RDKit;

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

void markAtomsBondsArom(RDMol& mol, const INT_VECT &ringIds,
                        std::set<unsigned int> &doneBonds) {
  // mark the bonds
  // here we want to be careful. We don't want to mark the fusing bonds
  // as aromatic - only the outside bonds in a fused system are marked aromatic.
  // - loop through the rings and count the number of times each bond appears in
  //   all the fused rings.
  // - bonds that appears only once are marked aromatic
  INT_MAP_INT bndCntr;
  const auto& info = mol.getRingInfo();
  const auto &brings = info.bondsInRings;

  for (auto ri : ringIds) {
    const uint32_t ringBegin = info.ringBegins[ri];
    const uint32_t ringEnd = info.ringBegins[ri + 1];
    for (uint32_t idx = ringBegin; idx != ringEnd; ++idx) {
      const uint32_t bi = brings[idx];
      ++bndCntr[bi];
    }
  }
  // now mark single or double bonds that have a count of 1 and the atoms they
  // connect as aromatic
  auto &atomVec = mol.getAtomDataVector();
  auto &bondVec = mol.getBondDataVector();
  for (const auto &bci : bndCntr) {
    if (bci.second == 1) {
      auto &bond = bondVec[bci.first];
      bond.setIsAromatic(true);
      switch (bond.getBondType()) {
        case BondEnums::SINGLE:
        case BondEnums::DOUBLE:
          bond.setBondType(BondEnums::AROMATIC);
          atomVec[bond.getBeginAtomIdx()].setIsAromatic(true);
          atomVec[bond.getEndAtomIdx()].setIsAromatic(true);
          break;
        default:
          break;
      }
      doneBonds.insert(bci.first);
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

bool incidentNonCyclicMultipleBond(const RDMolAtom& at, int &who) {
  // check if "at" has an non-cyclic multiple bond on it
  // if yes check which atom this bond goes to
  // and record the atomID in who
  auto &mol = at.mol();
  for (const auto &bond : mol.atomBonds(at.index())) {
    if (!mol.getRingInfo().numBondRings(bond.index())) {
      if (bond.data().getValenceContrib(at.index()) >= 2.0) {
        who = bond.data().getOtherAtomIdx(at.index());
        return true;
      }
    }
  }
  return false;
}

bool incidentCyclicMultipleBond(const ConstRDMolAtom& at) {
  auto &mol = at.mol();
  for (const auto& bond : mol.atomBonds(at.index())) {
    if (mol.getRingInfo().numBondRings(bond.index())) {
      if (bond.data().getValenceContrib(at.index()) >= 2.0) {
        return true;
      }
    }
  }
  return false;
}


bool incidentMultipleBond(const ConstRDMolAtom& at) {
    const auto &mol = at.mol();
    auto deg = mol.getAtomDegree(at.index()) + at.data().getNumExplicitHs();
    for (const auto bond : mol.atomBonds(at.index())) {
      if (!std::lround(bond.data().getValenceContrib(at.index()))) {
        --deg;
      }
    }
    return at.data().getValence(RDKit::AtomData::ValenceType::EXPLICIT) != deg;
  }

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

void applyHuckelToFused(RDMol &mol,  // molecule of interest
                        const INT_VECT &srings,  // list of all aromaticity candidate rings
                        const INT_VECT &fused,       // list of ring ids in the current fused system
                        const VECT_EDON_TYPE &edon,  // electron donor state for each atom
                        INT_INT_VECT_MAP &ringNeighs,  // list of neighbors for each candidate ring
                        int &narom,                    // number of aromatic ring so far
                        unsigned int maxNumFusedRings,
                        unsigned int minRingSize) {

  // this function check huckel rule on a fused system it starts
  // with the individual rings in the system and then proceeds to
  // check for larger system i.e. if we have a 3 ring fused system,
  // huckel rule checked first on all the 1 ring subsystems then 2
  // rung subsystems etc.

  auto& info = mol.getRingInfo();
  auto brings = info.bondsInRings;
  auto arings = info.atomsInRings;

  std::unordered_set<int> aromRings;
  auto nrings = rdcast<unsigned int>(fused.size());
  INT_VECT curRs;
  curRs.push_back(fused.front());
  int pos = -1;
  unsigned int i;
  unsigned int curSize = 0;
  INT_VECT comb;

  size_t nRingBonds = 0;
  {
    for (auto ridx : fused) {
      const uint32_t ri = srings[ridx];
      const uint32_t ringBegin = info.ringBegins[ri];
      const uint32_t ringEnd = info.ringBegins[ri + 1];
      for (uint32_t idx = ringBegin; idx != ringEnd; ++idx) {
        nRingBonds++;
      }
    }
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
    if (ringNeighs.size() && !RingUtils::checkFused(curRs, ringNeighs)) {
      continue;
    }

    // check aromaticity on the current fused system
    INT_VECT atsInRingSystem(mol.getNumAtoms(), 0);
    for (auto ridx : curRs) {
      const uint32_t ri = srings[ridx];
      const uint32_t ringBegin = info.ringBegins[ri];
      const uint32_t ringEnd = info.ringBegins[ri + 1];
      for (uint32_t idx = ringBegin; idx != ringEnd; ++idx) {
        const uint32_t rid = arings[idx];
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
      // convert cRings positions to ring info indices for markAtomsBondsArom
      INT_VECT curRsInfo;
      for (auto ridx : curRs) {
        curRsInfo.push_back(srings[ridx]);
      }
      markAtomsBondsArom(mol, curRsInfo, doneBonds);

      // add the ring IDs to the aromatic rings found so far
      // avoid duplicates
      std::copy(curRs.begin(), curRs.end(),
                std::inserter(aromRings, aromRings.begin()));
    }  // end check huckel rule
  }  // end while(1)
  narom += rdcast<int>(aromRings.size());
}

bool isAtomCandForArom(const ConstRDMolAtom& at, const ElectronDonorType edon,
                       bool allowThirdRow = true, bool allowTripleBonds = true,
                       bool allowHigherExceptions = true, bool onlyCorN = false,
                       bool allowExocyclicMultipleBonds = true) {
  if (onlyCorN && at.data().getAtomicNum() != 6 && at.data().getAtomicNum() != 7) {
    return false;
  }
  if (!allowThirdRow && at.data().getAtomicNum() > 10) {
    return false;
  }

  // limit aromaticity to:
  //   - the first two rows of the periodic table
  //   - Se and Te
  if (at.data().getAtomicNum() > 18 &&
      (!allowHigherExceptions ||
       (at.data().getAtomicNum() != 34 && at.data().getAtomicNum() != 52))) {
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
  auto defVal =
    PeriodicTable::getTable()->getDefaultValence(at.data().getAtomicNum());
  if (defVal > 0 && rdcast<int>(at.data().getTotalValence()) >
                        (PeriodicTable::getTable()->getDefaultValence(
                         at.data().getAtomicNum() - at.data().getFormalCharge()))) {
    return false;
  }

  // heteroatoms or charged carbons with radicals also disqualify us from being
  // considered. This was github issue 432 (heteroatoms) and 1936 (charged
  // carbons)
  if (at.data().getNumRadicalElectrons() &&
      (at.data().getAtomicNum() != 6 || at.data().getFormalCharge())) {
    return false;
  }

  // We are going to explicitly disallow atoms that have more
  // than one double or triple bond. This is to handle
  // the situation:
  //   C1=C=NC=N1 (sf.net bug 1934360)
  int nUnsaturations =
    at.data().getValence(AtomData::ValenceType::EXPLICIT) - at.mol().getAtomDegree(at.index());
  if (nUnsaturations > 1) {
    unsigned int nMult = 0;
    const auto &mol = at.mol();
    const auto &bondVec = mol.getBondDataVector();
    auto [bnd_begin, bnd_end] = mol.getAtomBonds(at.index());
    for (; bnd_begin != bnd_end; ++bnd_begin) {
      const BondData &bond = bondVec[*bnd_begin];
      switch (bond.getBondType()) {
        case BondEnums::SINGLE:
        case BondEnums::AROMATIC:
          break;
        case BondEnums::DOUBLE:
          ++nMult;
          break;
        case BondEnums::TRIPLE:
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
    const auto &mol = at.mol();
    const auto &bondVec = mol.getBondDataVector();
    auto [bnd_begin, bnd_end] = mol.getAtomBonds(at.index());
    for (; bnd_begin != bnd_end; ++bnd_begin) {
      const uint32_t bondIdx = *bnd_begin;
      const BondData &bond = bondVec[bondIdx];
      if ((bond.getBondType() == BondEnums::DOUBLE ||
           bond.getBondType() == BondEnums::TRIPLE) &&
          !queryIsBondInRing2(ConstRDMolBond(&mol, bondIdx))) {
        return false;
      }
    }
  }

  return (true);
}

ElectronDonorType getAtomDonorTypeArom(
    const RDMolAtom& at, bool exocyclicBondsStealElectrons = true) {
  const auto &mol = at.mol();
  const auto &atomVec = mol.getAtomDataVector();
  if (at.data().getAtomicNum() == 0) {
    return incidentCyclicMultipleBond(at) ? OneElectronDonorType
                                          : AnyElectronDonorType;
  }

  ElectronDonorType res = NoElectronDonorType;
  auto nelec = MolOps::countAtomElec(at);
  int who = -1;
  if (nelec < 0) {
    res = NoElectronDonorType;
  } else if (nelec == 0) {
    if (incidentNonCyclicMultipleBond(at, who)) {
      // This is borderline:  no electron to spare but may have an empty
      // p-orbital
      // Not sure if this should return vacantElectronDonorType
      // FIX: explicitly doing this as a note for potential problems
      //
      res = VacantElectronDonorType;
    } else if (incidentCyclicMultipleBond(at)) {
      // no electron but has one in a in cycle multiple bond
      res = OneElectronDonorType;
    } else {
      // no multiple bonds no electrons
      res = NoElectronDonorType;
    }
  } else if (nelec == 1) {
    if (incidentNonCyclicMultipleBond(at, who)) {
      // the only available electron is going to be from the
      // external multiple bond this electron will not be available
      // for aromaticity if this atom is bonded to a more electro
      // negative atom
      const auto &at2 = atomVec[who];
      if (exocyclicBondsStealElectrons &&
          PeriodicTable::getTable()->moreElectroNegative(at2.getAtomicNum(),
                                                         at.data().getAtomicNum())) {
        res = VacantElectronDonorType;
      } else {
        res = OneElectronDonorType;
      }
    } else {
      // require that the atom have at least one multiple bond
      if (incidentMultipleBond(at)) {
        res = OneElectronDonorType;
      }
      // account for the tropylium and cyclopropenyl cation cases
      else if (at.data().getFormalCharge() == 1) {
        res = VacantElectronDonorType;
      }
    }
  } else {
    if (incidentNonCyclicMultipleBond(at, who)) {
      // for cases with more than one electron :
      // if there is an incident multiple bond with an element that
      // is more electronegative than the this atom, count one less
      // electron
      const auto &at2 = atomVec[who];
      if (exocyclicBondsStealElectrons &&
          PeriodicTable::getTable()->moreElectroNegative(at2.getAtomicNum(),
                                                         at.data().getAtomicNum())) {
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

}  // namespace

namespace {

int mdlAromaticityHelper(RDMol &mol, const RingInfoCache &ringInfo) {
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

  INT_VECT cRings;  // holder for rings that are candidates for aromaticity
  const std::vector<uint32_t> &atomRings = ringInfo.atomsInRings;
  const auto &atomVec = mol.getAtomDataVector();
  for (uint32_t ridx = 0; ridx < ringInfo.numRings(); ++ridx) {
    bool allAromatic = true;
    bool allDummy = true;
    const uint32_t ringBegin = ringInfo.ringBegins[ridx];
    const uint32_t ringEnd = ringInfo.ringBegins[ridx + 1];
    for (uint32_t idx = ringBegin; idx != ringEnd; ++idx) {
      const uint32_t firstIdx = atomRings[idx];
      const AtomData &at = atomVec[firstIdx];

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
      auto rd_at = RDMolAtom(&mol, firstIdx);
      edon[firstIdx] = getAtomDonorTypeArom(rd_at, false);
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
      const auto const_rd_at = ConstRDMolAtom(&mol, firstIdx);
      acands[firstIdx] = isAtomCandForArom(
          const_rd_at, edon[firstIdx], allowThirdRow, allowTripleBonds,
          allowHigherExceptions, onlyCorN, allowExocyclicMultipleBonds);
      if (!acands[firstIdx]) {
        allAromatic = false;
      }
    }
    if (allAromatic && !allDummy) {
      cRings.push_back(ridx);
    }
  }

  // make the neighbor map for the rings
  // i.e. a ring is a neighbor a another candidate ring if
  // shares at least one bond
  // useful to figure out fused systems
  INT_INT_VECT_MAP neighMap;
  RingUtils::makeRingNeighborMap(mol, cRings, neighMap, maxFusedAromaticRingSize, 1);

  // now loop over all the candidate rings and check the
  // huckel rule - of course paying attention to fused systems.
  INT_VECT doneRs;
  int curr = 0;
  auto cnrs = rdcast<int>(cRings.size());
  boost::dynamic_bitset<> fusDone(cnrs);
  INT_VECT fused;

  while (curr < cnrs) {
    fused.clear();
    RingUtils::pickFusedRings(curr, neighMap, fused, fusDone);
    const unsigned int maxFused = 6;
    const unsigned int minRingSize = 6;
    applyHuckelToFused(mol, cRings, fused, edon, neighMap, narom,
                       maxFused, minRingSize);

    int rix;
    for (rix = 0; rix < cnrs; ++rix) {
      if (!fusDone[rix]) {
        curr = rix;
        break;
      }
    }
    if (rix == cnrs) {
      break;
    }
  }

  mol.setMolProp(PropToken(common_properties::numArom), narom, true);

  return narom;
}

int mmff94AromaticityHelper(RDMol &mol, const RingInfoCache &ringInfo) {
  // set aromaticity as done in MMFF94 init
  if (!mol.hasProp(PropToken(common_properties::_MMFFSanitized))) {
    bool isAromaticSet = false;
    for (const auto atom : mol.atoms()) {
      if (atom.data().getIsAromatic()) {
        isAromaticSet = true;
        break;
      }
    }
    if (isAromaticSet) {
      MolOps::Kekulize(mol, true);
    }
    mol.setMolProp(PropToken(common_properties::_MMFFSanitized), 1, true);
  }
  setMMFFAromaticity(mol);

  // count aromatic rings for return value
  int narom = 1;
  const auto &atomVec = mol.getAtomDataVector();
  for(uint32_t ridx = 0; ridx < ringInfo.numRings(); ++ridx) {
    bool isAromRing = true;
    const uint32_t ringBegin = ringInfo.ringBegins[ridx];
    const uint32_t ringEnd = ringInfo.ringBegins[ridx + 1];
    for (uint32_t idx = ringBegin; idx != ringEnd; ++idx) {
      const uint32_t aid = ringInfo.atomsInRings[idx];
      if (!atomVec[aid].getIsAromatic()) {
        isAromRing = false;
        break;
      }
    }
    if (isAromRing) {narom++;}
  }

  return narom;
}

// use minRingSize=0 or maxRingSize=0 to ignore these constraints
int aromaticityHelper(RDMol &mol, RingInfoCache& ringInfo,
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

  const std::vector<uint32_t> &atomRings = ringInfo.atomsInRings;

  INT_VECT cRings;  // holder for rings that are candidates for aromaticity
  for(uint32_t ring_idx=0; ring_idx<ringInfo.numRings(); ++ring_idx) {
    size_t ringSz = ringInfo.ringSize(ring_idx);
    // test ring size:
    if ((minRingSize && ringSz < minRingSize) ||
        (maxRingSize && ringSz > maxRingSize)) {
      continue;
    }
    bool allAromatic = true;
    bool allDummy = true;

    const uint32_t ringBegin = ringInfo.ringBegins[ring_idx];
    const uint32_t ringEnd = ringInfo.ringBegins[ring_idx + 1];

    for (size_t atom_counter = ringBegin; atom_counter != ringEnd; atom_counter++) {
      const uint32_t firstIdx = atomRings[atom_counter];
      RDMolAtom at(&mol, firstIdx);
      if (allDummy && !isAtomDummy(at)) {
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
      edon[firstIdx] = getAtomDonorTypeArom(at);
      acands[firstIdx] = isAtomCandForArom(at, edon[firstIdx]);
      if (!acands[firstIdx]) {
        allAromatic = false;
      }
    }
    if (allAromatic && !allDummy) {
      cRings.push_back(ring_idx);
    }
  }

  if (!includeFused) {
    // now loop over all the candidate rings and check the
    // huckel rule - skipping fused systems
    INT_INT_VECT_MAP neighMap;
    for (size_t ri = 0; ri < cRings.size(); ++ri) {
      INT_VECT fused;
      fused.push_back(ri);
      const unsigned int maxFused = 6;
      const unsigned int minRingSize = 0;
      applyHuckelToFused(mol, cRings, fused, edon, neighMap, narom,
                         maxFused, minRingSize);
    }
  } else {
    // make the neighbor map for the rings
    // i.e. a ring is a neighbor a another candidate ring if
    // shares at least one bond
    // useful to figure out fused systems
    INT_INT_VECT_MAP neighMap;
    RingUtils::makeRingNeighborMap(mol, cRings, neighMap, maxFusedAromaticRingSize,
                                   1);

    // now loop over all the candidate rings and check the
    // huckel rule - of course paying attention to fused systems.
    INT_VECT doneRs;
    int curr = 0;
    auto cnrs = rdcast<int>(cRings.size());
    boost::dynamic_bitset<> fusDone(cnrs);
    INT_VECT fused;
    while (curr < cnrs) {
      fused.clear();
      RingUtils::pickFusedRings(curr, neighMap, fused, fusDone);
      applyHuckelToFused(mol, cRings, fused, edon, neighMap, narom, 6);

      int rix;
      for (rix = 0; rix < cnrs; ++rix) {
        if (!fusDone[rix]) {
          curr = rix;
          break;
        }
      }
      if (rix == cnrs) {
        break;
      }
    }
  }

  mol.setMolProp(PropToken(common_properties::numArom), narom, true);
  return narom;
}


}  // end of anonymous namespace

// sets the aromaticity flags according to MMFF
void setMMFFAromaticity(RDMol &mol) {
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
  auto& ringInfo = mol.getRingInfo();
  auto &atomRings = ringInfo.atomsInRings;
  auto &atomVec = mol.getAtomDataVector();
  auto &bondVec = mol.getBondDataVector();
  boost::dynamic_bitset<> aromBitVect(mol.getNumAtoms());
  boost::dynamic_bitset<> aromRingBitVect(atomRings.size());

  while ((!aromRingsAllSet) && atomRings.size() && (nAromSet > old_nAromSet)) {
    // loop over all rings
    for (i = 0; i < ringInfo.numRings(); ++i) {
      const uint32_t ringBegin = ringInfo.ringBegins[i];
      const uint32_t ringEnd = ringInfo.ringBegins[i + 1];
      const uint32_t ringSize = ringEnd - ringBegin;
      // add 2 pi electrons for each double bond in the ring
      for (j = 0, pi_e = 0, moveToNextRing = false, isNOSinRing = false,
          exoDoubleBond = false;
           (!moveToNextRing) && (j < ringSize); ++j) {
        const uint32_t atomIdx = atomRings[ringBegin + j];
        const AtomData &atom = atomVec[atomIdx];
        // remember if this atom is nitrogen, oxygen or divalent sulfur
        if ((atom.getAtomicNum() == 7) || (atom.getAtomicNum() == 8) ||
            ((atom.getAtomicNum() == 16) && (mol.getAtomDegree(atomIdx) == 2))) {
          isNOSinRing = true;
        }

        // check whether this atom is double-bonded to next one in the ring
        nextInRing = (j == (ringSize - 1)) ? atomRings[ringBegin+0]
                                                      : atomRings[ringBegin + j + 1];

        if (bondVec[mol.getBondIndexBetweenAtoms(atomIdx, nextInRing)]
            .getBondType() == BondEnums::DOUBLE) {
          pi_e += 2;
        }
        // if this is not a double bond, check whether this is carbon
        // or nitrogen with total bond order = 4
        else {
          // if not, move on
          if ((atom.getAtomicNum() != 6) &&
              (!((atom.getAtomicNum() == 7) &&
                 ((atom.getValence(AtomData::ValenceType::EXPLICIT) +
                   atom.getNumImplicitHs()) == 4)))) {
            continue;
          }
          // loop over neighbors
          auto [nbrIdx, endNbrs] = mol.getAtomNeighbors(atomIdx);
          for (; nbrIdx != endNbrs; ++nbrIdx) {
            const AtomData &nbrAtom = atomVec[*nbrIdx];
            // if the neighbor is one of the ring atoms, skip it
            // since we are looking for exocyclic neighbors
            if (std::find(&atomRings[ringBegin], &atomRings[ringBegin+ringSize],
                          *nbrIdx) != &atomRings[ringBegin+ringSize]) {
              continue;
            }
            // it the neighbor is single-bonded, skip it
            if (bondVec[mol.getBondIndexBetweenAtoms(atomIdx, *nbrIdx)]
                    .getBondType() == BondEnums::SINGLE) {
              continue;
            }
            // if the neighbor is in a ring and its aromaticity
            // bit has not yet been set, then move to the next ring
            // we'll take care of this later
            if (queryIsAtomInRing2(ConstRDMolAtom(&mol,*nbrIdx)) &&
                (!(aromBitVect[*nbrIdx]))) {
              moveToNextRing = true;
              break;
            }
            // if the neighbor is in an aromatic ring and is
            // double-bonded to the current atom, add 1 pi electron
            if (bondVec[mol.getBondIndexBetweenAtoms(atomIdx, *nbrIdx)]
                    .getBondType() == BondEnums::DOUBLE) {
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
      for (j = 0, canBeAromatic = true; j < ringSize; ++j) {
        // set aromaticity as perceived
        aromBitVect[atomRings[ringBegin + j]] = 1;
        const AtomData &atom = atomVec[atomRings[ringBegin + j]];
        // if this is is a non-sp2 carbon or nitrogen
        // then this ring can't be aromatic
        if (((atom.getAtomicNum() == 6) || (atom.getAtomicNum() == 7)) &&
            (atom.getHybridization() != AtomEnums::SP2)) {
          canBeAromatic = false;
        }
      }
      // if this ring can't be aromatic, move to the next one
      if (!canBeAromatic) {
        continue;
      }
      // if there is N, O, S; no exocyclic double bonds;
      // the ring has an odd number of terms: add 2 pi electrons
      if (isNOSinRing && (!exoDoubleBond) && (ringSize % 2)) {
        pi_e += 2;
      }
      // if this ring satisfies the 4n+2 rule,
      // then mark its atoms as aromatic
      if ((pi_e > 2) && (!((pi_e - 2) % 4))) {
        aromRingBitVect[i] = 1;
        for (j = 0; j < ringSize; ++j) {
          atomVec[atomRings[ringBegin + j]].setIsAromatic(true);
        }
      }
    }
    // termination criterion: if we did not manage to set any more
    // aromatic atoms compared to the previous iteration, then
    // stop looping
    old_nAromSet = nAromSet;
    nAromSet = 0;
    aromRingsAllSet = true;
    for (i = 0; i < ringInfo.numRings(); ++i) {
      const uint32_t ringBegin = ringInfo.ringBegins[i];
      const uint32_t ringEnd = ringInfo.ringBegins[i + 1];
      const uint32_t ringSize = ringEnd - ringBegin;
      for (j = 0; j < ringSize; ++j) {
        if (aromBitVect[atomRings[ringBegin + j]]) {
          ++nAromSet;
        } else {
          aromRingsAllSet = false;
        }
      }
    }
  }
  for (i = 0; i < ringInfo.numRings(); ++i) {
    // if the ring is not aromatic, move to the next one
    const uint32_t ringBegin = ringInfo.ringBegins[i];
    const uint32_t ringEnd = ringInfo.ringBegins[i + 1];
    const uint32_t ringSize = ringEnd - ringBegin;
    if (!aromRingBitVect[i]) {
      continue;
    }
    for (j = 0; j < ringSize; ++j) {
      // mark all ring bonds as aromatic
      nextInRing = (j == (ringSize - 1)) ? atomRings[ringBegin + 0]
                                                    : atomRings[ringBegin + j + 1];
      auto &bond =
          bondVec[mol.getBondIndexBetweenAtoms(atomRings[ringBegin + j],
                                               nextInRing)];
      bond.setBondType(BondEnums::AROMATIC);
      bond.setIsAromatic(true);
    }
  }
  
  for (i = 0; i < ringInfo.numRings(); ++i) {
    const uint32_t ringBegin = ringInfo.ringBegins[i];
    const uint32_t ringEnd = ringInfo.ringBegins[i + 1];
    const uint32_t ringSize = ringEnd - ringBegin;
    // if the ring is not aromatic, move to the next one
    if (!aromRingBitVect[i]) {
      continue;
    }
    for (j = 0; j < ringSize; ++j) {
      const uint32_t atomIdx = atomRings[ringBegin + j];
      AtomData &atom = atomVec[atomIdx];
      if (atom.getAtomicNum() != 6) {
        int iv = mol.calcAtomImplicitValence(atomIdx, false);
        mol.calcAtomExplicitValence(atomIdx, false);
        if (iv) {
          atom.setNumExplicitHs(iv);
          mol.calcAtomImplicitValence(atomIdx, false);
        }
      }
    }
  }
}

namespace {
int setAromaticityImpl(RDMol &mol, AromaticityModel model,
                       std::function<int(RDMol &)> func) {
  // This function used to check if the input molecule came
  // with aromaticity information, assumed it is correct and
  // did not touch it. Now it ignores that information entirely.

  if (!mol.getRingInfo().isInitialized()) {
    MolOps::symmetrizeSSSR(mol);
  }
  auto &ring_info = mol.getRingInfo();
  int res;
  switch (model) {
    case AROMATICITY_DEFAULT:
    case AROMATICITY_RDKIT:
      res = aromaticityHelper(mol, ring_info, 0, 0, true);
      break;
    case AROMATICITY_SIMPLE:
      res = aromaticityHelper(mol, ring_info, 5, 6, false);
      break;
    case AROMATICITY_MDL:
      res = mdlAromaticityHelper(mol, ring_info);
      break;
    case AROMATICITY_MMFF94:
      res = mmff94AromaticityHelper(mol, ring_info);
      break;
    case AROMATICITY_CUSTOM:
      PRECONDITION(
          func,
          "function must be set when aromaticity model is AROMATICITY_CUSTOM");
      res = func(mol);
      break;
    default:
      throw ValueErrorException("Bad AromaticityModel");
  }
  return res;
}
}  // namespace

int setAromaticity(RDMol &mol, AromaticityModel model, int (*func)(RDMol &)) {
  return setAromaticityImpl(mol, model, func);
}
