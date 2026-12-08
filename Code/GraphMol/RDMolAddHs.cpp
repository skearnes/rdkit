//
//  Copyright (C) 2003-2025 Greg Landrum and other RDKit contributors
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
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <vector>

namespace RDKit {
namespace v2 {
namespace {
std::map<unsigned int, std::vector<unsigned int>> getIsoMap(RDMol &mol) {
  std::map<unsigned int, std::vector<unsigned int>> isoMap;
  // Wipe any existing _isotopicHs entries; they will be recomputed from
  // the molecule's current isotope-bearing H neighbors below.
  mol.clearAtomPropIfPresent(PropToken(common_properties::_isotopicHs));
  auto &bondVec = mol.getBondDataVector();
  const auto &atomVec = mol.getAtomDataVector();
  for (uint32_t bondIdx = 0, numBonds = uint32_t(bondVec.size());
       bondIdx < numBonds; ++bondIdx) {
    const BondData &bond = bondVec[bondIdx];
    const atomindex_t baIdx = bond.getBeginAtomIdx();
    const atomindex_t eaIdx = bond.getEndAtomIdx();
    const AtomData &ba = atomVec[baIdx];
    const AtomData &ea = atomVec[eaIdx];
    int ha = -1;
    unsigned int iso = 0;
    if (ba.getAtomicNum() == 1 && ba.getIsotope() && ea.getAtomicNum() != 1) {
      ha = eaIdx;
      iso = ba.getIsotope();
    } else if (ea.getAtomicNum() == 1 && ea.getIsotope() &&
               ba.getAtomicNum() != 1) {
      ha = baIdx;
      iso = ea.getIsotope();
    }
    if (ha == -1) {
      continue;
    }
    isoMap[ha].push_back(iso);
  }
  return isoMap;
}

//! Returns the number of swaps that turn \c probe into the order of the
//! atom's bonds, as Atom::getPerturbationOrder does.
int atomPerturbationOrder(const RDMol &mol, atomindex_t atomIdx,
                          const INT_LIST &probe) {
  auto [beginBonds, endBonds] = mol.getAtomBonds(atomIdx);
  const INT_LIST ref(beginBonds, endBonds);
  return static_cast<int>(countSwapsToInterconvert(probe, ref));
}

bool may_need_extra_H(const RDMol &mol, atomindex_t atomIdx,
                      unsigned int totalValence) {
  unsigned single_bonds = 0;
  unsigned aromatic_bonds = 0;
  const auto &bondVec = mol.getBondDataVector();
  auto [bondBegin, bondEnd] = mol.getAtomBonds(atomIdx);
  for (auto it = bondBegin; it != bondEnd; ++it) {
    const BondData &bond = bondVec[*it];
    if (bond.getBondType() == BondEnums::BondType::SINGLE) {
      ++single_bonds;
    } else if (bond.getBondType() == BondEnums::BondType::AROMATIC) {
      ++aromatic_bonds;
    } else {
      return false;
    }
  }
  return single_bonds == 1 && aromatic_bonds == 2 && totalValence == 3;
}

//! Returns whether the atom has square planar, trigonal bipyramidal, or
//! octahedral stereo, as Chirality::hasNonTetrahedralStereo does.
bool hasNonTetrahedralStereo(const AtomData &atom) {
  const auto tag = atom.getChiralTag();
  return tag == AtomEnums::ChiralType::CHI_SQUAREPLANAR ||
         tag == AtomEnums::ChiralType::CHI_TRIGONALBIPYRAMIDAL ||
         tag == AtomEnums::ChiralType::CHI_OCTAHEDRAL;
}

}  // namespace

namespace MolOps {
namespace {
//! What v1 keeps on an atom while removeHs runs. A vector of these follows
//! the atoms' indices as hydrogens are removed.
struct HeavyAtomRecord {
  //! Whether the atom's count was fixed when removeHs began: v1's
  //! noImplicit.
  bool fixedBefore = false;
  //! The hydrogens removeHs has added to the atom's count: v1's
  //! explicit-hydrogen count for an atom whose count was computed.
  unsigned int addedHs = 0;
  //! The atom's valence when the hydrogens to remove were chosen, which v1
  //! reads from its valence cache.
  unsigned int valence = 0;
};

// returns whether or not an adjustment was made, in case we want that info
bool adjustStereoAtomsIfRequired(RDMol &mol, atomindex_t atomIdx,
                                 atomindex_t heavyAtomIdx) {
  // nothing we can do if the degree is only 2 (and we should have covered
  // that earlier anyway)
  if (mol.getAtomDegree(heavyAtomIdx, AtomEnums::NeighborType::EXPLICIT) ==
      2) {
    return false;
  }
  if (mol.getBondIndexBetweenAtoms(atomIdx, heavyAtomIdx) ==
      std::numeric_limits<uint32_t>::max()) {
    return false;
  }
  auto [hbBegin, hbEnd] = mol.getAtomBonds(heavyAtomIdx);
  for (auto bIt = hbBegin; bIt != hbEnd; ++bIt) {
    BondData &bnd = mol.getBond(*bIt);
    if (bnd.getBondType() != BondEnums::BondType::DOUBLE ||
        bnd.getStereo() <= BondEnums::BondStereo::STEREOANY) {
      continue;
    }
    if (!mol.hasBondStereoAtoms(*bIt)) {
      continue;
    }
    const atomindex_t *stereoAtoms = mol.getBondStereoAtoms(*bIt);
    const atomindex_t storedA = stereoAtoms[0];
    const atomindex_t storedB = stereoAtoms[1];
    int slot = -1;
    if (storedA == atomIdx) {
      slot = 0;
    } else if (storedB == atomIdx) {
      slot = 1;
    } else {
      continue;
    }
    // find another neighbor of the heavy atom (not the double-bond partner,
    // not the H being removed) and substitute it into the stereo-atom slot.
    const atomindex_t dblNbrIdx = bnd.getOtherAtomIdx(heavyAtomIdx);
    auto [nbrBegin, nbrEnd] = mol.getAtomNeighbors(heavyAtomIdx);
    for (auto nIt = nbrBegin; nIt != nbrEnd; ++nIt) {
      const uint32_t nbrIdx = *nIt;
      if (nbrIdx == dblNbrIdx || nbrIdx == atomIdx) {
        continue;
      }
      const atomindex_t newA =
          (slot == 0) ? atomindex_t(nbrIdx) : storedA;
      const atomindex_t newB =
          (slot == 1) ? atomindex_t(nbrIdx) : storedB;
      mol.setBondStereoAtoms(*bIt, newA, newB);
      bool madeAdjustment = true;
      switch (bnd.getStereo()) {
        case BondEnums::BondStereo::STEREOCIS:
          bnd.setStereo(BondEnums::BondStereo::STEREOTRANS);
          break;
        case BondEnums::BondStereo::STEREOTRANS:
          bnd.setStereo(BondEnums::BondStereo::STEREOCIS);
          break;
        default:
          // I think we shouldn't need to do anything with E and Z...
          madeAdjustment = false;
          break;
      }
      return madeAdjustment;
    }
  }
  return false;
}

void molRemoveH(RDMol &mol, atomindex_t idx, bool updateExplicitCount,
                std::vector<HeavyAtomRecord> &records) {
  AtomData &atom = mol.getAtom(idx);
  PRECONDITION(atom.getAtomicNum() == 1, "idx corresponds to a non-Hydrogen");

  // Snapshot the bond indices for this H atom; we'll iterate over them
  // while mutating bond / atom state but the adjacency itself isn't
  // changing until removeAtom at the end.
  auto [hBondBegin, hBondEnd] = mol.getAtomBonds(idx);
  std::vector<uint32_t> hBondIndices(hBondBegin, hBondEnd);

  for (const uint32_t bondIdx : hBondIndices) {
    BondData &bond = mol.getBond(bondIdx);
    const atomindex_t heavyAtomIdx = bond.getOtherAtomIdx(idx);
    AtomData &heavyAtom = mol.getAtom(heavyAtomIdx);
    const int heavyAtomNum = heavyAtom.getAtomicNum();
    HeavyAtomRecord &record = records[heavyAtomIdx];

    // The neighbor keeps the H in a fixed count if we were told to
    // *or* if the neighbor is chiral, in which case the H is needed
    // in order to complete the coordination
    // *or* if the neighbor's count was already fixed:
    bool keepH = updateExplicitCount || record.fixedBefore ||
                 heavyAtom.getChiralTag() !=
                     AtomEnums::ChiralType::CHI_UNSPECIFIED;
    if (!keepH) {
      // this is a special case related to Issue 228 and the
      // "disappearing Hydrogen" problem discussed in MolOps::adjustHs
      //
      // If we remove a hydrogen from an aromatic N or P, or if
      // the heavy atom it is connected to is not in its default
      // valence state, we need to be *sure* to keep it in the count,
      // even if the H itself isn't marked as explicit
      const INT_VECT &defaultVs =
          PeriodicTable::getTable()->getValenceList(heavyAtomNum);
      keepH = ((heavyAtomNum == 7 || heavyAtomNum == 15 ||
                may_need_extra_H(mol, heavyAtomIdx, record.valence)) &&
               mol.isAromaticAtom(heavyAtomIdx)) ||
              (std::find(defaultVs.begin() + 1, defaultVs.end(),
                         int(record.valence)) != defaultVs.end());
    }
    if (keepH) {
      heavyAtom.setNumImplicitHs(heavyAtom.getNumImplicitHs() + 1);
      ++record.addedHs;
    }

    // One other consequence of removing the H from the graph is that we
    // may change the ordering of the bonds about a chiral center, which
    // may change the chiral label at that atom. Handle it explicitly.
    if (heavyAtom.getChiralTag() != AtomEnums::ChiralType::CHI_UNSPECIFIED) {
      INT_LIST neighborBondIndices;
      auto [habBegin, habEnd] = mol.getAtomBonds(heavyAtomIdx);
      for (auto it = habBegin; it != habEnd; ++it) {
        if (*it != bondIdx) {
          neighborBondIndices.push_back(int(*it));
        }
      }
      neighborBondIndices.push_back(int(bondIdx));
      const int nSwaps =
          atomPerturbationOrder(mol, heavyAtomIdx, neighborBondIndices);
      if (nSwaps % 2) {
        mol.invertAtomChirality(heavyAtomIdx);
      }
    }

    // If we are removing a H atom that defines bond stereo (e.g. imines),
    // also remove the bond stereo information, as it is no longer valid.
    if (mol.getAtomDegree(heavyAtomIdx, AtomEnums::NeighborType::EXPLICIT) ==
        2) {
      auto [habBegin, habEnd] = mol.getAtomBonds(heavyAtomIdx);
      for (auto it = habBegin; it != habEnd; ++it) {
        if (*it != bondIdx) {
          BondData &nbnd = mol.getBond(*it);
          if (nbnd.getStereo() > BondEnums::BondStereo::STEREOANY) {
            nbnd.setStereo(BondEnums::BondStereo::STEREONONE);
            mol.clearBondStereoAtoms(*it);
          }
          break;
        }
      }
    }

    // wavy bond → mark the beginning atom with _UnknownStereo
    if (bond.getBondDir() == BondEnums::BondDir::UNKNOWN &&
        bond.getBeginAtomIdx() == heavyAtomIdx) {
      mol.setSingleAtomProp(PropToken(common_properties::_UnknownStereo),
                            heavyAtomIdx, 1);
    } else if (bond.getBondDir() == BondEnums::BondDir::ENDDOWNRIGHT ||
               bond.getBondDir() == BondEnums::BondDir::ENDUPRIGHT) {
      // if the direction is set on this bond and the atom it's connected to
      // has no other single bonds with directions set, then we need to set
      // direction on one of the other neighbors in order to avoid double
      // bond stereochemistry possibly being lost. This was github #754
      bool foundADir = false;
      uint32_t oBondIdx = std::numeric_limits<uint32_t>::max();
      auto [habBegin, habEnd] = mol.getAtomBonds(heavyAtomIdx);
      for (auto it = habBegin; it != habEnd; ++it) {
        if (*it == bondIdx) {
          continue;
        }
        BondData &nbnd = mol.getBond(*it);
        if (nbnd.getBondType() == BondEnums::BondType::SINGLE) {
          if (nbnd.getBondDir() == BondEnums::BondDir::NONE) {
            oBondIdx = *it;
          } else {
            foundADir = true;
          }
        }
      }
      if (!foundADir && oBondIdx != std::numeric_limits<uint32_t>::max()) {
        BondData &oBond = mol.getBond(oBondIdx);
        const bool flipIt = (oBond.getBeginAtomIdx() == heavyAtomIdx) &&
                            (bond.getBeginAtomIdx() == heavyAtomIdx);
        if (flipIt) {
          oBond.setBondDir(
              bond.getBondDir() == BondEnums::BondDir::ENDDOWNRIGHT
                  ? BondEnums::BondDir::ENDUPRIGHT
                  : BondEnums::BondDir::ENDDOWNRIGHT);
        } else {
          oBond.setBondDir(bond.getBondDir());
        }
      }
      adjustStereoAtomsIfRequired(mol, idx, heavyAtomIdx);
    } else {
      adjustStereoAtomsIfRequired(mol, idx, heavyAtomIdx);
    }

    // remove the bond from any SGroups that might include it.
    for (auto &sg : mol.getSubstanceGroups()) {
      sg.removeBondWithIdx(bondIdx);
    }
  }

  // Finally, remove the atom from any SGroups that might include it, so the
  // SGroups don't get removed in removeAtom(). Since we allow removing
  // SGroup SAP lvidx H atoms, check for those and update them.
  for (auto &sg : mol.getSubstanceGroups()) {
    sg.removeAtomWithIdx(idx);
    sg.removeParentAtomWithIdx(idx);
    for (auto &sap : sg.getAttachPoints()) {
      if (sap.lvIdx == static_cast<int>(idx)) {
        sap.lvIdx = -1;
      }
    }
  }
  // computed properties will be cleared after all hydrogens are removed
  const bool clearProps = false;
  mol.removeAtom(idx, clearProps);
  records.erase(records.begin() + idx);
}

bool shouldRemoveH(const RDMol &mol, atomindex_t atomIdx,
                   const RemoveHsParameters &ps) {
  const AtomData &atom = mol.getAtom(atomIdx);
  if (atom.getAtomicNum() != 1) {
    return false;
  }
  if (!ps.removeWithQuery && mol.hasAtomQuery(atomIdx)) {
    return false;
  }
  const uint32_t degree =
      mol.getAtomDegree(atomIdx, AtomEnums::NeighborType::EXPLICIT);
  if (!ps.removeDegreeZero && degree == 0) {
    if (ps.showWarnings) {
      BOOST_LOG(rdWarningLog)
          << "WARNING: not removing hydrogen atom without neighbors"
          << std::endl;
    }
    return false;
  }
  if (!ps.removeHigherDegrees && degree > 1) {
    return false;
  }
  if (!ps.removeIsotopes && !ps.removeAndTrackIsotopes && atom.getIsotope()) {
    return false;
  }
  if (!ps.removeNonimplicit &&
      !mol.hasAtomProp(PropToken(common_properties::isImplicit), atomIdx)) {
    return false;
  }
  if (!ps.removeMapped && mol.getAtomMapNum(atomIdx)) {
    return false;
  }

  if (ps.removeInSGroups) {
    // If removing H in SGroups, do not remove H atoms in special
    // roles in the SGroup
    for (const auto &sg : mol.getSubstanceGroups()) {
      // The H atom is one of the "caps" of the SGroup. Technically,
      // it's not part of the group, but it defines its boundaries.
      for (const auto &bond_idx : sg.getBonds()) {
        if (sg.getBondType(bond_idx) == SubstanceGroup::BondType::XBOND) {
          const BondData &bond = mol.getBond(bond_idx);
          if (bond.getBeginAtomIdx() == atomIdx ||
              bond.getEndAtomIdx() == atomIdx) {
            return false;
          }
        }
      }

      for (const auto &sap : sg.getAttachPoints()) {
        // The H atom is an attach point. This would be weird, but is possible.
        // (if it is a 'leaving atom' we don't care, though)
        if (sap.aIdx == atomIdx) {
          return false;
        }
      }

      for (const auto &cs : sg.getCStates()) {
        // The bond to the H atom defines a CState
        const BondData &bond = mol.getBond(cs.bondIdx);
        if (bond.getBeginAtomIdx() == atomIdx ||
            bond.getEndAtomIdx() == atomIdx) {
          return false;
        }
      }
    }
  } else {
    for (const auto &sg : mol.getSubstanceGroups()) {
      if (sg.includesAtom(atomIdx)) {
        return false;
      }
    }
  }
  if (!ps.removeHydrides && atom.getFormalCharge() == -1) {
    return false;
  }
  bool removeIt = true;
  if (degree &&
      (!ps.removeDummyNeighbors || !ps.removeDefiningBondStereo ||
       !ps.removeOnlyHNeighbors || !ps.removeNontetrahedralNeighbors ||
       !ps.removeWithWedgedBond)) {
    bool onlyHNeighbors = true;
    auto [nbrBegin, nbrEnd] = mol.getAtomNeighbors(atomIdx);
    for (auto it = nbrBegin; it != nbrEnd; ++it) {
      const uint32_t nbrIdx = *it;
      const AtomData &nbr = mol.getAtom(nbrIdx);
      // is it a dummy?
      if (!ps.removeDummyNeighbors && nbr.getAtomicNum() < 1) {
        if (ps.showWarnings) {
          BOOST_LOG(rdWarningLog) << "WARNING: not removing hydrogen atom "
                                     "with dummy atom neighbors"
                                  << std::endl;
        }
        return false;
      }
      // does it have non-tetrahedral stereo:
      if (!ps.removeNontetrahedralNeighbors && hasNonTetrahedralStereo(nbr)) {
        if (ps.showWarnings) {
          BOOST_LOG(rdWarningLog)
              << "WARNING: not removing hydrogen atom "
                 "with neighbor that has non-tetrahedral stereochemistry"
              << std::endl;
        }
        return false;
      }
      if (!ps.removeOnlyHNeighbors && nbr.getAtomicNum() != 1) {
        onlyHNeighbors = false;
      }
      const uint32_t bondToNbrIdx =
          mol.getBondIndexBetweenAtoms(atomIdx, nbrIdx);
      const BondData &bondToNbr = mol.getBond(bondToNbrIdx);
      if (!ps.removeWithWedgedBond) {
        if (bondToNbr.getBondDir() == BondEnums::BondDir::BEGINDASH ||
            bondToNbr.getBondDir() == BondEnums::BondDir::BEGINWEDGE) {
          if (ps.showWarnings) {
            BOOST_LOG(rdWarningLog) << "WARNING: not removing hydrogen atom "
                                       "with wedged bond"
                                    << std::endl;
          }
          return false;
        }
      }
      // Check to see if the neighbor has a double bond and we're the only
      // neighbor at this end.  This was part of github #1810
      if (!ps.removeDefiningBondStereo &&
          mol.getAtomDegree(nbrIdx, AtomEnums::NeighborType::EXPLICIT) == 2) {
        auto [nbrBondBegin, nbrBondEnd] = mol.getAtomBonds(nbrIdx);
        for (auto bIt = nbrBondBegin; bIt != nbrBondEnd; ++bIt) {
          const BondData &nbrBnd = mol.getBond(*bIt);
          if (nbrBnd.getBondType() == BondEnums::BondType::DOUBLE &&
              (nbrBnd.getStereo() > BondEnums::BondStereo::STEREOANY ||
               bondToNbr.getBondDir() > BondEnums::BondDir::NONE)) {
            return false;
          }
        }
      }
    }
    if (removeIt && (!ps.removeOnlyHNeighbors && onlyHNeighbors)) {
      return false;
    }
  }
  return removeIt;
}

// Do not remove H atoms that are part of SGroups that only contain H atoms.
void filter_sgroup_emptying_hydrogens(const RDMol &mol,
                                      boost::dynamic_bitset<> &atomsToRemove) {
  for (const auto &sg : mol.getSubstanceGroups()) {
    const auto &atoms = sg.getAtoms();
    const auto &patoms = sg.getParentAtoms();

    // If the SGroup already didn't have atoms, we don't care about it
    if (atoms.empty() && patoms.empty()) {
      continue;
    }

    auto would_remove_atom = [&atomsToRemove](const auto idx) {
      return atomsToRemove[idx];
    };

    auto no_atoms = atoms.empty() ||
                    std::all_of(atoms.begin(), atoms.end(), would_remove_atom);
    if (no_atoms) {
      auto no_patoms =
          patoms.empty() ||
          std::all_of(patoms.begin(), patoms.end(), would_remove_atom);
      if (no_patoms) {
        for (auto atom : atoms) {
          atomsToRemove.set(atom, false);
        }
        for (auto patom : patoms) {
          atomsToRemove.set(patom, false);
        }
      }
    }
  }
}

//! Runs removeHs, keeping \c records, one per atom, in step with the atoms.
void removeHs(RDMol &mol, const RemoveHsParameters &ps, bool sanitize,
              std::vector<HeavyAtomRecord> &records) {
  if (ps.removeAndTrackIsotopes) {
    // if there are any non-isotopic Hs remove them first to make sure
    // chirality is preserved.
    bool needRemoveHs = false;
    for (const auto &atom : mol.getAtomDataVector()) {
      if (atom.getAtomicNum() == 1 && atom.getIsotope() == 0) {
        needRemoveHs = true;
        break;
      }
    }
    if (needRemoveHs) {
      RemoveHsParameters psCopy(ps);
      psCopy.removeAndTrackIsotopes = false;
      psCopy.removeIsotopes = false;
      removeHs(mol, psCopy, false, records);
    }
  }
  for (uint32_t atomIdx = 0, numAtoms = mol.getNumAtoms(); atomIdx < numAtoms;
       ++atomIdx) {
    mol.updateAtomPropertyCache(atomIdx, false);
    records[atomIdx].valence = mol.getAtomValence(atomIdx);
  }
  if (ps.removeAndTrackIsotopes) {
    for (const auto &pair : getIsoMap(mol)) {
      mol.setSingleAtomProp(PropToken(common_properties::_isotopicHs),
                            atomindex_t(pair.first), pair.second);
    }
  }
  boost::dynamic_bitset<> atomsToRemove{mol.getNumAtoms(), 0};

  for (uint32_t atomIdx = 0, numAtoms = mol.getNumAtoms(); atomIdx < numAtoms;
       ++atomIdx) {
    if (shouldRemoveH(mol, atomIdx, ps)) {
      atomsToRemove.set(atomIdx);
    }
  }

  // Once we know which H atoms would be removed, filter out those that
  // would cause any SGroups to become empty.
  if (ps.removeInSGroups) {
    filter_sgroup_emptying_hydrogens(mol, atomsToRemove);
  }

  // Remove the marked atoms one at a time. NOTE: stereochemistry handling
  // makes batch editing unsafe here.
  for (int idx = int(mol.getNumAtoms()) - 1; idx >= 0; --idx) {
    if (atomsToRemove[idx]) {
      molRemoveH(mol, atomindex_t(idx), ps.updateExplicitCount, records);
    }
  }
  // Fixing a count clears the atom's explicit valence. v1's cached explicit
  // valence counts the hydrogens an atom keeps and stays valid; v2's counts
  // bonds only, so it is computed again.
  for (uint32_t atomIdx = 0, numAtoms = mol.getNumAtoms(); atomIdx < numAtoms;
       ++atomIdx) {
    if (records[atomIdx].addedHs > 0) {
      mol.calcAtomExplicitValence(atomIdx, false);
    }
  }
  mol.clearComputedProps(true);

  // If we removed non-implicit Hs, atom indices may have shifted in ways
  // that invalidate derived properties (ring membership, etc); re-sanitize.
  if (!atomsToRemove.empty() && ps.removeNonimplicit && sanitize) {
    sanitizeMol(mol);
  }

  // A chiral atom whose count was computed and that kept more than one
  // removed H gets a computed count again, as v1 clears its explicit count.
  if (!atomsToRemove.empty()) {
    for (uint32_t atomIdx = 0, numAtoms = mol.getNumAtoms();
         atomIdx < numAtoms; ++atomIdx) {
      AtomData &atom = mol.getAtom(atomIdx);
      HeavyAtomRecord &record = records[atomIdx];
      if (!record.fixedBefore &&
          atom.getChiralTag() != AtomEnums::ChiralType::CHI_UNSPECIFIED &&
          record.addedHs > 1) {
        atom.setImplicitHsFixed(false);
        record.addedHs = 0;
        mol.updateAtomPropertyCache(atomIdx, false);
      }
    }
  }
}

}  // end of anonymous namespace

void removeHs(RDMol &mol, const RemoveHsParameters &ps, bool sanitize) {
  std::vector<HeavyAtomRecord> records(mol.getNumAtoms());
  for (uint32_t atomIdx = 0, numAtoms = mol.getNumAtoms(); atomIdx < numAtoms;
       ++atomIdx) {
    records[atomIdx].fixedBefore = mol.getAtom(atomIdx).getImplicitHsFixed();
  }
  removeHs(mol, ps, sanitize, records);
}

void removeAllHs(RDMol &mol, bool sanitize) {
  RemoveHsParameters ps;
  ps.removeDegreeZero = true;
  ps.removeHigherDegrees = true;
  ps.removeOnlyHNeighbors = true;
  ps.removeIsotopes = true;
  ps.removeDummyNeighbors = true;
  ps.removeDefiningBondStereo = true;
  ps.removeWithWedgedBond = true;
  ps.removeWithQuery = true;
  ps.removeNonimplicit = true;
  ps.removeInSGroups = true;
  ps.showWarnings = false;
  ps.removeHydrides = true;
  ps.removeNontetrahedralNeighbors = true;
  removeHs(mol, ps, sanitize);
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
