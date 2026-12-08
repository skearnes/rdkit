//
//  Copyright (C) 2003-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

namespace RDKit {
namespace v2 {
namespace {
std::map<unsigned int, std::vector<unsigned int>> getIsoMap(RDMol &mol) {
  std::map<unsigned int, std::vector<unsigned int>> isoMap;
  // Wipe any existing _isotopicHs entries; they will be recomputed from
  // the molecule's current isotope-bearing H neighbors below.
  mol.clearAtomPropIfPresent(common_properties::_isotopicHsToken);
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

int atomPerturbationOrder(const RDMol &mol, atomindex_t atomIdx,
                          const INT_LIST &probe) {
  // Replicates Atom::getPerturbationOrder against the flat adjacency.
  const size_t numBonds = mol.getAtomDegree(atomIdx);
  PRECONDITION(numBonds == probe.size(), "size mismatch");
  auto [beginBonds, endBonds] = mol.getAtomBonds(atomIdx);
  std::vector<int> copy(probe.begin(), probe.end());

  // The native bond list is sorted by construction; leave the safety check
  // in place to match the legacy fallback.
  bool isSorted = true;
  for (size_t i = 0; numBonds > 0 && i < numBonds - 1; ++i) {
    isSorted = isSorted && (beginBonds[i] < beginBonds[i + 1]);
  }
  if (isSorted) {
    int nSwaps = 0;
    for (size_t desti = 0, n = copy.size(); desti < n; ++desti) {
      size_t besti = desti;
      for (size_t srci = desti + 1; srci < n; ++srci) {
        if (copy[srci] < copy[besti]) {
          besti = srci;
        }
      }
      if (besti != desti) {
        ++nSwaps;
        std::swap(copy[besti], copy[desti]);
      }
    }
    return nSwaps;
  }
  std::vector<int> bondsCopy(beginBonds, endBonds);
  return static_cast<int>(countSwapsToInterconvert(bondsCopy, copy));
}

bool may_need_extra_H(const RDMol &mol, atomindex_t atomIdx) {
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
  const AtomData &atom = mol.getAtomDataVector()[atomIdx];
  const unsigned int totalValence =
      atom.getValence(AtomData::ValenceType::EXPLICIT) +
      atom.getValence(AtomData::ValenceType::IMPLICIT);
  return single_bonds == 1 && aromatic_bonds == 2 && totalValence == 3;
}

}  // namespace

namespace MolOps {
namespace {
// returns whether or not an adjustment was made, in case we want that info
bool adjustStereoAtomsIfRequired(RDMol &mol, atomindex_t atomIdx,
                                 atomindex_t heavyAtomIdx) {
  // nothing we can do if the degree is only 2 (and we should have covered
  // that earlier anyway)
  if (mol.getAtomDegree(heavyAtomIdx) == 2) {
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

void molRemoveH(RDMol &mol, atomindex_t idx, bool updateExplicitCount) {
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

    // we'll update the neighbor's explicit H count if we were told to
    // *or* if the neighbor is chiral, in which case the H is needed
    // in order to complete the coordination
    // *or* if the neighbor has the noImplicit flag set:
    if (updateExplicitCount || heavyAtom.getNoImplicit() ||
        heavyAtom.getChiralTag() != AtomEnums::ChiralType::CHI_UNSPECIFIED) {
      heavyAtom.setNumExplicitHs(heavyAtom.getNumExplicitHs() + 1);
    } else {
      // this is a special case related to Issue 228 and the
      // "disappearing Hydrogen" problem discussed in MolOps::adjustHs
      //
      // If we remove a hydrogen from an aromatic N or P, or if
      // the heavy atom it is connected to is not in its default
      // valence state, we need to be *sure* to increment the
      // explicit count, even if the H itself isn't marked as explicit
      const INT_VECT &defaultVs =
          PeriodicTable::getTable()->getValenceList(heavyAtomNum);
      const bool aromatic = mol.isAromaticAtom(heavyAtomIdx);
      const unsigned int heavyTotalValence =
          heavyAtom.getValence(AtomData::ValenceType::EXPLICIT) +
          heavyAtom.getValence(AtomData::ValenceType::IMPLICIT);
      if (((heavyAtomNum == 7 || heavyAtomNum == 15 ||
            may_need_extra_H(mol, heavyAtomIdx)) &&
           aromatic) ||
          (std::find(defaultVs.begin() + 1, defaultVs.end(),
                     int(heavyTotalValence)) != defaultVs.end())) {
        heavyAtom.setNumExplicitHs(heavyAtom.getNumExplicitHs() + 1);
      }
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
        // invert chirality
        switch (heavyAtom.getChiralTag()) {
          case AtomEnums::ChiralType::CHI_TETRAHEDRAL_CW:
            heavyAtom.setChiralTag(
                AtomEnums::ChiralType::CHI_TETRAHEDRAL_CCW);
            break;
          case AtomEnums::ChiralType::CHI_TETRAHEDRAL_CCW:
            heavyAtom.setChiralTag(
                AtomEnums::ChiralType::CHI_TETRAHEDRAL_CW);
            break;
          default:
            break;
        }
      }
    }

    // If we are removing a H atom that defines bond stereo (e.g. imines),
    // also remove the bond stereo information, as it is no longer valid.
    if (mol.getAtomDegree(heavyAtomIdx) == 2) {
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
      mol.setSingleAtomProp(common_properties::_UnknownStereoToken,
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
    for (auto &sg : getSubstanceGroups(mol)) {
      sg.removeBondWithIdx(bondIdx);
    }
  }

  // Finally, remove the atom from any SGroups that might include it, so the
  // SGroups don't get removed in removeAtom(). Since we allow removing
  // SGroup SAP lvidx H atoms, check for those and update them.
  for (auto &sg : getSubstanceGroups(mol)) {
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
}

bool shouldRemoveH(const RDMol &mol, atomindex_t atomIdx,
                   const RemoveHsParameters &ps) {
  const AtomData &atom = mol.getAtom(atomIdx);
  if (atom.getAtomicNum() != 1) {
    return false;
  }
  if (!ps.removeWithQuery && mol.getAtomQuery(atomIdx) != nullptr) {
    return false;
  }
  const uint32_t degree = mol.getAtomDegree(atomIdx);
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
      !mol.hasAtomProp(common_properties::isImplicitToken, atomIdx)) {
    return false;
  }
  if (!ps.removeMapped && mol.getAtomMapNum(atomIdx)) {
    return false;
  }

  if (ps.removeInSGroups) {
    // If removing H in SGroups, do not remove H atoms in special
    // roles in the SGroup
    for (const auto &sg : getSubstanceGroups(mol)) {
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
    for (const auto &sg : getSubstanceGroups(mol)) {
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
      if (!ps.removeNontetrahedralNeighbors &&
          Chirality::hasNonTetrahedralStereo(nbr)) {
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
      if (!ps.removeDefiningBondStereo && mol.getAtomDegree(nbrIdx) == 2) {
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
  for (const auto &sg : getSubstanceGroups(mol)) {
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

}  // end of anonymous namespace

void removeHs(RDMol &mol, const RemoveHsParameters &ps,
              MolOps::SanitizeTemp &temp, bool sanitize) {
  // The SanitizeTemp workspace is currently unused by the body itself; it's
  // threaded through the API so that an eventual sanitizeMol(RDMol&,
  // SanitizeTemp&) port can reuse the buffers without changing this
  // function's signature.
  (void)temp;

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
      removeHs(mol, psCopy, temp, false);
    }
  }
  for (uint32_t atomIdx = 0, numAtoms = mol.getNumAtoms(); atomIdx < numAtoms;
       ++atomIdx) {
    mol.updateAtomPropertyCache(atomIdx, false);
  }
  if (ps.removeAndTrackIsotopes) {
    for (const auto &pair : getIsoMap(mol)) {
      mol.setSingleAtomProp(common_properties::_isotopicHsToken,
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
      molRemoveH(mol, atomindex_t(idx), ps.updateExplicitCount);
    }
  }
  mol.clearComputedProps(true);

  // If we removed non-implicit Hs, atom indices may have shifted in ways
  // that invalidate derived properties (ring membership, etc); re-sanitize.
  if (!atomsToRemove.empty() && ps.removeNonimplicit && sanitize) {
    sanitizeMol(mol);
  }

  // If we removed Hs and any chiral atom ended up with more than one
  // explicit H, drop those redundant counts.
  if (!atomsToRemove.empty()) {
    auto &atomVec = mol.getAtomDataVector();
    for (uint32_t atomIdx = 0, numAtoms = uint32_t(atomVec.size());
         atomIdx < numAtoms; ++atomIdx) {
      AtomData &atom = atomVec[atomIdx];
      if (!atom.getNoImplicit() &&
          atom.getChiralTag() != AtomEnums::ChiralType::CHI_UNSPECIFIED) {
        if (atom.getNumExplicitHs() > 1) {
          atom.setNumExplicitHs(0);
          mol.updateAtomPropertyCache(atomIdx, false);
        }
      }
    }
  }
}

void removeHs(RDMol &mol, MolOps::SanitizeTemp &temp, bool implicitOnly,
              bool updateExplicitCount, bool sanitize) {
  RemoveHsParameters ps;
  ps.removeNonimplicit = !implicitOnly;
  ps.updateExplicitCount = updateExplicitCount;
  removeHs(mol, ps, temp, sanitize);
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
