//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/AddHs.h
//! The body of removeHs, a template over the molecule type. AddHs.cpp builds
//! it for RWMol and V2/AddHs.cpp for v2's molecule, each after including its
//! MolAccessor specialization and specializing HydrogenCounts.
#ifndef RD_SHARED_ADDHS_H
#define RD_SHARED_ADDHS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <map>
#include <type_traits>
#include <vector>

namespace RDKit::Shared::AddHs {
using ChiralType = Atom::ChiralType;
using BondDir = Bond::BondDir;
using BondStereo = Bond::BondStereo;
using BondType = Bond::BondType;
using MolOps::RemoveHsParameters;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! What removeHs reads and writes on a heavy atom's hydrogen count, for each
//! molecule type. v1 raises the atom's explicit-hydrogen count; v2 fixes
//! the atom's count and keeps, in a record per atom, what v1 reads from the
//! atom.
template <class Mol>
class HydrogenCounts;

template <class Mol>
std::map<unsigned int, std::vector<unsigned int>> getIsoMap(Mol &mol) {
  using A = MolAccessor<Mol>;
  std::map<unsigned int, std::vector<unsigned int>> isoMap;
  A::clearIsotopicHs(mol);
  for (const auto bond : A::bonds(mol)) {
    const auto ba = A::atomWithIndex(mol, A::beginAtomIndex(mol, bond));
    const auto ea = A::atomWithIndex(mol, A::endAtomIndex(mol, bond));
    int ha = -1;
    unsigned int iso = 0;
    if (A::atomicNum(mol, ba) == 1 && A::isotope(mol, ba) &&
        A::atomicNum(mol, ea) != 1) {
      ha = A::atomIndex(mol, ea);
      iso = A::isotope(mol, ba);
    } else if (A::atomicNum(mol, ea) == 1 && A::isotope(mol, ea) &&
               A::atomicNum(mol, ba) != 1) {
      ha = A::atomIndex(mol, ba);
      iso = A::isotope(mol, ea);
    }
    if (ha == -1) {
      continue;
    }
    auto &v = isoMap[ha];
    v.push_back(iso);
  }
  return isoMap;
}

template <class Mol, class AtomRef>
bool may_need_extra_H(const Mol &mol, AtomRef atom,
                      const HydrogenCounts<Mol> &counts) {
  using A = MolAccessor<Mol>;
  unsigned single_bonds = 0;
  unsigned aromatic_bonds = 0;
  for (const auto bond : A::atomBonds(mol, atom)) {
    if (A::bondType(mol, bond) == BondType::SINGLE) {
      ++single_bonds;
    } else if (A::bondType(mol, bond) == BondType::AROMATIC) {
      ++aromatic_bonds;
    } else {
      return false;
    }
  }
  return single_bonds == 1 && aromatic_bonds == 2 &&
         counts.cachedValence(mol, atom) == 3;
}

// returns whether or not an adjustment was made, in case we want that info
template <class Mol, class AtomRef>
bool adjustStereoAtomsIfRequired(Mol &mol, AtomRef atom, AtomRef heavyAtom) {
  using A = MolAccessor<Mol>;
  // nothing we can do if the degree is only 2 (and we should have covered
  // that earlier anyway)
  if (A::degree(mol, heavyAtom) == 2) {
    return false;
  }
  const unsigned int atomIdx = A::atomIndex(mol, atom);
  const unsigned int heavyAtomIdx = A::atomIndex(mol, heavyAtom);
  if (!A::hasBond(A::bondBetween(mol, atomIdx, heavyAtomIdx))) {
    return false;
  }
  for (const auto bnd : A::atomBonds(mol, heavyAtom)) {
    if (A::bondType(mol, bnd) == BondType::DOUBLE &&
        A::bondStereo(mol, bnd) > BondStereo::STEREOANY) {
      const int slot = A::stereoAtomSlot(mol, bnd, atomIdx);
      if (slot >= 0) {
        // slot is the position of this atom's index among the stereo atoms.
        // find the index of another atom attached to the heavy atom and
        // put it in that slot
        unsigned int dblNbrIdx = A::otherAtomIndex(mol, bnd, heavyAtomIdx);
        for (const auto nbr : A::atomNeighbors(mol, heavyAtom)) {
          const unsigned int nbrIdx = A::atomIndex(mol, nbr);
          if (nbrIdx == dblNbrIdx || nbrIdx == atomIdx) {
            continue;
          }
          A::setStereoAtom(mol, bnd, slot, nbrIdx);
          bool madeAdjustment = true;
          switch (A::bondStereo(mol, bnd)) {
            case BondStereo::STEREOCIS:
              A::setBondStereo(mol, bnd, BondStereo::STEREOTRANS);
              break;
            case BondStereo::STEREOTRANS:
              A::setBondStereo(mol, bnd, BondStereo::STEREOCIS);
              break;
            default:
              // I think we shouldn't need to do anything with E and Z...
              madeAdjustment = false;
              break;
          }
          return madeAdjustment;
        }
      }
    }
  }
  return false;
}

template <class Mol>
void molRemoveH(Mol &mol, unsigned int idx, bool updateExplicitCount,
                HydrogenCounts<Mol> &counts) {
  using A = MolAccessor<Mol>;
  const auto atom = A::atomWithIndex(mol, idx);
  PRECONDITION(A::atomicNum(mol, atom) == 1,
               "idx corresponds to a non-Hydrogen");
  for (const auto bond : A::atomBonds(mol, atom)) {
    const auto heavyAtom = A::otherAtom(mol, bond, atom);
    const unsigned int heavyAtomIdx = A::atomIndex(mol, heavyAtom);
    int heavyAtomNum = A::atomicNum(mol, heavyAtom);

    // we'll update the neighbor's explicit H count if we were told to
    // *or* if the neighbor is chiral, in which case the H is needed
    // in order to complete the coordination
    // *or* if the neighbor has the noImplicit flag set:
    if (updateExplicitCount || counts.fixedBefore(mol, heavyAtom) ||
        A::chiralTag(mol, heavyAtom) != ChiralType::CHI_UNSPECIFIED) {
      counts.keepHydrogen(mol, heavyAtom);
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
      if (((heavyAtomNum == 7 || heavyAtomNum == 15 ||
            may_need_extra_H(mol, heavyAtom, counts)) &&
           A::isAromaticAtom(mol, heavyAtom)) ||
          (std::find(defaultVs.begin() + 1, defaultVs.end(),
                     counts.cachedValence(mol, heavyAtom)) !=
           defaultVs.end())) {
        counts.keepHydrogen(mol, heavyAtom);
      }
    }

    // One other consequence of removing the H from the graph is
    // that we may change the ordering of the bonds about a
    // chiral center.  This may change the chiral label at that
    // atom.  We deal with that by explicitly checking here:
    if (A::chiralTag(mol, heavyAtom) != ChiralType::CHI_UNSPECIFIED) {
      INT_LIST neighborIndices;
      for (const auto nbnd : A::atomBonds(mol, heavyAtom)) {
        if (A::bondIndex(mol, nbnd) != A::bondIndex(mol, bond)) {
          neighborIndices.push_back(A::bondIndex(mol, nbnd));
        }
      }
      neighborIndices.push_back(A::bondIndex(mol, bond));

      int nSwaps = A::perturbationOrder(mol, heavyAtom, neighborIndices);
      if (nSwaps % 2) {
        A::invertChirality(mol, heavyAtom);
      }
    }

    // If we are removing a H atom that defines bond stereo (e.g. imines),
    // Then also remove the bond stereo information, as it is no longer valid.
    if (A::degree(mol, heavyAtom) == 2) {
      for (const auto nbnd : A::atomBonds(mol, heavyAtom)) {
        if (nbnd != bond) {
          if (A::bondStereo(mol, nbnd) > BondStereo::STEREOANY) {
            A::setBondStereo(mol, nbnd, BondStereo::STEREONONE);
            A::clearStereoAtoms(mol, nbnd);
          }
          break;
        }
      }
    }

    // if it's a wavy bond, then we need to
    // mark the beginning atom with the _UnknownStereo tag.
    // so that we know later that something was affecting its
    // stereochem
    const auto dir = A::bondDir(mol, bond);
    if (dir == BondDir::UNKNOWN &&
        A::beginAtomIndex(mol, bond) == heavyAtomIdx) {
      A::setUnknownStereo(mol, heavyAtom);
    } else if (dir == BondDir::ENDDOWNRIGHT || dir == BondDir::ENDUPRIGHT) {
      // if the direction is set on this bond and the atom it's connected to
      // has no other single bonds with directions set, then we need to set
      // direction on one of the other neighbors in order to avoid double
      // bond stereochemistry possibly being lost. This was github #754
      bool foundADir = false;
      bool foundOBond = false;
      auto oBond = bond;
      for (const auto nbnd : A::atomBonds(mol, heavyAtom)) {
        if (A::bondIndex(mol, nbnd) != A::bondIndex(mol, bond) &&
            A::bondType(mol, nbnd) == BondType::SINGLE) {
          if (A::bondDir(mol, nbnd) == BondDir::NONE) {
            oBond = nbnd;
            foundOBond = true;
          } else {
            foundADir = true;
          }
        }
      }
      if (!foundADir && foundOBond) {
        bool flipIt = (A::beginAtomIndex(mol, oBond) == heavyAtomIdx) &&
                      (A::beginAtomIndex(mol, bond) == heavyAtomIdx);
        if (flipIt) {
          A::setBondDir(mol, oBond,
                     dir == BondDir::ENDDOWNRIGHT ? BondDir::ENDUPRIGHT
                                                  : BondDir::ENDDOWNRIGHT);
        } else {
          A::setBondDir(mol, oBond, dir);
        }
      }
      // if this atom is one of the stereoatoms for a double bond we need
      // to switch the stereo atom on this end to be the other neighbor
      // This was part of github #1810
      adjustStereoAtomsIfRequired(mol, atom, heavyAtom);
    } else {
      // if this atom is one of the stereoatoms for a double bond we need
      // to switch the stereo atom on this end to be the other neighbor
      // This was part of github #1810
      adjustStereoAtomsIfRequired(mol, atom, heavyAtom);
    }

    // remove the bond from any SGroups that might include it.
    for (auto &sg : A::substanceGroups(mol)) {
      sg.removeBondWithIdx(A::bondIndex(mol, bond));
    }
  }

  // Finally, remove the atom from any SGroups that might include it, so that
  // the SGroups don't get removed in removeAtom(). Since we allow removing
  // SGroup SAP lvidx H atoms, we need to check for those and update them.
  for (auto &sg : A::substanceGroups(mol)) {
    sg.removeAtomWithIdx(idx);
    sg.removeParentAtomWithIdx(idx);

    for (auto &sap : sg.getAttachPoints()) {
      if (sap.lvIdx == static_cast<int>(idx)) {
        sap.lvIdx = -1;
      }
    }
  }
  // computed properties will be cleared after all hydrogens are removed
  A::removeAtom(mol, atom);
  counts.atomRemoved(idx);
}

template <class Mol, class AtomRef>
bool shouldRemoveH(const Mol &mol, AtomRef atom, const RemoveHsParameters &ps) {
  using A = MolAccessor<Mol>;
  if (A::atomicNum(mol, atom) != 1) {
    return false;
  }
  if (!ps.removeWithQuery && A::hasQuery(mol, atom)) {
    return false;
  }
  const unsigned int atomIdx = A::atomIndex(mol, atom);
  if (!ps.removeDegreeZero && !A::degree(mol, atom)) {
    if (ps.showWarnings) {
      BOOST_LOG(rdWarningLog)
          << "WARNING: not removing hydrogen atom without neighbors"
          << std::endl;
    }
    return false;
  }
  if (!ps.removeHigherDegrees && A::degree(mol, atom) > 1) {
    return false;
  }
  if (!ps.removeIsotopes && !ps.removeAndTrackIsotopes &&
      A::isotope(mol, atom)) {
    return false;
  }
  if (!ps.removeNonimplicit && !A::isImplicitHydrogen(mol, atom)) {
    return false;
  }
  if (!ps.removeMapped && A::atomMapNum(mol, atom)) {
    return false;
  }

  if (ps.removeInSGroups) {
    // If removing H in SGroups, do not remove H atoms in special
    // roles in the SGroup
    for (const auto &sg : A::substanceGroups(mol)) {
      using SubstanceGroupType = std::remove_cvref_t<decltype(sg)>;
      // The H atom is one of the "caps" of the SGroup. Technically,
      // it's not part of the group, but it defines its boundaries.
      for (const auto &bond_idx : sg.getBonds()) {
        if (sg.getBondType(bond_idx) == SubstanceGroupType::BondType::XBOND) {
          auto bond = A::bondWithIndex(mol, bond_idx);
          if (A::beginAtomIndex(mol, bond) == atomIdx ||
              A::endAtomIndex(mol, bond) == atomIdx) {
            return false;
          }
        }
      }

      for (const auto &sap : sg.getAttachPoints()) {
        // The H atoms is an attach point. This would be weird, but is possible.
        // (if it is a 'leaving atom' we don't care, though)
        if (sap.aIdx == atomIdx) {
          return false;
        }
      }

      for (const auto &cs : sg.getCStates()) {
        // The bond to the H atom defines a CState
        auto bond = A::bondWithIndex(mol, cs.bondIdx);
        if (A::beginAtomIndex(mol, bond) == atomIdx ||
            A::endAtomIndex(mol, bond) == atomIdx) {
          return false;
        }
      }
    }
  } else {
    for (const auto &sg : A::substanceGroups(mol)) {
      if (sg.includesAtom(atomIdx)) {
        return false;
      }
    }
  }
  if (!ps.removeHydrides && A::formalCharge(mol, atom) == -1) {
    return false;
  }
  bool removeIt = true;
  if (A::degree(mol, atom) &&
      (!ps.removeDummyNeighbors || !ps.removeDefiningBondStereo ||
       !ps.removeOnlyHNeighbors || !ps.removeNontetrahedralNeighbors ||
       !ps.removeWithWedgedBond)) {
    bool onlyHNeighbors = true;
    for (const auto nbr : A::atomNeighbors(mol, atom)) {
      // is it a dummy?
      if (!ps.removeDummyNeighbors && A::atomicNum(mol, nbr) < 1) {
        if (ps.showWarnings) {
          BOOST_LOG(rdWarningLog) << "WARNING: not removing hydrogen atom "
                                     "with dummy atom neighbors"
                                  << std::endl;
        }
        return false;
      }
      // does it have non-tetrahedral stereo:
      if (!ps.removeNontetrahedralNeighbors &&
          A::hasNonTetrahedralStereo(mol, nbr)) {
        if (ps.showWarnings) {
          BOOST_LOG(rdWarningLog)
              << "WARNING: not removing hydrogen atom "
                 "with neighbor that has non-tetrahedral stereochemistry"
              << std::endl;
        }
        return false;
      }
      if (!ps.removeOnlyHNeighbors && A::atomicNum(mol, nbr) != 1) {
        onlyHNeighbors = false;
      }
      const unsigned int nbrIdx = A::atomIndex(mol, nbr);
      if (!ps.removeWithWedgedBond) {
        const auto bnd = A::bondBetween(mol, atomIdx, nbrIdx);
        if (A::bondDir(mol, bnd) == BondDir::BEGINDASH ||
            A::bondDir(mol, bnd) == BondDir::BEGINWEDGE) {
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
      if (!ps.removeDefiningBondStereo && A::degree(mol, nbr) == 2) {
        for (const auto bnd : A::atomBonds(mol, nbr)) {
          if (A::bondType(mol, bnd) == BondType::DOUBLE &&
              (A::bondStereo(mol, bnd) > BondStereo::STEREOANY ||
               A::bondDir(mol, A::bondBetween(mol, atomIdx, nbrIdx)) >
                   BondDir::NONE)) {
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
template <class Mol>
void filter_sgroup_emptying_hydrogens(const Mol &mol,
                                      boost::dynamic_bitset<> &atomsToRemove) {
  using A = MolAccessor<Mol>;
  for (const auto &sg : A::substanceGroups(mol)) {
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

//! The parameters removeAllHs runs removeHs with.
inline RemoveHsParameters removeAllHsParameters() {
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
  return ps;
}

template <class Mol>
void removeHydrogens(Mol &mol, const RemoveHsParameters &ps, bool sanitize,
                     HydrogenCounts<Mol> &counts) {
  using A = MolAccessor<Mol>;
  if (ps.removeAndTrackIsotopes) {
    // if there are any non-isotopic Hs remove them first
    // to make sure chirality is preserved
    bool needRemoveHs = false;
    for (const auto atom : A::atoms(mol)) {
      if (A::atomicNum(mol, atom) == 1 && A::isotope(mol, atom) == 0) {
        needRemoveHs = true;
        break;
      }
    }
    if (needRemoveHs) {
      RemoveHsParameters psCopy(ps);
      psCopy.removeAndTrackIsotopes = false;
      psCopy.removeIsotopes = false;
      removeHydrogens(mol, psCopy, false, counts);
    }
  }
  for (const auto atom : A::atoms(mol)) {
    A::updatePropertyCache(mol, atom);
    counts.cacheValence(mol, atom);
  }
  if (ps.removeAndTrackIsotopes) {
    for (const auto &pair : getIsoMap(mol)) {
      A::setIsotopicHs(mol, pair.first, pair.second);
    }
  }
  boost::dynamic_bitset<> atomsToRemove{A::numAtoms(mol), 0};

  for (const auto atom : A::atoms(mol)) {
    if (shouldRemoveH(mol, atom, ps)) {
      atomsToRemove.set(A::atomIndex(mol, atom));
    }
  }  // end of the loop over atoms

  // Once we know which H atoms would be removed, filter out those that
  // would cause any SGroups to become empty
  if (ps.removeInSGroups) {
    filter_sgroup_emptying_hydrogens(mol, atomsToRemove);
  }

  // now that we know which atoms need to be removed, go ahead and remove them
  // NOTE: there's too much complexity around stereochemistry here
  // to be able to safely use batch editing.
  for (int idx = A::numAtoms(mol) - 1; idx >= 0; --idx) {
    if (atomsToRemove[idx]) {
      molRemoveH(mol, idx, ps.updateExplicitCount, counts);
    }
  }
  counts.finishRemoval(mol);
  A::clearComputedProps(mol, true);
  //
  //  If we didn't only remove implicit Hs, which are guaranteed to
  //  be the highest numbered atoms, we may have altered atom indices.
  //  This can screw up derived properties (such as ring members), so
  //  do some checks:
  //
  if (!atomsToRemove.empty() && ps.removeNonimplicit && sanitize) {
    A::sanitizeMol(mol);
  }

  // if we removed Hs and any chiral atoms now have more than 1 explict H,
  // remove those
  if (!atomsToRemove.empty()) {
    counts.resetStereocenters(mol);
  }
}

}  // namespace
}  // namespace RDKit::Shared::AddHs

#endif
