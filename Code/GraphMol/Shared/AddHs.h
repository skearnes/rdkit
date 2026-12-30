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
//! handle specializations and specializing HydrogenCounts.
#ifndef RD_SHARED_ADDHS_H
#define RD_SHARED_ADDHS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <utility>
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
  const MolHandle molecule(mol);
  std::map<unsigned int, std::vector<unsigned int>> isoMap;
  molecule.clearIsotopicHs();
  for (const auto bond : molecule.bonds()) {
    const auto ba = molecule.getAtomWithIdx(bond.getBeginAtomIdx());
    const auto ea = molecule.getAtomWithIdx(bond.getEndAtomIdx());
    int ha = -1;
    unsigned int iso = 0;
    if (ba.getAtomicNum() == 1 && ba.getIsotope() && ea.getAtomicNum() != 1) {
      ha = ea.getIdx();
      iso = ba.getIsotope();
    } else if (ea.getAtomicNum() == 1 && ea.getIsotope() &&
               ba.getAtomicNum() != 1) {
      ha = ba.getIdx();
      iso = ea.getIsotope();
    }
    if (ha == -1) {
      continue;
    }
    auto &v = isoMap[ha];
    v.push_back(iso);
  }
  return isoMap;
}

// Returns whether an atom has already been removed by removeHs(), which
// removes atoms in a batch edit, so that they remain in the molecule until it
// is committed. Code removing Hs must ignore them to get the same results as
// if they had been removed immediately. Since the Hs are removed in order of
// decreasing index, when removing the H with index currentIdx, the atoms
// already removed are the Hs to be removed with a higher index.
struct RemovedAtoms {
  const boost::dynamic_bitset<> &atomsToRemove;
  unsigned int currentIdx;

  bool operator()(unsigned int atomIdx) const {
    return atomIdx > currentIdx && atomsToRemove[atomIdx];
  }
};

template <class Mol, class AtomRef>
bool may_need_extra_H(const Mol &mol, AtomRef descriptor,
                      const HydrogenCounts<Mol> &counts,
                      const RemovedAtoms &isRemoved) {
  const AtomHandle<const Mol> atom(mol, descriptor);
  const unsigned int atomIdx = atom.getIdx();
  unsigned single_bonds = 0;
  unsigned aromatic_bonds = 0;
  for (const auto bond : atom.bonds()) {
    if (isRemoved(bond.getOtherAtomIdx(atomIdx))) {
      continue;
    }
    if (bond.getBondType() == BondType::SINGLE) {
      ++single_bonds;
    } else if (bond.getBondType() == BondType::AROMATIC) {
      ++aromatic_bonds;
    } else {
      return false;
    }
  }
  return single_bonds == 1 && aromatic_bonds == 2 &&
         counts.cachedValence(mol, descriptor) == 3;
}

// the number of bonds of an atom to atoms that haven't been removed (see
// RemovedAtoms)
template <class Mol, class AtomRef>
unsigned int getRemainingDegree(const Mol &mol, AtomRef descriptor,
                                const RemovedAtoms &isRemoved) {
  const AtomHandle<const Mol> atom(mol, descriptor);
  unsigned int degree = 0;
  for (const auto nbr : atom.neighbors()) {
    if (!isRemoved(nbr.getIdx())) {
      ++degree;
    }
  }
  return degree;
}

// returns whether or not an adjustment was made, in case we want that info
template <class Mol, class AtomRef>
bool adjustStereoAtomsIfRequired(Mol &mol, AtomRef atomDescriptor,
                                 AtomRef heavyAtomDescriptor,
                                 const RemovedAtoms &isRemoved) {
  const MolHandle molecule(mol);
  const AtomHandle<Mol> atom(mol, atomDescriptor);
  const AtomHandle<Mol> heavyAtom(mol, heavyAtomDescriptor);
  // nothing we can do if the degree is only 2 (and we should have covered
  // that earlier anyway)
  if (getRemainingDegree(mol, heavyAtomDescriptor, isRemoved) == 2) {
    return false;
  }
  const unsigned int atomIdx = atom.getIdx();
  const unsigned int heavyAtomIdx = heavyAtom.getIdx();
  if (!molecule.getBondBetweenAtoms(atomIdx, heavyAtomIdx)) {
    return false;
  }
  for (const auto bnd : heavyAtom.bonds()) {
    if (bnd.getBondType() == BondType::DOUBLE &&
        bnd.getStereo() > BondStereo::STEREOANY) {
      const int slot = bnd.stereoAtomSlot(atomIdx);
      if (slot >= 0) {
        // slot is the position of this atom's index among the stereo atoms.
        // find the index of another atom attached to the heavy atom and
        // put it in that slot
        unsigned int dblNbrIdx = bnd.getOtherAtomIdx(heavyAtomIdx);
        for (const auto nbr : heavyAtom.neighbors()) {
          const unsigned int nbrIdx = nbr.getIdx();
          if (nbrIdx == dblNbrIdx || nbrIdx == atomIdx || isRemoved(nbrIdx)) {
            continue;
          }
          bnd.setStereoAtom(slot, nbrIdx);
          bool madeAdjustment = true;
          switch (bnd.getStereo()) {
            case BondStereo::STEREOCIS:
              bnd.setStereo(BondStereo::STEREOTRANS);
              break;
            case BondStereo::STEREOTRANS:
              bnd.setStereo(BondStereo::STEREOCIS);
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
                HydrogenCounts<Mol> &counts, const RemovedAtoms &isRemoved) {
  const MolHandle molecule(mol);
  const auto atom = molecule.getAtomWithIdx(idx);
  PRECONDITION(atom.getAtomicNum() == 1, "idx corresponds to a non-Hydrogen");
  for (const auto bond : atom.bonds()) {
    const auto heavyAtom = bond.getOtherAtom(atom);
    const unsigned int heavyAtomIdx = heavyAtom.getIdx();
    // (the neighbor can be an H that has already been removed, such as the
    // other atom in [H][H])
    if (isRemoved(heavyAtomIdx)) {
      continue;
    }
    int heavyAtomNum = heavyAtom.getAtomicNum();

    // we'll update the neighbor's explicit H count if we were told to
    // *or* if the neighbor is chiral, in which case the H is needed
    // in order to complete the coordination
    // *or* if the neighbor has the noImplicit flag set:
    if (updateExplicitCount ||
        counts.fixedBefore(mol, heavyAtom.descriptor()) ||
        heavyAtom.getChiralTag() != ChiralType::CHI_UNSPECIFIED) {
      counts.keepHydrogen(mol, heavyAtom.descriptor());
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
            may_need_extra_H(mol, heavyAtom.descriptor(), counts, isRemoved)) &&
           heavyAtom.isAromaticAtom()) ||
          (std::find(defaultVs.begin() + 1, defaultVs.end(),
                     counts.cachedValence(mol, heavyAtom.descriptor())) !=
           defaultVs.end())) {
        counts.keepHydrogen(mol, heavyAtom.descriptor());
      }
    }

    // One other consequence of removing the H from the graph is
    // that we may change the ordering of the bonds about a
    // chiral center.  This may change the chiral label at that
    // atom.  We deal with that by explicitly checking here:
    if (heavyAtom.getChiralTag() != ChiralType::CHI_UNSPECIFIED) {
      INT_LIST neighborIndices;
      INT_LIST remainingBonds;
      for (const auto nbnd : heavyAtom.bonds()) {
        if (isRemoved(nbnd.getOtherAtomIdx(heavyAtomIdx))) {
          continue;
        }
        remainingBonds.push_back(nbnd.getIdx());
        if (nbnd.getIdx() != bond.getIdx()) {
          neighborIndices.push_back(nbnd.getIdx());
        }
      }
      neighborIndices.push_back(bond.getIdx());

      // (like heavyAtom.getPerturbationOrder(), but ignoring the bonds to
      // removed atoms)
      int nSwaps = static_cast<int>(
          countSwapsToInterconvert(neighborIndices, remainingBonds));
      if (nSwaps % 2) {
        heavyAtom.invertChirality();
      }
    }

    // If we are removing a H atom that defines bond stereo (e.g. imines),
    // Then also remove the bond stereo information, as it is no longer valid.
    if (getRemainingDegree(mol, heavyAtom.descriptor(), isRemoved) == 2) {
      for (const auto nbnd : heavyAtom.bonds()) {
        if (nbnd.descriptor() != bond.descriptor() &&
            !isRemoved(nbnd.getOtherAtomIdx(heavyAtomIdx))) {
          if (nbnd.getStereo() > BondStereo::STEREOANY) {
            nbnd.setStereo(BondStereo::STEREONONE);
            nbnd.clearStereoAtoms();
          }
          break;
        }
      }
    }

    // if it's a wavy bond, then we need to
    // mark the beginning atom with the _UnknownStereo tag.
    // so that we know later that something was affecting its
    // stereochem
    const auto dir = bond.getBondDir();
    if (dir == BondDir::UNKNOWN && bond.getBeginAtomIdx() == heavyAtomIdx) {
      heavyAtom.setUnknownStereo();
    } else if (dir == BondDir::ENDDOWNRIGHT || dir == BondDir::ENDUPRIGHT) {
      // if the direction is set on this bond and the atom it's connected to
      // has no other single bonds with directions set, then we need to set
      // direction on one of the other neighbors in order to avoid double
      // bond stereochemistry possibly being lost. This was github #754
      bool foundADir = false;
      bool foundOBond = false;
      auto oBond = bond;
      for (const auto nbnd : heavyAtom.bonds()) {
        if (nbnd.getIdx() != bond.getIdx() &&
            !isRemoved(nbnd.getOtherAtomIdx(heavyAtomIdx)) &&
            nbnd.getBondType() == BondType::SINGLE) {
          if (nbnd.getBondDir() == BondDir::NONE) {
            oBond = nbnd;
            foundOBond = true;
          } else {
            foundADir = true;
          }
        }
      }
      if (!foundADir && foundOBond) {
        bool flipIt = (oBond.getBeginAtomIdx() == heavyAtomIdx) &&
                      (bond.getBeginAtomIdx() == heavyAtomIdx);
        if (flipIt) {
          oBond.setBondDir(dir == BondDir::ENDDOWNRIGHT
                               ? BondDir::ENDUPRIGHT
                               : BondDir::ENDDOWNRIGHT);
        } else {
          oBond.setBondDir(dir);
        }
      }
      // if this atom is one of the stereoatoms for a double bond we need
      // to switch the stereo atom on this end to be the other neighbor
      // This was part of github #1810
      adjustStereoAtomsIfRequired(mol, atom.descriptor(),
                                  heavyAtom.descriptor(), isRemoved);
    } else {
      // if this atom is one of the stereoatoms for a double bond we need
      // to switch the stereo atom on this end to be the other neighbor
      // This was part of github #1810
      adjustStereoAtomsIfRequired(mol, atom.descriptor(),
                                  heavyAtom.descriptor(), isRemoved);
    }
  }

  // (the H and its bonds are removed from any SGroups by
  // removeHsFromSubstanceGroups())

  // computed properties will be cleared after all hydrogens are removed
  molecule.removeAtom(atom.descriptor());
}

// Removes the Hs to be removed, and their bonds, from any SGroups that include
// them, so that the SGroups don't get removed when the atoms are removed. Since
// we allow removing SGroup SAP lvidx H atoms, we need to check for those and
// update them. This is done for all the Hs at once, since doing it for each H
// would be quadratic.
template <class Mol>
void removeHsFromSubstanceGroups(Mol &mol,
                                 const boost::dynamic_bitset<> &atomsToRemove) {
  const MolHandle molecule(mol);
  auto &sgs = molecule.getSubstanceGroups();
  if (sgs.empty()) {
    return;
  }
  boost::dynamic_bitset<> bondsToRemove(molecule.getNumBonds());
  for (const auto atom : molecule.atoms()) {
    if (atomsToRemove[atom.getIdx()]) {
      for (const auto bond : atom.bonds()) {
        bondsToRemove.set(bond.getIdx());
      }
    }
  }
  // Like SubstanceGroup::remove{Atom,ParentAtom,Bond}WithIdx() for each
  // index, this only removes the first occurrence of each index. seen is
  // scratch space for it, which is all false between calls; it's allocated
  // once, since allocating it for each SGroup would be quadratic.
  boost::dynamic_bitset<> seen(
      std::max(molecule.getNumAtoms(), molecule.getNumBonds()));
  auto removeIndices = [&seen](const std::vector<unsigned int> &indices,
                               const boost::dynamic_bitset<> &toRemove,
                               std::vector<unsigned int> &remaining) {
    bool changed = false;
    for (auto idx : indices) {
      if (idx < toRemove.size() && toRemove[idx] && !seen[idx]) {
        seen.set(idx);
        changed = true;
      } else {
        remaining.push_back(idx);
      }
    }
    for (auto idx : indices) {
      if (idx < seen.size()) {
        seen.reset(idx);
      }
    }
    return changed;
  };
  for (auto &sg : sgs) {
    std::vector<unsigned int> remaining;
    if (removeIndices(sg.getBonds(), bondsToRemove, remaining)) {
      sg.setBonds(std::move(remaining));
    }
    remaining.clear();
    if (removeIndices(sg.getAtoms(), atomsToRemove, remaining)) {
      sg.setAtoms(std::move(remaining));
    }
    remaining.clear();
    if (removeIndices(sg.getParentAtoms(), atomsToRemove, remaining)) {
      sg.setParentAtoms(std::move(remaining));
    }
    for (auto &sap : sg.getAttachPoints()) {
      if (sap.lvIdx >= 0 &&
          static_cast<unsigned int>(sap.lvIdx) < atomsToRemove.size() &&
          atomsToRemove[sap.lvIdx]) {
        sap.lvIdx = -1;
      }
    }
  }
}

// Determines which H atoms can't be removed because of SGroups. This is
// computed once, when constructed, instead of looking at all the SGroups for
// each H, which would be quadratic (or worse, since looking up a bond by index
// is linear in the number of bonds).
//
// With removeInSGroups, H atoms with special roles in an SGroup can't be
// removed; this checks each SGroup's bonds, then its attach points, then its
// CStates, and a malformed SGroup (with a bond index out of range, or a bond
// with neither atom in the SGroup) only causes an exception when checking an
// H that isn't found to have a special role before reaching it. Otherwise, H
// atoms included in any SGroup can't be removed.
template <class Mol>
class SGroupHChecker {
 public:
  SGroupHChecker(const Mol &mol, const RemoveHsParameters &ps) : d_mol(mol) {
    if (!MolHandle(d_mol).getSubstanceGroups().empty()) {
      init(ps.removeInSGroups);
    }
  }

  // returns whether the H atom can't be removed because of the SGroups
  bool isProtected(unsigned int atomIdx) const {
    if (MolHandle(d_mol).getSubstanceGroups().empty()) {
      return false;
    }
    if (d_firstRole[atomIdx] < d_firstInvalid) {
      return true;
    }
    if (d_throwInvalid) {
      d_throwInvalid();
    }
    return false;
  }

 private:
  static constexpr auto none = std::numeric_limits<std::uint64_t>::max();

  void init(bool removeInSGroups) {
    const MolHandle molecule(d_mol);
    const auto numAtoms = molecule.getNumAtoms();
    d_firstRole.assign(numAtoms, none);
    std::uint64_t position = 0;
    auto setRole = [this, &position, numAtoms](unsigned int idx) {
      if (idx < numAtoms && d_firstRole[idx] == none) {
        d_firstRole[idx] = position;
      }
    };
    if (!removeInSGroups) {
      for (const auto &sg : molecule.getSubstanceGroups()) {
        // like SubstanceGroup::includesAtom()
        for (auto idx : sg.getAtoms()) {
          setRole(idx);
        }
        for (auto idx : sg.getParentAtoms()) {
          setRole(idx);
        }
        for (const auto &sap : sg.getAttachPoints()) {
          setRole(sap.aIdx);
          if (sap.lvIdx >= 0) {
            setRole(sap.lvIdx);
          }
        }
      }
      return;
    }

    // the begin and end atoms of each bond
    std::vector<std::pair<unsigned int, unsigned int>> bonds(
        molecule.getNumBonds());
    for (const auto bond : molecule.bonds()) {
      bonds[bond.getIdx()] = {bond.getBeginAtomIdx(), bond.getEndAtomIdx()};
    }
    boost::dynamic_bitset<> inSGroup(numAtoms);
    for (const auto &sg : molecule.getSubstanceGroups()) {
      for (auto idx : sg.getAtoms()) {
        if (idx < numAtoms) {
          inSGroup.set(idx);
        }
      }
      // The H atom is one of the "caps" of the SGroup. Technically,
      // it's not part of the group, but it defines its boundaries.
      for (auto bondIdx : sg.getBonds()) {
        if (bondIdx >= bonds.size()) {
          // getBondType() throws
          setInvalid(position, [&sg, bondIdx] { sg.getBondType(bondIdx); });
          break;
        }
        const auto [beginIdx, endIdx] = bonds[bondIdx];
        const bool beginIn = inSGroup[beginIdx];
        const bool endIn = inSGroup[endIdx];
        if (!beginIn && !endIn) {
          // getBondType() throws
          setInvalid(position, [&sg, bondIdx] { sg.getBondType(bondIdx); });
          break;
        }
        if (beginIn != endIn) {  // an XBOND
          setRole(beginIdx);
          setRole(endIdx);
        }
        ++position;
      }
      for (auto idx : sg.getAtoms()) {
        if (idx < numAtoms) {
          inSGroup.reset(idx);
        }
      }
      if (d_throwInvalid) {
        return;
      }

      // The H atom is an attach point. This would be weird, but is possible.
      // (if it is a 'leaving atom' we don't care, though)
      for (const auto &sap : sg.getAttachPoints()) {
        setRole(sap.aIdx);
        ++position;
      }

      // The bond to the H atom defines a CState
      for (const auto &cs : sg.getCStates()) {
        if (cs.bondIdx >= bonds.size()) {
          // getBondWithIdx() throws
          const auto bondIdx = cs.bondIdx;
          setInvalid(position, [this, bondIdx] {
            MolHandle(d_mol).getBondWithIdx(bondIdx).getBeginAtomIdx();
          });
          return;
        }
        setRole(bonds[cs.bondIdx].first);
        setRole(bonds[cs.bondIdx].second);
        ++position;
      }
    }
  }

  void setInvalid(std::uint64_t position, std::function<void()> throwIt) {
    d_firstInvalid = position;
    d_throwInvalid = std::move(throwIt);
  }

  const Mol &d_mol;
  // for each atom, the position, in the order in which the SGroups are
  // checked, at which it's first found to have a special role
  std::vector<std::uint64_t> d_firstRole;
  // the position of the first malformed SGroup bond, and a function throwing
  // the exception that reading it raises
  std::uint64_t d_firstInvalid = none;
  std::function<void()> d_throwInvalid;
};

template <class Mol, class AtomRef>
bool shouldRemoveH(const Mol &mol, AtomRef descriptor,
                   const RemoveHsParameters &ps,
                   const SGroupHChecker<Mol> &sgroupChecker) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> atom(mol, descriptor);
  if (atom.getAtomicNum() != 1) {
    return false;
  }
  if (!ps.removeWithQuery && atom.hasQuery()) {
    return false;
  }
  const unsigned int atomIdx = atom.getIdx();
  if (!ps.removeDegreeZero && !atom.getDegree()) {
    if (ps.showWarnings) {
      BOOST_LOG(rdWarningLog)
          << "WARNING: not removing hydrogen atom without neighbors"
          << std::endl;
    }
    return false;
  }
  if (!ps.removeHigherDegrees && atom.getDegree() > 1) {
    return false;
  }
  if (!ps.removeIsotopes && !ps.removeAndTrackIsotopes && atom.getIsotope()) {
    return false;
  }
  if (!ps.removeNonimplicit && !atom.isImplicitHydrogen()) {
    return false;
  }
  if (!ps.removeMapped && atom.getAtomMapNum()) {
    return false;
  }

  // If removing H in SGroups, do not remove H atoms in special roles in the
  // SGroup; otherwise, do not remove H atoms in SGroups
  if (sgroupChecker.isProtected(atomIdx)) {
    return false;
  }
  if (!ps.removeHydrides && atom.getFormalCharge() == -1) {
    return false;
  }
  bool removeIt = true;
  if (atom.getDegree() &&
      (!ps.removeDummyNeighbors || !ps.removeDefiningBondStereo ||
       !ps.removeOnlyHNeighbors || !ps.removeNontetrahedralNeighbors ||
       !ps.removeWithWedgedBond)) {
    bool onlyHNeighbors = true;
    for (const auto nbr : atom.neighbors()) {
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
      if (!ps.removeNontetrahedralNeighbors && nbr.hasNonTetrahedralStereo()) {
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
      const unsigned int nbrIdx = nbr.getIdx();
      if (!ps.removeWithWedgedBond) {
        const auto bnd = molecule.getBondBetweenAtoms(atomIdx, nbrIdx);
        if (bnd.getBondDir() == BondDir::BEGINDASH ||
            bnd.getBondDir() == BondDir::BEGINWEDGE) {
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
      if (!ps.removeDefiningBondStereo && nbr.getDegree() == 2) {
        for (const auto bnd : nbr.bonds()) {
          if (bnd.getBondType() == BondType::DOUBLE &&
              (bnd.getStereo() > BondStereo::STEREOANY ||
               molecule.getBondBetweenAtoms(atomIdx, nbrIdx).getBondDir() >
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
  const MolHandle molecule(mol);
  for (const auto &sg : molecule.getSubstanceGroups()) {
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

// Removing Hs while a batch edit is in progress isn't supported: the Hs
// wouldn't be removed until the batch edit is committed, but the heavy atoms
// they are bound to would be modified immediately (and a copy of the molecule
// wouldn't include the pending deletions).
template <class Mol>
void checkNotInBatchEdit(const Mol &mol) {
  if (MolHandle(mol).isInBatchEdit()) {
    throw ValueErrorException(
        "Hs can't be removed from a molecule with a batch edit in progress");
  }
}

// Sanitization refreshes the property cache and clears computed properties.
// We can go straight to it only when there are no H vertices to remove and
// no isotope or substance group bookkeeping to do.
template <class Mol>
bool canSanitizeDirectly(const Mol &mol, const RemoveHsParameters &ps) {
  const MolHandle molecule(mol);
  if (molecule.getNumAtoms() == 0) {
    return false;
  }
  // Isotope tracking clears stored _isotopicHs even when no H atoms remain.
  if (ps.removeAndTrackIsotopes) {
    return false;
  }
  if (!molecule.getSubstanceGroups().empty()) {
    return false;
  }
  for (const auto atom : molecule.atoms()) {
    if (atom.getAtomicNum() == 1) {
      return false;
    }
  }
  return true;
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
  checkNotInBatchEdit(mol);
  const MolHandle molecule(mol);
  const bool sanitizeAfterRemoval = sanitize && ps.removeNonimplicit;
  // Without sanitization the full path must update the cache itself.
  if (sanitizeAfterRemoval && canSanitizeDirectly(mol, ps)) {
    molecule.sanitizeMol();
    counts.resetStereocenters(mol);
    return;
  }
  if (ps.removeAndTrackIsotopes) {
    // if there are any non-isotopic Hs remove them first
    // to make sure chirality is preserved
    bool needRemoveHs = false;
    for (const auto atom : molecule.atoms()) {
      if (atom.getAtomicNum() == 1 && atom.getIsotope() == 0) {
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
  for (const auto atom : molecule.atoms()) {
    atom.updatePropertyCache();
    counts.cacheValence(mol, atom.descriptor());
  }
  if (ps.removeAndTrackIsotopes) {
    for (const auto &pair : getIsoMap(mol)) {
      molecule.setIsotopicHs(pair.first, pair.second);
    }
  }
  boost::dynamic_bitset<> atomsToRemove{molecule.getNumAtoms(), 0};

  const SGroupHChecker<Mol> sgroupChecker(mol, ps);
  for (const auto atom : molecule.atoms()) {
    if (shouldRemoveH(mol, atom.descriptor(), ps, sgroupChecker)) {
      atomsToRemove.set(atom.getIdx());
    }
  }  // end of the loop over atoms

  // Once we know which H atoms would be removed, filter out those that
  // would cause any SGroups to become empty
  if (ps.removeInSGroups) {
    filter_sgroup_emptying_hydrogens(mol, atomsToRemove);
  }

  // now that we know which atoms need to be removed, go ahead and remove them.
  // Removing them one at a time would be quadratic in the number of atoms, so
  // they are removed in a batch edit. Since they are removed in order of
  // decreasing index, the atoms already removed when removing an H are those to
  // be removed with a higher index; molRemoveH() ignores them, which gives the
  // same results as if they had been removed immediately.
  molecule.beginBatchEdit();
  try {
    removeHsFromSubstanceGroups(mol, atomsToRemove);
    for (int idx = molecule.getNumAtoms() - 1; idx >= 0; --idx) {
      if (atomsToRemove[idx]) {
        const RemovedAtoms isRemoved{atomsToRemove,
                                     static_cast<unsigned int>(idx)};
        molRemoveH(mol, idx, ps.updateExplicitCount, counts, isRemoved);
      }
    }
  } catch (...) {
    // don't leave the molecule in a batch edit, where any atoms removed
    // later would only be marked for removal
    molecule.rollbackBatchEdit();
    throw;
  }
  molecule.commitBatchEdit();
  counts.finishRemoval(mol, atomsToRemove);
  molecule.clearComputedProps(true);
  //
  //  If we didn't only remove implicit Hs, which are guaranteed to
  //  be the highest numbered atoms, we may have altered atom indices.
  //  This can screw up derived properties (such as ring members), so
  //  do some checks:
  //
  //  NOTE: atomsToRemove.empty() is only true for a molecule without atoms;
  //  it doesn't check whether any Hs were removed. Don't change it to
  //  atomsToRemove.any(): callers rely on removeHs() sanitizing the molecule
  //  even when there are no Hs to remove (for example, SmilesToMol() calls
  //  removeHs() instead of sanitizeMol()).
  //
  if (!atomsToRemove.empty() && sanitizeAfterRemoval) {
    molecule.sanitizeMol();
  }

  // if we removed Hs and any chiral atoms now have more than 1 explict H,
  // remove those (this is done for any non-empty molecule; see above)
  if (!atomsToRemove.empty()) {
    counts.resetStereocenters(mol);
  }
}

}  // namespace
}  // namespace RDKit::Shared::AddHs

#endif
