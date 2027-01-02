//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file Handles.h

  \brief The atoms, bonds, conformers, stereo groups, and substance groups of a
  Python v2 Mol, and how to read and change the molecule through them.
*/
#ifndef RD_V2_PYTHON_HANDLES_H
#define RD_V2_PYTHON_HANDLES_H

#include <nanobind/nanobind.h>

#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolSubstanceGroup.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <stdexcept>
#include <vector>

#include "MolHolder.h"

namespace RDKit::python {

//! An atom of a v2 Mol: the Python molecule, which it keeps alive, and the
//! atom's index. It holds no pointer into the molecule's arrays.
struct AtomHandle {
  nanobind::object owner;
  uint32_t index;
  //! The molecule's removals when the index was read. Removing an atom shifts
  //! the indices of others, so the handle is stale once the count changes.
  Removals removals;

  bool isCurrent(const Removals &current) const {
    return removals.atoms == current.atoms;
  }
  static constexpr const char *staleMessage =
      "Atoms or bonds have been removed from the molecule since this atom or "
      "bond was obtained from it, so its index may have changed. Get it from "
      "the molecule again.";
};

//! A bond of a v2 Mol, held as AtomHandle holds an atom. Removing an atom
//! makes it stale too, even one without bonds, since the atoms it joins shift.
struct BondHandle {
  nanobind::object owner;
  uint32_t index;
  Removals removals;

  bool isCurrent(const Removals &current) const {
    return removals.atoms == current.atoms && removals.bonds == current.bonds;
  }
  static constexpr const char *staleMessage = AtomHandle::staleMessage;
};

//! A conformer of a v2 Mol, held as AtomHandle holds an atom. The index names
//! it because conformers can share an ID.
struct ConformerHandle {
  nanobind::object owner;
  uint32_t index;
  Removals removals;
  //! Whether the conformer was made on its own rather than obtained from a
  //! molecule. Its owner then gains the atoms it is given positions for.
  bool standalone = false;

  bool isCurrent(const Removals &current) const {
    return removals.conformers == current.conformers;
  }
  static constexpr const char *staleMessage =
      "Conformers have been removed from the molecule since this conformer was "
      "obtained from it, so its index may have changed. Get it from the "
      "molecule again.";
};

//! A stereo group of a v2 Mol, held as AtomHandle holds an atom, or one that
//! has been created for the molecule but is not part of it.
struct StereoGroupHandle {
  nanobind::object owner;
  uint32_t index;
  Removals removals;
  //! Holds only the group, for one that is not part of the molecule.
  std::optional<StereoGroups> detached = std::nullopt;

  bool isCurrent(const Removals &current) const {
    return detached ? removals.atoms == current.atoms &&
                          removals.bonds == current.bonds
                    : removals.stereoGroups == current.stereoGroups;
  }
  static constexpr const char *staleMessage =
      "The molecule's stereo groups have been replaced or removed since this "
      "one was obtained from it, or atoms or bonds have been removed since "
      "this one was created. Get it from the molecule or create it again.";
};

//! A substance group of a v2 Mol, held as AtomHandle holds an atom, or a copy
//! of one.
struct SubstanceGroupHandle {
  nanobind::object owner;
  uint32_t index;
  Removals removals;
  //! The group itself, for a copy. It is not part of the molecule, so the
  //! handle never becomes stale.
  std::optional<RDMolSubstanceGroup> detached = std::nullopt;

  bool isCurrent(const Removals &current) const {
    return detached || removals.substanceGroups == current.substanceGroups;
  }
  static constexpr const char *staleMessage =
      "Substance groups have been removed from the molecule since this one was "
      "obtained from it, so its index may have changed. Get it from the "
      "molecule again.";
};

//! Returns whether two handles name the same index of the same Python
//! molecule, as v1's atoms are equal when they are the same object. A stale
//! handle does not equal a current one, and a handle that holds a group of its
//! own equals only itself.
template <class Handle>
bool sameHandle(const Handle &handle, const Handle &other) {
  if constexpr (requires { handle.detached; }) {
    if (handle.detached || other.detached) {
      return &handle == &other;
    }
  }
  return handle.owner.is(other.owner) && handle.index == other.index &&
         handle.isCurrent(other.removals);
}

template <class Handle>
std::size_t hashHandle(const Handle &handle) {
  return std::hash<const void *>{}(handle.owner.ptr()) ^ handle.index;
}

//! The indices of atoms or bonds, and the molecule's removals when they were
//! read, which a handle needs from under the same lock.
struct Indices {
  std::vector<uint32_t> values;
  Removals removals;
};

//! Returns a handle for each index.
template <class Handle>
std::vector<Handle> makeHandles(const nanobind::object &owner,
                                const Indices &indices) {
  std::vector<Handle> res;
  res.reserve(indices.values.size());
  for (auto index : indices.values) {
    res.push_back({owner, index, indices.removals});
  }
  return res;
}

//! Returns the holder of the handle's molecule. Needs the GIL.
template <class Handle>
MolHolder &holderOf(const Handle &handle) {
  return nanobind::cast<MolHolder &>(handle.owner);
}

//! Throws if the handle is stale. Needs the molecule's lock.
template <class Handle>
void checkCurrent(const Handle &handle, const MolHolder &holder) {
  if (!handle.isCurrent(holder.removals)) {
    throw std::runtime_error(Handle::staleMessage);
  }
}

//! Calls \c f with the handle's molecule and index as readMol does, without
//! releasing the GIL unless it has to wait. Throws if the handle is stale.
template <class Handle, class F>
auto readHandle(Handle &handle, F &&f) {
  auto &holder = holderOf(handle);
  return readMol(
      holder,
      [&](const RDMol &mol) {
        checkCurrent(handle, holder);
        return f(mol, handle.index);
      },
      false);
}

//! Calls \c f with the molecule and index of each handle as readMols does,
//! without releasing the GIL unless it has to wait. Throws if a handle is
//! stale.
template <class First, class Second, class F>
auto readHandles(First &first, Second &second, F &&f) {
  auto &firstHolder = holderOf(first);
  auto &secondHolder = holderOf(second);
  return readMols(
      {&firstHolder, &secondHolder},
      [&](const std::vector<const RDMol *> &mols) {
        checkCurrent(first, firstHolder);
        checkCurrent(second, secondHolder);
        return f(*mols[0], first.index, *mols[1], second.index);
      },
      false);
}

//! Calls \c f with the handle's molecule and index as writeMol does, without
//! releasing the GIL unless it has to wait. Throws if the handle is stale.
template <class Handle, class F>
auto writeHandle(Handle &handle, F &&f) {
  auto &holder = holderOf(handle);
  return writeMol(
      holder,
      [&](RDMol &mol) {
        checkCurrent(handle, holder);
        return f(mol, handle.index);
      },
      false);
}

//! Calls \c f with the molecule of \c target, and with the handle's molecule
//! and index, as writeMolFrom does, without releasing the GIL unless it has to
//! wait. Throws if the handle is stale.
template <class Handle, class F>
auto writeFromHandle(MolHolder &target, Handle &handle, F &&f) {
  auto &holder = holderOf(handle);
  return writeMolFrom(
      target, holder,
      [&](RDMol &mol, const RDMol &source) {
        checkCurrent(handle, holder);
        return f(mol, source, handle.index);
      },
      false);
}

//! Returns the group that the handle holds, or the molecule's.
inline const RDMolSubstanceGroup &substanceGroupOf(
    const SubstanceGroupHandle &group, const RDMol &mol, uint32_t index) {
  return group.detached ? *group.detached : mol.getSubstanceGroups()[index];
}
inline RDMolSubstanceGroup &substanceGroupOf(SubstanceGroupHandle &group,
                                             RDMol &mol, uint32_t index) {
  return group.detached ? *group.detached : mol.getSubstanceGroups()[index];
}

//! Calls \c f with the substance group as readHandle does.
template <class F>
auto readSubstanceGroup(SubstanceGroupHandle &group, F &&f) {
  return readHandle(group, [&](const RDMol &mol, uint32_t index) {
    return f(substanceGroupOf(group, mol, index));
  });
}

//! Calls \c f with the substance group as writeHandle does.
template <class F>
auto writeSubstanceGroup(SubstanceGroupHandle &group, F &&f) {
  return writeHandle(group, [&](RDMol &mol, uint32_t index) {
    return f(substanceGroupOf(group, mol, index));
  });
}

}  // namespace RDKit::python

#endif
