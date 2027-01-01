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

  \brief The atoms and bonds of a Python v2 Mol, and how to read and change the
  molecule through them.
*/
#ifndef RD_V2_PYTHON_HANDLES_H
#define RD_V2_PYTHON_HANDLES_H

#include <nanobind/nanobind.h>

#include <GraphMol/RDMol.h>

#include <cstdint>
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
};

//! Returns the holder of the handle's molecule. Needs the GIL.
template <class Handle>
MolHolder &holderOf(const Handle &handle) {
  return nanobind::cast<MolHolder &>(handle.owner);
}

//! Throws if the handle is stale. Needs the molecule's lock.
template <class Handle>
void checkCurrent(const Handle &handle, const MolHolder &holder) {
  if (!handle.isCurrent(holder.removals)) {
    throw std::runtime_error(
        "Atoms or bonds have been removed from the molecule since this atom "
        "or bond was obtained from it, so its index may have changed. Get it "
        "from the molecule again.");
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
template <class Handle, class F>
auto readHandles(Handle &first, Handle &second, F &&f) {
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

}  // namespace RDKit::python

#endif
