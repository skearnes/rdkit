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

  \brief The atoms and bonds of a Python v2.Mol, and how to read and change the
  molecule through them.
*/
#ifndef RD_V2_PYTHON_HANDLES_H
#define RD_V2_PYTHON_HANDLES_H

#include <nanobind/nanobind.h>

#include <GraphMol/V2/RDMol.h>

#include <cstdint>

#include "MolHolder.h"

namespace RDKit::v2::python {

//! An atom of a v2.Mol: the Python molecule, which it keeps alive, and the
//! atom's index. It holds no pointer into the molecule's arrays.
struct AtomHandle {
  nanobind::object owner;
  uint32_t index;
};

//! A bond of a v2.Mol, held as AtomHandle holds an atom.
struct BondHandle {
  nanobind::object owner;
  uint32_t index;
};

//! Calls \c f with the handle's molecule and index as readMol does, without
//! releasing the GIL unless it has to wait.
template <class Handle, class F>
auto readHandle(Handle &handle, F &&f) {
  auto &holder = nanobind::cast<MolHolder &>(handle.owner);
  return readMol(
      holder,
      [&f, index = handle.index](const RDMol &mol) { return f(mol, index); },
      false);
}

//! Calls \c f with the handle's molecule and index as writeMol does, without
//! releasing the GIL unless it has to wait.
template <class Handle, class F>
auto writeHandle(Handle &handle, F &&f) {
  auto &holder = nanobind::cast<MolHolder &>(handle.owner);
  return writeMol(
      holder, [&f, index = handle.index](RDMol &mol) { return f(mol, index); },
      false);
}

}  // namespace RDKit::v2::python

#endif
