//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file MolHolder.h

  \brief How the bindings use the RDMol behind a Python v2 Mol.
*/
#ifndef RD_V2_PYTHON_MOLHOLDER_H
#define RD_V2_PYTHON_MOLHOLDER_H

#include <nanobind/nanobind.h>

#include <GraphMol/RDMol.h>

#include <memory>
#include <utility>
#include <vector>

#include "MolLock.h"

namespace RDKit::python {

//! Returns the Python v2 Mol that holds \c holder. Needs the GIL.
inline nanobind::object ownerOf(MolHolder &holder) {
  return nanobind::find(&holder);
}

//! Returns a new Python v2 Mol that holds \c mol. Needs the GIL.
inline nanobind::object makeOwner(RDMol &&mol) {
  auto holder = std::make_unique<MolHolder>(std::move(mol));
  auto owner =
      nanobind::cast(holder.get(), nanobind::rv_policy::take_ownership);
  holder.release();
  return owner;
}

//! \name Access to a holder's molecule
//! The functions of the same names in MolLock.h, which has their rules, with
//! Python's GIL.
//! @{
template <class F>
auto readMol(MolHolder &holder, F &&f, bool releaseGil = true) {
  return detail::readMol<nanobind::gil_scoped_release>(
      holder, std::forward<F>(f), releaseGil);
}

template <class F>
auto readMols(const std::vector<MolHolder *> &holders, F &&f,
              bool releaseGil = true) {
  return detail::readMols<nanobind::gil_scoped_release>(
      holders, std::forward<F>(f), releaseGil);
}

template <class F>
auto writeMol(MolHolder &holder, F &&f, bool releaseGil = true) {
  return detail::writeMol<nanobind::gil_scoped_release>(
      holder, std::forward<F>(f), releaseGil);
}

template <class F>
auto writeMolFrom(MolHolder &target, MolHolder &source, F &&f,
                  bool releaseGil = true) {
  return detail::writeMolFrom<nanobind::gil_scoped_release>(
      target, source, std::forward<F>(f), releaseGil);
}

template <class F>
auto writeMols(const std::vector<MolHolder *> &targets,
               const std::vector<MolHolder *> &sources, F &&f) {
  return detail::writeMols<nanobind::gil_scoped_release>(targets, sources,
                                                         std::forward<F>(f));
}
//! @}

}  // namespace RDKit::python

#endif
