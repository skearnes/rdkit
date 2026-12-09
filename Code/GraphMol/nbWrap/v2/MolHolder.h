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

  \brief The RDMol behind a Python v2.Mol, and the lock rules for using it.
*/
#ifndef RD_V2_PYTHON_MOLHOLDER_H
#define RD_V2_PYTHON_MOLHOLDER_H

#include <nanobind/nanobind.h>

#include <GraphMol/V2/RDMol.h>

#include <mutex>
#include <shared_mutex>
#include <utility>

namespace RDKit::v2::python {

//! An RDMol shared with Python, with a lock that keeps writers from racing
//! readers once bindings release the GIL.
/*!
  Bindings reach the molecule only through readMol and writeMol. Neither waits
  on the lock while holding the GIL, and both drop the lock before taking the
  GIL back: RDKit's log can be redirected to Python, so a C++ call that holds
  the lock may need the GIL, and a thread waiting on the lock with the GIL
  held would deadlock against it.
*/
struct MolHolder {
  explicit MolHolder(RDMol &&rdmol) : mol(std::move(rdmol)) {}
  MolHolder(const MolHolder &) = delete;
  MolHolder &operator=(const MolHolder &) = delete;

  RDMol mol;
  std::shared_mutex lock;
};

//! Returns the Python v2.Mol that holds \c holder. Needs the GIL.
inline nanobind::object ownerOf(MolHolder &holder) {
  return nanobind::find(&holder);
}

//! Calls \c f with the molecule under the shared lock and returns its result.
/*!
  With \c releaseGil the GIL is released for the whole call, so other Python
  threads run while \c f works. Without it the lock is first tried with the
  GIL held, which suits calls too short to be worth releasing it, and the GIL
  is released only to wait. \c f must not touch Python objects.
*/
template <class F>
auto readMol(MolHolder &holder, F &&f, bool releaseGil = true) {
  if (!releaseGil && holder.lock.try_lock_shared()) {
    std::shared_lock guard(holder.lock, std::adopt_lock);
    return f(std::as_const(holder.mol));
  }
  nanobind::gil_scoped_release release;
  std::shared_lock guard(holder.lock);
  return f(std::as_const(holder.mol));
}

//! Calls \c f with the molecule under the exclusive lock and returns its
//! result.
/*!
  \c releaseGil works as for readMol. \c f must not touch Python objects.
*/
template <class F>
auto writeMol(MolHolder &holder, F &&f, bool releaseGil = true) {
  if (!releaseGil && holder.lock.try_lock()) {
    std::unique_lock guard(holder.lock, std::adopt_lock);
    return f(holder.mol);
  }
  nanobind::gil_scoped_release release;
  std::unique_lock guard(holder.lock);
  return f(holder.mol);
}

}  // namespace RDKit::v2::python

#endif
