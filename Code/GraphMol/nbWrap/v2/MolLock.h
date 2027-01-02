//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file MolLock.h

  \brief The lock rules for the RDMol behind a Python v2 Mol.

  The functions take the type that releases the GIL while it exists as
  \c GilRelease, so that this file needs no Python and
  catch_mol_lock.cpp can test it under ThreadSanitizer. Bindings call the
  functions of the same names in MolHolder.h.
*/
#ifndef RD_V2_PYTHON_MOLLOCK_H
#define RD_V2_PYTHON_MOLLOCK_H

#include <GraphMol/RDMol.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <map>
#include <mutex>
#include <shared_mutex>
#include <utility>
#include <vector>

namespace RDKit::python {

//! How many times atoms, bonds, conformers, stereo groups, and substance groups
//! have been removed from a molecule, or its stereo groups reordered.
struct Removals {
  std::uint64_t atoms = 0;
  std::uint64_t bonds = 0;
  std::uint64_t conformers = 0;
  std::uint64_t stereoGroups = 0;
  std::uint64_t substanceGroups = 0;
};

//! An RDMol shared with Python, with a lock that keeps writers from racing
//! readers once bindings release the GIL.
/*!
  Bindings reach the molecule only through readMol, readMols, writeMol,
  writeMols, and writeMolFrom in MolHolder.h. None waits on a lock while holding
  the GIL, and each drops its locks before taking the GIL back: RDKit's log can
  be redirected to Python, so a C++ call that holds the lock may need the GIL,
  and a thread waiting on the lock with the GIL held would deadlock against it.
*/
struct MolHolder {
  explicit MolHolder(RDMol &&rdmol) : mol(std::move(rdmol)) {}
  MolHolder(const MolHolder &) = delete;
  MolHolder &operator=(const MolHolder &) = delete;

  RDMol mol;
  //! Counted by writeMol, and guarded by the lock as the molecule is.
  Removals removals;
  std::shared_mutex lock;
};

//! Counts a removal if the molecule has fewer atoms, bonds, conformers, stereo
//! groups, or substance groups when this is destroyed than when it was made.
class RemovalCounter {
 public:
  explicit RemovalCounter(MolHolder &holder)
      : d_holder(holder),
        d_numAtoms(holder.mol.getNumAtoms()),
        d_numBonds(holder.mol.getNumBonds()),
        d_numConformers(holder.mol.getNumConformers()),
        d_numStereoGroups(numStereoGroups(holder.mol)),
        d_numSubstanceGroups(holder.mol.getSubstanceGroups().size()) {}
  RemovalCounter(const RemovalCounter &) = delete;
  RemovalCounter &operator=(const RemovalCounter &) = delete;
  ~RemovalCounter() {
    d_holder.removals.atoms += d_holder.mol.getNumAtoms() < d_numAtoms;
    d_holder.removals.bonds += d_holder.mol.getNumBonds() < d_numBonds;
    d_holder.removals.conformers +=
        d_holder.mol.getNumConformers() < d_numConformers;
    d_holder.removals.stereoGroups +=
        numStereoGroups(d_holder.mol) < d_numStereoGroups;
    d_holder.removals.substanceGroups +=
        d_holder.mol.getSubstanceGroups().size() < d_numSubstanceGroups;
  }

 private:
  static std::uint32_t numStereoGroups(const RDMol &mol) {
    const auto *groups = mol.getStereoGroups();
    return groups ? groups->getNumGroups() : 0;
  }

  MolHolder &d_holder;
  const std::uint32_t d_numAtoms;
  const std::uint32_t d_numBonds;
  const std::uint32_t d_numConformers;
  const std::uint32_t d_numStereoGroups;
  const std::size_t d_numSubstanceGroups;
};

namespace detail {

//! Calls \c f with the molecule under the shared lock and returns its result.
/*!
  With \c releaseGil the GIL is released for the whole call, so other Python
  threads run while \c f works. Without it the lock is first tried with the
  GIL held, which suits calls too short to be worth releasing it, and the GIL
  is released only to wait. \c f must not touch Python objects.
*/
template <class GilRelease, class F>
auto readMol(MolHolder &holder, F &&f, bool releaseGil = true) {
  if (!releaseGil && holder.lock.try_lock_shared()) {
    std::shared_lock guard(holder.lock, std::adopt_lock);
    return f(std::as_const(holder.mol));
  }
  const GilRelease release;
  std::shared_lock guard(holder.lock);
  return f(std::as_const(holder.mol));
}

//! Calls \c f with the molecules under their shared locks and returns its
//! result.
/*!
  \c f receives a pointer to each holder's molecule, or null for a null
  holder. The locks are taken once each, in address order, so that two calls
  over the same molecules cannot each hold a lock the other waits on while a
  writer waits too. \c releaseGil works as for readMol. \c f must not touch
  Python objects.
*/
template <class GilRelease, class F>
auto readMols(const std::vector<MolHolder *> &holders, F &&f,
              bool releaseGil = true) {
  std::vector<MolHolder *> ordered;
  std::vector<const RDMol *> mols;
  mols.reserve(holders.size());
  for (MolHolder *holder : holders) {
    if (holder) {
      ordered.push_back(holder);
    }
    mols.push_back(holder ? &holder->mol : nullptr);
  }
  std::sort(ordered.begin(), ordered.end(), std::less<MolHolder *>());
  ordered.erase(std::unique(ordered.begin(), ordered.end()), ordered.end());
  if (!releaseGil) {
    std::vector<std::shared_lock<std::shared_mutex>> guards;
    guards.reserve(ordered.size());
    if (std::all_of(ordered.begin(), ordered.end(),
                    [&guards](MolHolder *holder) {
                      return guards.emplace_back(holder->lock, std::try_to_lock)
                          .owns_lock();
                    })) {
      return f(std::as_const(mols));
    }
  }
  const GilRelease release;
  std::vector<std::shared_lock<std::shared_mutex>> guards;
  guards.reserve(ordered.size());
  for (MolHolder *holder : ordered) {
    guards.emplace_back(holder->lock);
  }
  return f(std::as_const(mols));
}

//! Calls \c f with the molecule under the exclusive lock and returns its
//! result.
/*!
  \c releaseGil works as for readMol. \c f must not touch Python objects, nor
  remove atoms, bonds, conformers, or substance groups and add as many, which
  would not count as a removal. If it replaces or reorders stereo groups without
  leaving fewer, it has to count that in \c holder.removals.
*/
template <class GilRelease, class F>
auto writeMol(MolHolder &holder, F &&f, bool releaseGil = true) {
  if (!releaseGil && holder.lock.try_lock()) {
    std::unique_lock guard(holder.lock, std::adopt_lock);
    RemovalCounter counter(holder);
    return f(holder.mol);
  }
  const GilRelease release;
  std::unique_lock guard(holder.lock);
  RemovalCounter counter(holder);
  return f(holder.mol);
}

//! Calls \c f with \c target under its exclusive lock and \c source under its
//! shared lock, and returns its result.
/*!
  The holders may be the same. \c releaseGil works as for readMol. \c f must
  keep the rules for writeMol.
*/
template <class GilRelease, class F>
auto writeMolFrom(MolHolder &target, MolHolder &source, F &&f,
                  bool releaseGil = true) {
  if (&target == &source) {
    return detail::writeMol<GilRelease>(
        target, [&f](RDMol &mol) { return f(mol, std::as_const(mol)); },
        releaseGil);
  }
  // std::lock and std::try_lock hold neither lock while they wait for the
  // other, so calls in opposite directions cannot deadlock.
  if (!releaseGil) {
    std::unique_lock targetGuard(target.lock, std::defer_lock);
    std::shared_lock sourceGuard(source.lock, std::defer_lock);
    if (std::try_lock(targetGuard, sourceGuard) == -1) {
      RemovalCounter counter(target);
      return f(target.mol, std::as_const(source.mol));
    }
  }
  const GilRelease release;
  std::unique_lock targetGuard(target.lock, std::defer_lock);
  std::shared_lock sourceGuard(source.lock, std::defer_lock);
  std::lock(targetGuard, sourceGuard);
  RemovalCounter counter(target);
  return f(target.mol, std::as_const(source.mol));
}

//! Calls \c f with the molecules of \c targets under their exclusive locks and
//! those of \c sources under their shared locks, and returns its result.
/*!
  \c f receives the pointers in the order of the holders. One holder may be
  there several times, and its lock is exclusive if it is a target. The locks
  are taken in address order, as for readMols, with the GIL released. \c f must
  keep the rules for writeMol.
*/
template <class GilRelease, class F>
auto writeMols(const std::vector<MolHolder *> &targets,
               const std::vector<MolHolder *> &sources, F &&f) {
  std::map<MolHolder *, bool, std::less<MolHolder *>> isTarget;
  std::vector<const RDMol *> sourceMols;
  for (MolHolder *holder : sources) {
    isTarget[holder] = false;
    sourceMols.push_back(&holder->mol);
  }
  std::vector<RDMol *> targetMols;
  for (MolHolder *holder : targets) {
    isTarget[holder] = true;
    targetMols.push_back(&holder->mol);
  }
  const GilRelease release;
  std::vector<std::shared_lock<std::shared_mutex>> sharedGuards;
  std::vector<std::unique_lock<std::shared_mutex>> exclusiveGuards;
  // Destroyed before the locks, which guard the counts.
  std::deque<RemovalCounter> counters;
  for (const auto &[holder, exclusive] : isTarget) {
    if (exclusive) {
      exclusiveGuards.emplace_back(holder->lock);
      counters.emplace_back(*holder);
    } else {
      sharedGuards.emplace_back(holder->lock);
    }
  }
  return f(std::as_const(targetMols), std::as_const(sourceMols));
}

}  // namespace detail

}  // namespace RDKit::python

#endif
