//
//  Copyright (C) 2001-2021 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/new_canon.h>
#include <GraphMol/Shared/Kekulize.h>
#include <boost/dynamic_bitset.hpp>
#include <utility>

namespace RDKit {
namespace Shared::Kekulize {
namespace {
// v1's implicit valence: the hydrogens the valence model adds, without
// explicit hydrogens. GitHub Issue 141's atom drops its explicit hydrogen
// and computes its count.
template <>
struct KekuleHydrogens<RWMol> {
  static unsigned int implicitValence(const RWMol &, const Atom *atom) {
    return atom->getValence(Atom::ValenceType::IMPLICIT);
  }
  static void makeCountComputed(RWMol &, Atom *atom) {
    atom->setNoImplicit(false);
    atom->setNumExplicitHs(0);
  }
};

template <>
void rankFragment(const RWMol &mol, UINT_VECT &atomRanks,
                  const boost::dynamic_bitset<> &atomsToUse,
                  const boost::dynamic_bitset<> &bondsToUse) {
  Canon::rankFragmentAtoms(mol, atomRanks, atomsToUse, bondsToUse);
}
}  // namespace
}  // namespace Shared::Kekulize

namespace MolOps {
namespace details {
void KekulizeFragment(RWMol &mol, const boost::dynamic_bitset<> &atomsToUse,
                      boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds,
                      bool canonical, unsigned int maxBackTracks) {
  Shared::Kekulize::KekulizeFragment(mol, atomsToUse, std::move(bondsToUse),
                                     markAtomsBonds, canonical, maxBackTracks);
}
}  // namespace details
void Kekulize(RWMol &mol, bool markAtomsBonds, bool canonical,
              unsigned int maxBackTracks) {
  Shared::Kekulize::Kekulize(mol, markAtomsBonds, canonical, maxBackTracks);
}
bool KekulizeIfPossible(RWMol &mol, bool markAtomsBonds, bool canonical,
                        unsigned int maxBackTracks) {
  return Shared::Kekulize::KekulizeIfPossible(mol, markAtomsBonds, canonical,
                                              maxBackTracks);
}
}  // namespace MolOps
}  // namespace RDKit
