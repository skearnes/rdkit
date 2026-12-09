//
//  Copyright (C) 2001-2021 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/new_canon.h>
#include <GraphMol/Shared/Kekulize.h>
#include <boost/dynamic_bitset.hpp>
#include <utility>

namespace RDKit {
namespace Shared::Kekulize {
namespace {
// The atom's computed hydrogen count, or none when the count is fixed.
// GitHub Issue 141's atom makes its count computed again.
template <>
struct KekuleHydrogens<v2::RDMol> {
  static unsigned int implicitValence(const v2::RDMol &mol,
                                      atomindex_t atomIdx) {
    const auto &atom = mol.getAtom(atomIdx);
    return atom.getImplicitHsFixed() ? 0 : atom.getNumImplicitHs();
  }
  static void makeCountComputed(v2::RDMol &mol, atomindex_t atomIdx) {
    mol.getAtom(atomIdx).setImplicitHsFixed(false);
  }
};

// Canonical ranking is not ported to RDMol, so an RDMol's atoms are ranked on
// a v1 copy of it.
template <>
void rankFragment(const v2::RDMol &mol, UINT_VECT &atomRanks,
                  const boost::dynamic_bitset<> &atomsToUse,
                  const boost::dynamic_bitset<> &bondsToUse) {
  Canon::rankFragmentAtoms(toRWMol(mol), atomRanks, atomsToUse, bondsToUse);
}
}  // namespace
}  // namespace Shared::Kekulize

namespace v2::MolOps {
namespace details {
void KekulizeFragment(RDMol &mol, const boost::dynamic_bitset<> &atomsToUse,
                      boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds,
                      bool canonical, unsigned int maxBackTracks) {
  RDKit::Shared::Kekulize::KekulizeFragment(
      mol, atomsToUse, std::move(bondsToUse), markAtomsBonds, canonical,
      maxBackTracks);
}
}  // namespace details
void Kekulize(RDMol &mol, bool markAtomsBonds, bool canonical,
              unsigned int maxBackTracks) {
  RDKit::Shared::Kekulize::Kekulize(mol, markAtomsBonds, canonical,
                                    maxBackTracks);
}
bool KekulizeIfPossible(RDMol &mol, bool markAtomsBonds, bool canonical,
                        unsigned int maxBackTracks) {
  return RDKit::Shared::Kekulize::KekulizeIfPossible(mol, markAtomsBonds,
                                                     canonical, maxBackTracks);
}
}  // namespace v2::MolOps
}  // namespace RDKit
