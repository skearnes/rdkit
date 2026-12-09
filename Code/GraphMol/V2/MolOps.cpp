//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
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
#include <GraphMol/Shared/Sanitize.h>
#include <GraphMol/new_canon.h>

#include <vector>

namespace RDKit {
namespace v2::MolOps::details {
unsigned int explicitValenceWithFixedHs(const RDMol &mol,
                                        unsigned int atomIdx) {
  const AtomData &atom = mol.getAtom(atomIdx);
  return mol.getAtomValence(atomIdx, AtomEnums::NeighborType::EXPLICIT) +
         (atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0);
}
}  // namespace v2::MolOps::details

namespace Shared::Sanitize {
namespace {
// Canonical ranking is not ported to RDMol, so an RDMol's atoms are ranked on
// a v1 copy of it.
template <>
void rankAtoms(const v2::RDMol &mol, std::vector<unsigned int> &ranks) {
  Canon::rankMolAtoms(toRWMol(mol), ranks);
}

template <>
struct LostHydrogens<v2::RDMol> {
  static unsigned int implicitHs(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getNumImplicitHs();
  }
  static void keepLostHs(v2::RDMol &mol, atomindex_t atomIdx,
                         unsigned int origHs, unsigned int) {
    mol.getAtom(atomIdx).setNumImplicitHs(origHs);
  }
};
}  // namespace
}  // namespace Shared::Sanitize

namespace v2::MolOps {
void cleanUp(RDMol &mol) { RDKit::Shared::Sanitize::cleanUp(mol); }

void cleanUpOrganometallics(RDMol &mol) {
  RDKit::Shared::Sanitize::cleanUpOrganometallics(mol);
}

void adjustHs(RDMol &mol) {
  RDKit::Shared::Sanitize::adjustHs(mol, nullptr);
}

void assignRadicals(RDMol &mol) {
  RDKit::Shared::Sanitize::assignRadicals(mol);
}

void cleanupAtropisomers(RDMol &mol) {
  std::vector<AtomEnums::HybridizationType> hybs;
  RDKit::Shared::Sanitize::hybridizationsOf(mol, hybs);
  RDKit::Shared::Sanitize::cleanupAtropisomersWithHybridizations(mol,
                                                                   hybs);
}

void sanitizeMol(RDMol &mol) {
  unsigned int failedOp = 0;
  sanitizeMol(mol, failedOp, SanitizeFlags::SANITIZE_ALL);
}

void sanitizeMol(RDMol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  RDKit::Shared::Sanitize::sanitizeMol(mol, operationThatFailed,
                                       sanitizeOps);
}
}  // namespace v2::MolOps
}  // namespace RDKit
