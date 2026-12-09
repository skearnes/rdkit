//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "ROMol.h"
#include "RWMol.h"
#include "Atom.h"
#include "Bond.h"
#include "MolAccess.h"
#include "MolOps.h"
#include <GraphMol/Shared/ConjugHybrid.h>

namespace RDKit {
// local utility namespace:
namespace {
// Kept for the Java Atom wrapper, which exposes this atom-level helper.
// MolOps::setConjugation() builds this cache once for the entire molecule.
[[maybe_unused]] void markConjAtomBonds(Atom *at) {
  PRECONDITION(at, "bad atom");
  auto &mol = at->getOwningMol();
  Shared::ConjugHybrid::markConjAtomBonds(
      mol, at, Shared::ConjugHybrid::conjAtomInfo(mol));
}
}  // namespace

namespace MolOps {
bool atomHasConjugatedBond(const Atom *at) {
  PRECONDITION(at, "bad atom");
  return Shared::ConjugHybrid::atomHasConjugatedBond(at->getOwningMol(), at);
}

void setConjugation(ROMol &mol) { Shared::ConjugHybrid::setConjugation(mol); }

void setHybridization(ROMol &mol) {
  Shared::ConjugHybrid::setHybridization(mol);
}
}  // end of namespace MolOps
}  // end of namespace RDKit
