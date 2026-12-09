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
#include <GraphMol/Shared/ConjugHybrid.h>

namespace RDKit::v2::MolOps {
bool atomHasConjugatedBond(const RDMol &mol, unsigned int atomIdx) {
  return RDKit::Shared::ConjugHybrid::atomHasConjugatedBond(
      mol, atomindex_t(atomIdx));
}

void setConjugation(RDMol &mol) {
  RDKit::Shared::ConjugHybrid::setConjugation(mol);
}

void setHybridization(RDMol &mol) {
  RDKit::Shared::ConjugHybrid::setHybridization(mol);
}
}  // namespace RDKit::v2::MolOps
