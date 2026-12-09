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
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/Atom.h>

namespace RDKit::v2 {
unsigned int numPiElectrons(const RDMol &mol, atomindex_t atomIndex) {
  return RDKit::Shared::Atoms::numPiElectrons(mol, atomIndex);
}
}  // namespace RDKit::v2
