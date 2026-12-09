//
//  Copyright (C) 2004-2024 Greg Landrum and other RDKit contributors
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
#include <GraphMol/Shared/Chirality.h>

namespace RDKit::v2 {
namespace Chirality {
void cleanupStereoGroups(RDMol &mol) {
  RDKit::Shared::ChiralityCleanup::cleanupStereoGroups(mol);
}
}  // namespace Chirality

namespace MolOps {
void cleanupChirality(RDMol &mol) {
  RDKit::Shared::ChiralityCleanup::cleanupChirality(mol);
}
}  // namespace MolOps
}  // namespace RDKit::v2
