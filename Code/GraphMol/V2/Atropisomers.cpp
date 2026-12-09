//
//  Copyright (C) 2004-2021 Tad hurst/CDD  and other RDKit contributors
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
#include <GraphMol/Shared/Atropisomers.h>

namespace RDKit::v2::Atropisomers {
void cleanupAtropisomerStereoGroups(RDMol &mol) {
  RDKit::Shared::AtropisomerCleanup::cleanupAtropisomerStereoGroups(mol);
}
}  // namespace RDKit::v2::Atropisomers
