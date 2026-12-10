//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/JointRing.h>

namespace RDKit::v2::detail {
std::vector<JointRingConstraint> collectJRConstraints(const RDMol &mol) {
  return Shared::JointRings::collectJRConstraints(mol);
}
}  // namespace RDKit::v2::detail
