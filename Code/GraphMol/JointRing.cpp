//
//  Copyright (C) 2026 ETH Zurich
//  Created by: Katharina Buchthal
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "JointRing.h"
#include "MolAccess.h"
#include "ROMol.h"
#include "Shared/JointRing.h"

namespace RDKit {
std::vector<JointRingConstraint> collectJRConstraints(const ROMol &mol) {
  return Shared::JointRings::collectJRConstraints(mol);
}
}  // namespace RDKit
