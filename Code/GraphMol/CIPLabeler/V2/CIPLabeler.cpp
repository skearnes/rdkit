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
#include <GraphMol/CIPLabeler/Shared/CIPLabeler.h>

#include "CIPLabeler.h"

namespace RDKit::v2::CIPLabeler {

void assignCIPLabels(RDMol &mol, const boost::dynamic_bitset<> &atoms,
                     const boost::dynamic_bitset<> &bonds,
                     unsigned int maxRecursiveIterations) {
  RDKit::Shared::CIPLabeling::assignCIPLabels(mol, atoms, bonds,
                                              maxRecursiveIterations);
}

void assignCIPLabels(RDMol &mol, unsigned int maxRecursiveIterations) {
  RDKit::Shared::CIPLabeling::assignCIPLabels(mol, maxRecursiveIterations);
}

}  // namespace RDKit::v2::CIPLabeler
