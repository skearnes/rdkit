//
//
//  Copyright (C) 2020 Schrödinger, LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <GraphMol/MolAccess.h>
#include <GraphMol/ROMol.h>

#include "CIPLabeler.h"
#include "Shared/CIPLabeler.h"

namespace RDKit {
namespace CIPLabeler {

void assignCIPLabels(ROMol &mol, const boost::dynamic_bitset<> &atoms,
                     const boost::dynamic_bitset<> &bonds,
                     unsigned int maxRecursiveIterations) {
  Shared::CIPLabeling::assignCIPLabels(mol, atoms, bonds,
                                       maxRecursiveIterations);
}

void assignCIPLabels(ROMol &mol, unsigned int maxRecursiveIterations) {
  Shared::CIPLabeling::assignCIPLabels(mol, maxRecursiveIterations);
}

}  // namespace CIPLabeler

namespace CIPLabeler_detail {
bool decrementRemainingCallCountAndCheck() {
  return Shared::CIPLabeling::iterationBudget.consume();
}
}  // namespace CIPLabeler_detail
}  // namespace RDKit
