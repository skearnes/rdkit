//
//  Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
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
#include <GraphMol/Shared/Aromaticity.h>

namespace RDKit {
namespace Shared::Aromaticity {
namespace {
// The atom's count is fixed at the hydrogens, which leaves a count that was
// already fixed as it is.
template <>
struct AromaticHydrogens<v2::RDMol> {
  static void fixCount(v2::RDMol &mol, atomindex_t atomIdx,
                       unsigned int numHs) {
    mol.getAtom(atomIdx).setNumImplicitHs(numHs);
    mol.calcAtomExplicitValence(atomIdx, false);
  }
};
}  // namespace
}  // namespace Shared::Aromaticity

namespace v2::MolOps {
int countAtomElec(const RDMol &mol, unsigned int atomIdx) {
  return RDKit::Shared::Aromaticity::countDonatableElectrons(
      mol, atomindex_t(atomIdx));
}

void setMMFFAromaticity(RDMol &mol) {
  RDKit::Shared::Aromaticity::setMMFFAromaticity(mol);
}

int setAromaticity(RDMol &mol, AromaticityModel model, int (*func)(RDMol &)) {
  return RDKit::Shared::Aromaticity::setAromaticity(mol, model, func);
}
}  // namespace v2::MolOps
}  // namespace RDKit
