//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDMolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/PeriodicTable.h>

#include <algorithm>
#include <cstdint>

namespace RDKit {
namespace v2 {
namespace {
bool isBondOrderQuery(const RDMol &mol, const uint32_t bondIndex) {
  if (const auto q = mol.getBondQuery(bondIndex)) {
    // complex bond type queries are also bond order queries!
    if (q->getTypeLabel() == "BondOrder" ||
        QueryOps::hasComplexBondTypeQuery(q)) {
      return true;
    }
  }
  return false;
}
}  // namespace

namespace MolOps {
int countAtomElec(const RDMol &mol, unsigned int atomIdx) {
  const AtomData &at = mol.getAtom(atomIdx);

  // default valence :
  auto dv = PeriodicTable::getTable()->getDefaultValence(at.getAtomicNum());
  if (dv <= 1) {
    // univalent elements can't be either aromatic or conjugated
    return -1;
  }

  // total atom degree:
  int degree = mol.getAtomDegree(atomIdx);

  auto [bondBegin, bondEnd] = mol.getAtomBonds(atomIdx);
  for (auto bondIt = bondBegin; bondIt != bondEnd; ++bondIt) {
    // don't count bonds that aren't actually contributing to the valence here:
    // if the bond is "real" (not undefined or zero), it always contributes to
    // valence/degree, and in case the bond is a query bond with no order, we
    // still need to check if the query is a bond query
    if (!mol.getBond(*bondIt).getTwiceValenceContrib(atomIdx) &&
        !isBondOrderQuery(mol, *bondIt)) {
      --degree;
    }
  }

  // if we are more than 3 coordinated we should not be aromatic
  if (degree > 3) {
    return -1;
  }

  // number of lone pair electrons = (outer shell elecs) - (default valence)
  auto nlp = PeriodicTable::getTable()->getNouterElecs(at.getAtomicNum()) - dv;

  // subtract the charge to get the true number of lone pair electrons:
  nlp = std::max(nlp - at.getFormalCharge(), 0);

  int nRadicals = at.getNumRadicalElectrons();

  // num electrons available for donation into the pi system:
  int res = (dv - degree) + nlp - nRadicals;

  if (res > 1) {
    // if we have an incident bond with order higher than 2,
    // (e.g. triple or higher), we only want to return 1 electron
    // we detect this using the total unsaturation, because we
    // know that there aren't multiple unsaturations (detected
    // above in isAtomCandForArom())
    int nUnsaturations =
        int(details::explicitValenceWithFixedHs(mol, atomIdx)) -
        int(mol.getAtomDegree(atomIdx, AtomEnums::NeighborType::EXPLICIT));
    if (nUnsaturations > 1) {
      res = 1;
    }
  }

  return res;
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
