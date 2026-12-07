//
//  Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "GraphMol/RDMol.h"
#include <GraphMol/RDKitBase.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/Rings.h>
#include <RDGeneral/types.h>
#include <boost/dynamic_bitset.hpp>
#include <cstdint>
#include <functional>
#include <set>
#include <stdexcept>

namespace RDKit {
namespace MolOps {
bool isBondOrderQuery(const Bond *bond) {
  if (bond->hasQuery()) {
    auto q = dynamic_cast<const QueryBond *>(bond)->getQuery();
    // complex bond type queries are also bond order queries!
    if (q->getTypeLabel() == "BondOrder" ||
        QueryOps::hasComplexBondTypeQuery(*q)) {
      return true;
    }
  }
  return false;
}
bool isBondOrderQuery(const RDMol &mol, const uint32_t bondIndex) {
  if (const auto q = mol.getBondQuery(bondIndex)) {
    // complex bond type queries are also bond order queries!
    if (q->getTypeLabel() == "BondOrder" ||
        QueryOps::hasComplexBondTypeQuery(*q)) {
      return true;
    }
  }
  return false;
}
int countAtomElec(const Atom *at) {
  PRECONDITION(at, "bad atom");

  // default valence :
  auto dv = PeriodicTable::getTable()->getDefaultValence(at->getAtomicNum());
  if (dv <= 1) {
    // univalent elements can't be either aromatic or conjugated
    return -1;
  }

  // total atom degree:
  int degree = at->getDegree() + at->getTotalNumHs();

  const auto &mol = at->getOwningMol();
  for (const auto bond : mol.atomBonds(at)) {
    // don't count bonds that aren't actually contributing to the valence here:
    // if the bond is "real" (not undefined or zero), it always contributes to
    // valence/degree, and in case the bond is a query bond with no order, we
    // still need to check if the query is a bond query
    if (!static_cast<Bond *>(bond)->getValenceContrib(at) &&
        !isBondOrderQuery(bond)) {
      --degree;
    }
  }

  // if we are more than 3 coordinated we should not be aromatic
  if (degree > 3) {
    return -1;
  }

  // number of lone pair electrons = (outer shell elecs) - (default valence)
  auto nlp = PeriodicTable::getTable()->getNouterElecs(at->getAtomicNum()) - dv;

  // subtract the charge to get the true number of lone pair electrons:
  nlp = std::max(nlp - at->getFormalCharge(), 0);

  int nRadicals = at->getNumRadicalElectrons();

  // num electrons available for donation into the pi system:
  int res = (dv - degree) + nlp - nRadicals;

  if (res > 1) {
    // if we have an incident bond with order higher than 2,
    // (e.g. triple or higher), we only want to return 1 electron
    // we detect this using the total unsaturation, because we
    // know that there aren't multiple unsaturations (detected
    // above in isAtomCandForArom())
    int nUnsaturations =
        at->getValence(Atom::ValenceType::EXPLICIT) - at->getDegree();
    if (nUnsaturations > 1) {
      res = 1;
    }
  }

  return res;
}

int countAtomElec(const ConstRDMolAtom &at) {

  // default valence :
  auto dv = PeriodicTable::getTable()->getDefaultValence(at.data().getAtomicNum());
  if (dv <= 1) {
    // univalent elements can't be either aromatic or conjugated
    return -1;
  }
  const auto& mol = at.mol();
  // total atom degree:
  int degree = mol.getAtomTotalDegree(at.index());
  for (const auto& bond : mol.atomBonds(at.index())) {
    // don't count bonds that aren't actually contributing to the valence here:
    // if the bond is "real" (not undefined or zero), it always contributes to
    // valence/degree, and in case the bond is a query bond with no order, we
    // still need to check if the query is a bond query
    if (!bond.data().getTwiceValenceContrib(at.index()) &&
        !isBondOrderQuery(mol, bond.index())) {
      --degree;
    }
  }

  // if we are more than 3 coordinated we should not be aromatic
  if (degree > 3) {
    return -1;
  }

  // number of lone pair electrons = (outer shell elecs) - (default valence)
  auto nlp = PeriodicTable::getTable()->getNouterElecs(at.data().getAtomicNum()) - dv;

  // subtract the charge to get the true number of lone pair electrons:
  nlp = std::max(nlp - at.data().getFormalCharge(), 0);

  int nRadicals = at.data().getNumRadicalElectrons();

  // num electrons available for donation into the pi system:
  int res = (dv - degree) + nlp - nRadicals;
  if (res > 1) {
    // if we have an incident bond with order higher than 2,
    // (e.g. triple or higher), we only want to return 1 electron
    // we detect this using the total unsaturation, because we
    // know that there aren't multiple unsaturations (detected
    // above in isAtomCandForArom())
    int nUnsaturations = at.data().getValence(AtomData::ValenceType::EXPLICIT) -
        mol.getAtomDegree(at.index());
    if (nUnsaturations > 1) {
      res = 1;
    }
  }

  return res;
}
