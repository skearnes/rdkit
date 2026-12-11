//
//  Copyright (C) 2020 Greg Landrum and T5 Informatics GmbH
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/Shared/FindStereo.h>
#include <RDGeneral/Invariant.h>

#include "Chirality.h"

namespace RDKit {
namespace Chirality {

namespace detail {

bool isAtomPotentialNontetrahedralCenter(const Atom *atom) {
  PRECONDITION(atom, "atom is null");
  return Shared::FindStereo::isAtomPotentialNontetrahedralCenter(
      atom->getOwningMol(), atom);
}

bool isAtomPotentialTetrahedralChalcogenCenter(const Atom *atom) {
  PRECONDITION(atom, "atom is null");
  return Shared::FindStereo::isAtomPotentialTetrahedralChalcogenCenter(
      atom->getOwningMol(), atom);
}

bool isAtomPotentialTetrahedralCenter(const Atom *atom) {
  PRECONDITION(atom, "atom is null");
  const auto &mol = atom->getOwningMol();
  return Shared::FindStereo::isAtomPotentialTetrahedralCenter(
      mol, *mol.getRingInfo(), atom);
}

bool isAtomPotentialStereoAtom(const Atom *atom) {
  PRECONDITION(atom, "atom is null");
  const auto &mol = atom->getOwningMol();
  return Shared::FindStereo::isAtomPotentialStereoAtom(
      mol, *mol.getRingInfo(), atom, getAllowNontetrahedralChirality());
}

StereoInfo getStereoInfo(const Bond *bond) {
  PRECONDITION(bond, "bond is null");
  return Shared::FindStereo::getBondStereoInfo(bond->getOwningMol(), bond);
}

StereoInfo getStereoInfo(const Atom *atom) {
  PRECONDITION(atom, "atom is null");
  return Shared::FindStereo::getAtomStereoInfo(atom->getOwningMol(), atom);
}

bool isBondPotentialStereoBond(const Bond *bond) {
  PRECONDITION(bond, "bond is null");
  const auto &mol = bond->getOwningMol();
  return Shared::FindStereo::isBondPotentialStereoBond(mol, *mol.getRingInfo(),
                                                       bond);
}
}  // namespace detail

std::vector<StereoInfo> findPotentialStereo(ROMol &mol, bool cleanIt,
                                            bool findPossible) {
  if (!mol.getRingInfo()->isSymmSssr()) {
    MolOps::symmetrizeSSSR(mol);
  }

  if (mol.needsUpdatePropertyCache()) {
    mol.updatePropertyCache(false);
  }
  std::vector<StereoInfo> res = Shared::FindStereo::findPotentialStereo(
      mol, *mol.getRingInfo(), cleanIt, findPossible);
  mol.setProp("_potentialStereo", res, true);
  return res;
}

// const_casts are always ugly, but we know that findPotentialStereo()
// doesn't modify the molecule if cleanIt is false:
std::vector<StereoInfo> findPotentialStereo(const ROMol &mol) {
  bool cleanIt = false;
  return findPotentialStereo(const_cast<ROMol &>(mol), cleanIt);
}

}  // namespace Chirality
}  // namespace RDKit
