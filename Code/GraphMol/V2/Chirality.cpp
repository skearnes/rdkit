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
#include <GraphMol/V2/Rings.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/Chirality.h>
#include <RDGeneral/Exceptions.h>

#include <vector>

namespace RDKit {
namespace {
using StereoInfo = RDKit::Chirality::StereoInfo;

void symmetrizeRingsIfNeeded(v2::RDMol &mol) {
  if (!mol.getRingInfo().isSymmSssr()) {
    MolOps::symmetrizeSSSR(mol);
  }
}

void updatePropertyCacheIfNeeded(v2::RDMol &mol) {
  if (mol.needsUpdatePropertyCache()) {
    mol.updatePropertyCache(false);
  }
}
}  // namespace

namespace Chirality {
void cleanupStereoGroups(v2::RDMol &mol) {
  RDKit::Shared::ChiralityCleanup::cleanupStereoGroups(mol);
}

std::vector<StereoInfo> findPotentialStereo(const v2::RDMol &mol, bool cleanIt,
                                            bool flagPossible) {
  if (cleanIt) {
    throw ValueErrorException(
        "findPotentialStereo with cleanIt changes the molecule: pass a "
        "non-const one");
  }
  if (mol.needsUpdatePropertyCache()) {
    throw ValueErrorException(
        "findPotentialStereo on a const molecule needs its property cache: "
        "call updatePropertyCache first");
  }
  if (mol.getRingInfo().isSymmSssr()) {
    return RDKit::Shared::FindStereo::findPotentialStereo(
        mol, mol.getRingInfo(), cleanIt, flagPossible);
  }
  RingInfo rings;
  v2::MolOps::symmetrizeSSSR(mol, rings);
  return RDKit::Shared::FindStereo::findPotentialStereo(mol, rings, cleanIt,
                                                        flagPossible);
}

std::vector<StereoInfo> findPotentialStereo(v2::RDMol &mol, bool cleanIt,
                                            bool flagPossible) {
  symmetrizeRingsIfNeeded(mol);
  updatePropertyCacheIfNeeded(mol);
  return RDKit::Shared::FindStereo::findPotentialStereo(mol, mol.getRingInfo(),
                                                        cleanIt, flagPossible);
}
}  // namespace Chirality

namespace MolOps {
void cleanupChirality(v2::RDMol &mol) {
  RDKit::Shared::ChiralityCleanup::cleanupChirality(mol);
}

void setBondStereoFromDirections(v2::RDMol &mol) {
  RDKit::Shared::StereoPerception::setBondStereoFromDirections(mol);
}

void assignStereochemistry(v2::RDMol &mol, bool cleanIt, bool force,
                           bool flagPossibleStereoCenters) {
  if (!force && mol.getIsStereochemDone()) {
    return;
  }
  updatePropertyCacheIfNeeded(mol);
  symmetrizeRingsIfNeeded(mol);
  RDKit::Shared::StereoPerception::stereoPerception(
      mol, mol.getRingInfo(), v2::detail::firstConformer(mol), cleanIt,
      flagPossibleStereoCenters);
  mol.setIsStereochemDone(true);
}
}  // namespace MolOps
}  // namespace RDKit
