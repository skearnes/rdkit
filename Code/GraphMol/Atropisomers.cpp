//
//  Copyright (C) 2004-2021 Tad hurst/CDD  and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//
#include <list>
#include <RDGeneral/RDLog.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/FileParsers/MolFileStereochem.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/Shared/Atropisomers.h>
#include <GraphMol/Shared/WedgeBonds.h>
#include <Geometry/point.h>
#include <boost/dynamic_bitset.hpp>
#include <algorithm>
#include <RDGeneral/Ranking.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit {
namespace Atropisomers {

bool getAtropisomerAtomsAndBonds(const Bond *bond,
                                 AtropAtomAndBondVec atomsAndBondVects[2],
                                 const ROMol &mol) {
  PRECONDITION(bond, "no bond");
  return Shared::AtropisomerBonds::getAtropisomerAtomsAndBonds(
      mol, bond, atomsAndBondVects);
}

void cleanupAtropisomerStereoGroups(ROMol &mol) {
  Shared::AtropisomerCleanup::cleanupAtropisomerStereoGroups(mol);
}

void detectAtropisomerChirality(ROMol &mol, const Conformer *conf) {
  detectAtropisomerChirality(mol, conf, true);
}

void detectAtropisomerChirality(ROMol &mol, const Conformer *conf,
                                const bool replaceExistingTags) {
  PRECONDITION(conf == nullptr || &(conf->getOwningMol()) == &mol,
               "conformer does not belong to molecule");
  Shared::AtropisomerDetection::detectAtropisomerChirality(mol, conf,
                                                           replaceExistingTags);
}
void getAllAtomIdsForStereoGroup(
    const ROMol &mol, const StereoGroup &group,
    std::vector<unsigned int> &atomIds,
    const std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds) {
  Shared::AtropisomerWedging::getAllAtomIdsForStereoGroup(
      mol, group.getAtoms(), group.getBonds(), atomIds, wedgeBonds);
}

void wedgeBondsFromAtropisomers(
    const ROMol &mol, const Conformer *conf,
    std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds) {
  PRECONDITION(conf == nullptr || &(conf->getOwningMol()) == &mol,
               "conformer does not belong to molecule");
  // TODO(skearnes/rdkit#104): this sets bond directions, swaps bond atoms,
  // and finds rings on its const input.
  Shared::AtropisomerWedging::wedgeBondsFromAtropisomers(
      const_cast<ROMol &>(mol), conf, wedgeBonds);
}

bool doesMolHaveAtropisomers(const ROMol &mol) {
  for (auto bond : mol.bonds()) {
    auto bondStereo = bond->getStereo();

    if (bondStereo == Bond::BondStereo::STEREOATROPCW ||
        bondStereo == Bond::BondStereo::STEREOATROPCCW) {
      return true;
    }
  }
  return false;
}
}  // namespace Atropisomers
}  // namespace RDKit
