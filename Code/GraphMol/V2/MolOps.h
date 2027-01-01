//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file V2/MolOps.h

  \brief Molecule operations on RDMol.

  The overloads of v1's MolOps, Chirality, and Atropisomers functions that take
  an RDMol, by their v2 names. The headers that declare them document them.
*/
#include <RDGeneral/export.h>
#ifndef RD_RDMOLOPS_H
#define RD_RDMOLOPS_H

#include <GraphMol/Atropisomers.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>

namespace RDKit::v2 {
namespace MolOps {
using RDKit::MolOps::adjustHs;
using RDKit::MolOps::AromaticityModel;
using RDKit::MolOps::assignRadicals;
using RDKit::MolOps::assignStereochemistry;
using RDKit::MolOps::atomHasConjugatedBond;
using RDKit::MolOps::cleanUp;
using RDKit::MolOps::cleanupAtropisomers;
using RDKit::MolOps::cleanupChirality;
using RDKit::MolOps::cleanUpOrganometallics;
using RDKit::MolOps::countAtomElec;
using RDKit::MolOps::fastFindRings;
using RDKit::MolOps::findRingFamilies;
using RDKit::MolOps::findSSSR;
using RDKit::MolOps::get3DDistanceMat;
using RDKit::MolOps::getDistanceMat;
using RDKit::MolOps::getMolFrags;
using RDKit::MolOps::Kekulize;
using RDKit::MolOps::KekulizeIfPossible;
using RDKit::MolOps::removeAllHs;
using RDKit::MolOps::removeHs;
using RDKit::MolOps::RemoveHsParameters;
using RDKit::MolOps::SanitizeFlags;
using RDKit::MolOps::sanitizeMol;
using RDKit::MolOps::setAromaticity;
using RDKit::MolOps::setBondStereoFromDirections;
using RDKit::MolOps::setConjugation;
using RDKit::MolOps::setHybridization;
using RDKit::MolOps::setMMFFAromaticity;
using RDKit::MolOps::symmetrizeSSSR;
using RDKit::MolOps::SymmetrizeSSSRAlgorithm;

namespace details {
using RDKit::MolOps::details::KekulizeFragment;
}  // namespace details
}  // namespace MolOps

namespace Chirality {
using RDKit::Chirality::cleanupStereoGroups;
using RDKit::Chirality::findPotentialStereo;
}  // namespace Chirality

namespace Atropisomers {
using RDKit::Atropisomers::cleanupAtropisomerStereoGroups;
}  // namespace Atropisomers
}  // namespace RDKit::v2

#endif
