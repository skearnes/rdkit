//
//  Copyright (C) 2004-2025 Tad Hurst/CDD and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>

#ifndef RD_ATROPISOMERS_H
#define RD_ATROPISOMERS_H

#include <GraphMol/RDKitBase.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Shared/MolHandles.h>
#include <string>
#include <stdexcept>

namespace RDKit {
namespace v2 {
class RDMol;
namespace detail {
class ConformerView;
}
}  // namespace v2
namespace Atropisomers {
using AtropAtomAndBondVec = std::pair<Atom *, std::vector<Bond *>>;
//! AtropAtomAndBondVec for either molecule type
template <class Mol>
using AtropAtomAndBondHandles =
    std::pair<Shared::AtomHandle<Mol>, std::vector<Shared::BondHandle<Mol>>>;
RDKIT_GRAPHMOL_EXPORT void detectAtropisomerChirality(ROMol &mol,
                                                      const Conformer *conf);
//! \overload
RDKIT_GRAPHMOL_EXPORT void detectAtropisomerChirality(
    v2::RDMol &mol, v2::detail::ConformerView conf,
    bool replaceExistingTags = true);
RDKIT_GRAPHMOL_EXPORT void detectAtropisomerChirality(ROMol &mol,
                                                      const Conformer *conf,
                                                      bool replaceExistingTags);
RDKIT_GRAPHMOL_EXPORT void wedgeBondsFromAtropisomers(
    const ROMol &mol, const Conformer *conf,
    std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds);
//! \overload
RDKIT_GRAPHMOL_EXPORT void wedgeBondsFromAtropisomers(
    v2::RDMol &mol, v2::detail::ConformerView conf,
    std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds);

RDKIT_GRAPHMOL_EXPORT bool doesMolHaveAtropisomers(const ROMol &mol);

RDKIT_GRAPHMOL_EXPORT bool getAtropisomerAtomsAndBonds(
    const Bond *bond, AtropAtomAndBondVec atomAndBonds[2], const ROMol &mol);
//! \overload
template <class Mol>
bool getAtropisomerAtomsAndBonds(Shared::BondHandle<Mol> bond,
                                 AtropAtomAndBondHandles<Mol> atomAndBonds[2],
                                 Shared::MolHandle<Mol> mol);

RDKIT_GRAPHMOL_EXPORT void getAllAtomIdsForStereoGroup(
    const ROMol &mol, const StereoGroup &group,
    std::vector<unsigned int> &atomIds,
    const std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds);
//! \overload
template <class Mol>
void getAllAtomIdsForStereoGroup(
    Shared::MolHandle<Mol> mol, Shared::StereoGroupHandle<Mol> group,
    std::vector<unsigned int> &atomIds,
    const std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds);

RDKIT_GRAPHMOL_EXPORT void cleanupAtropisomerStereoGroups(ROMol &mol);
//! \overload
RDKIT_GRAPHMOL_EXPORT void cleanupAtropisomerStereoGroups(v2::RDMol &mol);
}  // namespace Atropisomers
}  // namespace RDKit
#endif
