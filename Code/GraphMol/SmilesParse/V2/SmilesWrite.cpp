//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/SmilesParse/V2/SmilesWrite.h>

#include <GraphMol/SmilesParse/Shared/CXSmilesWrite.h>
#include <GraphMol/SmilesParse/Shared/SmilesWrite.h>
#include <GraphMol/Shared/WedgeBonds.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/utils.h>

namespace RDKit::v2 {
namespace {
void checkNoQueries(const RDMol &mol) {
  for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    if (mol.hasAtomQuery(atomIdx)) {
      throw ValueErrorException(
          "v2's SMILES writer does not support query atoms");
    }
  }
  for (std::uint32_t bondIdx = 0; bondIdx < mol.getNumBonds(); ++bondIdx) {
    if (mol.hasBondQuery(bondIdx)) {
      throw ValueErrorException(
          "v2's SMILES writer does not support query bonds");
    }
  }
}

//! Clears the direction and mol block configuration of each bond that can
//! have a direction, but gives a wavy bond the direction UNKNOWN and keeps its
//! configuration, which the CXSMILES writer reads.
void clearBondDirs(RDMol &mol) {
  using A = MolAccessor<RDMol>;
  for (std::uint32_t bondIdx = 0; bondIdx < mol.getNumBonds(); ++bondIdx) {
    if (!Shared::Wedging::canHaveDirection(mol, bondIdx)) {
      continue;
    }
    unsigned int cfg = 0;
    if (A::bondPropIfPresent(mol, bondIdx, common_properties::_MolFileBondCfg,
                             cfg) &&
        cfg == 2) {
      A::setBondDir(mol, bondIdx, Bond::BondDir::UNKNOWN);
    } else {
      if (A::bondDir(mol, bondIdx) != Bond::BondDir::NONE) {
        A::setBondDir(mol, bondIdx, Bond::BondDir::NONE);
      }
      A::clearBondProp(mol, bondIdx, common_properties::_MolFileBondCfg);
    }
  }
}

//! Appends the CXSMILES extensions, after a space, if there are any.
void appendCXExtensions(RDMol &mol, const SmilesOutputOrder &order,
                        std::uint32_t flags, std::string &smiles) {
  const auto cxext = Shared::CXSmilesWriting::getCXExtensions(
      mol, order.atoms, order.bonds, detail::firstConformer(mol), flags);
  if (!cxext.empty()) {
    smiles += " " + cxext;
  }
}
}  // namespace

std::string MolToSmiles(const RDMol &mol, const SmilesWriteParams &params,
                        SmilesOutputOrder *order) {
  checkNoQueries(mol);
  SmilesOutputOrder localOrder;
  auto &res = order ? *order : localOrder;
  const bool doingCXSmiles = false;
  const bool includeStereoGroups = false;
  return Shared::SmilesWriting::molToSmiles(
      mol, params, doingCXSmiles, includeStereoGroups, res.atoms, res.bonds);
}

std::string MolFragmentToSmiles(const RDMol &mol,
                                const SmilesWriteParams &params,
                                const std::vector<int> &atomsToUse,
                                const std::vector<int> *bondsToUse,
                                const std::vector<std::string> *atomSymbols,
                                const std::vector<std::string> *bondSymbols,
                                SmilesOutputOrder *order) {
  checkNoQueries(mol);
  for (const auto atomIdx : atomsToUse) {
    PRECONDITION(
        atomIdx >= 0 && static_cast<unsigned int>(atomIdx) < mol.getNumAtoms(),
        "atom index out of range");
  }
  if (bondsToUse) {
    for (const auto bondIdx : *bondsToUse) {
      PRECONDITION(bondIdx >= 0 &&
                       static_cast<unsigned int>(bondIdx) < mol.getNumBonds(),
                   "bond index out of range");
    }
  }
  SmilesOutputOrder localOrder;
  auto &res = order ? *order : localOrder;
  return Shared::SmilesWriting::molFragmentToSmiles(
      mol, params, atomsToUse, bondsToUse, atomSymbols, bondSymbols, res.atoms,
      res.bonds);
}

std::string MolToCXSmiles(const RDMol &mol, const SmilesWriteParams &params,
                          std::uint32_t flags,
                          RestoreBondDirOption restoreBondDirs) {
  checkNoQueries(mol);
  RDMol tmol(mol);
  SmilesWriteParams writeParams = params;
  // kekulize before picking wedges, which would otherwise see the aromatic
  // molecule and could wedge a bond that the SMILES writes as double
  if (writeParams.doKekule) {
    MolOps::Kekulize(tmol);
    writeParams.doKekule = false;
  }
  const bool doingCXSmiles = true;
  const bool includeStereoGroups =
      flags & SmilesWrite::CXSmilesFields::CX_ENHANCEDSTEREO;
  SmilesOutputOrder order;
  auto res = Shared::SmilesWriting::molToSmiles(
      tmol, writeParams, doingCXSmiles, includeStereoGroups, order.atoms,
      order.bonds);
  if (res.empty()) {
    return res;
  }

  if (restoreBondDirs == RestoreBondDirOptionTrue) {
    const bool allBondTypes = true;
    const bool verify = false;
    Shared::Wedging::reapplyMolBlockWedging(tmol, allBondTypes, verify);
  } else if (restoreBondDirs == RestoreBondDirOptionClear) {
    clearBondDirs(tmol);
  }

  if (!writeParams.doIsomericSmiles) {
    flags &= ~(SmilesWrite::CXSmilesFields::CX_ENHANCEDSTEREO |
               SmilesWrite::CXSmilesFields::CX_BOND_CFG);
  }

  if (writeParams.cleanStereo) {
    if (tmol.needsUpdatePropertyCache()) {
      tmol.updatePropertyCache(false);
    }
    const bool cleanIt = true;
    MolOps::assignStereochemistry(tmol, cleanIt);
    Chirality::cleanupStereoGroups(tmol);
  }

  appendCXExtensions(tmol, order, flags, res);
  return res;
}

std::string MolFragmentToCXSmiles(const RDMol &mol,
                                  const SmilesWriteParams &params,
                                  const std::vector<int> &atomsToUse,
                                  const std::vector<int> *bondsToUse,
                                  const std::vector<std::string> *atomSymbols,
                                  const std::vector<std::string> *bondSymbols,
                                  SmilesOutputOrder *order) {
  SmilesOutputOrder localOrder;
  auto &outputOrder = order ? *order : localOrder;
  auto res = MolFragmentToSmiles(mol, params, atomsToUse, bondsToUse,
                                 atomSymbols, bondSymbols, &outputOrder);
  // picking the wedges edits the molecule, so the extensions come from a copy
  RDMol tmol(mol);
  appendCXExtensions(tmol, outputOrder, SmilesWrite::CXSmilesFields::CX_ALL,
                     res);
  return res;
}

std::vector<std::string> MolToRandomSmilesVect(
    const RDMol &mol, unsigned int numSmiles, unsigned int randomSeed,
    bool doIsomericSmiles, bool doKekule, bool allBondsExplicit,
    bool allHsExplicit) {
  checkNoQueries(mol);
  if (randomSeed > 0) {
    getRandomGenerator(rdcast<int>(randomSeed));
  }
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmiles;
  params.doKekule = doKekule;
  params.canonical = false;
  params.allBondsExplicit = allBondsExplicit;
  params.allHsExplicit = allHsExplicit;
  params.doRandom = true;
  std::vector<std::string> res;
  res.reserve(numSmiles);
  for (unsigned int i = 0; i < numSmiles; ++i) {
    res.push_back(MolToSmiles(mol, params));
  }
  return res;
}

}  // namespace RDKit::v2
