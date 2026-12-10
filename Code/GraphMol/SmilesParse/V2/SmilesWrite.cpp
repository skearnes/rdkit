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

#include <GraphMol/SmilesParse/Shared/SmilesWrite.h>
#include <GraphMol/V2/MolAccess.h>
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
