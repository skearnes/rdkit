//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file SmilesParse/V2/SmilesWrite.h
//! Writing SMILES from v2's molecule, with v1's SMILES writer.
#include <RDGeneral/export.h>
#ifndef RD_SMILESPARSE_V2_SMILESWRITE_H
#define RD_SMILESPARSE_V2_SMILESWRITE_H

#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/V2/RDMol.h>

#include <cstdint>
#include <string>
#include <vector>

namespace RDKit::v2 {

//! The order in which a SMILES writer wrote a molecule's atoms and bonds,
//! by index: what v1's writers store as _smilesAtomOutputOrder and
//! _smilesBondOutputOrder.
struct SmilesOutputOrder {
  std::vector<unsigned int> atoms;
  std::vector<unsigned int> bonds;
};

namespace detail {
//! SmilesWriteParams with the fields that v1's free arguments set.
inline SmilesWriteParams smilesWriteParams(bool doIsomericSmiles, bool doKekule,
                                           int rootedAtAtom, bool canonical,
                                           bool allBondsExplicit,
                                           bool allHsExplicit, bool doRandom,
                                           bool ignoreAtomMapNumbers) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmiles;
  params.doKekule = doKekule;
  params.rootedAtAtom = rootedAtAtom;
  params.canonical = canonical;
  params.allBondsExplicit = allBondsExplicit;
  params.allHsExplicit = allHsExplicit;
  params.doRandom = doRandom;
  params.ignoreAtomMapNumbers = ignoreAtomMapNumbers;
  return params;
}
}  // namespace detail

//! Returns the molecule's SMILES, as v1's MolToSmiles.
/*!
  The writer works on a copy, so the molecule is unchanged, and several
  threads may write one molecule at once. With \c params.doRandom, the writer
  draws from the random number generator that all of RDKit shares
  (getRandomGenerator), so only one thread at a time may write that way.

  \param order if not null, receives the output order.

  \throws ValueErrorException if the molecule has query atoms or bonds.
*/
RDKIT_SMILESPARSEV2_EXPORT std::string MolToSmiles(
    const RDMol &mol, const SmilesWriteParams &params,
    SmilesOutputOrder *order = nullptr);

//! \overload
//! Takes v1's free arguments, the SmilesWriteParams fields they set.
inline std::string MolToSmiles(const RDMol &mol, bool doIsomericSmiles = true,
                               bool doKekule = false, int rootedAtAtom = -1,
                               bool canonical = true,
                               bool allBondsExplicit = false,
                               bool allHsExplicit = false,
                               bool doRandom = false,
                               bool ignoreAtomMapNumbers = false) {
  return MolToSmiles(
      mol, detail::smilesWriteParams(doIsomericSmiles, doKekule, rootedAtAtom,
                                     canonical, allBondsExplicit, allHsExplicit,
                                     doRandom, ignoreAtomMapNumbers));
}

//! Returns the SMILES of part of the molecule, as v1's MolFragmentToSmiles.
/*!
  \param atomsToUse the atoms to write.
  \param bondsToUse if not null, the bonds to write; otherwise the bonds
  between the atoms in \c atomsToUse.
  \param atomSymbols if not null, the symbol to write for each atom of the
  molecule.
  \param bondSymbols if not null, the symbol to write for each bond of the
  molecule.
  \param order if not null, receives the output order.

  \throws ValueErrorException if the molecule has query atoms or bonds.
  \throws Invar::Invariant if an atom or bond index is out of range.
*/
RDKIT_SMILESPARSEV2_EXPORT std::string MolFragmentToSmiles(
    const RDMol &mol, const SmilesWriteParams &params,
    const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    const std::vector<std::string> *atomSymbols = nullptr,
    const std::vector<std::string> *bondSymbols = nullptr,
    SmilesOutputOrder *order = nullptr);

//! \overload
//! Takes v1's free arguments, the SmilesWriteParams fields they set.
inline std::string MolFragmentToSmiles(
    const RDMol &mol, const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    const std::vector<std::string> *atomSymbols = nullptr,
    const std::vector<std::string> *bondSymbols = nullptr,
    bool doIsomericSmiles = true, bool doKekule = false, int rootedAtAtom = -1,
    bool canonical = true, bool allBondsExplicit = false,
    bool allHsExplicit = false) {
  return MolFragmentToSmiles(
      mol,
      detail::smilesWriteParams(doIsomericSmiles, doKekule, rootedAtAtom,
                                canonical, allBondsExplicit, allHsExplicit,
                                false, false),
      atomsToUse, bondsToUse, atomSymbols, bondSymbols);
}

//! Returns canonical CXSMILES for the molecule, as v1's MolToCXSmiles.
/*!
  Writes SMILES followed by the CXSMILES extensions that \c flags selects,
  from a copy, so the molecule is unchanged, and several threads may write one
  molecule at once. With \c params.doRandom, only one thread at a time may
  write, as for MolToSmiles.
  \param restoreBondDirs RestoreBondDirOptionTrue restores the bond directions
  that the molecule's mol block wedging records; RestoreBondDirOptionClear
  clears every bond direction but a wavy bond's.
  \throws ValueErrorException if the molecule has query atoms or bonds.
*/
RDKIT_SMILESPARSEV2_EXPORT std::string MolToCXSmiles(
    const RDMol &mol, const SmilesWriteParams &params,
    std::uint32_t flags = SmilesWrite::CXSmilesFields::CX_ALL,
    RestoreBondDirOption restoreBondDirs =
        RestoreBondDirOption::RestoreBondDirOptionClear);

//! \overload
//! Takes v1's free arguments, the SmilesWriteParams fields they set, and
//! writes every CXSMILES extension.
inline std::string MolToCXSmiles(const RDMol &mol, bool doIsomericSmiles = true,
                                 bool doKekule = false, int rootedAtAtom = -1,
                                 bool canonical = true,
                                 bool allBondsExplicit = false,
                                 bool allHsExplicit = false,
                                 bool doRandom = false) {
  return MolToCXSmiles(
      mol, detail::smilesWriteParams(doIsomericSmiles, doKekule, rootedAtAtom,
                                     canonical, allBondsExplicit, allHsExplicit,
                                     doRandom, false));
}

//! Returns CXSMILES for part of the molecule, as v1's MolFragmentToCXSmiles.
/*!
  Writes MolFragmentToSmiles' SMILES followed by every CXSMILES extension. The
  molecule is unchanged.
  \param order if not null, receives the output order.
  \throws ValueErrorException if the molecule has query atoms or bonds.
  \throws Invar::Invariant if an atom or bond index is out of range.
*/
RDKIT_SMILESPARSEV2_EXPORT std::string MolFragmentToCXSmiles(
    const RDMol &mol, const SmilesWriteParams &params,
    const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    const std::vector<std::string> *atomSymbols = nullptr,
    const std::vector<std::string> *bondSymbols = nullptr,
    SmilesOutputOrder *order = nullptr);

//! \overload
//! Takes v1's free arguments, the SmilesWriteParams fields they set.
inline std::string MolFragmentToCXSmiles(
    const RDMol &mol, const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    const std::vector<std::string> *atomSymbols = nullptr,
    const std::vector<std::string> *bondSymbols = nullptr,
    bool doIsomericSmiles = true, bool doKekule = false, int rootedAtAtom = -1,
    bool canonical = true, bool allBondsExplicit = false,
    bool allHsExplicit = false) {
  return MolFragmentToCXSmiles(
      mol,
      detail::smilesWriteParams(doIsomericSmiles, doKekule, rootedAtAtom,
                                canonical, allBondsExplicit, allHsExplicit,
                                false, false),
      atomsToUse, bondsToUse, atomSymbols, bondSymbols);
}

//! Returns \c numSmiles random SMILES of the molecule, which may repeat, as
//! v1's MolToRandomSmilesVect.
/*!
  It draws from the random number generator that all of RDKit shares
  (getRandomGenerator), so only one thread at a time may call it.

  \param randomSeed if positive, reseeds that generator.

  \throws ValueErrorException if the molecule has query atoms or bonds.
*/
RDKIT_SMILESPARSEV2_EXPORT std::vector<std::string> MolToRandomSmilesVect(
    const RDMol &mol, unsigned int numSmiles, unsigned int randomSeed = 0,
    bool doIsomericSmiles = true, bool doKekule = false,
    bool allBondsExplicit = false, bool allHsExplicit = false);

}  // namespace RDKit::v2
#endif
