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
//! The overloads of SmilesWrite.h's functions that take v2's molecule, by
//! their v2 names, and overloads that take v1's free arguments.
#include <RDGeneral/export.h>
#ifndef RD_SMILESPARSE_V2_SMILESWRITE_H
#define RD_SMILESPARSE_V2_SMILESWRITE_H

#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/V2/RDMol.h>

#include <cstdint>
#include <string>
#include <vector>

namespace RDKit::v2 {

using RDKit::MolFragmentToCXSmiles;
using RDKit::MolFragmentToSmiles;
using RDKit::MolToCXSmiles;
using RDKit::MolToRandomSmilesVect;
using RDKit::MolToSmiles;
using RDKit::SmilesOutputOrder;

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

}  // namespace RDKit::v2
#endif
