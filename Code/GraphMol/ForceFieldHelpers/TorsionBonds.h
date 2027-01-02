//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_TORSIONBONDS_H
#define RD_TORSIONBONDS_H

#include <GraphMol/RDMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/Invariant.h>

#include <memory>
#include <string>
#include <vector>

namespace RDKit::ForceFieldsHelper {

//! Every match of the SMARTS for the bonds of torsions.
/*!
  \c DefaultTorsionBondSmarts is the class for UFF's or MMFF's default SMARTS,
  which is parsed once.
*/
template <class DefaultTorsionBondSmarts>
std::vector<MatchVectType> findTorsionBonds(
    const ROMol &mol, const std::string &torsionBondSmarts) {
  std::vector<MatchVectType> matchVect;
  const ROMol *defaultQuery = DefaultTorsionBondSmarts::query();
  const ROMol *query = (torsionBondSmarts == DefaultTorsionBondSmarts::string())
                           ? defaultQuery
                           : SmartsToMol(torsionBondSmarts);
  TEST_ASSERT(query);
  SubstructMatch(mol, *query, matchVect);
  if (query != defaultQuery) {
    delete query;
  }
  return matchVect;
}

//! \overload
template <class DefaultTorsionBondSmarts>
std::vector<MatchVectType> findTorsionBonds(
    const RDMol &mol, const std::string &torsionBondSmarts) {
  static const std::unique_ptr<const RDMol> defaultQuery =
      v2::SmilesParse::RDMolFromSmarts(DefaultTorsionBondSmarts::string());
  if (torsionBondSmarts == DefaultTorsionBondSmarts::string()) {
    return SubstructMatch(mol, *defaultQuery);
  }
  const auto query = v2::SmilesParse::RDMolFromSmarts(torsionBondSmarts);
  TEST_ASSERT(query);
  return SubstructMatch(mol, *query);
}

}  // namespace RDKit::ForceFieldsHelper

#endif
