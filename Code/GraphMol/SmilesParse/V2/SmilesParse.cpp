//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "SmilesParse.h"

#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/RWMol.h>

#include <memory>
#include <string>

namespace RDKit::v2::SmilesParse {

std::unique_ptr<RDMol> RDMolFromSmiles(const std::string &smi,
                                       const SmilesParserParams &params) {
  const auto mol = detail::MolFromSmilesWithoutStereoPerception(smi, params);
  if (!mol) {
    return nullptr;
  }
  return std::make_unique<RDMol>(detail::rdmolFromParsedSmiles(*mol, params));
}

std::unique_ptr<RDMol> RDMolFromSmarts(const std::string &sma,
                                       const SmartsParserParams &params) {
  const auto mol = MolFromSmarts(sma, params);
  return mol ? std::make_unique<RDMol>(toRDMol(*mol)) : nullptr;
}

namespace detail {
RDMol rdmolFromParsedSmiles(const RWMol &mol,
                            const SmilesParserParams &params) {
  RDMol result = toRDMol(mol);
  // MolFromSmiles perceives stereo after sanitizing or removing hydrogens.
  if (params.sanitize || params.removeHs) {
    MolOps::assignStereochemistry(result, true, true, true);
  }
  return result;
}
}  // namespace detail

}  // namespace RDKit::v2::SmilesParse
