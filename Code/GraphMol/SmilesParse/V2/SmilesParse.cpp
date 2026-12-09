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
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/RWMol.h>

#include <memory>
#include <string>

namespace RDKit::v2::SmilesParse {

std::unique_ptr<RDMol> RDMolFromSmiles(const std::string &smi,
                                       const SmilesParserParams &params) {
  const auto mol = MolFromSmiles(smi, params);
  if (!mol) {
    return nullptr;
  }
  return std::make_unique<RDMol>(toRDMol(*mol));
}

}  // namespace RDKit::v2::SmilesParse
