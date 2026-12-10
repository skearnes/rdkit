//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/WedgeBonds.h>

namespace RDKit::v2::detail {
std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
pickBondsToWedge(RDMol &mol, ConformerView conf) {
  return Shared::Wedging::pickBondsToWedge(mol, conf);
}

void wedgeBondsFromAtropisomers(
    RDMol &mol, ConformerView conf,
    std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds) {
  Shared::AtropisomerWedging::wedgeBondsFromAtropisomers(mol, conf, wedgeBonds);
}
}  // namespace RDKit::v2::detail
