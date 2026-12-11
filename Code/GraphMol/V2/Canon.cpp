//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/Canon.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/new_canon.h>
#include <GraphMol/Shared/Canon.h>

namespace RDKit::v2::Canon {
void canonicalizeEnhancedStereo(RDMol &mol,
                                const std::vector<unsigned int> *atomRanks) {
  if (mol.getStereoGroups() == nullptr ||
      !mol.getStereoGroups()->getNumGroups()) {
    return;
  }

  std::vector<unsigned int> localRanks;
  if (!atomRanks) {
    rankMolAtoms(mol, localRanks);
    atomRanks = &localRanks;
  }
  Shared::CanonTraversal::canonicalizeEnhancedStereo(mol, *atomRanks);
}

void canonicalizeFragment(RDMol &mol, int atomIdx,
                          std::vector<RDKit::Canon::AtomColors> &colors,
                          const std::vector<unsigned int> &ranks,
                          std::vector<detail::MolStackElem> &molStack,
                          const boost::dynamic_bitset<> *atomsInPlay,
                          const boost::dynamic_bitset<> *bondsInPlay,
                          const std::vector<std::string> *bondSymbols,
                          bool doIsomericSmiles, bool doRandom,
                          bool doChiralInversions) {
  Shared::CanonTraversal::canonicalizeFragment(
      mol, atomIdx, colors, ranks, molStack, atomsInPlay, bondsInPlay,
      bondSymbols, doIsomericSmiles, doRandom, doChiralInversions);
}
}  // namespace RDKit::v2::Canon
