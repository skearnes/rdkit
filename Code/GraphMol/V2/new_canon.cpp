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
#include <GraphMol/V2/Rings.h>
#include <GraphMol/V2/new_canon.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/NewCanon.h>

#include <string>
#include <vector>

namespace RDKit::Canon {
namespace {
//! Calls \c rank with \c mol's rings, or with rings found for the call when
//! the molecule has none that fastFindRings or a fuller search found.
template <class Rank>
void withRings(const v2::RDMol &mol, Rank rank) {
  const RingInfo &molRings = mol.getRingInfo();
  if (molRings.isFindFastOrBetter()) {
    rank(molRings);
    return;
  }
  RingInfo rings;
  v2::MolOps::fastFindRings(mol, rings);
  rank(rings);
}
}  // namespace

void rankMolAtoms(const v2::RDMol &mol, std::vector<unsigned int> &res,
                  bool breakTies, bool includeChirality, bool includeIsotopes,
                  bool includeAtomMaps, bool includeChiralPresence,
                  bool includeStereoGroups, bool useNonStereoRanks,
                  bool includeRingStereo) {
  if (!mol.getNumAtoms()) {
    return;
  }
  withRings(mol, [&](const RingInfo &rings) {
    RDKit::Shared::NewCanon::rankMolAtoms(
        mol, rings, res, breakTies, includeChirality, includeIsotopes,
        includeAtomMaps, includeChiralPresence, includeStereoGroups,
        useNonStereoRanks, includeRingStereo);
  });
}

void rankFragmentAtoms(const v2::RDMol &mol, std::vector<unsigned int> &res,
                       const boost::dynamic_bitset<> &atomsInPlay,
                       const boost::dynamic_bitset<> &bondsInPlay,
                       const std::vector<std::string> *atomSymbols,
                       const std::vector<std::string> *bondSymbols,
                       bool breakTies, bool includeChirality,
                       bool includeIsotopes, bool includeAtomMaps,
                       bool includeChiralPresence, bool includeRingStereo) {
  RDKit::Shared::NewCanon::checkFragmentArguments(mol, atomsInPlay, bondsInPlay,
                                                  atomSymbols, bondSymbols);
  if (!mol.getNumAtoms()) {
    return;
  }
  withRings(mol, [&](const RingInfo &rings) {
    RDKit::Shared::NewCanon::rankFragmentAtoms(
        mol, rings, res, atomsInPlay, bondsInPlay, atomSymbols, bondSymbols,
        breakTies, includeChirality, includeIsotopes, includeAtomMaps,
        includeChiralPresence, includeRingStereo);
  });
}
}  // namespace RDKit::Canon
