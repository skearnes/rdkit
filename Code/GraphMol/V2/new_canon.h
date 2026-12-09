//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/new_canon.h
//! Canonical atom ranking for v2::RDMol, as new_canon.h's for ROMol.
#ifndef RD_V2_NEW_CANON_H
#define RD_V2_NEW_CANON_H

#include <RDGeneral/export.h>

#include <boost/dynamic_bitset.hpp>

#include <string>
#include <vector>

namespace RDKit::v2 {
class RDMol;

namespace Canon {
//! Ranks \c mol's atoms canonically into \c res, as v1's
//! Canon::rankMolAtoms does. An empty molecule leaves \c res as it is.
//!
//! The ranks read the molecule's rings when it has rings that fastFindRings
//! or a fuller search found. Otherwise the call finds the rings for itself
//! and leaves the molecule's ring info as it is, so ranking a const RDMol
//! writes nothing to it.
RDKIT_GRAPHMOLV2_EXPORT void rankMolAtoms(
    const RDMol &mol, std::vector<unsigned int> &res, bool breakTies = true,
    bool includeChirality = true, bool includeIsotopes = true,
    bool includeAtomMaps = true, bool includeChiralPresence = false,
    bool includeStereoGroups = true, bool useNonStereoRanks = false,
    bool includeRingStereo = true);

//! Ranks the atoms of the fragment of \c mol in \c atomsInPlay and
//! \c bondsInPlay, as v1's Canon::rankFragmentAtoms does. Atom maps on dummy
//! atoms are always used. Rings are read or found as rankMolAtoms reads them.
//!
//! Raises Invar::Invariant when a bitset or a symbol vector does not have
//! one entry per atom or bond.
RDKIT_GRAPHMOLV2_EXPORT void rankFragmentAtoms(
    const RDMol &mol, std::vector<unsigned int> &res,
    const boost::dynamic_bitset<> &atomsInPlay,
    const boost::dynamic_bitset<> &bondsInPlay,
    const std::vector<std::string> *atomSymbols,
    const std::vector<std::string> *bondSymbols, bool breakTies,
    bool includeChirality, bool includeIsotope, bool includeAtomMaps,
    bool includeChiralPresence, bool includeRingStereo = true);

//! rankFragmentAtoms without bond symbols.
inline void rankFragmentAtoms(
    const RDMol &mol, std::vector<unsigned int> &res,
    const boost::dynamic_bitset<> &atomsInPlay,
    const boost::dynamic_bitset<> &bondsInPlay,
    const std::vector<std::string> *atomSymbols = nullptr,
    bool breakTies = true, bool includeChirality = true,
    bool includeIsotopes = true, bool includeAtomMaps = true,
    bool includeChiralPresence = false, bool includeRingStereo = true) {
  rankFragmentAtoms(mol, res, atomsInPlay, bondsInPlay, atomSymbols, nullptr,
                    breakTies, includeChirality, includeIsotopes,
                    includeAtomMaps, includeChiralPresence, includeRingStereo);
}
}  // namespace Canon
}  // namespace RDKit::v2

#endif
