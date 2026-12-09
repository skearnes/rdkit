//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Subgraphs/V2/Subgraphs.h
//! Finding subgraphs and paths in v2's molecule, as v1's Subgraphs.h does.
#include <RDGeneral/export.h>
#ifndef RD_SUBGRAPHS_V2_SUBGRAPHS_H
#define RD_SUBGRAPHS_V2_SUBGRAPHS_H

#include <GraphMol/Subgraphs/Subgraphs.h>

#include <boost/dynamic_bitset.hpp>

namespace RDKit::v2 {
class RDMol;

//! Finds the subgraphs of each length from \c lowerLen to \c upperLen bonds,
//! as v1's findAllSubgraphsOfLengthsMtoN does.
/*!
  \param mol the molecule
  \param lowerLen the fewest bonds in a subgraph
  \param upperLen the most bonds in a subgraph
  \param useHs whether subgraphs may contain bonds to hydrogen atoms in the
      graph. This adds no hydrogens.
  \param rootedAtAtom if non-negative, only subgraphs with a bond to this atom
  \param ignoreAtoms if given, skips the subgraphs with a bond to any atom it
      sets. It holds a bit for each atom.

  \return a map from length to the subgraphs of that length, each a list of
      bond indices. Every length in the range has an entry.
*/
RDKIT_SUBGRAPHSV2_EXPORT INT_PATH_LIST_MAP findAllSubgraphsOfLengthsMtoN(
    const RDMol &mol, unsigned int lowerLen, unsigned int upperLen,
    bool useHs = false, int rootedAtAtom = -1,
    const boost::dynamic_bitset<> *ignoreAtoms = nullptr);

//! Finds the subgraphs of \c targetLen bonds, as v1's
//! findAllSubgraphsOfLengthN does.
/*!
  The parameters are findAllSubgraphsOfLengthsMtoN's, and the result is a list
  of subgraphs, each a list of bond indices.
*/
RDKIT_SUBGRAPHSV2_EXPORT PATH_LIST findAllSubgraphsOfLengthN(
    const RDMol &mol, unsigned int targetLen, bool useHs = false,
    int rootedAtAtom = -1,
    const boost::dynamic_bitset<> *ignoreAtoms = nullptr);

//! Finds the unbranched paths of each length from \c lowerLen to \c upperLen,
//! as v1's findAllPathsOfLengthsMtoN does.
/*!
  \param mol the molecule
  \param lowerLen the shortest path, in bonds or atoms as \c useBonds says
  \param upperLen the longest path, in bonds or atoms as \c useBonds says
  \param useBonds whether paths are lists of bond indices rather than atom
      indices
  \param useHs whether paths may contain hydrogen atoms in the graph. This
      adds no hydrogens.
  \param rootedAtAtom if non-negative, only paths that start at this atom
  \param onlyShortestPaths whether to keep only the paths no longer than the
      shortest path between their ends. The distance matrix is computed for
      the call and not stored on the molecule.
  \param ignoreAtoms if given, skips the paths through any atom it sets. It
      holds a bit for each atom.

  \return a map from length to the paths of that length
*/
RDKIT_SUBGRAPHSV2_EXPORT INT_PATH_LIST_MAP findAllPathsOfLengthsMtoN(
    const RDMol &mol, unsigned int lowerLen, unsigned int upperLen,
    bool useBonds = true, bool useHs = false, int rootedAtAtom = -1,
    bool onlyShortestPaths = false,
    const boost::dynamic_bitset<> *ignoreAtoms = nullptr);

//! Finds the unbranched paths of \c targetLen, as v1's findAllPathsOfLengthN
//! does.
/*!
  The parameters are findAllPathsOfLengthsMtoN's, and the result is a list of
  paths.
*/
RDKIT_SUBGRAPHSV2_EXPORT PATH_LIST findAllPathsOfLengthN(
    const RDMol &mol, unsigned int targetLen, bool useBonds = true,
    bool useHs = false, int rootedAtAtom = -1, bool onlyShortestPaths = false,
    const boost::dynamic_bitset<> *ignoreAtoms = nullptr);

}  // namespace RDKit::v2

#endif
