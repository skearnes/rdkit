//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Subgraphs/V2/Subgraphs.h>
#include <GraphMol/Subgraphs/Shared/Subgraphs.h>

#include <vector>

namespace RDKit::v2 {

INT_PATH_LIST_MAP findAllSubgraphsOfLengthsMtoN(
    const RDMol &mol, unsigned int lowerLen, unsigned int upperLen,
    bool useHs, int rootedAtAtom, const boost::dynamic_bitset<> *ignoreAtoms) {
  return RDKit::Shared::SubgraphSearch::findAllSubgraphsOfLengthsMtoN(
      mol, lowerLen, upperLen, useHs, rootedAtAtom, ignoreAtoms);
}

PATH_LIST findAllSubgraphsOfLengthN(
    const RDMol &mol, unsigned int targetLen, bool useHs, int rootedAtAtom,
    const boost::dynamic_bitset<> *ignoreAtoms) {
  return RDKit::Shared::SubgraphSearch::findAllSubgraphsOfLengthN(
      mol, targetLen, useHs, rootedAtAtom, ignoreAtoms);
}

INT_PATH_LIST_MAP findAllPathsOfLengthsMtoN(
    const RDMol &mol, unsigned int lowerLen, unsigned int upperLen,
    bool useBonds, bool useHs, int rootedAtAtom, bool onlyShortestPaths,
    const boost::dynamic_bitset<> *ignoreAtoms) {
  std::vector<double> distances;
  if (onlyShortestPaths) {
    distances = MolOps::getDistanceMat(mol);
  }
  return RDKit::Shared::SubgraphSearch::findAllPathsOfLengthsMtoN(
      mol, lowerLen, upperLen, useBonds, useHs, rootedAtAtom,
      onlyShortestPaths ? distances.data() : nullptr, ignoreAtoms);
}

PATH_LIST findAllPathsOfLengthN(
    const RDMol &mol, unsigned int targetLen, bool useBonds, bool useHs,
    int rootedAtAtom, bool onlyShortestPaths,
    const boost::dynamic_bitset<> *ignoreAtoms) {
  return findAllPathsOfLengthsMtoN(mol, targetLen, targetLen, useBonds, useHs,
                                   rootedAtAtom, onlyShortestPaths,
                                   ignoreAtoms)[targetLen];
}

}  // namespace RDKit::v2
