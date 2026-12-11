//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/TopologicalTorsionGenerator.h
//! The bodies of the topological torsion fingerprint's environments and
//! additional output, templates over the molecule type where they read one.
//! TopologicalTorsionGenerator.cpp builds them for ROMol and
//! V2/TopologicalTorsionGenerator.cpp for v2's molecule, each after including
//! its handle specializations.
/*!
  getEnvironments calls findAllPathsOfLengthN unqualified: ordinary lookup
  finds v1's for an ROMol, and argument-dependent lookup finds v2's for v2's
  molecule.
*/
#ifndef RD_SHARED_TOPOLOGICALTORSIONGENERATOR_H
#define RD_SHARED_TOPOLOGICALTORSIONGENERATOR_H

#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/FingerprintUtil.h>
#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>
#include <GraphMol/Shared/MolHandles.h>
#include <GraphMol/Subgraphs/Subgraphs.h>
#include <RDGeneral/Invariant.h>

#include <boost/dynamic_bitset.hpp>

#include <cstdint>
#include <memory>
#include <vector>

namespace RDKit::Shared::TopologicalTorsionFingerprint {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The body of TopologicalTorsionEnvGenerator::getEnvironments: an
//! environment for each unbranched path of the arguments' atom count that
//! starts or ends in \c fromAtoms, if it is given, and touches no ignored
//! atom.
/*!
  A path that visits an atom other than its first twice is skipped, as such
  a cycle has no canonical code (GitHub #811); one that returns to its first
  atom is kept. \c makeEnvironment(bitId, path)
  makes an environment.
*/
template <typename OutputType, class Environment, class Mol,
          class MakeEnvironment>
std::vector<Environment> getEnvironments(
    const Mol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *ignoreAtoms,
    const std::vector<std::uint32_t> *atomInvariants, bool hashResults,
    MakeEnvironment makeEnvironment) {
  const MolHandle molecule(mol);
  using namespace AtomPairs;
  auto *topologicalTorsionArguments =
      dynamic_cast<TopologicalTorsion::TopologicalTorsionArguments *>(
          arguments);
  PRECONDITION(topologicalTorsionArguments, "bad arguments type");

  std::vector<Environment> result;

  const unsigned int atomCount = molecule.getNumAtoms();
  std::unique_ptr<boost::dynamic_bitset<>> fromAtomsBV;
  if (fromAtoms) {
    fromAtomsBV = std::make_unique<boost::dynamic_bitset<>>(atomCount);
    for (auto fAt : *fromAtoms) {
      fromAtomsBV->set(fAt);
    }
  }
  std::unique_ptr<boost::dynamic_bitset<>> ignoreAtomsBV;
  if (ignoreAtoms) {
    ignoreAtomsBV = std::make_unique<boost::dynamic_bitset<>>(atomCount);
    for (auto fAt : *ignoreAtoms) {
      ignoreAtomsBV->set(fAt);
    }
  }
  boost::dynamic_bitset<> pAtoms(atomCount);
  bool useBonds = false;
  bool useHs = false;
  int rootedAtAtom = -1;
  PATH_LIST paths = findAllPathsOfLengthN(
      mol, topologicalTorsionArguments->d_torsionAtomCount, useBonds, useHs,
      rootedAtAtom, topologicalTorsionArguments->df_onlyShortestPaths);
  for (const auto &path : paths) {
    bool keepIt = true;
    if (fromAtomsBV) {
      keepIt = false;
    }
    std::vector<std::uint32_t> pathCodes;
    if (fromAtomsBV) {
      if (fromAtomsBV->test(static_cast<std::uint32_t>(path.front())) ||
          fromAtomsBV->test(static_cast<std::uint32_t>(path.back()))) {
        keepIt = true;
      }
    }
    if (keepIt && ignoreAtomsBV) {
      for (int pElem : path) {
        if (ignoreAtomsBV->test(pElem)) {
          keepIt = false;
          break;
        }
      }
    }
    if (keepIt) {
      pAtoms.reset();
      for (auto pIt = path.begin(); pIt < path.end(); ++pIt) {
        if (pIt != path.begin() && *pIt != *(path.begin()) && pAtoms[*pIt]) {
          pathCodes.clear();
          break;
        }
        pAtoms.set(*pIt);
        unsigned int code = (*atomInvariants)[*pIt] % ((1 << codeSize) - 1) + 1;
        // An atom inside the path has one more of its bonds in the path than
        // an end does.
        if (pIt != path.begin() && pIt + 1 != path.end()) {
          --code;
        }
        pathCodes.push_back(code);
      }
      if (pathCodes.size()) {
        OutputType code;
        if (hashResults) {
          code = getTopologicalTorsionHash(pathCodes);
        } else {
          code = getTopologicalTorsionCode(
              pathCodes, topologicalTorsionArguments->df_includeChirality);
        }
        result.push_back(makeEnvironment(code, path));
      }
    }
  }
  return result;
}

//! The body of TopologicalTorsionAtomEnv::updateAdditionalOutput, which
//! records that the path \c atomPath sets \c bitId.
inline void updateAdditionalOutput(AdditionalOutput *additionalOutput,
                                   std::uint64_t bitId,
                                   const INT_VECT &atomPath) {
  if (additionalOutput->atomToBits || additionalOutput->atomCounts) {
    for (auto aid : atomPath) {
      if (additionalOutput->atomToBits) {
        additionalOutput->atomToBits->at(aid).push_back(bitId);
      }
      if (additionalOutput->atomCounts) {
        additionalOutput->atomCounts->at(aid)++;
      }
    }
  }
  if (additionalOutput->bitPaths) {
    (*additionalOutput->bitPaths)[bitId].push_back(atomPath);
  }
  if (additionalOutput->atomsPerBit) {
    (*additionalOutput->atomsPerBit)[bitId].push_back(atomPath);
  }
}

}  // namespace
}  // namespace RDKit::Shared::TopologicalTorsionFingerprint

#endif
