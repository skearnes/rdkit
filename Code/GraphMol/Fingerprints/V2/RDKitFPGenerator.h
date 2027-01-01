//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/RDKitFPGenerator.h
//! v2's RDKit fingerprint generator, as v1's RDKitFPGenerator.h has it. It
//! takes v1's RDKitFPArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_RDKITFPGENERATOR_H
#define RD_FINGERPRINTS_V2_RDKITFPGENERATOR_H

#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit::v2::RDKitFP {
using RDKit::RDKitFP::RDKitFPArguments;
using RDKit::RDKitFP::RDKitFPAtomEnv;
using RDKit::RDKitFP::RDKitFPAtomInvGenerator;
using RDKit::RDKitFP::RDKitFPEnvGenerator;

//! Returns an RDKit fingerprint generator, as v1's getRDKitFPGenerator does.
/*!
  The generator keeps a copy of the atom invariants generator it is given,
  and uses RDKitFPAtomInvGenerator if it is not. Its additional output fills
  \c atomToBits, \c atomCounts, \c bitPaths, and \c atomsPerBit.

  \tparam OutputType std::uint32_t or std::uint64_t, the type of the bit IDs
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getRDKitFPGenerator(
    const RDKitFPArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::RDKitFP::getRDKitFPGenerator<OutputType>(
          args,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          true));
}

//! \overload
/*!
  \param minPath the fewest bonds in a path
  \param maxPath the most bonds in a path
  \param useHs whether paths include the molecule's explicit hydrogens
  \param branchedPaths whether to use branched subgraphs, not only linear
      paths
  \param useBondOrder whether bond orders enter the path hashes
  \param atomInvariantsGenerator if given, computes the atom invariants
  \param countSimulation whether the bit fingerprints simulate counts
  \param countBounds the counts at which simulated counts set each bit
  \param fpSize the size of the bit and count fingerprints
  \param numBitsPerFeature the number of bits each path sets in the bit
      fingerprints
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getRDKitFPGenerator(
    unsigned int minPath = 1, unsigned int maxPath = 7, bool useHs = true,
    bool branchedPaths = true, bool useBondOrder = true,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    bool countSimulation = false,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8},
    std::uint32_t fpSize = 2048, std::uint32_t numBitsPerFeature = 2) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::RDKitFP::getRDKitFPGenerator<OutputType>(
          minPath, maxPath, useHs, branchedPaths, useBondOrder,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          countSimulation, std::move(countBounds), fpSize, numBitsPerFeature,
          true));
}

}  // namespace RDKit::v2::RDKitFP

#endif
