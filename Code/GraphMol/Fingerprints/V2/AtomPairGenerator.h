//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/AtomPairGenerator.h
//! v2's atom-pair fingerprint generator, as v1's AtomPairGenerator.h has it.
//! It takes v1's AtomPairArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_ATOMPAIRGENERATOR_H
#define RD_FINGERPRINTS_V2_ATOMPAIRGENERATOR_H

#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit::v2::AtomPair {
using RDKit::AtomPair::AtomPairArguments;
using RDKit::AtomPair::AtomPairAtomEnv;
using RDKit::AtomPair::AtomPairAtomInvGenerator;
using RDKit::AtomPair::AtomPairEnvGenerator;

//! Returns an atom-pair fingerprint generator, as v1's getAtomPairGenerator
//! does.
/*!
  The generator keeps a copy of the atom invariants generator it is given,
  and uses an AtomPairAtomInvGenerator with the arguments'
  \c includeChirality if it is not. Its additional output fills
  \c atomToBits, \c atomCounts, \c bitInfoMap, and \c atomsPerBit. 3D
  distances raise ConformerException for a molecule without the conformer.

  \tparam OutputType std::uint32_t or std::uint64_t, the type of the bit IDs
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getAtomPairGenerator(
    const AtomPairArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::AtomPair::getAtomPairGenerator<OutputType>(
          args,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          true));
}

//! \overload
/*!
  \param minDistance the shortest distance between the atoms of a pair
  \param maxDistance the longest distance between the atoms of a pair
  \param includeChirality whether bit IDs include chirality
  \param use2D whether distances are topological, rather than from a
      conformer
  \param atomInvariantsGenerator if given, computes the atom invariants
  \param useCountSimulation whether the bit fingerprints simulate counts
  \param fpSize the size of the bit and count fingerprints
  \param countBounds the counts at which simulated counts set each bit
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getAtomPairGenerator(
    unsigned int minDistance = 1,
    unsigned int maxDistance = RDKit::AtomPairs::maxPathLen - 1,
    bool includeChirality = false, bool use2D = true,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    bool useCountSimulation = true, std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8}) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::AtomPair::getAtomPairGenerator<OutputType>(
          minDistance, maxDistance, includeChirality, use2D,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          useCountSimulation, fpSize, std::move(countBounds), true));
}

}  // namespace RDKit::v2::AtomPair

#endif
