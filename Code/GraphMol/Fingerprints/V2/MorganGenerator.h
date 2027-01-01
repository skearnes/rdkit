//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/MorganGenerator.h
//! v2's Morgan fingerprint generator, as v1's MorganGenerator.h has it. It
//! takes v1's MorganArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_MORGANGENERATOR_H
#define RD_FINGERPRINTS_V2_MORGANGENERATOR_H

#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit::v2::MorganFingerprint {
using RDKit::MorganFingerprint::MorganArguments;
using RDKit::MorganFingerprint::MorganAtomEnv;
using RDKit::MorganFingerprint::MorganAtomInvGenerator;
using RDKit::MorganFingerprint::MorganBondInvGenerator;
using RDKit::MorganFingerprint::MorganEnvGenerator;

//! Returns a Morgan fingerprint generator, as v1's getMorganGenerator does.
/*!
  The generator keeps a copy of each invariant generator it is given, and
  uses MorganAtomInvGenerator and MorganBondInvGenerator for those it is not.
  \c includeChirality reads the atoms' CIP labels as FingerprintGenerator
  describes. Its additional output fills
  \c atomToBits, \c atomCounts, \c bitInfoMap, and \c atomsPerBit.

  \tparam OutputType std::uint32_t or std::uint64_t, the type of the bit IDs
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getMorganGenerator(
    const MorganArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    const BondInvariantsGenerator *bondInvariantsGenerator = nullptr) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::MorganFingerprint::getMorganGenerator<OutputType>(
          args,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          bondInvariantsGenerator ? bondInvariantsGenerator->clone() : nullptr,
          true, true));
}

//! \overload
/*!
  \param radius the number of times environments grow
  \param countSimulation whether the bit fingerprints simulate counts
  \param includeChirality whether bit IDs include chirality
  \param useBondTypes whether the default bond invariants are bond types
  \param onlyNonzeroInvariants whether only atoms with nonzero invariants set
      bits
  \param includeRedundantEnvironments whether environments that cover the
      same bonds as an earlier one set bits
  \param atomInvariantsGenerator if given, computes the atom invariants
  \param bondInvariantsGenerator if given, computes the bond invariants
  \param fpSize the size of the bit and count fingerprints
  \param countBounds the counts at which simulated counts set each bit
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getMorganGenerator(
    unsigned int radius, bool countSimulation, bool includeChirality,
    bool useBondTypes, bool onlyNonzeroInvariants,
    bool includeRedundantEnvironments,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    const BondInvariantsGenerator *bondInvariantsGenerator = nullptr,
    std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8}) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::MorganFingerprint::getMorganGenerator<OutputType>(
          radius, countSimulation, includeChirality, useBondTypes,
          onlyNonzeroInvariants, includeRedundantEnvironments,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          bondInvariantsGenerator ? bondInvariantsGenerator->clone() : nullptr,
          fpSize, std::move(countBounds), true, true));
}

//! \overload
/*!
  As v1's, this overload has no \c includeRedundantEnvironments, so an
  invariants generator in sixth place is the atom invariants generator.
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getMorganGenerator(
    unsigned int radius, bool countSimulation = false,
    bool includeChirality = false, bool useBondTypes = true,
    bool onlyNonzeroInvariants = false,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    const BondInvariantsGenerator *bondInvariantsGenerator = nullptr,
    std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8}) {
  return getMorganGenerator<OutputType>(
      radius, countSimulation, includeChirality, useBondTypes,
      onlyNonzeroInvariants, false, atomInvariantsGenerator,
      bondInvariantsGenerator, fpSize, std::move(countBounds));
}

}  // namespace RDKit::v2::MorganFingerprint

#endif
