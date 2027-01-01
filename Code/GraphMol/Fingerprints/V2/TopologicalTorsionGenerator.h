//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/TopologicalTorsionGenerator.h
//! v2's topological torsion fingerprint generator, as v1's
//! TopologicalTorsionGenerator.h has it. It takes v1's
//! TopologicalTorsionArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_TOPOLOGICALTORSIONGENERATOR_H
#define RD_FINGERPRINTS_V2_TOPOLOGICALTORSIONGENERATOR_H

#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit::v2::TopologicalTorsion {
using RDKit::TopologicalTorsion::TopologicalTorsionArguments;
using RDKit::TopologicalTorsion::TopologicalTorsionAtomEnv;
using RDKit::TopologicalTorsion::TopologicalTorsionEnvGenerator;

//! Returns a topological torsion fingerprint generator, as v1's
//! getTopologicalTorsionGenerator does.
/*!
  The generator keeps a copy of the atom invariants generator it is given,
  and uses an AtomPair::AtomPairAtomInvGenerator with the arguments'
  \c includeChirality and the torsion correction if it is not. Its
  additional output fills \c atomToBits, \c atomCounts, \c bitPaths, and
  \c atomsPerBit.

  \tparam OutputType std::uint64_t, the type of the bit IDs, which a torsion
      of four atoms' codes overflows in 32 bits
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>>
getTopologicalTorsionGenerator(
    const TopologicalTorsionArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::TopologicalTorsion::getTopologicalTorsionGenerator<OutputType>(
          args,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          true));
}

//! \overload
/*!
  \param includeChirality whether bit IDs include chirality
  \param torsionAtomCount the number of atoms in a torsion
  \param atomInvariantsGenerator if given, computes the atom invariants
  \param countSimulation whether the bit fingerprints simulate counts
  \param fpSize the size of the bit and count fingerprints
  \param countBounds the counts at which simulated counts set each bit
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>>
getTopologicalTorsionGenerator(
    bool includeChirality = false, std::uint32_t torsionAtomCount = 4,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    bool countSimulation = true, std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8}) {
  return std::unique_ptr<FingerprintGenerator<OutputType>>(
      RDKit::TopologicalTorsion::getTopologicalTorsionGenerator<OutputType>(
          includeChirality, torsionAtomCount,
          atomInvariantsGenerator ? atomInvariantsGenerator->clone() : nullptr,
          countSimulation, fpSize, std::move(countBounds), true));
}

}  // namespace RDKit::v2::TopologicalTorsion

#endif
