//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/AtomPairGenerator.h
//! The bodies of the atom-pair fingerprint's atom codes, environments, bit
//! IDs, and additional output, templates over the molecule type where they
//! read one. FingerprintUtil.cpp and AtomPairGenerator.cpp build them for
//! ROMol and V2/AtomPairGenerator.cpp for v2's molecule, each after including
//! its handle specializations. atomCode takes the atom's fields, which
//! each caller reads, so v1's getAtomCode also serves an atom outside a
//! molecule.
#ifndef RD_SHARED_ATOMPAIRGENERATOR_H
#define RD_SHARED_ATOMPAIRGENERATOR_H

#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/FingerprintUtil.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/hash/hash.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace RDKit::Shared::AtomPairFingerprint {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The body of AtomPairs::getAtomCode, from the atom's degree, pi
//! electrons, and atomic number: its branch count less \c branchSubtract, its
//! pi electrons, its element type, and, for \c includeChirality, its CIP
//! label \c cipCode.
inline std::uint32_t atomCode(unsigned int degree, unsigned int numPi,
                              unsigned int atomicNum,
                              unsigned int branchSubtract,
                              bool includeChirality,
                              const std::string &cipCode) {
  using namespace AtomPairs;
  std::uint32_t code;

  unsigned int numBranches = 0;
  if (degree > branchSubtract) {
    numBranches = degree - branchSubtract;
  }

  code = numBranches % maxNumBranches;
  unsigned int nPi = numPi % maxNumPi;
  code |= nPi << numBranchBits;

  unsigned int typeIdx = 0;
  unsigned int nTypes = 1 << numTypeBits;
  while (typeIdx < nTypes) {
    if (atomNumberTypes[typeIdx] == atomicNum) {
      break;
    } else if (atomNumberTypes[typeIdx] > atomicNum) {
      typeIdx = nTypes;
      break;
    }
    ++typeIdx;
  }
  if (typeIdx == nTypes) {
    --typeIdx;
  }
  code |= typeIdx << (numBranchBits + numPiBits);
  if (includeChirality) {
    std::uint32_t offset = numBranchBits + numPiBits + numTypeBits;
    if (cipCode == "R") {
      code |= 1 << offset;
    } else if (cipCode == "S") {
      code |= 2 << offset;
    }
  }
  POSTCONDITION(code < static_cast<std::uint32_t>(
                           1 << (codeSize + (includeChirality ? 2 : 0))),
                "code exceeds number of bits");
  return code;
}

//! The body of AtomPairEnvGenerator::getEnvironments: an environment for each
//! pair of atoms, neither ignored and one of them in \c fromAtoms if it is
//! given, whose distance rounded down is within the arguments' range.
/*!
  \c getDistances(use2D) returns the distance matrix the arguments ask for,
  indexed by row; \c makeEnvironment(first, second, distance) makes an
  environment.
*/
template <typename OutputType, class Environment, class Mol,
          class GetDistances, class MakeEnvironment>
std::vector<Environment> getEnvironments(
    const Mol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *ignoreAtoms,
    const AdditionalOutput *additionalOutput, GetDistances getDistances,
    MakeEnvironment makeEnvironment) {
  const MolHandle molecule(mol);
  const unsigned int atomCount = molecule.getNumAtoms();
  PRECONDITION(!additionalOutput || !additionalOutput->atomToBits ||
                   additionalOutput->atomToBits->size() == atomCount,
               "bad atomToBits size in AdditionalOutput");

  auto *atomPairArguments =
      dynamic_cast<AtomPair::AtomPairArguments *>(arguments);
  PRECONDITION(atomPairArguments, "bad arguments type");
  std::vector<Environment> result;

  const auto distanceMatrix = getDistances(atomPairArguments->df_use2D);

  for (unsigned int i = 0; i < atomCount; ++i) {
    if (ignoreAtoms && std::find(ignoreAtoms->begin(), ignoreAtoms->end(), i) !=
                           ignoreAtoms->end()) {
      continue;
    }

    for (unsigned int j = i + 1; j < atomCount; ++j) {
      if (ignoreAtoms && std::find(ignoreAtoms->begin(), ignoreAtoms->end(),
                                   j) != ignoreAtoms->end()) {
        continue;
      }

      if (fromAtoms &&
          (std::find(fromAtoms->begin(), fromAtoms->end(), i) ==
           fromAtoms->end()) &&
          (std::find(fromAtoms->begin(), fromAtoms->end(), j) ==
           fromAtoms->end())) {
        continue;
      }
      auto distance = static_cast<unsigned int>(
          std::floor(distanceMatrix[i * atomCount + j]));

      if (distance >= atomPairArguments->d_minDistance &&
          distance <= atomPairArguments->d_maxDistance) {
        result.push_back(makeEnvironment(i, j, distance));
      }
    }
  }

  return result;
}

//! The body of AtomPairAtomEnv::getBitId: the pair's hash, or its atom-pair
//! code if \c hashResults is false.
template <typename OutputType>
OutputType getBitId(const FingerprintArguments *arguments,
                    const std::vector<std::uint32_t> *atomInvariants,
                    unsigned int atomIdFirst, unsigned int atomIdSecond,
                    unsigned int distance, bool hashResults) {
  using namespace AtomPairs;
  PRECONDITION((atomInvariants->size() >= atomIdFirst) &&
                   (atomInvariants->size() >= atomIdSecond),
               "bad atom invariants size");

  std::uint32_t codeSizeLimit =
      (1 << (codeSize +
             (arguments->df_includeChirality ? numChiralBits : 0))) -
      1;

  std::uint32_t atomCodeFirst = (*atomInvariants)[atomIdFirst] % codeSizeLimit;

  std::uint32_t atomCodeSecond =
      (*atomInvariants)[atomIdSecond] % codeSizeLimit;

  std::uint32_t bitId = 0;
  if (hashResults) {
    gboost::hash_combine(bitId, std::min(atomCodeFirst, atomCodeSecond));
    gboost::hash_combine(bitId, distance);
    gboost::hash_combine(bitId, std::max(atomCodeFirst, atomCodeSecond));
  } else {
    bitId = getAtomPairCode(atomCodeFirst, atomCodeSecond, distance,
                            arguments->df_includeChirality);
  }
  return bitId;
}

//! The body of AtomPairAtomEnv::updateAdditionalOutput, which records that
//! the pair sets \c bitId.
inline void updateAdditionalOutput(AdditionalOutput *additionalOutput,
                                   std::uint64_t bitId,
                                   unsigned int atomIdFirst,
                                   unsigned int atomIdSecond) {
  if (additionalOutput->bitInfoMap) {
    (*additionalOutput->bitInfoMap)[bitId].emplace_back(atomIdFirst,
                                                        atomIdSecond);
  }
  if (additionalOutput->atomToBits) {
    additionalOutput->atomToBits->at(atomIdFirst).push_back(bitId);
    additionalOutput->atomToBits->at(atomIdSecond).push_back(bitId);
  }
  if (additionalOutput->atomCounts) {
    additionalOutput->atomCounts->at(atomIdFirst)++;
    additionalOutput->atomCounts->at(atomIdSecond)++;
  }
  if (additionalOutput->atomsPerBit) {
    (*additionalOutput->atomsPerBit)[bitId].push_back(std::vector<int>{
        static_cast<int>(atomIdFirst), static_cast<int>(atomIdSecond)});
  }
}

}  // namespace
}  // namespace RDKit::Shared::AtomPairFingerprint

#endif
