//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/FingerprintGenerator.h
//! The assembly of a fingerprint from a generator's environments: hashing
//! and folding them, count simulation, additional output, and fingerprinting
//! many molecules on threads. These are templates over the molecule and
//! generator types. FingerprintGenerator.cpp builds them for v1's generators
//! and V2/FingerprintGenerator.cpp for v2's, each after including its
//! handle specializations. The namespace is not
//! Shared::FingerprintGenerator, which would hide RDKit::FingerprintGenerator
//! from the other Shared namespaces.
#ifndef RD_SHARED_FINGERPRINTGENERATOR_H
#define RD_SHARED_FINGERPRINTGENERATOR_H

#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/SparseBitVect.h>
#include <DataStructs/SparseIntVect.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDThreads.h>

#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/variate_generator.hpp>

#include <algorithm>
#include <climits>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>
#ifdef RDK_BUILD_THREADSAFE_SSS
#include <thread>
#endif

namespace RDKit::Shared::FingerprintAssembly {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

// The functions that are not templates are inline so that a file using some
// of them compiles without unused-function warnings.

inline void reinitAdditionalOutput(AdditionalOutput &ao, size_t numAtoms) {
  if (ao.atomCounts) {
    ao.atomCounts->resize(numAtoms);
    std::fill(ao.atomCounts->begin(), ao.atomCounts->end(), 0);
  }
  if (ao.atomToBits) {
    ao.atomToBits->resize(numAtoms);
    std::fill(ao.atomToBits->begin(), ao.atomToBits->end(),
              std::vector<std::uint64_t>());
  }
  if (ao.bitInfoMap) {
    ao.bitInfoMap->clear();
  }
  if (ao.bitPaths) {
    ao.bitPaths->clear();
  }
}

template <typename OutputType>
void duplicateAdditionalOutputBit(AdditionalOutput &oldAO,
                                  AdditionalOutput &newAO, OutputType origBitId,
                                  OutputType newBitId) {
  PRECONDITION(!((oldAO.bitInfoMap != nullptr) ^ (newAO.bitInfoMap != nullptr)),
               "bitInfoMap not allocated");
  PRECONDITION(!((oldAO.atomToBits != nullptr) ^ (newAO.atomToBits != nullptr)),
               "atomToBits not allocated");
  PRECONDITION(!((oldAO.bitPaths != nullptr) ^ (newAO.bitPaths != nullptr)),
               "bitPaths not allocated");

  // we don't need to do anything with atomCounts

  if (oldAO.atomToBits) {
    if (newAO.atomToBits->empty()) {
      newAO.atomToBits->resize(oldAO.atomToBits->size());
    }
    for (unsigned int i = 0; i < oldAO.atomToBits->size(); ++i) {
      const auto &nv = oldAO.atomToBits->at(i);
      if (std::find(nv.begin(), nv.end(), origBitId) != nv.end()) {
        newAO.atomToBits->at(i).push_back(newBitId);
      }
    }
  }
  if (oldAO.bitInfoMap) {
    const auto v = oldAO.bitInfoMap->find(origBitId);
    if (v != oldAO.bitInfoMap->end()) {
      (*newAO.bitInfoMap)[newBitId] = v->second;
    }
  }
  if (oldAO.bitPaths) {
    const auto v = oldAO.bitPaths->find(origBitId);
    if (v != oldAO.bitPaths->end()) {
      (*newAO.bitPaths)[newBitId] = v->second;
    }
  }
  if (oldAO.atomsPerBit) {
    const auto v = oldAO.atomsPerBit->find(origBitId);
    if (v != oldAO.atomsPerBit->end()) {
      (*newAO.atomsPerBit)[newBitId] = v->second;
    }
  }
}

inline void setupTempAdditionalOutput(FingerprintFuncArguments &args,
                                      AdditionalOutput &countSimulationOutput,
                                      size_t numAtoms) {
  if (args.additionalOutput->atomToBits) {
    countSimulationOutput.allocateAtomToBits();
  }
  if (args.additionalOutput->atomCounts) {
    countSimulationOutput.allocateAtomCounts();
  }
  if (args.additionalOutput->bitInfoMap) {
    countSimulationOutput.allocateBitInfoMap();
  }
  if (args.additionalOutput->bitPaths) {
    countSimulationOutput.allocateBitPaths();
  }
  if (args.additionalOutput->atomsPerBit) {
    countSimulationOutput.allocateAtomsPerBit();
  }
  reinitAdditionalOutput(*args.additionalOutput, numAtoms);
}

//! Owns the invariants a v1 generator returns.
inline std::unique_ptr<std::vector<std::uint32_t>> ownInvariants(
    std::vector<std::uint32_t> *invariants) {
  return std::unique_ptr<std::vector<std::uint32_t>>(invariants);
}

//! Owns the invariants a v2 generator returns.
inline std::unique_ptr<std::vector<std::uint32_t>> ownInvariants(
    std::vector<std::uint32_t> &&invariants) {
  return std::make_unique<std::vector<std::uint32_t>>(std::move(invariants));
}

//! Deletes an environment a v1 generator returns.
template <typename OutputType>
void releaseEnvironment(AtomEnvironment<OutputType> *env) {
  delete env;
}

//! Leaves an environment a v2 generator returns to its owner.
template <typename OutputType>
void releaseEnvironment(std::unique_ptr<AtomEnvironment<OutputType>> &) {}

//! The body of getFingerprintHelper: counts the bit IDs of the environments
//! the generators find in the molecule, folded to \c fpSize bits unless it is
//! 0. The environment generator reads \c envMol, which v1 copies from \c mol
//! to assign stereochemistry for chirality; the invariant generators read
//! \c mol.
template <typename OutputType, class Mol, class EnvironmentGenerator,
          class AtomInvariantsGenerator, class BondInvariantsGenerator>
std::unique_ptr<SparseIntVect<OutputType>> countEnvironments(
    const Mol &mol, const Mol &envMol, FingerprintFuncArguments &args,
    const std::uint64_t fpSize, FingerprintArguments *fingerprintArguments,
    const EnvironmentGenerator &atomEnvironmentGenerator,
    const AtomInvariantsGenerator *atomInvariantsGenerator,
    const BondInvariantsGenerator *bondInvariantsGenerator) {
  const MolHandle molecule(mol);
  if (args.additionalOutput) {
    reinitAdditionalOutput(*args.additionalOutput, molecule.getNumAtoms());
  }

  bool hashResults = false;
  if (fpSize != 0) {
    hashResults = true;
  }

  std::unique_ptr<std::vector<std::uint32_t>> atomInvariants = nullptr;
  if (args.customAtomInvariants) {
    atomInvariants.reset(
        new std::vector<std::uint32_t>(*args.customAtomInvariants));
  } else if (atomInvariantsGenerator) {
    atomInvariants =
        ownInvariants(atomInvariantsGenerator->getAtomInvariants(mol));
  }

  std::unique_ptr<std::vector<std::uint32_t>> bondInvariants = nullptr;
  if (args.customBondInvariants) {
    bondInvariants.reset(
        new std::vector<std::uint32_t>(*args.customBondInvariants));
  } else if (bondInvariantsGenerator) {
    bondInvariants =
        ownInvariants(bondInvariantsGenerator->getBondInvariants(mol));
  }

  // create all atom environments that will generate the bit-ids that will
  // make up the fingerprint
  auto atomEnvironments = atomEnvironmentGenerator.getEnvironments(
      envMol, fingerprintArguments, args.fromAtoms, args.ignoreAtoms,
      args.confId, args.additionalOutput, atomInvariants.get(),
      bondInvariants.get(), hashResults);

  // allocate the result
  auto res = std::make_unique<SparseIntVect<OutputType>>(
      fpSize ? fpSize : atomEnvironmentGenerator.getResultSize());

  // define a mersenne twister with customized parameters.
  // The standard parameters (used to create boost::mt19937)
  // result in an RNG that's much too computationally intensive
  // to seed.
  // These are the parameters that have been used for the RDKit fingerprint.
  typedef boost::random::mersenne_twister<std::uint32_t, 32, 4, 2, 31,
                                          0x9908b0df, 11, 7, 0x9d2c5680, 15,
                                          0xefc60000, 18, 3346425566U>
      rng_type;
  typedef boost::uniform_int<> distrib_type;
  typedef boost::variate_generator<rng_type &, distrib_type> source_type;
  std::unique_ptr<rng_type> generator;
  //
  // if we generate arbitrarily sized ints then mod them down to the
  // appropriate size, we can guarantee that a fingerprint of
  // size x has the same bits set as one of size 2x that's been folded
  // in half.  This is a nice guarantee to have.
  //
  std::unique_ptr<distrib_type> dist;
  std::unique_ptr<source_type> randomSource;
  if (fingerprintArguments->d_numBitsPerFeature > 1) {
    // we will only create the RNG if we're going to need it
    generator.reset(new rng_type(42u));
    dist.reset(new distrib_type(0, INT_MAX));
    randomSource.reset(new source_type(*generator, *dist));
  }

  // iterate over every atom environment and generate bit-ids that will make
  // up the fingerprint
  for (auto &env : atomEnvironments) {
    OutputType seed = env->getBitId(fingerprintArguments, atomInvariants.get(),
                                    bondInvariants.get(), args.additionalOutput,
                                    hashResults, fpSize);

    auto bitId = seed;
    if (fpSize != 0) {
      bitId %= fpSize;
    }
    res->setVal(bitId, res->getVal(bitId) + 1);
    if (args.additionalOutput) {
      env->updateAdditionalOutput(args.additionalOutput, bitId);
    }
    // do the additional bits if required:
    if (fingerprintArguments->d_numBitsPerFeature > 1) {
      generator->seed(static_cast<rng_type::result_type>(seed));

      for (boost::uint32_t bitN = 1;
           bitN < fingerprintArguments->d_numBitsPerFeature; ++bitN) {
        bitId = (*randomSource)();
        if (fpSize != 0) {
          bitId %= fpSize;
        }
        res->setVal(bitId, res->getVal(bitId) + 1);
        if (args.additionalOutput) {
          env->updateAdditionalOutput(args.additionalOutput, bitId);
        }
      }
    }
    releaseEnvironment<OutputType>(env);
  }

  return res;
}

// todo getSparseFingerprint does not completely produce the same output as
// getSparseCountFingerprint. Count simulation and potential 64 bit outputs
// makes size limiting necessary for getSparseFingerprint. This can be
// changed if there is another way to avoid the size limitation of
// SparseBitVect

//! The body of getSparseFingerprint. \c helper(args, fpSize) runs the
//! generator's getFingerprintHelper, and \c environmentResultSize is its
//! environment generator's getResultSize().
template <typename OutputType, class Helper>
std::unique_ptr<SparseBitVect> sparseFingerprint(
    Helper helper, unsigned int numAtoms, FingerprintFuncArguments &args,
    const FingerprintArguments &fingerprintArguments,
    std::uint64_t environmentResultSize) {
  // make sure the result will fit into SparseBitVect
  std::uint32_t resultSize =
      std::min((std::uint64_t)std::numeric_limits<std::uint32_t>::max(),
               environmentResultSize);

  std::uint32_t effectiveSize = resultSize;
  if (fingerprintArguments.df_countSimulation) {
    // effective size needs to be smaller than result size to compensate for
    // count simulation
    effectiveSize /= fingerprintArguments.d_countBounds.size();
  }

  AdditionalOutput countSimulationOutput;
  AdditionalOutput *origAO = nullptr;
  if (fingerprintArguments.df_countSimulation && args.additionalOutput) {
    setupTempAdditionalOutput(args, countSimulationOutput, numAtoms);
    origAO = args.additionalOutput;
    args.additionalOutput = &countSimulationOutput;
  }

  auto tempResult = helper(args, effectiveSize);

  auto result = std::make_unique<SparseBitVect>(resultSize);

  for (auto val : tempResult->getNonzeroElements()) {
    if (fingerprintArguments.df_countSimulation) {
      for (unsigned int i = 0; i < fingerprintArguments.d_countBounds.size();
           ++i) {
        // for every bound in the d_countBounds in dp_fingerprintArguments,
        // set a bit if the occurrence count is equal or higher than the bound
        // for that bit
        const auto &bounds_count = fingerprintArguments.d_countBounds;
        if (val.second >= static_cast<int>(bounds_count[i])) {
          OutputType nBitId = val.first * bounds_count.size() + i;
          result->setBit(nBitId);
          if (args.additionalOutput) {
            duplicateAdditionalOutputBit(*args.additionalOutput, *origAO,
                                         static_cast<OutputType>(val.first),
                                         nBitId);
          }
        }
      }
    } else {
      result->setBit(val.first);
    }
  }
  if (origAO) {
    if (origAO->atomCounts) {
      *origAO->atomCounts = *countSimulationOutput.atomCounts;
    }
    args.additionalOutput = origAO;
  }

  return result;
}

//! The body of getCountFingerprint, with \c helper as sparseFingerprint's.
template <class Helper>
std::unique_ptr<SparseIntVect<std::uint32_t>> countFingerprint(
    Helper helper, FingerprintFuncArguments &args,
    const FingerprintArguments &fingerprintArguments) {
  auto tempResult = helper(args, fingerprintArguments.d_fpSize);

  auto result = std::make_unique<SparseIntVect<std::uint32_t>>(
      fingerprintArguments.d_fpSize);
  for (auto val : tempResult->getNonzeroElements()) {
    result->setVal(val.first, val.second);
  }

  return result;
}

//! The body of getFingerprint, with \c helper as sparseFingerprint's.
template <typename OutputType, class Helper>
std::unique_ptr<ExplicitBitVect> bitFingerprint(
    Helper helper, unsigned int numAtoms, FingerprintFuncArguments &args,
    const FingerprintArguments &fingerprintArguments) {
  std::uint32_t effectiveSize = fingerprintArguments.d_fpSize;
  if (fingerprintArguments.df_countSimulation) {
    if (fingerprintArguments.d_countBounds.empty()) {
      throw ValueErrorException("Count bounds are empty");
    }

    if (fingerprintArguments.d_countBounds.size() >= effectiveSize) {
      throw ValueErrorException("Count bounds size is >= fingerprint size");
    }

    // effective size needs to be smaller than result size to compensate for
    // count simulation
    effectiveSize /= fingerprintArguments.d_countBounds.size();
  }

  AdditionalOutput countSimulationOutput;
  AdditionalOutput *origAO = nullptr;
  if (fingerprintArguments.df_countSimulation && args.additionalOutput) {
    setupTempAdditionalOutput(args, countSimulationOutput, numAtoms);
    origAO = args.additionalOutput;
    args.additionalOutput = &countSimulationOutput;
  }
  auto tempResult = helper(args, effectiveSize);

  auto result =
      std::make_unique<ExplicitBitVect>(fingerprintArguments.d_fpSize);
  for (auto val : tempResult->getNonzeroElements()) {
    if (fingerprintArguments.df_countSimulation) {
      for (unsigned int i = 0; i < fingerprintArguments.d_countBounds.size();
           ++i) {
        // for every bound in the d_countBounds in dp_fingerprintArguments,
        // set a bit if the occurrence count is equal or higher than the bound
        // for that bit
        const auto &bounds_count = fingerprintArguments.d_countBounds;
        if (val.second >= static_cast<int>(bounds_count[i])) {
          OutputType nBitId = val.first * bounds_count.size() + i;
          result->setBit(nBitId);
          if (args.additionalOutput) {
            duplicateAdditionalOutputBit(*args.additionalOutput, *origAO,
                                         static_cast<OutputType>(val.first),
                                         nBitId);
          }
        }
      }
    } else {
      result->setBit(val.first);
    }
  }

  if (origAO) {
    if (origAO->atomCounts) {
      *origAO->atomCounts = *countSimulationOutput.atomCounts;
    }
    args.additionalOutput = origAO;
  }

  return result;
}

//! The body of the generators' methods that fingerprint many molecules:
//! \c func(mol, args) fingerprints one, and a null molecule gets a null
//! fingerprint.
template <typename ReturnType, class Mol, typename FuncType>
std::vector<std::unique_ptr<ReturnType>> mtgetFingerprints(
    FuncType func, const std::vector<const Mol *> &mols, int numThreads) {
  std::vector<std::uint32_t> *fromAtoms = nullptr;
  std::vector<std::uint32_t> *ignoreAtoms = nullptr;
  std::vector<std::uint32_t> *customAtomInvariants = nullptr;
  std::vector<std::uint32_t> *customBondInvariants = nullptr;
  int confId = -1;
  AdditionalOutput *additionalOutput = nullptr;
  FingerprintFuncArguments args(fromAtoms, ignoreAtoms, confId,
                                additionalOutput, customAtomInvariants,
                                customBondInvariants);

  std::vector<std::unique_ptr<ReturnType>> result;
  auto numThreadsToUse = getNumThreadsToUse(numThreads);
  unsigned int nmols = mols.size();
  result.reserve(nmols);
  if (numThreadsToUse == 1) {
    for (auto i = 0u; i < nmols; ++i) {
      if (!mols[i]) {
        result.emplace_back(std::unique_ptr<ReturnType>());
      } else {
        result.emplace_back(std::move(func(*mols[i], args)));
      }
    }
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  else {
    std::vector<std::vector<std::unique_ptr<ReturnType>>> accum(
        numThreadsToUse);
    std::vector<std::thread> tg;
    for (auto ti = 0u; ti < numThreadsToUse; ++ti) {
      auto lfunc = [&](unsigned int tidx) {
        for (auto midx = tidx; midx < mols.size(); midx += numThreadsToUse) {
          if (!mols[midx]) {
            accum[tidx].emplace_back(std::unique_ptr<ReturnType>());
          } else {
            accum[tidx].emplace_back(std::move(func(*mols[midx], args)));
          }
        }
      };
      tg.emplace_back(std::thread(lfunc, ti));
    }
    for (auto &thread : tg) {
      if (thread.joinable()) {
        thread.join();
      }
    }
    for (auto midx = 0u; midx < mols.size(); ++midx) {
      auto tidx = midx % numThreadsToUse;
      auto jidx = midx / numThreadsToUse;
      result.emplace_back(std::move(accum[tidx][jidx]));
    }
  }
#endif
  return result;
}

}  // namespace
}  // namespace RDKit::Shared::FingerprintAssembly

#endif
