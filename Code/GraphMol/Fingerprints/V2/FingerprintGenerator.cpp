//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/V2/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/MorganGenerator.h>
#include <GraphMol/Fingerprints/V2/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/V2/TopologicalTorsionGenerator.h>
#include <GraphMol/Fingerprints/Shared/FingerprintGenerator.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <utility>

namespace RDKit::v2 {

namespace {
//! Raises for the arguments v2 cannot fingerprint with yet.
void checkSupported(const FingerprintArguments &arguments) {
  if (arguments.df_includeChirality) {
    throw ValueErrorException(
        "includeChirality needs CIP labels, which v2 does not compute yet");
  }
}
}  // namespace

template <typename OutputType>
FingerprintGenerator<OutputType>::FingerprintGenerator(
    std::unique_ptr<AtomEnvironmentGenerator<OutputType>>
        atomEnvironmentGenerator,
    std::unique_ptr<FingerprintArguments> fingerprintArguments,
    std::unique_ptr<AtomInvariantsGenerator> atomInvariantsGenerator,
    std::unique_ptr<BondInvariantsGenerator> bondInvariantsGenerator)
    : dp_fingerprintArguments(std::move(fingerprintArguments)),
      dp_atomEnvironmentGenerator(std::move(atomEnvironmentGenerator)),
      dp_atomInvariantsGenerator(std::move(atomInvariantsGenerator)),
      dp_bondInvariantsGenerator(std::move(bondInvariantsGenerator)) {
  PRECONDITION(dp_atomEnvironmentGenerator, "no atom environment generator");
  PRECONDITION(dp_fingerprintArguments, "no fingerprint arguments");
  checkSupported(*dp_fingerprintArguments);
  dp_atomEnvironmentGenerator->dp_fingerprintArguments =
      dp_fingerprintArguments.get();
}

template <typename OutputType>
std::string FingerprintGenerator<OutputType>::infoString() const {
  std::string separator = " --- ";
  return dp_fingerprintArguments->commonArgumentsString() + separator +
         dp_fingerprintArguments->infoString() + separator +
         dp_atomEnvironmentGenerator->infoString() + separator +
         (dp_atomInvariantsGenerator
              ? (dp_atomInvariantsGenerator->infoString() + separator)
              : ("No atom invariants generator" + separator)) +
         (dp_bondInvariantsGenerator
              ? (dp_bondInvariantsGenerator->infoString())
              : "No bond invariants generator");
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<OutputType>>
FingerprintGenerator<OutputType>::getFingerprintHelper(
    const RDMol &mol, FingerprintFuncArguments &args,
    std::uint64_t fpSize) const {
  // getOptions() lets a caller change the arguments after construction.
  checkSupported(*dp_fingerprintArguments);
  return RDKit::Shared::FingerprintAssembly::countEnvironments<OutputType>(
      mol, mol, args, fpSize, dp_fingerprintArguments.get(),
      *dp_atomEnvironmentGenerator, dp_atomInvariantsGenerator.get(),
      dp_bondInvariantsGenerator.get());
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<OutputType>>
FingerprintGenerator<OutputType>::getSparseCountFingerprint(
    const RDMol &mol, FingerprintFuncArguments &args) const {
  return getFingerprintHelper(mol, args);
}

template <typename OutputType>
std::unique_ptr<SparseBitVect>
FingerprintGenerator<OutputType>::getSparseFingerprint(
    const RDMol &mol, FingerprintFuncArguments &args) const {
  return RDKit::Shared::FingerprintAssembly::sparseFingerprint<OutputType>(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t size) {
        return getFingerprintHelper(mol, helperArgs, size);
      },
      mol.getNumAtoms(), args, *dp_fingerprintArguments,
      dp_atomEnvironmentGenerator->getResultSize());
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<std::uint32_t>>
FingerprintGenerator<OutputType>::getCountFingerprint(
    const RDMol &mol, FingerprintFuncArguments &args) const {
  return RDKit::Shared::FingerprintAssembly::countFingerprint(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t size) {
        return getFingerprintHelper(mol, helperArgs, size);
      },
      args, *dp_fingerprintArguments);
}

template <typename OutputType>
std::unique_ptr<ExplicitBitVect>
FingerprintGenerator<OutputType>::getFingerprint(
    const RDMol &mol, FingerprintFuncArguments &args) const {
  return RDKit::Shared::FingerprintAssembly::bitFingerprint<OutputType>(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t size) {
        return getFingerprintHelper(mol, helperArgs, size);
      },
      mol.getNumAtoms(), args, *dp_fingerprintArguments);
}

template <typename OutputType>
std::vector<std::unique_ptr<ExplicitBitVect>>
FingerprintGenerator<OutputType>::getFingerprints(
    const std::vector<const RDMol *> &mols, int numThreads) const {
  return RDKit::Shared::FingerprintAssembly::mtgetFingerprints<
      ExplicitBitVect>(
      [&](const RDMol &mol, FingerprintFuncArguments &args) {
        return getFingerprint(mol, args);
      },
      mols, numThreads);
}

template <typename OutputType>
std::vector<std::unique_ptr<SparseBitVect>>
FingerprintGenerator<OutputType>::getSparseFingerprints(
    const std::vector<const RDMol *> &mols, int numThreads) const {
  return RDKit::Shared::FingerprintAssembly::mtgetFingerprints<SparseBitVect>(
      [&](const RDMol &mol, FingerprintFuncArguments &args) {
        return getSparseFingerprint(mol, args);
      },
      mols, numThreads);
}

template <typename OutputType>
std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
FingerprintGenerator<OutputType>::getCountFingerprints(
    const std::vector<const RDMol *> &mols, int numThreads) const {
  return RDKit::Shared::FingerprintAssembly::mtgetFingerprints<
      SparseIntVect<std::uint32_t>>(
      [&](const RDMol &mol, FingerprintFuncArguments &args) {
        return getCountFingerprint(mol, args);
      },
      mols, numThreads);
}

template <typename OutputType>
std::vector<std::unique_ptr<SparseIntVect<OutputType>>>
FingerprintGenerator<OutputType>::getSparseCountFingerprints(
    const std::vector<const RDMol *> &mols, int numThreads) const {
  return RDKit::Shared::FingerprintAssembly::mtgetFingerprints<
      SparseIntVect<OutputType>>(
      [&](const RDMol &mol, FingerprintFuncArguments &args) {
        return getSparseCountFingerprint(mol, args);
      },
      mols, numThreads);
}

template class FingerprintGenerator<std::uint32_t>;
template class FingerprintGenerator<std::uint64_t>;

namespace {
//! A generator of the given type with its default arguments. \c function
//! names the caller in the exception for an unknown type.
std::unique_ptr<FingerprintGenerator<std::uint64_t>> defaultGenerator(
    FPType fpType, const char *function) {
  switch (fpType) {
    case FPType::AtomPairFP:
      return AtomPair::getAtomPairGenerator<std::uint64_t>();
    case FPType::MorganFP:
      return MorganFingerprint::getMorganGenerator<std::uint64_t>(2);
    case FPType::RDKitFP:
      return RDKitFP::getRDKitFPGenerator<std::uint64_t>();
    case FPType::TopologicalTorsionFP:
      return TopologicalTorsion::getTopologicalTorsionGenerator<
          std::uint64_t>();
  }
  throw UnimplementedFPException(
      std::string("Fingerprint type not implemented for ") + function);
}
}  // namespace

std::unique_ptr<SparseIntVect<std::uint64_t>> getSparseCountFP(
    const RDMol &mol, FPType fpType) {
  return defaultGenerator(fpType, "getSparseCountFP")
      ->getSparseCountFingerprint(mol);
}

std::unique_ptr<SparseBitVect> getSparseFP(const RDMol &mol, FPType fpType) {
  return defaultGenerator(fpType, "getSparseFP")->getSparseFingerprint(mol);
}

std::unique_ptr<SparseIntVect<std::uint32_t>> getCountFP(const RDMol &mol,
                                                         FPType fpType) {
  return defaultGenerator(fpType, "getCountFP")->getCountFingerprint(mol);
}

std::unique_ptr<ExplicitBitVect> getFP(const RDMol &mol, FPType fpType) {
  return defaultGenerator(fpType, "getFP")->getFingerprint(mol);
}

std::vector<std::unique_ptr<SparseIntVect<std::uint64_t>>>
getSparseCountFPBulk(const std::vector<const RDMol *> &mols, FPType fpType) {
  return defaultGenerator(fpType, "getSparseCountFP")
      ->getSparseCountFingerprints(mols);
}

std::vector<std::unique_ptr<SparseBitVect>> getSparseFPBulk(
    const std::vector<const RDMol *> &mols, FPType fpType) {
  return defaultGenerator(fpType, "getSparseFP")->getSparseFingerprints(mols);
}

std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>> getCountFPBulk(
    const std::vector<const RDMol *> &mols, FPType fpType) {
  return defaultGenerator(fpType, "getCountFP")->getCountFingerprints(mols);
}

std::vector<std::unique_ptr<ExplicitBitVect>> getFPBulk(
    const std::vector<const RDMol *> &mols, FPType fpType) {
  return defaultGenerator(fpType, "getFP")->getFingerprints(mols);
}

}  // namespace RDKit::v2
