//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/CIPLabeler/V2/CIPLabeler.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/V2/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/MorganGenerator.h>
#include <GraphMol/Fingerprints/V2/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/V2/TopologicalTorsionGenerator.h>
#include <GraphMol/Fingerprints/Shared/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/Shared/FingerprintJSON.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <optional>
#include <utility>

namespace RDKit::v2 {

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
void FingerprintGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  RDKit::Shared::FingerprintJSON::generatorToJSON(
      pt, *dp_fingerprintArguments, *dp_atomEnvironmentGenerator,
      dp_atomInvariantsGenerator.get(), dp_bondInvariantsGenerator.get());
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<OutputType>>
FingerprintGenerator<OutputType>::getFingerprintHelper(
    const RDMol &mol, FingerprintFuncArguments &args,
    std::uint64_t fpSize) const {
  // As v1 does, the environments read a copy with the stereochemistry
  // assigned. v1's Morgan labels that copy when it reaches it; v2's
  // environment generators take a const molecule, so the copy is labeled
  // here.
  std::optional<RDMol> assigned;
  const RDMol *envMol = &mol;
  if (dp_fingerprintArguments->df_includeChirality &&
      !mol.getIsStereochemDone()) {
    assigned.emplace(mol);
    MolOps::assignStereochemistry(*assigned);
    if (!assigned->hasProp(common_properties::_CIPComputedToken)) {
      CIPLabeler::assignCIPLabels(*assigned);
    }
    envMol = &*assigned;
  }
  return RDKit::Shared::FingerprintAssembly::countEnvironments<OutputType>(
      mol, *envMol, args, fpSize, dp_fingerprintArguments.get(),
      *dp_atomEnvironmentGenerator, dp_atomInvariantsGenerator.get(),
      dp_bondInvariantsGenerator.get());
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<OutputType>>
FingerprintGenerator<OutputType>::getSparseCountFingerprint(
    const RDMol &mol, FingerprintFuncArguments args) const {
  return getFingerprintHelper(mol, args);
}

template <typename OutputType>
std::unique_ptr<SparseBitVect>
FingerprintGenerator<OutputType>::getSparseFingerprint(
    const RDMol &mol, FingerprintFuncArguments args) const {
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
    const RDMol &mol, FingerprintFuncArguments args) const {
  return RDKit::Shared::FingerprintAssembly::countFingerprint(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t size) {
        return getFingerprintHelper(mol, helperArgs, size);
      },
      args, *dp_fingerprintArguments);
}

template <typename OutputType>
std::unique_ptr<ExplicitBitVect>
FingerprintGenerator<OutputType>::getFingerprint(
    const RDMol &mol, FingerprintFuncArguments args) const {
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

template <typename OutputType>
std::string generatorToJSON(const FingerprintGenerator<OutputType> &generator) {
  boost::property_tree::ptree pt;
  generator.toJSON(pt);
  return RDKit::Shared::FingerprintJSON::toString(pt);
}

template RDKIT_FINGERPRINTSV2_EXPORT std::string generatorToJSON(
    const FingerprintGenerator<std::uint32_t> &generator);
template RDKIT_FINGERPRINTSV2_EXPORT std::string generatorToJSON(
    const FingerprintGenerator<std::uint64_t> &generator);

namespace {
std::unique_ptr<AtomEnvironmentGenerator<std::uint64_t>> envGeneratorNamed(
    const std::string &type) {
  if (type == "MorganEnvGenerator") {
    return std::make_unique<
        MorganFingerprint::MorganEnvGenerator<std::uint64_t>>();
  } else if (type == "RDKitFPEnvGenerator") {
    return std::make_unique<RDKitFP::RDKitFPEnvGenerator<std::uint64_t>>();
  } else if (type == "AtomPairEnvGenerator") {
    return std::make_unique<AtomPair::AtomPairEnvGenerator<std::uint64_t>>();
  } else if (type == "TopologicalTorsionEnvGenerator") {
    return std::make_unique<
        TopologicalTorsion::TopologicalTorsionEnvGenerator<std::uint64_t>>();
  }
  return nullptr;
}

std::unique_ptr<AtomInvariantsGenerator> atomInvGeneratorNamed(
    const std::string &type) {
  if (type == "MorganAtomInvGenerator") {
    return std::make_unique<MorganFingerprint::MorganAtomInvGenerator>();
  } else if (type == "MorganFeatureAtomInvGenerator") {
    throw ValueErrorException(
        "Morgan's feature invariants need substructure matching, which v2 "
        "does not have yet");
  } else if (type == "RDKitFPAtomInvGenerator") {
    return std::make_unique<RDKitFP::RDKitFPAtomInvGenerator>();
  } else if (type == "AtomPairAtomInvGenerator") {
    return std::make_unique<AtomPair::AtomPairAtomInvGenerator>();
  }
  return nullptr;
}

std::unique_ptr<BondInvariantsGenerator> bondInvGeneratorNamed(
    const std::string &type) {
  if (type == "MorganBondInvGenerator") {
    return std::make_unique<MorganFingerprint::MorganBondInvGenerator>();
  }
  return nullptr;
}
}  // namespace

std::unique_ptr<FingerprintGenerator<std::uint64_t>> generatorFromJSON(
    const std::string &json) {
  auto parts = RDKit::Shared::FingerprintJSON::partsFromJSON<
      AtomEnvironmentGenerator<std::uint64_t>, AtomInvariantsGenerator,
      BondInvariantsGenerator>(json, envGeneratorNamed, atomInvGeneratorNamed,
                               bondInvGeneratorNamed);
  if (!parts.arguments) {
    throw ValueErrorException(
        "FingerprintGenerator JSON has no fingerprintArguments");
  }
  if (!parts.envGenerator) {
    throw ValueErrorException(
        "FingerprintGenerator JSON has no atomEnvironmentGenerator");
  }
  return std::make_unique<FingerprintGenerator<std::uint64_t>>(
      std::move(parts.envGenerator), std::move(parts.arguments),
      std::move(parts.atomInvGenerator), std::move(parts.bondInvGenerator));
}

namespace {
//! A generator of the given type with its default arguments. \c function
//! names the caller in the exception for an unknown type.
std::unique_ptr<FingerprintGenerator<std::uint64_t>> defaultGenerator(
    FPType fpType, const char *function) {
  switch (fpType) {
    case FPType::AtomPairFP:
      return AtomPair::getAtomPairGenerator<std::uint64_t>(
          AtomPair::AtomPairArguments());
    case FPType::MorganFP:
      return MorganFingerprint::getMorganGenerator<std::uint64_t>(
          MorganFingerprint::MorganArguments(2));
    case FPType::RDKitFP:
      return RDKitFP::getRDKitFPGenerator<std::uint64_t>(
          RDKitFP::RDKitFPArguments());
    case FPType::TopologicalTorsionFP:
      return TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>(
          TopologicalTorsion::TopologicalTorsionArguments());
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
