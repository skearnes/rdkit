//
//  Copyright (C) 2018-2025 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <DataStructs/SparseIntVect.h>
#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/SparseBitVect.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/Shared/FingerprintGenerator.h>
#include <RDGeneral/hash/hash.hpp>
#include <cstdint>

#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <RDGeneral/RDThreads.h>
#ifdef RDK_BUILD_THREADSAFE_SSS
#include <thread>
#include <future>
#endif

namespace RDKit {

FingerprintArguments::FingerprintArguments(
    const bool countSimulation, const std::vector<std::uint32_t> countBounds,
    std::uint32_t fpSize, std::uint32_t numBitsPerFeature,
    bool includeChirality)
    : df_countSimulation(countSimulation),
      df_includeChirality(includeChirality),
      d_countBounds(countBounds),
      d_fpSize(fpSize),
      d_numBitsPerFeature(numBitsPerFeature) {
  PRECONDITION(!countSimulation || !countBounds.empty(),
               "bad count bounds provided");
  PRECONDITION(d_numBitsPerFeature > 0, "numBitsPerFeature must be >0");
}

std::string FingerprintArguments::commonArgumentsString() const {
  return "Common arguments : countSimulation=" +
         std::to_string(df_countSimulation) +
         " fpSize=" + std::to_string(d_fpSize) +
         " bitsPerFeature=" + std::to_string(d_numBitsPerFeature) +
         " includeChirality=" + std::to_string(df_includeChirality);
}

void FingerprintArguments::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("countSimulation", df_countSimulation);
  pt.put("fpSize", d_fpSize);
  pt.put("numBitsPerFeature", d_numBitsPerFeature);
  pt.put("includeChirality", df_includeChirality);

  boost::property_tree::ptree countBoundsNode;
  for (const auto &bound : d_countBounds) {
    boost::property_tree::ptree boundNode;
    boundNode.put("", bound);
    countBoundsNode.push_back(std::make_pair("", boundNode));
  }
  pt.add_child("countBounds", countBoundsNode);
}

void FingerprintArguments::fromJSON(const boost::property_tree::ptree &pt) {
  df_countSimulation = pt.get<bool>("countSimulation", df_countSimulation);
  d_fpSize = pt.get<std::uint32_t>("fpSize", d_fpSize);
  d_numBitsPerFeature =
      pt.get<std::uint32_t>("numBitsPerFeature", d_numBitsPerFeature);
  df_includeChirality = pt.get<bool>("includeChirality", df_includeChirality);

  d_countBounds.clear();
  auto countBoundsNode = pt.get_child_optional("countBounds");
  if (countBoundsNode) {
    for (const auto &boundNode : *countBoundsNode) {
      d_countBounds.push_back(boundNode.second.get_value<std::uint32_t>());
    }
  }
}

template <typename OutputType>
FingerprintGenerator<OutputType>::FingerprintGenerator(
    AtomEnvironmentGenerator<OutputType> *atomEnvironmentGenerator,
    FingerprintArguments *fingerprintArguments,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, bool ownsAtomInvGenerator,
    bool ownsBondInvGenerator)
    : df_ownsAtomInvGenerator(ownsAtomInvGenerator),
      df_ownsBondInvGenerator(ownsBondInvGenerator) {
  this->dp_atomEnvironmentGenerator = atomEnvironmentGenerator;
  this->dp_atomEnvironmentGenerator->dp_fingerprintArguments =
      fingerprintArguments;

  this->dp_fingerprintArguments = fingerprintArguments;
  this->dp_atomInvariantsGenerator = atomInvariantsGenerator;
  this->dp_bondInvariantsGenerator = bondInvariantsGenerator;
}

template FingerprintGenerator<std::uint32_t>::FingerprintGenerator(
    AtomEnvironmentGenerator<std::uint32_t> *atomEnvironmentGenerator,
    FingerprintArguments *fingerprintArguments,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, bool ownsAtomInvGenerator,
    bool ownsBondInvGenerator);

template FingerprintGenerator<std::uint64_t>::FingerprintGenerator(
    AtomEnvironmentGenerator<std::uint64_t> *atomEnvironmentGenerator,
    FingerprintArguments *fingerprintArguments,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, bool ownsAtomInvGenerator,
    bool ownsBondInvGenerator);

template <typename OutputType>
FingerprintGenerator<OutputType>::~FingerprintGenerator() {
  delete dp_atomEnvironmentGenerator;
  delete dp_fingerprintArguments;
  if (df_ownsAtomInvGenerator) {
    delete dp_atomInvariantsGenerator;
  }
  if (df_ownsBondInvGenerator) {
    delete dp_bondInvariantsGenerator;
  }
}

template FingerprintGenerator<std::uint32_t>::~FingerprintGenerator();

template FingerprintGenerator<std::uint64_t>::~FingerprintGenerator();

template std::string FingerprintGenerator<std::uint32_t>::infoString() const;

template std::string FingerprintGenerator<std::uint64_t>::infoString() const;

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

template RDKIT_FINGERPRINTS_EXPORT void FingerprintGenerator<
    std::uint32_t>::toJSON(boost::property_tree::ptree &pt) const;

template RDKIT_FINGERPRINTS_EXPORT void FingerprintGenerator<
    std::uint64_t>::toJSON(boost::property_tree::ptree &pt) const;

template <typename OutputType>
void FingerprintGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("name", "FingerprintGenerator");
  boost::property_tree::ptree argsNode;
  dp_fingerprintArguments->toJSON(argsNode);
  pt.add_child("fingerprintArguments", argsNode);
  boost::property_tree::ptree envGenNode;
  dp_atomEnvironmentGenerator->toJSON(envGenNode);
  pt.add_child("atomEnvironmentGenerator", envGenNode);
  if (dp_atomInvariantsGenerator) {
    boost::property_tree::ptree atomInvGenNode;
    dp_atomInvariantsGenerator->toJSON(atomInvGenNode);
    pt.add_child("atomInvariantsGenerator", atomInvGenNode);
  }
  if (dp_bondInvariantsGenerator) {
    boost::property_tree::ptree bondInvGenNode;
    dp_bondInvariantsGenerator->toJSON(bondInvGenNode);
    pt.add_child("bondInvariantsGenerator", bondInvGenNode);
  }
}

template void FingerprintGenerator<std::uint32_t>::fromJSON(
    const boost::property_tree::ptree &pt);
template void FingerprintGenerator<std::uint64_t>::fromJSON(
    const boost::property_tree::ptree &pt);
template <typename OutputType>
void FingerprintGenerator<OutputType>::fromJSON(
    const boost::property_tree::ptree &) {}

template RDKIT_FINGERPRINTS_EXPORT std::string generatorToJSON(
    const FingerprintGenerator<std::uint32_t> &generator);
template RDKIT_FINGERPRINTS_EXPORT std::string generatorToJSON(
    const FingerprintGenerator<std::uint64_t> &generator);

template <typename OutputType>
std::string generatorToJSON(const FingerprintGenerator<OutputType> &generator) {
  boost::property_tree::ptree pt;
  generator.toJSON(pt);
  std::ostringstream buf;
  boost::property_tree::write_json(buf, pt, false);
  auto str = buf.str();
  boost::algorithm::trim(str);
  return str;
}

std::unique_ptr<FingerprintGenerator<std::uint64_t>> generatorFromJSON(
    const std::string &json) {
  std::istringstream ss;
  ss.str(json);
  boost::property_tree::ptree pt;
  boost::property_tree::read_json(ss, pt);

  std::unique_ptr<AtomEnvironmentGenerator<std::uint64_t>> envGen;
  std::unique_ptr<FingerprintArguments> fpArgs;
  std::unique_ptr<AtomInvariantsGenerator> atomInvGen;
  std::unique_ptr<BondInvariantsGenerator> bondInvGen;

  auto fpArgsNode = pt.get_child_optional("fingerprintArguments");
  if (fpArgsNode) {
    auto typ = fpArgsNode->get_optional<std::string>("type");
    if (!typ) {
      throw ValueErrorException(
          "FingerprintArguments type not specified in JSON");
    }
    if (*typ == "MorganArguments") {
      fpArgs.reset(new MorganFingerprint::MorganArguments());
    } else if (*typ == "RDKitFPArguments") {
      fpArgs.reset(new RDKitFP::RDKitFPArguments());
    } else if (*typ == "AtomPairArguments") {
      fpArgs.reset(new AtomPair::AtomPairArguments());
    } else if (*typ == "TopologicalTorsionArguments") {
      fpArgs.reset(new TopologicalTorsion::TopologicalTorsionArguments());
    } else {
      throw ValueErrorException("Unknown FingerprintArguments type: " + *typ);
    }
    fpArgs->fromJSON(*fpArgsNode);
  }
  auto envGenNode = pt.get_child_optional("atomEnvironmentGenerator");
  if (envGenNode) {
    auto typ = envGenNode->get_optional<std::string>("type");
    if (!typ) {
      throw ValueErrorException(
          "AtomEnvironmentGenerator type not specified in JSON");
    }
    if (*typ == "MorganEnvGenerator") {
      envGen.reset(new MorganFingerprint::MorganEnvGenerator<std::uint64_t>());
    } else if (*typ == "RDKitFPEnvGenerator") {
      envGen.reset(new RDKitFP::RDKitFPEnvGenerator<std::uint64_t>());
    } else if (*typ == "AtomPairEnvGenerator") {
      envGen.reset(new AtomPair::AtomPairEnvGenerator<std::uint64_t>());
    } else if (*typ == "TopologicalTorsionEnvGenerator") {
      envGen.reset(new TopologicalTorsion::TopologicalTorsionEnvGenerator<
                   std::uint64_t>());
    } else {
      throw ValueErrorException("Unknown AtomEnvGenerator type: " + *typ);
    }
    envGen->fromJSON(*envGenNode);
  }
  auto atomInvGenNode = pt.get_child_optional("atomInvariantsGenerator");
  if (atomInvGenNode) {
    auto typ = atomInvGenNode->get_optional<std::string>("type");
    if (!typ) {
      throw ValueErrorException(
          "AtomInvariantsGenerator type not specified in JSON");
    }
    if (*typ == "MorganAtomInvGenerator") {
      atomInvGen.reset(new MorganFingerprint::MorganAtomInvGenerator());
    } else if (*typ == "MorganFeatureAtomInvGenerator") {
      atomInvGen.reset(new MorganFingerprint::MorganFeatureAtomInvGenerator());
    } else if (*typ == "RDKitFPAtomInvGenerator") {
      atomInvGen.reset(new RDKitFP::RDKitFPAtomInvGenerator());
    } else if (*typ == "AtomPairAtomInvGenerator") {
      atomInvGen.reset(new AtomPair::AtomPairAtomInvGenerator());
    } else {
      throw ValueErrorException("Unknown AtomInvariantsGenerator type: " +
                                *typ);
    }
    atomInvGen->fromJSON(*atomInvGenNode);
  }
  auto bondInvGenNode = pt.get_child_optional("bondInvariantsGenerator");
  if (bondInvGenNode) {
    auto typ = bondInvGenNode->get_optional<std::string>("type");
    if (!typ) {
      throw ValueErrorException(
          "BondInvariantsGenerator type not specified in JSON");
    }
    if (*typ == "MorganBondInvGenerator") {
      bondInvGen.reset(new MorganFingerprint::MorganBondInvGenerator());
    } else {
      throw ValueErrorException("Unknown BondInvariantsGenerator type: " +
                                *typ);
    }
    bondInvGen->fromJSON(*bondInvGenNode);
  }

  return std::make_unique<FingerprintGenerator<std::uint64_t>>(
      envGen.release(), fpArgs.release(),
      atomInvGen ? atomInvGen.release() : nullptr,
      bondInvGen ? bondInvGen.release() : nullptr, true, true);
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<OutputType>>
FingerprintGenerator<OutputType>::getFingerprintHelper(
    const ROMol &mol, FingerprintFuncArguments &args,
    const std::uint64_t fpSize) const {
  const ROMol *lmol = &mol;
  std::unique_ptr<ROMol> tmol;
  if (dp_fingerprintArguments->df_includeChirality &&
      !mol.hasProp(common_properties::_StereochemDone)) {
    tmol = std::unique_ptr<ROMol>(new ROMol(mol));
    MolOps::assignStereochemistry(*tmol);
    lmol = tmol.get();
  }
  return Shared::FingerprintAssembly::countEnvironments<OutputType>(
      mol, *lmol, args, fpSize, dp_fingerprintArguments,
      *dp_atomEnvironmentGenerator, dp_atomInvariantsGenerator,
      dp_bondInvariantsGenerator);
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<OutputType>>
FingerprintGenerator<OutputType>::getSparseCountFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const {
  return getFingerprintHelper(mol, args);
}

template <typename OutputType>
std::unique_ptr<SparseBitVect>
FingerprintGenerator<OutputType>::getSparseFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const {
  return Shared::FingerprintAssembly::sparseFingerprint<OutputType>(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t fpSize) {
        return getFingerprintHelper(mol, helperArgs, fpSize);
      },
      mol.getNumAtoms(), args, *dp_fingerprintArguments,
      dp_atomEnvironmentGenerator->getResultSize());
}

template <typename OutputType>
std::unique_ptr<SparseIntVect<std::uint32_t>>
FingerprintGenerator<OutputType>::getCountFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const {
  return Shared::FingerprintAssembly::countFingerprint(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t fpSize) {
        return getFingerprintHelper(mol, helperArgs, fpSize);
      },
      args, *dp_fingerprintArguments);
}

template <typename OutputType>
std::unique_ptr<ExplicitBitVect>
FingerprintGenerator<OutputType>::getFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const {
  return Shared::FingerprintAssembly::bitFingerprint<OutputType>(
      [&](FingerprintFuncArguments &helperArgs, std::uint64_t fpSize) {
        return getFingerprintHelper(mol, helperArgs, fpSize);
      },
      mol.getNumAtoms(), args, *dp_fingerprintArguments);
}

template <typename OutputType>
std::vector<std::unique_ptr<ExplicitBitVect>>
FingerprintGenerator<OutputType>::getFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const {
  auto fpfunc = [&](const ROMol &mol, FingerprintFuncArguments &args) {
    return this->getFingerprint(mol, args);
  };
  return Shared::FingerprintAssembly::mtgetFingerprints<ExplicitBitVect>(
      fpfunc, mols, numThreads);
}

template <typename OutputType>
std::vector<std::unique_ptr<SparseBitVect>>
FingerprintGenerator<OutputType>::getSparseFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const {
  auto fpfunc = [&](const ROMol &mol, FingerprintFuncArguments &args) {
    return this->getSparseFingerprint(mol, args);
  };
  return Shared::FingerprintAssembly::mtgetFingerprints<SparseBitVect>(
      fpfunc, mols, numThreads);
}

template <typename OutputType>
std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
FingerprintGenerator<OutputType>::getCountFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const {
  auto fpfunc = [&](const ROMol &mol, FingerprintFuncArguments &args) {
    return this->getCountFingerprint(mol, args);
  };
  return Shared::FingerprintAssembly::mtgetFingerprints<
      SparseIntVect<std::uint32_t>>(fpfunc, mols, numThreads);
}

template <typename OutputType>
std::vector<std::unique_ptr<SparseIntVect<OutputType>>>
FingerprintGenerator<OutputType>::getSparseCountFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const {
  auto fpfunc = [&](const ROMol &mol, FingerprintFuncArguments &args) {
    return this->getSparseCountFingerprint(mol, args);
  };
  return Shared::FingerprintAssembly::mtgetFingerprints<
      SparseIntVect<OutputType>>(fpfunc, mols, numThreads);
}

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<SparseIntVect<std::uint32_t>>
FingerprintGenerator<std::uint32_t>::getSparseCountFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<SparseIntVect<std::uint64_t>>
FingerprintGenerator<std::uint64_t>::getSparseCountFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<SparseBitVect>
FingerprintGenerator<std::uint32_t>::getSparseFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<SparseBitVect>
FingerprintGenerator<std::uint64_t>::getSparseFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<SparseIntVect<std::uint32_t>>
FingerprintGenerator<std::uint32_t>::getCountFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<SparseIntVect<std::uint32_t>>
FingerprintGenerator<std::uint64_t>::getCountFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<ExplicitBitVect>
FingerprintGenerator<std::uint32_t>::getFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::unique_ptr<ExplicitBitVect>
FingerprintGenerator<std::uint64_t>::getFingerprint(
    const ROMol &mol, FingerprintFuncArguments &args) const;

template RDKIT_FINGERPRINTS_EXPORT std::vector<std::unique_ptr<ExplicitBitVect>>
FingerprintGenerator<std::uint32_t>::getFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT std::vector<std::unique_ptr<ExplicitBitVect>>
FingerprintGenerator<std::uint64_t>::getFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT std::vector<std::unique_ptr<SparseBitVect>>
FingerprintGenerator<std::uint32_t>::getSparseFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT std::vector<std::unique_ptr<SparseBitVect>>
FingerprintGenerator<std::uint64_t>::getSparseFingerprints(
    const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT
    std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
    FingerprintGenerator<std::uint32_t>::getCountFingerprints(
        const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT
    std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
    FingerprintGenerator<std::uint64_t>::getCountFingerprints(
        const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT
    std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
    FingerprintGenerator<std::uint32_t>::getSparseCountFingerprints(
        const std::vector<const ROMol *> &mols, int numThreads) const;

template RDKIT_FINGERPRINTS_EXPORT
    std::vector<std::unique_ptr<SparseIntVect<std::uint64_t>>>
    FingerprintGenerator<std::uint64_t>::getSparseCountFingerprints(
        const std::vector<const ROMol *> &mols, int numThreads) const;

SparseIntVect<std::uint64_t> *getSparseCountFP(const ROMol &mol,
                                               FPType fPType) {
  std::vector<const ROMol *> tempVect(1, &mol);
  return (*getSparseCountFPBulk(tempVect, fPType))[0];
}

SparseBitVect *getSparseFP(const ROMol &mol, FPType fPType) {
  std::vector<const ROMol *> tempVect(1, &mol);
  return (*getSparseFPBulk(tempVect, fPType))[0];
}

SparseIntVect<std::uint32_t> *getCountFP(const ROMol &mol, FPType fPType) {
  std::vector<const ROMol *> tempVect(1, &mol);
  return (*getCountFPBulk(tempVect, fPType))[0];
}

ExplicitBitVect *getFP(const ROMol &mol, FPType fPType) {
  std::vector<const ROMol *> tempVect(1, &mol);
  return (*getFPBulk(tempVect, fPType))[0];
}

std::vector<SparseIntVect<std::uint64_t> *> *getSparseCountFPBulk(
    const std::vector<const ROMol *> molVector, FPType fPType) {
  FingerprintGenerator<std::uint64_t> *generator = nullptr;
  switch (fPType) {
    case FPType::AtomPairFP: {
      generator = AtomPair::getAtomPairGenerator<std::uint64_t>();
      break;
    }
    case FPType::MorganFP: {
      generator = MorganFingerprint::getMorganGenerator<std::uint64_t>(2);
      break;
    }
    case FPType::RDKitFP: {
      generator = RDKitFP::getRDKitFPGenerator<std::uint64_t>();
      break;
    }
    case FPType::TopologicalTorsionFP: {
      generator =
          TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>();
      break;
    }
    default: {
      throw UnimplementedFPException(
          "Fingerprint type not implemented for getSparseCountFP");
    }
  }
  auto *res = new std::vector<SparseIntVect<std::uint64_t> *>();

  for (const auto *mol : molVector) {
    res->push_back(generator->getSparseCountFingerprint(*mol));
  }

  delete generator;
  return res;
}

std::vector<SparseBitVect *> *getSparseFPBulk(
    const std::vector<const ROMol *> molVector, FPType fPType) {
  FingerprintGenerator<std::uint64_t> *generator = nullptr;
  switch (fPType) {
    case FPType::AtomPairFP: {
      generator = AtomPair::getAtomPairGenerator<std::uint64_t>();
      break;
    }
    case FPType::MorganFP: {
      generator = MorganFingerprint::getMorganGenerator<std::uint64_t>(2);
      break;
    }
    case FPType::RDKitFP: {
      generator = RDKitFP::getRDKitFPGenerator<std::uint64_t>();
      break;
    }
    case FPType::TopologicalTorsionFP: {
      generator =
          TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>();
      break;
    }
    default: {
      throw UnimplementedFPException(
          "Fingerprint type not implemented for getSparseFP");
    }
  }
  auto *res = new std::vector<SparseBitVect *>();

  for (const auto *mol : molVector) {
    res->push_back(generator->getSparseFingerprint(*mol));
  }

  delete generator;
  return res;
}

std::vector<SparseIntVect<std::uint32_t> *> *getCountFPBulk(
    const std::vector<const ROMol *> molVector, FPType fPType) {
  FingerprintGenerator<std::uint64_t> *generator = nullptr;
  switch (fPType) {
    case FPType::AtomPairFP: {
      generator = AtomPair::getAtomPairGenerator<std::uint64_t>();
      break;
    }
    case FPType::MorganFP: {
      generator = MorganFingerprint::getMorganGenerator<std::uint64_t>(2);
      break;
    }
    case FPType::RDKitFP: {
      generator = RDKitFP::getRDKitFPGenerator<std::uint64_t>();
      break;
    }
    case FPType::TopologicalTorsionFP: {
      generator =
          TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>();
      break;
    }
    default: {
      throw UnimplementedFPException(
          "Fingerprint type not implemented for getCountFP");
    }
  }
  auto *res = new std::vector<SparseIntVect<std::uint32_t> *>();

  for (const auto *mol : molVector) {
    res->push_back(generator->getCountFingerprint(*mol));
  }

  delete generator;
  return res;
}

std::vector<ExplicitBitVect *> *getFPBulk(
    const std::vector<const ROMol *> molVector, FPType fPType) {
  FingerprintGenerator<std::uint64_t> *generator = nullptr;
  switch (fPType) {
    case FPType::AtomPairFP: {
      generator = AtomPair::getAtomPairGenerator<std::uint64_t>();
      break;
    }
    case FPType::MorganFP: {
      generator = MorganFingerprint::getMorganGenerator<std::uint64_t>(2);
      break;
    }
    case FPType::RDKitFP: {
      generator = RDKitFP::getRDKitFPGenerator<std::uint64_t>();
      break;
    }
    case FPType::TopologicalTorsionFP: {
      generator =
          TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>();
      break;
    }
    default: {
      throw UnimplementedFPException(
          "Fingerprint type not implemented for getFP");
    }
  }
  auto *res = new std::vector<ExplicitBitVect *>();

  for (const auto *mol : molVector) {
    res->push_back(generator->getFingerprint(*mol));
  }

  delete generator;
  return res;
}

}  // namespace RDKit
