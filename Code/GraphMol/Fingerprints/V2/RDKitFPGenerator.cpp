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
#include <GraphMol/Subgraphs/V2/Subgraphs.h>
#include <GraphMol/Fingerprints/V2/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/Shared/RDKitFPGenerator.h>
#include <RDGeneral/Invariant.h>

#include <limits>
#include <string>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit::v2::RDKitFP {

std::vector<std::uint32_t> RDKitFPAtomInvGenerator::getAtomInvariants(
    const RDMol &mol) const {
  std::vector<std::uint32_t> invariants;
  RDKit::Shared::RDKitFingerprint::defaultAtomInvariants(mol, invariants);
  return invariants;
}

std::string RDKitFPAtomInvGenerator::infoString() const {
  return "RDKitFPAtomInvGenerator";
}

void RDKitFPAtomInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "RDKitFPAtomInvGenerator");
}

std::unique_ptr<AtomInvariantsGenerator> RDKitFPAtomInvGenerator::clone()
    const {
  return std::make_unique<RDKitFPAtomInvGenerator>();
}

template <typename OutputType>
OutputType RDKitFPAtomEnv<OutputType>::getBitId(
    FingerprintArguments *, const std::vector<std::uint32_t> *,
    const std::vector<std::uint32_t> *, AdditionalOutput *, const bool,
    const std::uint64_t) const {
  return d_bitId;
}

template <typename OutputType>
void RDKitFPAtomEnv<OutputType>::updateAdditionalOutput(
    AdditionalOutput *additionalOutput, std::uint64_t bitId) const {
  PRECONDITION(additionalOutput, "bad output pointer");
  RDKit::Shared::RDKitFingerprint::updateAdditionalOutput(
      additionalOutput, bitId, d_atomsInPath, d_bondPath);
}

template <typename OutputType>
std::vector<std::unique_ptr<AtomEnvironment<OutputType>>>
RDKitFPEnvGenerator<OutputType>::getEnvironments(
    const RDMol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *ignoreAtoms,
    int,                       // confId
    const AdditionalOutput *,  // additionalOutput
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *,  // bondInvariants
    bool                                 // hashResults
) const {
  using Environment = std::unique_ptr<AtomEnvironment<OutputType>>;
  return RDKit::Shared::RDKitFingerprint::getEnvironments<OutputType,
                                                          Environment>(
      mol, arguments, fromAtoms, ignoreAtoms, atomInvariants,
      [](OutputType bitId, const boost::dynamic_bitset<> &atomsInPath,
         const INT_VECT &path) -> Environment {
        return std::make_unique<RDKitFPAtomEnv<OutputType>>(
            bitId, atomsInPath, path);
      });
}

template <typename OutputType>
std::string RDKitFPEnvGenerator<OutputType>::infoString() const {
  return "RDKitFPEnvGenerator";
}

template <typename OutputType>
void RDKitFPEnvGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "RDKitFPEnvGenerator");
}

template <typename OutputType>
OutputType RDKitFPEnvGenerator<OutputType>::getResultSize() const {
  return std::numeric_limits<OutputType>::max();
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getRDKitFPGenerator(
    const RDKitFPArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator) {
  std::unique_ptr<AtomInvariantsGenerator> atomInvariants =
      atomInvariantsGenerator ? atomInvariantsGenerator->clone()
                              : std::make_unique<RDKitFPAtomInvGenerator>();
  return std::make_unique<FingerprintGenerator<OutputType>>(
      std::make_unique<RDKitFPEnvGenerator<OutputType>>(),
      std::make_unique<RDKitFPArguments>(args), std::move(atomInvariants));
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getRDKitFPGenerator(
    unsigned int minPath, unsigned int maxPath, bool useHs, bool branchedPaths,
    bool useBondOrder, const AtomInvariantsGenerator *atomInvariantsGenerator,
    bool countSimulation, std::vector<std::uint32_t> countBounds,
    std::uint32_t fpSize, std::uint32_t numBitsPerFeature) {
  RDKitFPArguments arguments(minPath, maxPath, useHs, branchedPaths,
                             useBondOrder, countSimulation,
                             std::move(countBounds), fpSize,
                             numBitsPerFeature);
  return getRDKitFPGenerator<OutputType>(arguments, atomInvariantsGenerator);
}

template class RDKitFPAtomEnv<std::uint32_t>;
template class RDKitFPAtomEnv<std::uint64_t>;
template class RDKitFPEnvGenerator<std::uint32_t>;
template class RDKitFPEnvGenerator<std::uint64_t>;

template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint32_t>>
    getRDKitFPGenerator(const RDKitFPArguments &,
                        const AtomInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getRDKitFPGenerator(const RDKitFPArguments &,
                        const AtomInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint32_t>>
    getRDKitFPGenerator(unsigned int, unsigned int, bool, bool, bool,
                        const AtomInvariantsGenerator *, bool,
                        std::vector<std::uint32_t>, std::uint32_t,
                        std::uint32_t);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getRDKitFPGenerator(unsigned int, unsigned int, bool, bool, bool,
                        const AtomInvariantsGenerator *, bool,
                        std::vector<std::uint32_t>, std::uint32_t,
                        std::uint32_t);

}  // namespace RDKit::v2::RDKitFP
