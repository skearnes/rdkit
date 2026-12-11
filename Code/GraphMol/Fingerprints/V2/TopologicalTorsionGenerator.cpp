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
#include <GraphMol/Fingerprints/V2/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/TopologicalTorsionGenerator.h>
#include <GraphMol/Fingerprints/Shared/TopologicalTorsionGenerator.h>
#include <RDGeneral/Invariant.h>

#include <string>
#include <utility>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit::v2::TopologicalTorsion {

template <typename OutputType>
OutputType TopologicalTorsionAtomEnv<OutputType>::getBitId(
    FingerprintArguments *, const std::vector<std::uint32_t> *,
    const std::vector<std::uint32_t> *, AdditionalOutput *, const bool,
    const std::uint64_t) const {
  return d_bitId;
}

template <typename OutputType>
void TopologicalTorsionAtomEnv<OutputType>::updateAdditionalOutput(
    AdditionalOutput *additionalOutput, std::uint64_t bitId) const {
  PRECONDITION(additionalOutput, "bad output pointer");
  RDKit::Shared::TopologicalTorsionFingerprint::updateAdditionalOutput(
      additionalOutput, bitId, d_atomPath);
}

template <typename OutputType>
std::vector<std::unique_ptr<AtomEnvironment<OutputType>>>
TopologicalTorsionEnvGenerator<OutputType>::getEnvironments(
    const RDMol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *ignoreAtoms,
    int,                       // confId
    const AdditionalOutput *,  // additionalOutput
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *,  // bondInvariants
    bool hashResults) const {
  using Environment = std::unique_ptr<AtomEnvironment<OutputType>>;
  return RDKit::Shared::TopologicalTorsionFingerprint::getEnvironments<
      OutputType, Environment>(
      mol, arguments, fromAtoms, ignoreAtoms, atomInvariants, hashResults,
      [](OutputType bitId, const INT_VECT &path) -> Environment {
        return std::make_unique<TopologicalTorsionAtomEnv<OutputType>>(bitId,
                                                                       path);
      });
}

template <typename OutputType>
std::string TopologicalTorsionEnvGenerator<OutputType>::infoString() const {
  return "TopologicalTorsionEnvGenerator";
}

template <typename OutputType>
void TopologicalTorsionEnvGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "TopologicalTorsionEnvGenerator");
}

template <typename OutputType>
OutputType TopologicalTorsionEnvGenerator<OutputType>::getResultSize() const {
  using namespace RDKit::AtomPairs;
  const auto *arguments = dynamic_cast<const TopologicalTorsionArguments *>(
      this->dp_fingerprintArguments);
  PRECONDITION(arguments, "bad arguments type");
  OutputType result = 1;
  return result << (arguments->d_torsionAtomCount *
                    (codeSize +
                     (arguments->df_includeChirality ? numChiralBits : 0)));
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>>
getTopologicalTorsionGenerator(
    const TopologicalTorsionArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator) {
  std::unique_ptr<AtomInvariantsGenerator> atomInvariants =
      atomInvariantsGenerator
          ? atomInvariantsGenerator->clone()
          : std::make_unique<AtomPair::AtomPairAtomInvGenerator>(
                args.df_includeChirality, true);
  return std::make_unique<FingerprintGenerator<OutputType>>(
      std::make_unique<TopologicalTorsionEnvGenerator<OutputType>>(),
      std::make_unique<TopologicalTorsionArguments>(args),
      std::move(atomInvariants));
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>>
getTopologicalTorsionGenerator(
    bool includeChirality, std::uint32_t torsionAtomCount,
    const AtomInvariantsGenerator *atomInvariantsGenerator,
    bool countSimulation, std::uint32_t fpSize,
    std::vector<std::uint32_t> countBounds) {
  TopologicalTorsionArguments arguments(includeChirality, torsionAtomCount,
                                        countSimulation, std::move(countBounds),
                                        fpSize);
  return getTopologicalTorsionGenerator<OutputType>(arguments,
                                                    atomInvariantsGenerator);
}

template class TopologicalTorsionAtomEnv<std::uint64_t>;
template class TopologicalTorsionEnvGenerator<std::uint64_t>;

template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getTopologicalTorsionGenerator(const TopologicalTorsionArguments &,
                                   const AtomInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getTopologicalTorsionGenerator(bool, std::uint32_t,
                                   const AtomInvariantsGenerator *, bool,
                                   std::uint32_t, std::vector<std::uint32_t>);

}  // namespace RDKit::v2::TopologicalTorsion
