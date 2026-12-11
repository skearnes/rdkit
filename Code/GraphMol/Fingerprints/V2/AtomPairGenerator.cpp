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
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Fingerprints/V2/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/CIPLabels.h>
#include <GraphMol/Fingerprints/Shared/AtomPairGenerator.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <string>
#include <utility>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit::v2::AtomPair {

std::vector<std::uint32_t> AtomPairAtomInvGenerator::getAtomInvariants(
    const RDMol &mol) const {
  std::vector<std::uint32_t> invariants(mol.getNumAtoms());
  std::string cipCode;
  const RDKit::Shared::MolHandle molecule(mol);
  for (atomindex_t i = 0; i < mol.getNumAtoms(); ++i) {
    const auto atom = molecule.getAtomWithIdx(i);
    if (df_includeChirality) {
      // v1 assigns the labels with CIPLabeler on reaching a chiral atom.
      if (atom.getChiralTag() != Atom::CHI_UNSPECIFIED) {
        detail::requireCIPLabels(mol);
      }
      cipCode = detail::atomCIPCode(mol, i);
    }
    invariants[i] = RDKit::Shared::AtomPairFingerprint::atomCode(
                        atom.getDegree(), numPiElectrons(mol, i),
                        static_cast<unsigned int>(atom.getAtomicNum()), 0,
                        df_includeChirality, cipCode) -
                    (df_topologicalTorsionCorrection ? 2 : 0);
  }
  return invariants;
}

std::string AtomPairAtomInvGenerator::infoString() const {
  return "AtomPairInvariantGenerator topologicalTorsionCorrection=" +
         std::to_string(df_topologicalTorsionCorrection);
}

void AtomPairAtomInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "AtomPairAtomInvGenerator");
  pt.put("includeChirality", df_includeChirality);
  pt.put("topologicalTorsionCorrection", df_topologicalTorsionCorrection);
}

void AtomPairAtomInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_includeChirality = pt.get<bool>("includeChirality", df_includeChirality);
  df_topologicalTorsionCorrection = pt.get<bool>(
      "topologicalTorsionCorrection", df_topologicalTorsionCorrection);
}

std::unique_ptr<AtomInvariantsGenerator> AtomPairAtomInvGenerator::clone()
    const {
  return std::make_unique<AtomPairAtomInvGenerator>(
      df_includeChirality, df_topologicalTorsionCorrection);
}

template <typename OutputType>
OutputType AtomPairAtomEnv<OutputType>::getBitId(
    FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *,  // bondInvariants
    AdditionalOutput *,                  // additionalOutput
    const bool hashResults,
    const std::uint64_t  // fpSize
) const {
  return RDKit::Shared::AtomPairFingerprint::getBitId<OutputType>(
      arguments, atomInvariants, d_atomIdFirst, d_atomIdSecond, d_distance,
      hashResults);
}

template <typename OutputType>
void AtomPairAtomEnv<OutputType>::updateAdditionalOutput(
    AdditionalOutput *additionalOutput, std::uint64_t bitId) const {
  PRECONDITION(additionalOutput, "bad output pointer");
  RDKit::Shared::AtomPairFingerprint::updateAdditionalOutput(
      additionalOutput, bitId, d_atomIdFirst, d_atomIdSecond);
}

template <typename OutputType>
std::vector<std::unique_ptr<AtomEnvironment<OutputType>>>
AtomPairEnvGenerator<OutputType>::getEnvironments(
    const RDMol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *ignoreAtoms, int confId,
    const AdditionalOutput *additionalOutput,
    const std::vector<std::uint32_t> *,  // atomInvariants
    const std::vector<std::uint32_t> *,  // bondInvariants
    bool                                 // hashResults
) const {
  using Environment = std::unique_ptr<AtomEnvironment<OutputType>>;
  return RDKit::Shared::AtomPairFingerprint::getEnvironments<OutputType,
                                                             Environment>(
      mol, arguments, fromAtoms, ignoreAtoms, additionalOutput,
      [&mol, confId](bool use2D) {
        return use2D ? MolOps::getDistanceMat(mol)
                     : MolOps::get3DDistanceMat(mol, confId);
      },
      [](unsigned int first, unsigned int second,
         unsigned int distance) -> Environment {
        return std::make_unique<AtomPairAtomEnv<OutputType>>(first, second,
                                                             distance);
      });
}

template <typename OutputType>
std::string AtomPairEnvGenerator<OutputType>::infoString() const {
  return "AtomPairEnvironmentGenerator";
}

template <typename OutputType>
void AtomPairEnvGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "AtomPairEnvGenerator");
}

template <typename OutputType>
OutputType AtomPairEnvGenerator<OutputType>::getResultSize() const {
  using namespace RDKit::AtomPairs;
  OutputType result = 1;
  return result << (numAtomPairFingerprintBits +
                    2 * (this->dp_fingerprintArguments->df_includeChirality
                             ? numChiralBits
                             : 0));
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getAtomPairGenerator(
    const AtomPairArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator) {
  std::unique_ptr<AtomInvariantsGenerator> atomInvariants =
      atomInvariantsGenerator
          ? atomInvariantsGenerator->clone()
          : std::make_unique<AtomPairAtomInvGenerator>(
                args.df_includeChirality);
  return std::make_unique<FingerprintGenerator<OutputType>>(
      std::make_unique<AtomPairEnvGenerator<OutputType>>(),
      std::make_unique<AtomPairArguments>(args), std::move(atomInvariants));
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getAtomPairGenerator(
    unsigned int minDistance, unsigned int maxDistance, bool includeChirality,
    bool use2D, const AtomInvariantsGenerator *atomInvariantsGenerator,
    bool useCountSimulation, std::uint32_t fpSize,
    std::vector<std::uint32_t> countBounds) {
  AtomPairArguments arguments(useCountSimulation, includeChirality, use2D,
                              minDistance, maxDistance, std::move(countBounds),
                              fpSize);
  return getAtomPairGenerator<OutputType>(arguments, atomInvariantsGenerator);
}

template class AtomPairAtomEnv<std::uint32_t>;
template class AtomPairAtomEnv<std::uint64_t>;
template class AtomPairEnvGenerator<std::uint32_t>;
template class AtomPairEnvGenerator<std::uint64_t>;

template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint32_t>>
    getAtomPairGenerator(const AtomPairArguments &,
                         const AtomInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getAtomPairGenerator(const AtomPairArguments &,
                         const AtomInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint32_t>>
    getAtomPairGenerator(unsigned int, unsigned int, bool, bool,
                         const AtomInvariantsGenerator *, bool, std::uint32_t,
                         std::vector<std::uint32_t>);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getAtomPairGenerator(unsigned int, unsigned int, bool, bool,
                         const AtomInvariantsGenerator *, bool, std::uint32_t,
                         std::vector<std::uint32_t>);

}  // namespace RDKit::v2::AtomPair
