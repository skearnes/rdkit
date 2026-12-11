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
#include <GraphMol/Fingerprints/V2/CIPLabels.h>
#include <GraphMol/Fingerprints/V2/MorganGenerator.h>
#include <GraphMol/Fingerprints/Shared/FingerprintUtil.h>
#include <GraphMol/Fingerprints/Shared/MorganGenerator.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <limits>
#include <string>

namespace RDKit {

namespace Shared::Morgan {
namespace {
template <>
class MorganChirality<v2::RDMol> {
 public:
  //! Does nothing: the codes check for the labels when they read one, since
  //! v1 labels every molecule here but reads only some labels.
  static void ensureLabels(const v2::RDMol &) {}
  //! The atom's label. Raises for a molecule without its labels, which the
  //! caller assigns with v2's CIPLabeler.
  static std::string atomCode(const v2::RDMol &mol, atomindex_t atom) {
    v2::detail::requireCIPLabels(mol);
    return v2::detail::atomCIPCode(mol, atom);
  }
  //! The bond's label, raising as atomCode does.
  static std::string bondCode(const v2::RDMol &mol, std::uint32_t bond) {
    v2::detail::requireCIPLabels(mol);
    return v2::detail::bondCIPCode(mol, bond);
  }
};
}  // namespace
}  // namespace Shared::Morgan

namespace v2::MorganFingerprint {

MorganAtomInvGenerator::MorganAtomInvGenerator(bool includeRingMembership)
    : df_includeRingMembership(includeRingMembership) {}

std::vector<std::uint32_t> MorganAtomInvGenerator::getAtomInvariants(
    const RDMol &mol) const {
  std::vector<std::uint32_t> invariants(mol.getNumAtoms());
  RDKit::Shared::FingerprintUtil::getConnectivityInvariants(
      mol, invariants, df_includeRingMembership);
  return invariants;
}

std::string MorganAtomInvGenerator::infoString() const {
  return "MorganInvariantGenerator includeRingMembership=" +
         std::to_string(df_includeRingMembership);
}

void MorganAtomInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganAtomInvGenerator");
  pt.put("includeRingMembership", df_includeRingMembership);
}

void MorganAtomInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_includeRingMembership =
      pt.get<bool>("includeRingMembership", df_includeRingMembership);
}

std::unique_ptr<AtomInvariantsGenerator> MorganAtomInvGenerator::clone()
    const {
  return std::make_unique<MorganAtomInvGenerator>(df_includeRingMembership);
}

MorganBondInvGenerator::MorganBondInvGenerator(bool useBondTypes,
                                               bool useChirality)
    : df_useBondTypes(useBondTypes), df_useChirality(useChirality) {}

std::vector<std::uint32_t> MorganBondInvGenerator::getBondInvariants(
    const RDMol &mol) const {
  std::vector<std::uint32_t> invariants(mol.getNumBonds());
  RDKit::Shared::Morgan::getBondInvariants(mol, invariants, df_useBondTypes,
                                           df_useChirality);
  return invariants;
}

std::string MorganBondInvGenerator::infoString() const {
  return "MorganInvariantGenerator useBondTypes=" +
         std::to_string(df_useBondTypes) +
         " useChirality=" + std::to_string(df_useChirality);
}

void MorganBondInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganBondInvGenerator");
  pt.put("useBondTypes", df_useBondTypes);
  pt.put("useChirality", df_useChirality);
}

void MorganBondInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_useBondTypes = pt.get<bool>("useBondTypes", df_useBondTypes);
  df_useChirality = pt.get<bool>("useChirality", df_useChirality);
}

std::unique_ptr<BondInvariantsGenerator> MorganBondInvGenerator::clone()
    const {
  return std::make_unique<MorganBondInvGenerator>(df_useBondTypes,
                                                  df_useChirality);
}

template <typename OutputType>
OutputType MorganAtomEnv<OutputType>::getBitId(
    FingerprintArguments *, const std::vector<std::uint32_t> *,
    const std::vector<std::uint32_t> *, AdditionalOutput *, const bool,
    const std::uint64_t) const {
  return d_code;
}

template <typename OutputType>
void MorganAtomEnv<OutputType>::updateAdditionalOutput(
    AdditionalOutput *additionalOutput, std::uint64_t bitId) const {
  PRECONDITION(additionalOutput, "bad output pointer");
  RDKit::Shared::Morgan::updateAdditionalOutput(
      additionalOutput, bitId, d_atomId, d_layer, d_numAtoms, [this]() {
        PRECONDITION(d_distances, "no distance matrix for atomsPerBit");
        return d_distances->data();
      });
}

template <typename OutputType>
std::vector<std::unique_ptr<AtomEnvironment<OutputType>>>
MorganEnvGenerator<OutputType>::getEnvironments(
    const RDMol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *,  // ignoreAtoms
    int,                                 // confId
    const AdditionalOutput *additionalOutput,
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *bondInvariants,
    bool  // hashResults
) const {
  // The environments share one distance matrix, computed only for the
  // output that reads it.
  std::shared_ptr<const std::vector<double>> distances;
  if (additionalOutput && additionalOutput->atomsPerBit) {
    distances = std::make_shared<const std::vector<double>>(
        MolOps::getDistanceMat(mol));
  }
  const unsigned int numAtoms = mol.getNumAtoms();
  using Environment = std::unique_ptr<AtomEnvironment<OutputType>>;
  return RDKit::Shared::Morgan::getEnvironments<OutputType, Environment>(
      mol, arguments, fromAtoms, atomInvariants, bondInvariants,
      [&](std::uint32_t code, unsigned int atomId,
          unsigned int layer) -> Environment {
        return std::make_unique<MorganAtomEnv<OutputType>>(
            code, atomId, layer, distances, numAtoms);
      });
}

template <typename OutputType>
std::string MorganEnvGenerator<OutputType>::infoString() const {
  return "MorganEnvironmentGenerator";
}

template <typename OutputType>
void MorganEnvGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganEnvGenerator");
}

template <typename OutputType>
OutputType MorganEnvGenerator<OutputType>::getResultSize() const {
  return std::numeric_limits<OutputType>::max();
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getMorganGenerator(
    const MorganArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator,
    const BondInvariantsGenerator *bondInvariantsGenerator) {
  std::unique_ptr<AtomInvariantsGenerator> atomInvariants =
      atomInvariantsGenerator ? atomInvariantsGenerator->clone()
                              : std::make_unique<MorganAtomInvGenerator>();
  std::unique_ptr<BondInvariantsGenerator> bondInvariants =
      bondInvariantsGenerator ? bondInvariantsGenerator->clone()
                              : std::make_unique<MorganBondInvGenerator>(
                                    args.df_useBondTypes,
                                    args.df_includeChirality);
  return std::make_unique<FingerprintGenerator<OutputType>>(
      std::make_unique<MorganEnvGenerator<OutputType>>(),
      std::make_unique<MorganArguments>(args), std::move(atomInvariants),
      std::move(bondInvariants));
}

template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getMorganGenerator(
    unsigned int radius, bool countSimulation, bool includeChirality,
    bool useBondTypes, bool onlyNonzeroInvariants,
    bool includeRedundantEnvironments,
    const AtomInvariantsGenerator *atomInvariantsGenerator,
    const BondInvariantsGenerator *bondInvariantsGenerator,
    std::uint32_t fpSize, std::vector<std::uint32_t> countBounds) {
  MorganArguments arguments(radius, countSimulation, includeChirality,
                            onlyNonzeroInvariants, countBounds, fpSize,
                            includeRedundantEnvironments, useBondTypes);
  return getMorganGenerator<OutputType>(arguments, atomInvariantsGenerator,
                                        bondInvariantsGenerator);
}

template class MorganAtomEnv<std::uint32_t>;
template class MorganAtomEnv<std::uint64_t>;
template class MorganEnvGenerator<std::uint32_t>;
template class MorganEnvGenerator<std::uint64_t>;

template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint32_t>>
    getMorganGenerator(const MorganArguments &, const AtomInvariantsGenerator *,
                       const BondInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getMorganGenerator(const MorganArguments &, const AtomInvariantsGenerator *,
                       const BondInvariantsGenerator *);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint32_t>>
    getMorganGenerator(unsigned int, bool, bool, bool, bool, bool,
                       const AtomInvariantsGenerator *,
                       const BondInvariantsGenerator *, std::uint32_t,
                       std::vector<std::uint32_t>);
template RDKIT_FINGERPRINTSV2_EXPORT
    std::unique_ptr<FingerprintGenerator<std::uint64_t>>
    getMorganGenerator(unsigned int, bool, bool, bool, bool, bool,
                       const AtomInvariantsGenerator *,
                       const BondInvariantsGenerator *, std::uint32_t,
                       std::vector<std::uint32_t>);

}  // namespace v2::MorganFingerprint
}  // namespace RDKit
