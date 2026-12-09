//
//  Copyright (C) 2018-2025 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/hash/hash.hpp>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <RDGeneral/BoostEndInclude.h>
#include <tuple>
#include <algorithm>
#include <memory>

#include <GraphMol/Fingerprints/FingerprintUtil.h>
#include <GraphMol/Fingerprints/Shared/MorganGenerator.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit {
namespace Shared::Morgan {
namespace {
template <>
class MorganChirality<ROMol> {
 public:
  //! Labels the atoms with CIPLabeler, unless the molecule has its labels
  //! or the legacy stereo perception is on.
  static void labelAtoms(const ROMol &mol) {
    if (!Chirality::getUseLegacyStereoPerception() &&
        !mol.hasProp(common_properties::_CIPComputed)) {
      CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
    }
  }

  //! The atom's CIP label, or an empty string.
  static std::string atomCode(const ROMol &, const Atom *atom) {
    std::string cip = "";
    atom->getPropIfPresent(common_properties::_CIPCode, cip);
    return cip;
  }

  //! The stereo a double bond contributes to its invariant.
  static int32_t doubleBondStereo(const ROMol &mol, const Bond *bond) {
    auto bondStereo = static_cast<int32_t>(bond->getStereo());
    if (!Chirality::getUseLegacyStereoPerception()) {
      // if we aren't using legacy stereo, we need to compute the CIP
      // codes
      if (!mol.hasProp(common_properties::_CIPComputed)) {
        CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
      }

      // for backwards compatibility, if we are E or Z, set those,
      // otherwise just use whatever the bondStereo is set to.
      std::string cipCode;
      if (bond->getPropIfPresent(common_properties::_CIPCode, cipCode)) {
        if (cipCode == "E") {
          bondStereo = static_cast<int32_t>(Bond::STEREOE);
        } else if (cipCode == "Z") {
          bondStereo = static_cast<int32_t>(Bond::STEREOZ);
        }
      }
    }
    return bondStereo;
  }
};
}  // namespace
}  // namespace Shared::Morgan

namespace MorganFingerprint {

using namespace MorganFingerprints;

MorganAtomInvGenerator::MorganAtomInvGenerator(const bool includeRingMembership)
    : df_includeRingMembership(includeRingMembership) {}

std::vector<std::uint32_t> *MorganAtomInvGenerator::getAtomInvariants(
    const ROMol &mol) const {
  unsigned int nAtoms = mol.getNumAtoms();
  std::unique_ptr<std::vector<std::uint32_t>> atomInvariants(
      new std::vector<std::uint32_t>(nAtoms));
  getConnectivityInvariants(mol, *atomInvariants, df_includeRingMembership);
  return atomInvariants.release();
}

std::string MorganAtomInvGenerator::infoString() const {
  return "MorganInvariantGenerator includeRingMembership=" +
         std::to_string(df_includeRingMembership);
}
void MorganAtomInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganAtomInvGenerator");
  pt.put("includeRingMembership", df_includeRingMembership);
  AtomInvariantsGenerator::toJSON(pt);
}
void MorganAtomInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_includeRingMembership =
      pt.get<bool>("includeRingMembership", df_includeRingMembership);
  AtomInvariantsGenerator::fromJSON(pt);
}

MorganAtomInvGenerator *MorganAtomInvGenerator::clone() const {
  return new MorganAtomInvGenerator(df_includeRingMembership);
}

namespace {
// getFeatureInvariants() checks this too, but only once the generator is used.
void checkFeaturePatternCount(std::size_t count) {
  if (count > maxFeatureInvariantPatterns) {
    throw ValueErrorException("MorganFeatureAtomInvGenerator takes at most " +
                              std::to_string(maxFeatureInvariantPatterns) +
                              " patterns");
  }
}
}  // namespace

MorganFeatureAtomInvGenerator::MorganFeatureAtomInvGenerator(
    const std::vector<const ROMol *> *patterns) {
  if (patterns) {
    checkFeaturePatternCount(patterns->size());
    if (std::find(patterns->begin(), patterns->end(), nullptr) !=
        patterns->end()) {
      throw ValueErrorException(
          "MorganFeatureAtomInvGenerator got a null pattern");
    }
    dp_patterns = new std::vector<const ROMol *>;
    dp_patterns->reserve(patterns->size());
    for (auto pattern : *patterns) {
      dp_patterns->push_back(new ROMol(*pattern));
    }
  }
}

void MorganFeatureAtomInvGenerator::cleanUpPatterns() {
  if (dp_patterns) {
    for (auto mol : *dp_patterns) {
      delete mol;
    }
    delete dp_patterns;
    dp_patterns = nullptr;
  }
}

MorganFeatureAtomInvGenerator::~MorganFeatureAtomInvGenerator() {
  cleanUpPatterns();
}

std::string MorganFeatureAtomInvGenerator::infoString() const {
  return "MorganFeatureInvariantGenerator";
}
void MorganFeatureAtomInvGenerator::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganFeatureAtomInvGenerator");
  if (dp_patterns) {
    boost::property_tree::ptree patternsNode;
    for (const auto &pattern : *dp_patterns) {
      boost::property_tree::ptree patternNode;
      std::string smarts = MolToSmarts(*pattern);
      patternNode.put("", smarts);
      patternsNode.push_back(std::make_pair("", patternNode));
    }
    pt.add_child("patternSMARTS", patternsNode);
  }
  AtomInvariantsGenerator::toJSON(pt);
}
void MorganFeatureAtomInvGenerator::fromJSON(
    const boost::property_tree::ptree &pt) {
  if (pt.get_child_optional("patternSMARTS")) {
    // A pattern dropped here would move every later one to another bit.
    std::vector<std::unique_ptr<ROMol>> patterns;
    for (const auto &patternNode : pt.get_child("patternSMARTS")) {
      std::string smarts = patternNode.second.get_value<std::string>();
      patterns.emplace_back(SmartsToMol(smarts));
      if (!patterns.back()) {
        throw ValueErrorException(
            "MorganFeatureAtomInvGenerator could not parse pattern SMARTS " +
            smarts);
      }
    }
    checkFeaturePatternCount(patterns.size());
    cleanUpPatterns();
    dp_patterns = new std::vector<const ROMol *>();
    dp_patterns->reserve(patterns.size());
    for (auto &pattern : patterns) {
      dp_patterns->push_back(pattern.release());
    }
  }
  AtomInvariantsGenerator::fromJSON(pt);
}

MorganFeatureAtomInvGenerator *MorganFeatureAtomInvGenerator::clone() const {
  return new MorganFeatureAtomInvGenerator(dp_patterns);
}

std::vector<std::uint32_t> *MorganFeatureAtomInvGenerator::getAtomInvariants(
    const ROMol &mol) const {
  unsigned int nAtoms = mol.getNumAtoms();
  std::vector<std::uint32_t> *result = new std::vector<std::uint32_t>(nAtoms);

  getFeatureInvariants(mol, *result, dp_patterns);
  return result;
}

MorganBondInvGenerator::MorganBondInvGenerator(const bool useBondTypes,
                                               const bool useChirality)
    : df_useBondTypes(useBondTypes), df_useChirality(useChirality) {}

std::vector<std::uint32_t> *MorganBondInvGenerator::getBondInvariants(
    const ROMol &mol) const {
  std::vector<std::uint32_t> *result =
      new std::vector<std::uint32_t>(mol.getNumBonds());
  Shared::Morgan::getBondInvariants(mol, *result, df_useBondTypes,
                                    df_useChirality);
  return result;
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
  BondInvariantsGenerator::toJSON(pt);
}
void MorganBondInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_useBondTypes = pt.get<bool>("useBondTypes", df_useBondTypes);
  df_useChirality = pt.get<bool>("useChirality", df_useChirality);
  BondInvariantsGenerator::fromJSON(pt);
}

MorganBondInvGenerator *MorganBondInvGenerator::clone() const {
  return new MorganBondInvGenerator(df_useBondTypes, df_useChirality);
}

template <typename OutputType>
OutputType MorganEnvGenerator<OutputType>::getResultSize() const {
  return std::numeric_limits<OutputType>::max();
}

std::string MorganArguments::infoString() const {
  return "MorganArguments onlyNonzeroInvariants=" +
         std::to_string(df_onlyNonzeroInvariants) +
         " radius=" + std::to_string(d_radius);
}
void MorganArguments::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganArguments");
  pt.put("onlyNonzeroInvariants", df_onlyNonzeroInvariants);
  pt.put("radius", d_radius);
  FingerprintArguments::toJSON(pt);
}
void MorganArguments::fromJSON(const boost::property_tree::ptree &pt) {
  d_radius = pt.get<std::uint32_t>("radius", d_radius);
  df_onlyNonzeroInvariants =
      pt.get<bool>("onlyNonzeroInvariants", df_onlyNonzeroInvariants);
  FingerprintArguments::fromJSON(pt);
}

template <typename OutputType>
void MorganAtomEnv<OutputType>::updateAdditionalOutput(
    AdditionalOutput *additionalOutput, std::uint64_t bitId) const {
  PRECONDITION(additionalOutput, "bad output pointer");
  PRECONDITION(d_mol, "bad mol pointer");
  Shared::Morgan::updateAdditionalOutput(
      additionalOutput, bitId, d_atomId, d_layer, d_mol->getNumAtoms(),
      [this]() { return MolOps::getDistanceMat(*d_mol); });
}

template <typename OutputType>
OutputType MorganAtomEnv<OutputType>::getBitId(
    FingerprintArguments *,              // arguments
    const std::vector<std::uint32_t> *,  // atomInvariants
    const std::vector<std::uint32_t> *,  // bondInvariants
    AdditionalOutput *,                  // additional Output
    const bool,                          // hashResults
    const std::uint64_t                  // fpSize
) const {
  return d_code;
}  // namespace MorganFingerprint

template <typename OutputType>
std::vector<AtomEnvironment<OutputType> *>
MorganEnvGenerator<OutputType>::getEnvironments(
    const ROMol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *,  // ignoreAtoms
    const int,                           // confId
    const AdditionalOutput *,            // additionalOutput
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *bondInvariants,
    const bool  // hashResults
) const {
  return Shared::Morgan::getEnvironments<OutputType,
                                         AtomEnvironment<OutputType> *>(
      mol, arguments, fromAtoms, atomInvariants, bondInvariants,
      [&mol](std::uint32_t code, unsigned int atomId,
             unsigned int layer) -> AtomEnvironment<OutputType> * {
        return new MorganAtomEnv<OutputType>(code, atomId, layer, &mol);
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
  AtomEnvironmentGenerator<OutputType>::toJSON(pt);
}

template <typename OutputType>
void MorganEnvGenerator<OutputType>::fromJSON(
    const boost::property_tree::ptree &pt) {
  AtomEnvironmentGenerator<OutputType>::fromJSON(pt);
}

template <typename OutputType>
FingerprintGenerator<OutputType> *getMorganGenerator(
    const MorganArguments &args,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, bool ownsAtomInvGen,
    bool ownsBondInvGen) {
  AtomEnvironmentGenerator<OutputType> *morganEnvGenerator =
      new MorganEnvGenerator<OutputType>();

  bool ownsAtomInvGenerator = ownsAtomInvGen;
  if (!atomInvariantsGenerator) {
    atomInvariantsGenerator = new MorganAtomInvGenerator();
    ownsAtomInvGenerator = true;
  }

  bool ownsBondInvGenerator = ownsBondInvGen;
  if (!bondInvariantsGenerator) {
    bondInvariantsGenerator = new MorganBondInvGenerator(
        args.df_useBondTypes, args.df_includeChirality);
    ownsBondInvGenerator = true;
  }

  return new FingerprintGenerator<OutputType>(
      morganEnvGenerator, new MorganArguments(args), atomInvariantsGenerator,
      bondInvariantsGenerator, ownsAtomInvGenerator, ownsBondInvGenerator);
}

template <typename OutputType>
FingerprintGenerator<OutputType> *getMorganGenerator(
    unsigned int radius, bool countSimulation, bool includeChirality,
    bool useBondTypes, bool onlyNonzeroInvariants,
    bool includeRedundantEnvironments,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, std::uint32_t fpSize,
    std::vector<std::uint32_t> countBounds, bool ownsAtomInvGen,
    bool ownsBondInvGen) {
  MorganArguments arguments(radius, countSimulation, includeChirality,
                            onlyNonzeroInvariants, countBounds, fpSize,
                            includeRedundantEnvironments, useBondTypes);

  return getMorganGenerator<OutputType>(arguments, atomInvariantsGenerator,
                                        bondInvariantsGenerator, ownsAtomInvGen,
                                        ownsBondInvGen);
}

template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint32_t>
    *getMorganGenerator(const MorganArguments &, AtomInvariantsGenerator *,
                        BondInvariantsGenerator *, bool, bool);
template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint64_t>
    *getMorganGenerator(const MorganArguments &, AtomInvariantsGenerator *,
                        BondInvariantsGenerator *, bool, bool);

template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint32_t> *
getMorganGenerator(unsigned int radius, bool countSimulation,
                   bool includeChirality, bool useBondTypes,
                   bool onlyNonzeroInvariants,
                   bool includeRedundantEnvironments,
                   AtomInvariantsGenerator *atomInvariantsGenerator,
                   BondInvariantsGenerator *bondInvariantsGenerator,
                   std::uint32_t fpSize, std::vector<std::uint32_t> countBounds,
                   bool ownsAtomInvGen, bool ownsBondInvGen);

template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint64_t> *
getMorganGenerator(unsigned int radius, bool countSimulation,
                   bool includeChirality, bool useBondTypes,
                   bool onlyNonzeroInvariants,
                   bool includeRedundantEnvironments,
                   AtomInvariantsGenerator *atomInvariantsGenerator,
                   BondInvariantsGenerator *bondInvariantsGenerator,
                   std::uint32_t fpSize, std::vector<std::uint32_t> countBounds,
                   bool ownsAtomInvGen, bool ownsBondInvGen);

}  // namespace MorganFingerprint
}  // namespace RDKit
