//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/MorganGenerator.h
//! v2's Morgan fingerprint generator, as v1's MorganGenerator.h has it. It
//! takes v1's MorganArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_MORGANGENERATOR_H
#define RD_FINGERPRINTS_V2_MORGANGENERATOR_H

#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace RDKit::v2::MorganFingerprint {
using RDKit::MorganFingerprint::MorganArguments;

//! ECFP-type atom invariants, as v1's MorganAtomInvGenerator computes them.
class RDKIT_FINGERPRINTSV2_EXPORT MorganAtomInvGenerator
    : public AtomInvariantsGenerator {
 public:
  //! \param includeRingMembership whether an atom's invariant includes
  //!     whether it is in a ring
  explicit MorganAtomInvGenerator(bool includeRingMembership = true);

  std::vector<std::uint32_t> getAtomInvariants(
      const RDMol &mol) const override;
  std::string infoString() const override;
  std::unique_ptr<AtomInvariantsGenerator> clone() const override;
  void toJSON(boost::property_tree::ptree &pt) const override;
  void fromJSON(const boost::property_tree::ptree &pt) override;

 private:
  bool df_includeRingMembership;
};

//! Bond invariants, as v1's MorganBondInvGenerator computes them.
class RDKIT_FINGERPRINTSV2_EXPORT MorganBondInvGenerator
    : public BondInvariantsGenerator {
 public:
  /*!
    \param useBondTypes whether a bond's invariant is its type
    \param useChirality whether a double bond's invariant includes its
        stereo, from its CIP label as FingerprintGenerator describes
  */
  explicit MorganBondInvGenerator(bool useBondTypes = true,
                                  bool useChirality = false);

  std::vector<std::uint32_t> getBondInvariants(
      const RDMol &mol) const override;
  std::string infoString() const override;
  std::unique_ptr<BondInvariantsGenerator> clone() const override;
  void toJSON(boost::property_tree::ptree &pt) const override;
  void fromJSON(const boost::property_tree::ptree &pt) override;

 private:
  bool df_useBondTypes;
  bool df_useChirality;
};

//! A Morgan environment's bit ID, with what its additional output needs.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT MorganAtomEnv
    : public AtomEnvironment<OutputType> {
 public:
  //! \param code the environment's bit ID
  //! \param atomId the atom at the environment's center
  //! \param layer the environment's radius
  //! \param distances the molecule's distance matrix, which the \c
  //!     atomsPerBit output reads, or null when the caller did not ask for it
  //! \param numAtoms the molecule's number of atoms
  MorganAtomEnv(std::uint32_t code, unsigned int atomId, unsigned int layer,
                std::shared_ptr<const std::vector<double>> distances,
                unsigned int numAtoms)
      : d_code(code),
        d_atomId(atomId),
        d_layer(layer),
        d_distances(std::move(distances)),
        d_numAtoms(numAtoms) {}

  OutputType getBitId(FingerprintArguments *arguments,
                      const std::vector<std::uint32_t> *atomInvariants,
                      const std::vector<std::uint32_t> *bondInvariants,
                      AdditionalOutput *additionalOutput,
                      const bool hashResults = false,
                      const std::uint64_t fpSize = 0) const override;
  void updateAdditionalOutput(AdditionalOutput *output,
                              std::uint64_t bitId) const override;

 private:
  const OutputType d_code;
  const unsigned int d_atomId;
  const unsigned int d_layer;
  const std::shared_ptr<const std::vector<double>> d_distances;
  const unsigned int d_numAtoms;
};

//! Finds the Morgan environments of a molecule, as v1's MorganEnvGenerator
//! does.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT MorganEnvGenerator
    : public AtomEnvironmentGenerator<OutputType> {
 public:
  //! Reads \c fromAtoms, and computes the distance matrix when the
  //! additional output asks for \c atomsPerBit. Like v1's, it ignores
  //! \c ignoreAtoms, \c confId, and \c hashResults.
  std::vector<std::unique_ptr<AtomEnvironment<OutputType>>> getEnvironments(
      const RDMol &mol, FingerprintArguments *arguments,
      const std::vector<std::uint32_t> *fromAtoms,
      const std::vector<std::uint32_t> *ignoreAtoms, int confId,
      const AdditionalOutput *additionalOutput,
      const std::vector<std::uint32_t> *atomInvariants,
      const std::vector<std::uint32_t> *bondInvariants,
      bool hashResults = false) const override;
  std::string infoString() const override;
  OutputType getResultSize() const override;
  void toJSON(boost::property_tree::ptree &pt) const override;
};

//! Returns a Morgan fingerprint generator, as v1's getMorganGenerator does.
/*!
  The generator keeps a copy of each invariant generator it is given, and
  uses MorganAtomInvGenerator and MorganBondInvGenerator for those it is not.
  \c includeChirality reads the atoms' CIP labels as FingerprintGenerator
  describes. Its additional output fills
  \c atomToBits, \c atomCounts, \c bitInfoMap, and \c atomsPerBit.

  \tparam OutputType std::uint32_t or std::uint64_t, the type of the bit IDs
*/
template <typename OutputType>
RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<FingerprintGenerator<OutputType>>
getMorganGenerator(
    const MorganArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    const BondInvariantsGenerator *bondInvariantsGenerator = nullptr);

//! \overload
/*!
  \param radius the number of times environments grow
  \param countSimulation whether the bit fingerprints simulate counts
  \param includeChirality whether bit IDs include chirality
  \param useBondTypes whether the default bond invariants are bond types
  \param onlyNonzeroInvariants whether only atoms with nonzero invariants set
      bits
  \param includeRedundantEnvironments whether environments that cover the
      same bonds as an earlier one set bits
  \param atomInvariantsGenerator if given, computes the atom invariants
  \param bondInvariantsGenerator if given, computes the bond invariants
  \param fpSize the size of the bit and count fingerprints
  \param countBounds the counts at which simulated counts set each bit
*/
template <typename OutputType>
RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<FingerprintGenerator<OutputType>>
getMorganGenerator(
    unsigned int radius, bool countSimulation, bool includeChirality,
    bool useBondTypes, bool onlyNonzeroInvariants,
    bool includeRedundantEnvironments,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    const BondInvariantsGenerator *bondInvariantsGenerator = nullptr,
    std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8});

//! \overload
/*!
  As v1's, this overload has no \c includeRedundantEnvironments, so an
  invariants generator in sixth place is the atom invariants generator.
*/
template <typename OutputType>
std::unique_ptr<FingerprintGenerator<OutputType>> getMorganGenerator(
    unsigned int radius, bool countSimulation = false,
    bool includeChirality = false, bool useBondTypes = true,
    bool onlyNonzeroInvariants = false,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    const BondInvariantsGenerator *bondInvariantsGenerator = nullptr,
    std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8}) {
  return getMorganGenerator<OutputType>(
      radius, countSimulation, includeChirality, useBondTypes,
      onlyNonzeroInvariants, false, atomInvariantsGenerator,
      bondInvariantsGenerator, fpSize, std::move(countBounds));
}

}  // namespace RDKit::v2::MorganFingerprint

#endif
