//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/RDKitFPGenerator.h
//! v2's RDKit fingerprint generator, as v1's RDKitFPGenerator.h has it. It
//! takes v1's RDKitFPArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_RDKITFPGENERATOR_H
#define RD_FINGERPRINTS_V2_RDKITFPGENERATOR_H

#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <boost/dynamic_bitset.hpp>

#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace RDKit::v2::RDKitFP {
using RDKit::RDKitFP::RDKitFPArguments;

//! Atom invariants of atomic number and aromaticity, as v1's
//! RDKitFPAtomInvGenerator computes them.
class RDKIT_FINGERPRINTSV2_EXPORT RDKitFPAtomInvGenerator
    : public AtomInvariantsGenerator {
 public:
  std::vector<std::uint32_t> getAtomInvariants(
      const RDMol &mol) const override;
  std::string infoString() const override;
  std::unique_ptr<AtomInvariantsGenerator> clone() const override;
  void toJSON(boost::property_tree::ptree &pt) const override;
};

//! An RDKit fingerprint environment's bit ID, with the path its additional
//! output reports.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT RDKitFPAtomEnv
    : public AtomEnvironment<OutputType> {
 public:
  //! \param bitId the environment's bit ID
  //! \param atomsInPath the atoms the path's bonds touch
  //! \param bondPath the bond indices of the path
  RDKitFPAtomEnv(OutputType bitId, boost::dynamic_bitset<> atomsInPath,
                 INT_VECT bondPath)
      : d_bitId(bitId),
        d_atomsInPath(std::move(atomsInPath)),
        d_bondPath(std::move(bondPath)) {}

  OutputType getBitId(FingerprintArguments *arguments,
                      const std::vector<std::uint32_t> *atomInvariants,
                      const std::vector<std::uint32_t> *bondInvariants,
                      AdditionalOutput *additionalOutput,
                      const bool hashResults = false,
                      const std::uint64_t fpSize = 0) const override;
  void updateAdditionalOutput(AdditionalOutput *output,
                              std::uint64_t bitId) const override;

 private:
  const OutputType d_bitId;
  const boost::dynamic_bitset<> d_atomsInPath;
  const INT_VECT d_bondPath;
};

//! Finds the paths or subgraphs of a molecule, as v1's RDKitFPEnvGenerator
//! does.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT RDKitFPEnvGenerator
    : public AtomEnvironmentGenerator<OutputType> {
 public:
  //! Reads \c fromAtoms, \c ignoreAtoms, and \c atomInvariants. Like v1's,
  //! it ignores \c confId, \c additionalOutput, \c bondInvariants, and
  //! \c hashResults. Paths through a bond or atom with a complex query set
  //! no bits.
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

//! Returns an RDKit fingerprint generator, as v1's getRDKitFPGenerator does.
/*!
  The generator keeps a copy of the atom invariants generator it is given,
  and uses RDKitFPAtomInvGenerator if it is not. Its additional output fills
  \c atomToBits, \c atomCounts, \c bitPaths, and \c atomsPerBit.

  \tparam OutputType std::uint32_t or std::uint64_t, the type of the bit IDs
*/
template <typename OutputType>
RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<FingerprintGenerator<OutputType>>
getRDKitFPGenerator(
    const RDKitFPArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr);

}  // namespace RDKit::v2::RDKitFP

#endif
