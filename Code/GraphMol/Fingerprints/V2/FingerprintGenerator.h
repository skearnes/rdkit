//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/FingerprintGenerator.h
//! v2's fingerprint generators: v1's classes and public methods, taking v2's
//! molecule. They use v1's argument classes, AtomEnvironment, and
//! AdditionalOutput, which name no molecule type.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_FINGERPRINTGENERATOR_H
#define RD_FINGERPRINTS_V2_FINGERPRINTGENERATOR_H

#include <GraphMol/Fingerprints/FingerprintGenerator.h>

#include <boost/property_tree/ptree_fwd.hpp>

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace RDKit::v2 {
class RDMol;

//! Finds the atom environments that a fingerprint hashes, as v1's
//! AtomEnvironmentGenerator does.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT AtomEnvironmentGenerator {
 public:
  AtomEnvironmentGenerator() = default;
  AtomEnvironmentGenerator(const AtomEnvironmentGenerator &) = delete;
  AtomEnvironmentGenerator &operator=(const AtomEnvironmentGenerator &) =
      delete;
  virtual ~AtomEnvironmentGenerator() = default;

  //! Returns the environments in \c mol, with v1's parameters.
  /*!
    \param mol the molecule
    \param arguments the fingerprint's arguments, of the type its generator
        reads
    \param fromAtoms if given, the atoms that environments may start from;
        what that means depends on the fingerprint
    \param ignoreAtoms if given, atoms that environments skip; what that
        means depends on the fingerprint
    \param confId the conformer, for fingerprints that read coordinates
    \param additionalOutput the additional output the caller asked for, which
        some generators prepare for
    \param atomInvariants an invariant for each atom
    \param bondInvariants an invariant for each bond
    \param hashResults whether the bit IDs will be folded to a fingerprint
        size
  */
  virtual std::vector<std::unique_ptr<AtomEnvironment<OutputType>>>
  getEnvironments(const RDMol &mol, FingerprintArguments *arguments,
                  const std::vector<std::uint32_t> *fromAtoms = nullptr,
                  const std::vector<std::uint32_t> *ignoreAtoms = nullptr,
                  int confId = -1,
                  const AdditionalOutput *additionalOutput = nullptr,
                  const std::vector<std::uint32_t> *atomInvariants = nullptr,
                  const std::vector<std::uint32_t> *bondInvariants = nullptr,
                  bool hashResults = false) const = 0;

  //! Describes the generator and its settings.
  virtual std::string infoString() const = 0;

  //! The number of bit IDs before folding.
  virtual OutputType getResultSize() const = 0;

  //! Writes the generator's type and settings under v1's keys.
  virtual void toJSON(boost::property_tree::ptree &pt) const = 0;
  //! Reads the settings that toJSON writes.
  virtual void fromJSON(const boost::property_tree::ptree &) {}

  //! The arguments of the FingerprintGenerator that owns this generator,
  //! which it sets.
  const FingerprintArguments *dp_fingerprintArguments = nullptr;
};

//! Computes an invariant for each atom, as v1's AtomInvariantsGenerator
//! does.
class RDKIT_FINGERPRINTSV2_EXPORT AtomInvariantsGenerator {
 public:
  AtomInvariantsGenerator() = default;
  AtomInvariantsGenerator(const AtomInvariantsGenerator &) = delete;
  AtomInvariantsGenerator &operator=(const AtomInvariantsGenerator &) = delete;
  virtual ~AtomInvariantsGenerator() = default;

  //! Returns an invariant for each atom of \c mol.
  virtual std::vector<std::uint32_t> getAtomInvariants(
      const RDMol &mol) const = 0;
  //! Describes the generator and its settings.
  virtual std::string infoString() const = 0;
  //! Returns a copy of the generator.
  virtual std::unique_ptr<AtomInvariantsGenerator> clone() const = 0;
  //! Writes the generator's type and settings under v1's keys.
  virtual void toJSON(boost::property_tree::ptree &pt) const = 0;
  //! Reads the settings that toJSON writes.
  virtual void fromJSON(const boost::property_tree::ptree &) {}
};

//! Computes an invariant for each bond, as v1's BondInvariantsGenerator
//! does.
class RDKIT_FINGERPRINTSV2_EXPORT BondInvariantsGenerator {
 public:
  BondInvariantsGenerator() = default;
  BondInvariantsGenerator(const BondInvariantsGenerator &) = delete;
  BondInvariantsGenerator &operator=(const BondInvariantsGenerator &) = delete;
  virtual ~BondInvariantsGenerator() = default;

  //! Returns an invariant for each bond of \c mol.
  virtual std::vector<std::uint32_t> getBondInvariants(
      const RDMol &mol) const = 0;
  //! Describes the generator and its settings.
  virtual std::string infoString() const = 0;
  //! Returns a copy of the generator.
  virtual std::unique_ptr<BondInvariantsGenerator> clone() const = 0;
  //! Writes the generator's type and settings under v1's keys.
  virtual void toJSON(boost::property_tree::ptree &pt) const = 0;
  //! Reads the settings that toJSON writes.
  virtual void fromJSON(const boost::property_tree::ptree &) {}
};

//! Generates one style of fingerprint in each output format, as v1's
//! FingerprintGenerator does.
/*!
  Its methods return v1's results and fill v1's AdditionalOutput. Calls on
  one generator may run concurrently, each with its own additional output,
  on the same molecule or different ones.

  The chirality options read the CIP labels that CIPLabeler stores, as v1's
  do without legacy stereo perception; v2 ignores that setting. For a
  molecule whose stereochemistry is not assigned, as
  RDMol::getIsStereochemDone reports, the environments read a copy with its
  stereochemistry and labels assigned, as v1's do. The invariant generators,
  and the environments of a molecule whose stereochemistry is assigned, read
  the molecule itself. Where it has no _CIPComputed, v1 labels it and v2
  raises ValueErrorException, since its generators take a const molecule:
  the caller assigns the labels with v2::CIPLabeler::assignCIPLabels.
*/
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT FingerprintGenerator {
 public:
  //! Owns each generator and the arguments; the invariant generators may be
  //! null.
  FingerprintGenerator(
      std::unique_ptr<AtomEnvironmentGenerator<OutputType>>
          atomEnvironmentGenerator,
      std::unique_ptr<FingerprintArguments> fingerprintArguments,
      std::unique_ptr<AtomInvariantsGenerator> atomInvariantsGenerator =
          nullptr,
      std::unique_ptr<BondInvariantsGenerator> bondInvariantsGenerator =
          nullptr);
  FingerprintGenerator(const FingerprintGenerator &) = delete;
  FingerprintGenerator &operator=(const FingerprintGenerator &) = delete;

  FingerprintArguments *getOptions() { return dp_fingerprintArguments.get(); }
  const FingerprintArguments *getOptions() const {
    return dp_fingerprintArguments.get();
  }

  //! Fingerprints the molecule. \c args selects the atoms, the conformer,
  //! the additional output, and custom invariants, as for v1's generators.
  std::unique_ptr<SparseIntVect<OutputType>> getSparseCountFingerprint(
      const RDMol &mol, FingerprintFuncArguments &args) const;
  //! \copydoc getSparseCountFingerprint
  std::unique_ptr<SparseBitVect> getSparseFingerprint(
      const RDMol &mol, FingerprintFuncArguments &args) const;
  //! \copydoc getSparseCountFingerprint
  std::unique_ptr<SparseIntVect<std::uint32_t>> getCountFingerprint(
      const RDMol &mol, FingerprintFuncArguments &args) const;
  //! \copydoc getSparseCountFingerprint
  std::unique_ptr<ExplicitBitVect> getFingerprint(
      const RDMol &mol, FingerprintFuncArguments &args) const;

  //! Fingerprints each molecule on \c numThreads threads, as
  //! getNumThreadsToUse counts them; a null molecule gets a null
  //! fingerprint.
  std::vector<std::unique_ptr<ExplicitBitVect>> getFingerprints(
      const std::vector<const RDMol *> &mols, int numThreads = 1) const;
  //! \copydoc getFingerprints
  std::vector<std::unique_ptr<SparseBitVect>> getSparseFingerprints(
      const std::vector<const RDMol *> &mols, int numThreads = 1) const;
  //! \copydoc getFingerprints
  std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
  getCountFingerprints(const std::vector<const RDMol *> &mols,
                       int numThreads = 1) const;
  //! \copydoc getFingerprints
  std::vector<std::unique_ptr<SparseIntVect<OutputType>>>
  getSparseCountFingerprints(const std::vector<const RDMol *> &mols,
                             int numThreads = 1) const;

  //! \overload
  //! Takes the fields of FingerprintFuncArguments, as v1's does.
  std::unique_ptr<SparseIntVect<OutputType>> getSparseCountFingerprint(
      const RDMol &mol, const std::vector<std::uint32_t> *fromAtoms = nullptr,
      const std::vector<std::uint32_t> *ignoreAtoms = nullptr, int confId = -1,
      AdditionalOutput *additionalOutput = nullptr,
      const std::vector<std::uint32_t> *customAtomInvariants = nullptr,
      const std::vector<std::uint32_t> *customBondInvariants = nullptr) const {
    FingerprintFuncArguments ffa(fromAtoms, ignoreAtoms, confId,
                                 additionalOutput, customAtomInvariants,
                                 customBondInvariants);
    return getSparseCountFingerprint(mol, ffa);
  }
  //! \overload
  //! Takes the fields of FingerprintFuncArguments, as v1's does.
  std::unique_ptr<SparseBitVect> getSparseFingerprint(
      const RDMol &mol, const std::vector<std::uint32_t> *fromAtoms = nullptr,
      const std::vector<std::uint32_t> *ignoreAtoms = nullptr, int confId = -1,
      AdditionalOutput *additionalOutput = nullptr,
      const std::vector<std::uint32_t> *customAtomInvariants = nullptr,
      const std::vector<std::uint32_t> *customBondInvariants = nullptr) const {
    FingerprintFuncArguments ffa(fromAtoms, ignoreAtoms, confId,
                                 additionalOutput, customAtomInvariants,
                                 customBondInvariants);
    return getSparseFingerprint(mol, ffa);
  }
  //! \overload
  //! Takes the fields of FingerprintFuncArguments, as v1's does.
  std::unique_ptr<SparseIntVect<std::uint32_t>> getCountFingerprint(
      const RDMol &mol, const std::vector<std::uint32_t> *fromAtoms = nullptr,
      const std::vector<std::uint32_t> *ignoreAtoms = nullptr, int confId = -1,
      AdditionalOutput *additionalOutput = nullptr,
      const std::vector<std::uint32_t> *customAtomInvariants = nullptr,
      const std::vector<std::uint32_t> *customBondInvariants = nullptr) const {
    FingerprintFuncArguments ffa(fromAtoms, ignoreAtoms, confId,
                                 additionalOutput, customAtomInvariants,
                                 customBondInvariants);
    return getCountFingerprint(mol, ffa);
  }
  //! \overload
  //! Takes the fields of FingerprintFuncArguments, as v1's does.
  std::unique_ptr<ExplicitBitVect> getFingerprint(
      const RDMol &mol, const std::vector<std::uint32_t> *fromAtoms = nullptr,
      const std::vector<std::uint32_t> *ignoreAtoms = nullptr, int confId = -1,
      AdditionalOutput *additionalOutput = nullptr,
      const std::vector<std::uint32_t> *customAtomInvariants = nullptr,
      const std::vector<std::uint32_t> *customBondInvariants = nullptr) const {
    FingerprintFuncArguments ffa(fromAtoms, ignoreAtoms, confId,
                                 additionalOutput, customAtomInvariants,
                                 customBondInvariants);
    return getFingerprint(mol, ffa);
  }

  //! Describes the generator, its arguments, and its invariant generators.
  std::string infoString() const;

  //! Writes the generator under v1's keys, as generatorToJSON describes.
  void toJSON(boost::property_tree::ptree &pt) const;

 private:
  std::unique_ptr<SparseIntVect<OutputType>> getFingerprintHelper(
      const RDMol &mol, FingerprintFuncArguments &args,
      std::uint64_t fpSize = 0) const;

  std::unique_ptr<FingerprintArguments> dp_fingerprintArguments;
  std::unique_ptr<AtomEnvironmentGenerator<OutputType>>
      dp_atomEnvironmentGenerator;
  std::unique_ptr<AtomInvariantsGenerator> dp_atomInvariantsGenerator;
  std::unique_ptr<BondInvariantsGenerator> dp_bondInvariantsGenerator;
};

//! Returns \c generator as JSON, as v1's generatorToJSON does. The text is
//! v1's for the same generator, so v1's generatorFromJSON reads it.
template <typename OutputType>
RDKIT_FINGERPRINTSV2_EXPORT std::string generatorToJSON(
    const FingerprintGenerator<OutputType> &generator);

//! Reads a generator from the JSON that v1's or v2's generatorToJSON
//! writes, with 64-bit bit IDs, as v1's generatorFromJSON does.
/*!
  Raises ValueErrorException for JSON without arguments or an environment
  generator, for a part with no type or an unknown one, and for Morgan's
  feature invariants, which need substructure matching. Raises the JSON
  parser's exception for text that is not JSON.
*/
RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<FingerprintGenerator<std::uint64_t>>
generatorFromJSON(const std::string &json);

using RDKit::FPType;

//! \name Fingerprints from default generators
//! These fingerprint molecules with a generator of the given type and its
//! default arguments, Morgan's with radius 2, as v1's functions of the same
//! names do. They raise UnimplementedFPException for an unknown type. The
//! \c Bulk forms give a null fingerprint for a null molecule, which v1's do
//! not accept.
//! @{

RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<SparseIntVect<std::uint64_t>>
getSparseCountFP(const RDMol &mol, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<SparseBitVect> getSparseFP(
    const RDMol &mol, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<SparseIntVect<std::uint32_t>>
getCountFP(const RDMol &mol, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<ExplicitBitVect> getFP(
    const RDMol &mol, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT
std::vector<std::unique_ptr<SparseIntVect<std::uint64_t>>>
getSparseCountFPBulk(const std::vector<const RDMol *> &mols, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT std::vector<std::unique_ptr<SparseBitVect>>
getSparseFPBulk(const std::vector<const RDMol *> &mols, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT
std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>>
getCountFPBulk(const std::vector<const RDMol *> &mols, FPType fpType);

RDKIT_FINGERPRINTSV2_EXPORT std::vector<std::unique_ptr<ExplicitBitVect>>
getFPBulk(const std::vector<const RDMol *> &mols, FPType fpType);

//! @}

}  // namespace RDKit::v2

#endif
