//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/AtomPairGenerator.h
//! v2's atom-pair fingerprint generator, as v1's AtomPairGenerator.h has it.
//! It takes v1's AtomPairArguments.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_ATOMPAIRGENERATOR_H
#define RD_FINGERPRINTS_V2_ATOMPAIRGENERATOR_H

#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace RDKit::v2::AtomPair {
using RDKit::AtomPair::AtomPairArguments;

//! Atom invariants from each atom's branches, pi electrons, and element, as
//! v1's AtomPairAtomInvGenerator computes them.
/*!
  With \c includeChirality, getAtomInvariants reads the CIP labels as
  FingerprintGenerator describes. Like v1, it needs them only when some atom
  has a chiral tag.
*/
class RDKIT_FINGERPRINTSV2_EXPORT AtomPairAtomInvGenerator
    : public AtomInvariantsGenerator {
 public:
  //! \param includeChirality whether the invariants include CIP labels
  //! \param topologicalTorsionCorrection whether to subtract 2 from each
  //!     invariant, as the topological torsion fingerprint expects
  explicit AtomPairAtomInvGenerator(bool includeChirality = false,
                                    bool topologicalTorsionCorrection = false)
      : df_includeChirality(includeChirality),
        df_topologicalTorsionCorrection(topologicalTorsionCorrection) {}

  std::vector<std::uint32_t> getAtomInvariants(
      const RDMol &mol) const override;
  std::string infoString() const override;
  std::unique_ptr<AtomInvariantsGenerator> clone() const override;
  void toJSON(boost::property_tree::ptree &pt) const override;
  void fromJSON(const boost::property_tree::ptree &pt) override;

 private:
  bool df_includeChirality;
  bool df_topologicalTorsionCorrection;
};

//! An atom pair: its two atoms and the distance between them.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT AtomPairAtomEnv
    : public AtomEnvironment<OutputType> {
 public:
  //! \param atomIdFirst the pair's first atom
  //! \param atomIdSecond the pair's second atom
  //! \param distance the distance between the atoms, rounded down
  AtomPairAtomEnv(unsigned int atomIdFirst, unsigned int atomIdSecond,
                  unsigned int distance)
      : d_atomIdFirst(atomIdFirst),
        d_atomIdSecond(atomIdSecond),
        d_distance(distance) {}

  OutputType getBitId(FingerprintArguments *arguments,
                      const std::vector<std::uint32_t> *atomInvariants,
                      const std::vector<std::uint32_t> *bondInvariants,
                      AdditionalOutput *additionalOutput,
                      const bool hashResults = false,
                      const std::uint64_t fpSize = 0) const override;
  void updateAdditionalOutput(AdditionalOutput *output,
                              std::uint64_t bitId) const override;

 private:
  const unsigned int d_atomIdFirst;
  const unsigned int d_atomIdSecond;
  const unsigned int d_distance;
};

//! Finds a molecule's atom pairs, as v1's AtomPairEnvGenerator does.
template <typename OutputType>
class RDKIT_FINGERPRINTSV2_EXPORT AtomPairEnvGenerator
    : public AtomEnvironmentGenerator<OutputType> {
 public:
  //! Reads \c fromAtoms, \c ignoreAtoms, the size of \c additionalOutput's
  //! \c atomToBits, and, for 3D distances, \c confId. Like v1's, it ignores
  //! \c bondInvariants and leaves \c atomInvariants and \c hashResults to the
  //! environments' bit IDs.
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

//! Returns an atom-pair fingerprint generator, as v1's getAtomPairGenerator
//! does.
/*!
  The generator keeps a copy of the atom invariants generator it is given,
  and uses an AtomPairAtomInvGenerator with the arguments'
  \c includeChirality if it is not. Its additional output fills
  \c atomToBits, \c atomCounts, \c bitInfoMap, and \c atomsPerBit. 3D
  distances raise ConformerException for a molecule without the conformer.

  \tparam OutputType std::uint32_t or std::uint64_t, the type of the bit IDs
*/
template <typename OutputType>
RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<FingerprintGenerator<OutputType>>
getAtomPairGenerator(
    const AtomPairArguments &args,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr);

//! \overload
/*!
  \param minDistance the shortest distance between the atoms of a pair
  \param maxDistance the longest distance between the atoms of a pair
  \param includeChirality whether bit IDs include chirality
  \param use2D whether distances are topological, rather than from a
      conformer
  \param atomInvariantsGenerator if given, computes the atom invariants
  \param useCountSimulation whether the bit fingerprints simulate counts
  \param fpSize the size of the bit and count fingerprints
  \param countBounds the counts at which simulated counts set each bit
*/
template <typename OutputType>
RDKIT_FINGERPRINTSV2_EXPORT std::unique_ptr<FingerprintGenerator<OutputType>>
getAtomPairGenerator(
    unsigned int minDistance = 1,
    unsigned int maxDistance = RDKit::AtomPairs::maxPathLen - 1,
    bool includeChirality = false, bool use2D = true,
    const AtomInvariantsGenerator *atomInvariantsGenerator = nullptr,
    bool useCountSimulation = true, std::uint32_t fpSize = 2048,
    std::vector<std::uint32_t> countBounds = {1, 2, 4, 8});

}  // namespace RDKit::v2::AtomPair

#endif
