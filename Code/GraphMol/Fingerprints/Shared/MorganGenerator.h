//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/MorganGenerator.h
//! The bodies of the Morgan generator's environments, bond invariants, and
//! additional output, templates over the molecule type. MorganGenerator.cpp
//! builds them for ROMol and V2/MorganGenerator.cpp for v2's molecule, each
//! after including its MolAccessor specialization and specializing
//! MorganChirality.
#ifndef RD_SHARED_MORGANGENERATOR_H
#define RD_SHARED_MORGANGENERATOR_H

#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/FingerprintUtil.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/hash/hash.hpp>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

namespace RDKit::Shared::Morgan {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The CIP labels that the chirality options read, for each molecule type:
//! ensureLabels(mol) makes sure the molecule has CIPLabeler's labels, and
//! atomCode(mol, atom) and bondCode(mol, bond) return the stored label, or
//! an empty string. v1 labels the input molecule unless it has
//! _CIPComputed; v2, whose generators take a const molecule, raises there.
template <class Mol>
class MorganChirality;

//! Whether the chirality options read CIPLabeler's labels: v1's do unless
//! legacy stereo perception is on, and v2's, without legacy modes, always
//! do.
template <class Mol>
bool useCIPLabeler() {
  if constexpr (MolAccessor<Mol>::hasLegacyModes) {
    return !RDKit::Chirality::getUseLegacyStereoPerception();
  } else {
    return true;
  }
}

//! The stereo a double bond contributes to its invariant: its bond stereo,
//! or STEREOE or STEREOZ for a bond with that label from CIPLabeler.
template <class Mol, class BondRef>
int32_t doubleBondStereo(const Mol &mol, BondRef bond) {
  using A = MolAccessor<Mol>;
  auto bondStereo = static_cast<int32_t>(A::bondStereo(mol, bond));
  if (useCIPLabeler<Mol>()) {
    MorganChirality<Mol>::ensureLabels(mol);
    // for backwards compatibility, if we are E or Z, set those,
    // otherwise just use whatever the bondStereo is set to.
    const std::string cipCode = MorganChirality<Mol>::bondCode(mol, bond);
    if (cipCode == "E") {
      bondStereo = static_cast<int32_t>(Bond::STEREOE);
    } else if (cipCode == "Z") {
      bondStereo = static_cast<int32_t>(Bond::STEREOZ);
    }
  }
  return bondStereo;
}

//! The body of MorganBondInvGenerator::getBondInvariants, which fills
//! \c result with an invariant for each bond.
template <class Mol>
void getBondInvariants(const Mol &mol, std::vector<std::uint32_t> &result,
                       bool useBondTypes, bool useChirality) {
  using A = MolAccessor<Mol>;
  for (unsigned int i = 0; i < A::numBonds(mol); ++i) {
    const auto bond = A::bondWithIndex(mol, i);
    int32_t bondInvariant = 1;
    if (useBondTypes) {
      if (!useChirality || A::bondType(mol, bond) != Bond::DOUBLE ||
          A::bondStereo(mol, bond) == Bond::STEREONONE) {
        bondInvariant = static_cast<int32_t>(A::bondType(mol, bond));
      } else {
        const int32_t bondStereo = doubleBondStereo(mol, bond);
        const int32_t stereoOffset = 100;
        const int32_t bondTypeOffset = 10;
        bondInvariant =
            stereoOffset +
            bondTypeOffset * static_cast<int32_t>(A::bondType(mol, bond)) +
            bondStereo;
      }
    }
    result[A::bondIndex(mol, bond)] = static_cast<int32_t>(bondInvariant);
  }
}

//! The body of MorganAtomEnv::updateAdditionalOutput. \c distances() returns
//! the molecule's distance matrix, which atomsPerBit reads for an
//! environment beyond its central atom.
template <class Distances>
void updateAdditionalOutput(AdditionalOutput *additionalOutput,
                            std::uint64_t bitId, unsigned int atomId,
                            unsigned int layer, unsigned int numAtoms,
                            Distances distances) {
  if (additionalOutput->bitInfoMap) {
    (*additionalOutput->bitInfoMap)[bitId].emplace_back(atomId, layer);
  }
  if (additionalOutput->atomCounts) {
    (*additionalOutput->atomCounts)[atomId]++;
  }
  if (additionalOutput->atomToBits) {
    (*additionalOutput->atomToBits)[atomId].push_back(bitId);
  }
  if (additionalOutput->atomsPerBit) {
    std::vector<int> atomsInvolved;
    atomsInvolved.push_back(atomId);
    if (layer > 0) {
      const double *dm = distances();
      for (unsigned int i = 0; i < numAtoms; ++i) {
        if (static_cast<unsigned int>(dm[atomId * numAtoms + i] + .1) <=
                layer &&
            i != atomId) {
          atomsInvolved.push_back(i);
        }
      }
    }
    (*additionalOutput->atomsPerBit)[bitId].push_back(std::move(atomsInvolved));
  }
}

//! The body of MorganEnvGenerator::getEnvironments.
//! \c makeEnvironment(code, atomId, layer) returns an \c Environment, the
//! element type of the generator's result.
template <typename OutputType, class Environment, class Mol,
          class MakeEnvironment>
std::vector<Environment> getEnvironments(
    const Mol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *bondInvariants,
    MakeEnvironment makeEnvironment) {
  using A = MolAccessor<Mol>;
  using MorganFingerprint::MorganArguments;
  using MorganFingerprints::AccumTuple;
  PRECONDITION(atomInvariants && (atomInvariants->size() >= A::numAtoms(mol)),
               "bad atom invariants size");
  PRECONDITION(bondInvariants && (bondInvariants->size() >= A::numBonds(mol)),
               "bad bond invariants size");
  auto *morganArguments = dynamic_cast<MorganArguments *>(arguments);
  PRECONDITION(morganArguments, "bad arguments type");

  unsigned int nAtoms = A::numAtoms(mol);
  const unsigned int maxNumResults = (morganArguments->d_radius + 1) * nAtoms;

  std::vector<Environment> result = std::vector<Environment>();
  result.reserve(maxNumResults);

  // if we are using chirality, we need to make sure the atoms have R/S labels
  if (morganArguments->df_includeChirality && useCIPLabeler<Mol>()) {
    MorganChirality<Mol>::ensureLabels(mol);
  }

  std::vector<OutputType> currentInvariants(atomInvariants->size());
  std::copy(atomInvariants->begin(), atomInvariants->end(),
            currentInvariants.begin());
  // will hold bit ids calculated this round to be used as invariants next
  // round
  std::vector<OutputType> nextLayerInvariants(nAtoms);

  // will hold up to date invariants of neighboring atoms with bond
  // types, these invariants hold information from atoms around radius
  // as big as current layer around the current atom
  std::vector<std::pair<int32_t, uint32_t>> neighborhoodInvariants;
  // Max number of neighbors expected.
  neighborhoodInvariants.reserve(8);

  boost::dynamic_bitset<> includeAtoms(nAtoms);
  if (fromAtoms) {
    for (auto idx : *fromAtoms) {
      includeAtoms.set(idx, 1);
    }
  } else {
    includeAtoms.set();
  }

  boost::dynamic_bitset<> chiralAtoms(nAtoms);

  // these are the neighborhoods that have already been added
  // to the fingerprint
  std::unordered_set<boost::dynamic_bitset<>> neighborhoods;
  neighborhoods.reserve(maxNumResults);
  // these are the environments around each atom:
  std::vector<boost::dynamic_bitset<>> atomNeighborhoods(
      nAtoms, boost::dynamic_bitset<>(A::numBonds(mol)));
  // holds atoms in the environment (neighborhood) for the current layer for
  // each atom, starts with the immediate neighbors of atoms and expands
  // with every iteration
  std::vector<boost::dynamic_bitset<>> roundAtomNeighborhoods =
      atomNeighborhoods;
  boost::dynamic_bitset<> deadAtoms(nAtoms);

  // if df_onlyNonzeroInvariants is set order the atoms to make sure atoms
  // with zero invariants are processed last so that in case of duplicate
  // environments atoms with non-zero invariants are used
  std::vector<unsigned int> atomOrder(nAtoms);
  if (morganArguments->df_onlyNonzeroInvariants) {
    std::vector<std::pair<int32_t, uint32_t>> ordering;
    for (unsigned int i = 0; i < nAtoms; ++i) {
      if (!currentInvariants[i]) {
        ordering.emplace_back(1, i);
      } else {
        ordering.emplace_back(0, i);
      }
    }
    std::sort(ordering.begin(), ordering.end());
    for (unsigned int i = 0; i < nAtoms; ++i) {
      atomOrder[i] = ordering[i].second;
    }
  } else {
    for (unsigned int i = 0; i < nAtoms; ++i) {
      atomOrder[i] = i;
    }
  }

  // add the round 0 invariants to the result
  for (unsigned int i = 0; i < nAtoms; ++i) {
    if (includeAtoms[i]) {
      if (!morganArguments->df_onlyNonzeroInvariants || currentInvariants[i]) {
        result.push_back(makeEnvironment(currentInvariants[i], i, 0));
      }
    }
  }

  // now do our subsequent rounds:
  for (unsigned int layer = 0; layer < morganArguments->d_radius; ++layer) {
    std::vector<AccumTuple> allNeighborhoodsThisRound;
    for (auto atomIdx : atomOrder) {
      // skip atoms which will not generate unique environments
      // (neighborhoods) anymore
      if (!deadAtoms[atomIdx]) {
        const auto tAtom = A::atomWithIndex(mol, atomIdx);
        if (!A::degree(mol, tAtom)) {
          deadAtoms.set(atomIdx, 1);
          continue;
        }

        // add up to date invariants of neighbors
        // This should keep capacity, so reallocation only triggers if we
        // haven't seen a molecule of this size.
        neighborhoodInvariants.clear();

        for (const auto bond : A::atomBonds(mol, tAtom)) {
          const unsigned int bondIdx = A::bondIndex(mol, bond);
          roundAtomNeighborhoods[atomIdx][bondIdx] = 1;

          unsigned int oIdx = A::otherAtomIndex(mol, bond, atomIdx);
          roundAtomNeighborhoods[atomIdx] |= atomNeighborhoods[oIdx];

          auto bt = static_cast<int32_t>((*bondInvariants)[bondIdx]);
          neighborhoodInvariants.push_back(
              std::make_pair(bt, currentInvariants[oIdx]));
        }

        // sort the neighbor list:
        std::sort(neighborhoodInvariants.begin(), neighborhoodInvariants.end());
        // and now calculate the new invariant and test if the atom is newly
        // "chiral"
        std::uint32_t invar = layer;
        gboost::hash_combine(invar, currentInvariants[atomIdx]);
        bool looksChiral =
            (A::chiralTag(mol, tAtom) != Atom::CHI_UNSPECIFIED);
        for (std::vector<std::pair<int32_t, uint32_t>>::const_iterator it =
                 neighborhoodInvariants.begin();
             it != neighborhoodInvariants.end(); ++it) {
          // add the contribution to the new invariant:
          gboost::hash_combine(invar, *it);

          // check our "chirality":
          if (morganArguments->df_includeChirality && looksChiral &&
              !chiralAtoms[atomIdx]) {
            if (it->first != static_cast<int32_t>(Bond::SINGLE)) {
              looksChiral = false;
            } else if (it != neighborhoodInvariants.begin() &&
                       it->second == (it - 1)->second) {
              looksChiral = false;
            }
          }
        }

        if (morganArguments->df_includeChirality && looksChiral) {
          chiralAtoms[atomIdx] = 1;
          // add an extra value to the invariant to reflect chirality:
          const std::string cip = MorganChirality<Mol>::atomCode(mol, tAtom);
          if (cip == "R") {
            gboost::hash_combine(invar, 3);
          } else if (cip == "S") {
            gboost::hash_combine(invar, 2);
          } else {
            gboost::hash_combine(invar, 1);
          }
        }

        // this rounds bit id will be next rounds atom invariant, so we save
        // it here
        nextLayerInvariants[atomIdx] = static_cast<OutputType>(invar);

        // store the environment that generated this bit id along with the bit
        // id and the atom id
        allNeighborhoodsThisRound.push_back(
            std::make_tuple(roundAtomNeighborhoods[atomIdx],
                            static_cast<OutputType>(invar), atomIdx));
      }
    }

    std::sort(allNeighborhoodsThisRound.begin(),
              allNeighborhoodsThisRound.end());
    for (std::vector<AccumTuple>::const_iterator iter =
             allNeighborhoodsThisRound.begin();
         iter != allNeighborhoodsThisRound.end(); ++iter) {
      // if we haven't seen this exact environment before, add it to the
      // result
      if (morganArguments->df_includeRedundantEnvironments ||
          neighborhoods.count(std::get<0>(*iter)) == 0) {
        if (!morganArguments->df_onlyNonzeroInvariants ||
            (*atomInvariants)[std::get<2>(*iter)]) {
          if (includeAtoms[std::get<2>(*iter)]) {
            result.push_back(makeEnvironment(
                std::get<1>(*iter), std::get<2>(*iter), layer + 1));
            neighborhoods.insert(std::get<0>(*iter));
          }
        }
      } else {
        // we have seen this exact environment before, this atom
        // is now out of consideration:
        deadAtoms[std::get<2>(*iter)] = 1;
      }
    }

    // the invariants from this round become the next round invariants:
    currentInvariants.swap(nextLayerInvariants);
    std::fill(nextLayerInvariants.begin(), nextLayerInvariants.end(), 0);

    // this rounds calculated neighbors will be next rounds initial neighbors,
    // so the radius can grow every iteration
    atomNeighborhoods = roundAtomNeighborhoods;
  }

  return result;
}

}  // namespace
}  // namespace RDKit::Shared::Morgan

#endif
