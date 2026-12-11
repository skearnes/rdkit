//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/RDKitFPGenerator.h
//! The bodies of the RDKit fingerprint's atom invariants, path enumeration,
//! query bonds, bond hashes, environments, and additional output, templates
//! over the molecule type. FingerprintUtil.cpp and RDKitFPGenerator.cpp build
//! them for ROMol and V2/RDKitFPGenerator.cpp for v2's molecule, each after
//! including its handle specializations and its
//! findAllSubgraphsOfLengthsMtoN and findAllPathsOfLengthsMtoN, which the
//! calls here find by argument type. The namespace is not Shared::RDKitFP,
//! which would hide RDKit::RDKitFP from code in RDKit::Shared.
#ifndef RD_SHARED_RDKITFPGENERATOR_H
#define RD_SHARED_RDKITFPGENERATOR_H

#include <GraphMol/Bond.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Shared/MolHandles.h>
#include <GraphMol/Subgraphs/Subgraphs.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/hash/hash.hpp>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace RDKit::Shared::RDKitFingerprint {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The body of RDKitFPUtils::buildDefaultRDKitFingerprintAtomInvariants and
//! RDKitFPAtomInvGenerator::getAtomInvariants: each atom's atomic number and
//! aromatic flag.
template <class Mol>
void defaultAtomInvariants(const Mol &mol,
                           std::vector<std::uint32_t> &invariants) {
  const MolHandle molecule(mol);
  invariants.clear();
  invariants.reserve(molecule.getNumAtoms());
  for (unsigned int i = 0; i < molecule.getNumAtoms(); ++i) {
    const auto atom = molecule.getAtomWithIdx(i);
    unsigned int aHash = (atom.getAtomicNum() % 128) << 1 |
                         static_cast<unsigned int>(atom.getIsAromatic());
    invariants.push_back(aHash);
  }
}

//! The body of RDKitFPUtils::enumerateAllPaths. \c ignoreAtoms is a pointer
//! to the bitset of atoms to skip, or null.
template <class Mol, class IgnoreAtoms>
void enumerateAllPaths(const Mol &mol, INT_PATH_LIST_MAP &allPaths,
                       const std::vector<std::uint32_t> *fromAtoms,
                       bool branchedPaths, bool useHs, unsigned int minPath,
                       unsigned int maxPath, IgnoreAtoms ignoreAtoms) {
  const MolHandle molecule(mol);
  PRECONDITION(!ignoreAtoms || ignoreAtoms->size() == molecule.getNumAtoms(),
               "bad ignoreAtoms size");
  if (!fromAtoms) {
    if (branchedPaths) {
      int rootedAtAtom = -1;
      allPaths = findAllSubgraphsOfLengthsMtoN(mol, minPath, maxPath, useHs,
                                               rootedAtAtom, ignoreAtoms);
    } else {
      bool useBonds = true;
      int rootedAtAtom = -1;
      bool onlyShortestPaths = false;
      allPaths = findAllPathsOfLengthsMtoN(mol, minPath, maxPath, useBonds,
                                           useHs, rootedAtAtom,
                                           onlyShortestPaths, ignoreAtoms);
    }
  } else {
    for (auto aidx : *fromAtoms) {
      INT_PATH_LIST_MAP tPaths;
      if (branchedPaths) {
        tPaths = findAllSubgraphsOfLengthsMtoN(mol, minPath, maxPath, useHs,
                                               aidx, ignoreAtoms);
      } else {
        bool useBonds = true;
        bool onlyShortestPaths = false;
        tPaths =
            findAllPathsOfLengthsMtoN(mol, minPath, maxPath, useBonds, useHs,
                                      aidx, onlyShortestPaths, ignoreAtoms);
      }
      for (INT_PATH_LIST_MAP::const_iterator tpit = tPaths.begin();
           tpit != tPaths.end(); ++tpit) {
        allPaths[tpit->first].insert(allPaths[tpit->first].begin(),
                                     tpit->second.begin(), tpit->second.end());
      }
    }
  }
}

//! The body of RDKitFPUtils::identifyQueryBonds. Fills \c bondCache with
//! each bond's descriptor, by index, and sets bits of \c isQueryBond for
//! each bond with a complex query (1) or a complex query on its begin (2) or
//! end (4) atom. \c isQueryBond holds an entry per bond.
template <class Mol, class BondCache>
void identifyQueryBonds(const Mol &mol, BondCache &bondCache,
                        std::vector<short> &isQueryBond) {
  const MolHandle molecule(mol);
  bondCache.resize(molecule.getNumBonds());
  for (unsigned int i = 0; i < molecule.getNumBonds(); ++i) {
    const auto bond = molecule.getBondWithIdx(i);
    isQueryBond[i] = 0x0;
    bondCache[i] = bond.descriptor();
    if (bond.isComplexQuery()) {
      isQueryBond[i] = 0x1;
    }
    if (molecule.getAtomWithIdx(bond.getBeginAtomIdx()).isComplexQuery()) {
      isQueryBond[i] |= 0x2;
    }
    if (molecule.getAtomWithIdx(bond.getEndAtomIdx()).isComplexQuery()) {
      isQueryBond[i] |= 0x4;
    }
  }
}

//! The body of RDKitFPUtils::generateBondHashes. \c bondCache holds each
//! bond's descriptor, by index, and \c isQueryBond is nonzero for each bond
//! whose paths are skipped.
template <class Mol, class BondCache>
std::vector<unsigned int> generateBondHashes(
    const Mol &mol, boost::dynamic_bitset<> &atomsInPath,
    const BondCache &bondCache, const std::vector<short> &isQueryBond,
    const PATH_TYPE &path, bool useBondOrder,
    const std::vector<std::uint32_t> *atomInvariants) {
  const MolHandle molecule(mol);
  PRECONDITION(
      !atomInvariants || atomInvariants->size() >= molecule.getNumAtoms(),
      "bad atomInvariants size");

  std::vector<unsigned int> bondHashes;
  atomsInPath.reset();
  bool queryInPath = false;
  std::vector<unsigned int> atomDegrees(molecule.getNumAtoms(), 0);
  for (unsigned int i = 0; i < path.size() && !queryInPath; ++i) {
    const BondHandle<const Mol> bi(mol, bondCache[path[i]]);
    CHECK_INVARIANT(bi, "bond not in cache");
    atomDegrees[bi.getBeginAtomIdx()]++;
    atomDegrees[bi.getEndAtomIdx()]++;
    atomsInPath.set(bi.getBeginAtomIdx());
    atomsInPath.set(bi.getEndAtomIdx());
    if (isQueryBond[path[i]]) {
      queryInPath = true;
    }
  }
  if (queryInPath) {
    return bondHashes;
  }

  // calculate the bond hashes:
  std::vector<unsigned int> bondNbrs(path.size(), 0);
  bondHashes.reserve(path.size() + 1);

  for (unsigned int i = 0; i < path.size(); ++i) {
    const BondHandle<const Mol> bi(mol, bondCache[path[i]]);
    const unsigned int biBegin = bi.getBeginAtomIdx();
    const unsigned int biEnd = bi.getEndAtomIdx();
    for (unsigned int j = i + 1; j < path.size(); ++j) {
      const BondHandle<const Mol> bj(mol, bondCache[path[j]]);
      const unsigned int bjBegin = bj.getBeginAtomIdx();
      const unsigned int bjEnd = bj.getEndAtomIdx();
      if (biBegin == bjBegin || biBegin == bjEnd || biEnd == bjBegin ||
          biEnd == bjEnd) {
        ++bondNbrs[i];
        ++bondNbrs[j];
      }
    }
    // we have the count of neighbors for bond bi, compute its hash:
    unsigned int a1Hash = (*atomInvariants)[biBegin];
    unsigned int a2Hash = (*atomInvariants)[biEnd];
    unsigned int deg1 = atomDegrees[biBegin];
    unsigned int deg2 = atomDegrees[biEnd];
    if (a1Hash < a2Hash) {
      std::swap(a1Hash, a2Hash);
      std::swap(deg1, deg2);
    } else if (a1Hash == a2Hash && deg1 < deg2) {
      std::swap(deg1, deg2);
    }
    unsigned int bondHash = 1;
    if (useBondOrder) {
      if (bi.getIsAromatic() || bi.getBondType() == Bond::AROMATIC) {
        // makes sure aromatic bonds always hash as aromatic
        bondHash = Bond::AROMATIC;
      } else {
        bondHash = bi.getBondType();
      }
    }
    std::uint32_t ourHash = bondNbrs[i];
    gboost::hash_combine(ourHash, bondHash);
    gboost::hash_combine(ourHash, a1Hash);
    gboost::hash_combine(ourHash, deg1);
    gboost::hash_combine(ourHash, a2Hash);
    gboost::hash_combine(ourHash, deg2);
    bondHashes.push_back(ourHash);
  }
  return bondHashes;
}

//! The body of RDKitFPAtomEnv::updateAdditionalOutput, for the environment
//! of the path \c bondPath through the atoms \c atomsInPath.
inline void updateAdditionalOutput(AdditionalOutput *additionalOutput,
                                   std::uint64_t bitId,
                                   const boost::dynamic_bitset<> &atomsInPath,
                                   const INT_VECT &bondPath) {
  if (additionalOutput->bitPaths) {
    (*additionalOutput->bitPaths)[bitId].push_back(bondPath);
  }
  if (additionalOutput->atomToBits || additionalOutput->atomCounts ||
      additionalOutput->atomsPerBit) {
    if (additionalOutput->atomsPerBit) {
      (*additionalOutput->atomsPerBit)[bitId].emplace_back();
    }
    for (size_t i = 0; i < atomsInPath.size(); ++i) {
      if (atomsInPath[i]) {
        if (additionalOutput->atomsPerBit) {
          (*additionalOutput->atomsPerBit)[bitId].back().push_back(i);
        }
        if (additionalOutput->atomToBits) {
          auto &alist = additionalOutput->atomToBits->at(i);
          if (std::find(alist.begin(), alist.end(), bitId) == alist.end()) {
            alist.push_back(bitId);
          }
        }
        if (additionalOutput->atomCounts) {
          additionalOutput->atomCounts->at(i)++;
        }
      }
    }
  }
}

//! The body of RDKitFPEnvGenerator::getEnvironments.
/*!
  \c makeEnvironment(bitId, atomsInPath, path) returns an \c Environment, the
  element type of the generator's result. Paths through a bond or atom with a
  complex query set no bits.
*/
template <typename OutputType, class Environment, class Mol,
          class MakeEnvironment>
std::vector<Environment> getEnvironments(
    const Mol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *ignoreAtoms,
    const std::vector<std::uint32_t> *atomInvariants,
    MakeEnvironment makeEnvironment) {
  const MolHandle molecule(mol);
  PRECONDITION(
      !atomInvariants || atomInvariants->size() >= molecule.getNumAtoms(),
      "bad atomInvariants size");

  auto *fpArguments = dynamic_cast<RDKitFP::RDKitFPArguments *>(arguments);
  PRECONDITION(fpArguments, "bad arguments type");

  std::vector<Environment> result;

  INT_PATH_LIST_MAP allPaths;

  boost::dynamic_bitset<> ignoreAtomsBitset;
  if (ignoreAtoms) {
    ignoreAtomsBitset.resize(molecule.getNumAtoms());
    std::ranges::for_each(*ignoreAtoms, [&](const auto atomIdx) {
      ignoreAtomsBitset.set(atomIdx);
    });
  }
  enumerateAllPaths(mol, allPaths, fromAtoms, fpArguments->df_branchedPaths,
                    fpArguments->df_useHs, fpArguments->d_minPath,
                    fpArguments->d_maxPath,
                    ignoreAtoms ? &ignoreAtomsBitset : nullptr);

  std::vector<short> isQueryBond(molecule.getNumBonds(), 0);
  std::vector<BondDescriptor<const Mol>> bondCache;
  identifyQueryBonds(mol, bondCache, isQueryBond);

  boost::dynamic_bitset<> atomsInPath(molecule.getNumAtoms());
  for (INT_PATH_LIST_MAP_CI paths = allPaths.begin(); paths != allPaths.end();
       paths++) {
    for (const auto &path : paths->second) {
      std::vector<std::uint32_t> bondHashes = generateBondHashes(
          mol, atomsInPath, bondCache, isQueryBond, path,
          fpArguments->df_useBondOrder, atomInvariants);
      if (!bondHashes.size()) {
        continue;
      }

      // hash the path to generate a seed:
      unsigned long seed;
      if (path.size() > 1) {
        std::sort(bondHashes.begin(), bondHashes.end());

        // The number of distinct atoms in the path distinguishes C1CC1 from
        // CC(C)C.
        bondHashes.push_back(static_cast<std::uint32_t>(atomsInPath.count()));
        seed = gboost::hash_range(bondHashes.begin(), bondHashes.end());
      } else {
        seed = bondHashes[0];
      }

      result.push_back(
          makeEnvironment(static_cast<OutputType>(seed), atomsInPath, path));
    }
  }

  return result;
}

}  // namespace
}  // namespace RDKit::Shared::RDKitFingerprint

#endif
