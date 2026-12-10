//
//  Copyright (C) 2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Bridgeheads.h
//! The bodies of MolOps::details::findRingPairs and MolOps::findBridgeheads,
//! as templates over the molecule type. Bridgeheads.cpp builds them for v1's
//! molecules and V2/Chirality.cpp for v2's; each includes its MolAccessor
//! specialization first. Rings come from the RingInfo the caller passes, which
//! must hold the symmetrized SSSR for findBridgeheads to find every pair.
#ifndef RD_SHARED_BRIDGEHEADS_H
#define RD_SHARED_BRIDGEHEADS_H

#include <GraphMol/Bridgeheads.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Invariant.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace RDKit::Shared::Bridgeheads {
using RingPairs = std::vector<std::pair<std::pair<unsigned int, unsigned int>,
                                        std::vector<unsigned int>>>;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
//! The body of MolOps::details::findRingPairs: the pairs of \c rings that
//! share at least \c minCommonBonds bonds, with the shared bond indices.
template <class Mol>
RingPairs findRingPairs(const Mol &mol, const RingInfo &ringInfo,
                        unsigned int minCommonBonds,
                        const std::vector<unsigned int> &onlyWithAtoms) {
  using A = MolAccessor<Mol>;
  PRECONDITION(ringInfo.isInitialized(), "RingInfo must be initialized");
  const auto &rings = ringInfo.bondRings();

  boost::dynamic_bitset<> ringsToUse(ringInfo.numRings());
  if (onlyWithAtoms.empty()) {
    ringsToUse.set();
  } else {
    for (auto i : onlyWithAtoms) {
      for (auto r : ringInfo.atomMembers(i)) {
        ringsToUse.set(r);
      }
    }
  }

  std::vector<boost::dynamic_bitset<>> ringMasks(rings.size());
  for (auto i = ringsToUse.find_first(); i != boost::dynamic_bitset<>::npos;
       i = ringsToUse.find_next(i)) {
    ringMasks[i].resize(A::numBonds(mol));
    for (auto b : rings[i]) {
      ringMasks[i].set(b);
    }
  }
  RingPairs ringPairs;
  for (auto i = ringsToUse.find_first(); i != boost::dynamic_bitset<>::npos;
       i = ringsToUse.find_next(i)) {
    for (auto j = ringsToUse.find_next(i); j != boost::dynamic_bitset<>::npos;
         j = ringsToUse.find_next(j)) {
      auto commonBonds = ringMasks[i] & ringMasks[j];
      if (commonBonds.count() < minCommonBonds) {
        continue;
      }
      std::vector<unsigned int> sharedBonds;
      size_t pos = commonBonds.find_first();
      while (pos != boost::dynamic_bitset<>::npos) {
        sharedBonds.push_back(pos);
        pos = commonBonds.find_next(pos);
      }
      ringPairs.emplace_back(std::make_pair(i, j), sharedBonds);
    }
  }
  return ringPairs;
}

//! The body of MolOps::findBridgeheads, finding them in \c ringInfo's rings.
template <class Mol>
std::vector<MolOps::Bridgehead> findBridgeheads(
    const Mol &mol, const RingInfo &ringInfo,
    const std::vector<unsigned int> &onlyWithAtoms) {
  using A = MolAccessor<Mol>;
  // find pairs of rings that share at least two bonds:
  const auto ringPairs = findRingPairs(mol, ringInfo, 2, onlyWithAtoms);

  // mark all bonds that are part of the shared rings
  boost::dynamic_bitset<> bondsAreInSharedRings(A::numBonds(mol));
  const auto &bondRings = ringInfo.bondRings();
  for (const auto &[pr, sharedBonds] : ringPairs) {
    for (const auto pri : {pr.first, pr.second}) {
      for (const auto bi : bondRings[pri]) {
        bondsAreInSharedRings.set(bi);
      }
    }
  }

  // lambda to count the number of shared ring bonds for at atom
  auto getAtomSharedRingBondCount = [&bondsAreInSharedRings, &bondRings, &mol](
                                        unsigned int ai, unsigned int i,
                                        unsigned int j) {
    const auto &ringi = bondRings[i];
    const auto &ringj = bondRings[j];
    unsigned int ringBondCount = 0;
    for (const auto bnd : A::atomBonds(mol, A::atomWithIndex(mol, ai))) {
      const auto bi = A::bondIndex(mol, bnd);
      if (bondsAreInSharedRings.test(bi) &&
          (std::ranges::find(ringi, bi) != ringi.end() ||
           std::ranges::find(ringj, bi) != ringj.end())) {
        ++ringBondCount;
      }
    }
    return ringBondCount;
  };

  const auto &atomRings = ringInfo.atomRings();
  std::vector<MolOps::Bridgehead> bridgeheads;
  for (const auto &[pr, sharedBonds] : ringPairs) {
    const auto &[i, j] = pr;
    const auto &ringi = atomRings[i];
    const auto &ringj = atomRings[j];
    // Find atoms with at least three ring bonds that are common to both rings.
    // We know that these can only be involved in the shared bonds, so we can
    // limit the atoms we consider to the atoms involved in those bonds.
    std::set<unsigned int> commonAtoms;
    for (const auto bi : sharedBonds) {
      const auto bondi = A::bondWithIndex(mol, bi);
      for (const auto ai :
           {A::beginAtomIndex(mol, bondi), A::endAtomIndex(mol, bondi)}) {
        if (getAtomSharedRingBondCount(ai, i, j) < 3) {
          continue;
        }
        if (std::ranges::find(ringi, ai) != ringi.end() &&
            std::ranges::find(ringj, ai) != ringj.end()) {
          commonAtoms.insert(ai);
        }
      }
    }

    if (commonAtoms.size() == 2) {
      auto it = commonAtoms.begin();
      unsigned int atom1 = *it;
      ++it;
      unsigned int atom2 = *it;
      if (!onlyWithAtoms.empty()) {
        if (std::ranges::find(onlyWithAtoms, atom1) == onlyWithAtoms.end() &&
            std::ranges::find(onlyWithAtoms, atom2) == onlyWithAtoms.end()) {
          continue;
        }
      }
      bridgeheads.emplace_back(
          atom1, atom2, std::vector<unsigned int>(ringi.begin(), ringi.end()),
          std::vector<unsigned int>(ringj.begin(), ringj.end()));
    }
  }
  return bridgeheads;
}
}  // namespace
}  // namespace RDKit::Shared::Bridgeheads

#endif
