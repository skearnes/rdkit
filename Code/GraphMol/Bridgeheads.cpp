//
// Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "RDKitBase.h"
#include "Bridgeheads.h"
#include "MolAccess.h"
#include "RDMolAccess.h"

#include <iostream>
#include <boost/dynamic_bitset.hpp>
#include <vector>
#include <set>
#include <algorithm>
#include <unordered_map>

namespace RDKit {
using Shared::MolHandle;
namespace MolOps {

namespace details {
// returns indices for all pairs of rings that share at least two bonds along
// with the shared bond indices
template <class Mol>
std::vector<
    std::pair<std::pair<unsigned int, unsigned int>, std::vector<unsigned int>>>
findRingPairs(MolHandle<Mol> mol, const RingInfo *ringInfo,
              unsigned int minCommonBonds,
              const std::vector<unsigned int> &onlyWithAtoms) {
  PRECONDITION(ringInfo->isInitialized(), "RingInfo must be initialized");
  const auto &rings = ringInfo->bondRings();

  boost::dynamic_bitset<> ringsToUse(ringInfo->numRings());
  if (onlyWithAtoms.empty()) {
    ringsToUse.set();
  } else {
    for (auto i : onlyWithAtoms) {
      for (auto r : ringInfo->atomMembers(i)) {
        ringsToUse.set(r);
      }
    }
  }

  std::vector<boost::dynamic_bitset<>> ringMasks(rings.size());
  for (auto i = ringsToUse.find_first(); i != boost::dynamic_bitset<>::npos;
       i = ringsToUse.find_next(i)) {
    ringMasks[i].resize(mol.getNumBonds());
    for (auto b : rings[i]) {
      ringMasks[i].set(b);
    }
  }
  std::vector<std::pair<std::pair<unsigned int, unsigned int>,
                        std::vector<unsigned int>>>
      ringPairs;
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

std::vector<
    std::pair<std::pair<unsigned int, unsigned int>, std::vector<unsigned int>>>
findRingPairs(const ROMol &mol, unsigned int minCommonBonds,
              const std::vector<unsigned int> &onlyWithAtoms) {
  return findRingPairs(MolHandle(mol), mol.getRingInfo(), minCommonBonds,
                       onlyWithAtoms);
}
}  // namespace details

namespace {

template <class Mol>
std::vector<Bridgehead> bridgeheadFinder(
    MolHandle<Mol> mol, const RingInfo *ringinfo,
    const std::vector<unsigned int> &onlyWithAtoms) {
  // find pairs of rings that share at least two bonds:
  const auto ringPairs =
      details::findRingPairs(mol, ringinfo, 2, onlyWithAtoms);

  // mark all bonds that are part of the shared rings
  boost::dynamic_bitset<> bondsAreInSharedRings(mol.getNumBonds());
  const auto bondRings = ringinfo->bondRings();
  for (const auto &[pr, sharedBonds] : ringPairs) {
    for (const auto pri : {pr.first, pr.second}) {
      for (const auto bi : bondRings[pri]) {
        bondsAreInSharedRings.set(bi);
      }
    }
  }

  std::unordered_map<unsigned int, unsigned int> atomSharedRingBondCount;
  // lambda to count the number of shared ring bonds for at atom
  auto getAtomSharedRingBondCount = [&bondsAreInSharedRings, ringinfo, mol](
                                        unsigned int ai, unsigned int i,
                                        unsigned int j) {
    const auto bondRings = ringinfo->bondRings();
    const auto &ringi = bondRings[i];
    const auto &ringj = bondRings[j];
    unsigned int ringBondCount = 0;
    for (const auto bnd : mol.atomBonds(mol.getAtomWithIdx(ai))) {
      const auto bi = bnd->getIdx();
      if (bondsAreInSharedRings.test(bi) &&
          (std::ranges::find(ringi, bi) != ringi.end() ||
           std::ranges::find(ringj, bi) != ringj.end())) {
        ++ringBondCount;
      }
    }
    return ringBondCount;
  };

  const auto atomRings = ringinfo->atomRings();
  std::vector<Bridgehead> bridgeheads;
  for (const auto &[pr, sharedBonds] : ringPairs) {
    const auto &[i, j] = pr;
    const auto &ringi = atomRings[i];
    const auto &ringj = atomRings[j];
    // Find atoms with at least three ring bonds that are common to both rings.
    // We know that these can only be involved in the shared bonds, so we can
    // limit the atoms we consider to the atoms involved in those bonds.
    std::set<unsigned int> commonAtoms;
    for (const auto bi : sharedBonds) {
      auto bondi = mol.getBondWithIdx(bi);
      for (const auto ai : {bondi->getBeginAtomIdx(), bondi->getEndAtomIdx()}) {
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

  // Implementation for finding bridgeheads goes here
  return bridgeheads;
}
}  // namespace

std::vector<Bridgehead> findBridgeheads(
    ROMol &mol, const std::vector<unsigned int> &onlyWithAtoms) {
  // We don't get a complete list of all of the bridghead pairs unless we have
  // the symmetric set of smallest rings.
  if (!mol.getRingInfo()->isSymmSssr()) {
    MolOps::symmetrizeSSSR(mol);
  }
  return bridgeheadFinder(MolHandle(mol), mol.getRingInfo(), onlyWithAtoms);
}

std::vector<Bridgehead> findBridgeheads(
    const RDMol &mol, const std::vector<unsigned int> &onlyWithAtoms) {
  RingInfo found;
  const RingInfo *rings = &mol.getRingInfo();
  if (!rings->isSymmSssr()) {
    symmetrizeSSSR(mol, found);
    rings = &found;
  }
  return bridgeheadFinder(MolHandle(mol), rings, onlyWithAtoms);
}

namespace {
//! Returns the bridgehead atoms in \c bridgeheads that are in
//! \c onlyWithAtoms, if it has any.
std::vector<unsigned int> bridgeheadAtomsIn(
    const std::vector<Bridgehead> &bridgeheads,
    const std::vector<unsigned int> &onlyWithAtoms) {
  std::set<unsigned int> bridgeheadAtoms;
  for (const auto &bh : bridgeheads) {
    if (!onlyWithAtoms.empty()) {
      if (std::ranges::find(onlyWithAtoms, bh.atom1) != onlyWithAtoms.end()) {
        bridgeheadAtoms.insert(bh.atom1);
      }
      if (std::ranges::find(onlyWithAtoms, bh.atom2) != onlyWithAtoms.end()) {
        bridgeheadAtoms.insert(bh.atom2);
      }
    } else {
      bridgeheadAtoms.insert(bh.atom1);
      bridgeheadAtoms.insert(bh.atom2);
    }
  }
  std::vector<unsigned int> result(bridgeheadAtoms.begin(),
                                   bridgeheadAtoms.end());
  return result;
}
}  // namespace

std::vector<unsigned int> findBridgeheadAtoms(
    const ROMol &mol, const std::vector<unsigned int> &onlyWithAtoms) {
  // We can find all of the bridgehead atoms with only the SSSR rings, we don't
  // need the symmetric set
  if (!mol.getRingInfo()->isSssrOrBetter()) {
    MolOps::findSSSR(mol);
  }
  return bridgeheadAtomsIn(
      bridgeheadFinder(MolHandle(mol), mol.getRingInfo(), onlyWithAtoms),
      onlyWithAtoms);
}
std::vector<unsigned int> findBridgeheadAtoms(
    const RDMol &mol, const std::vector<unsigned int> &onlyWithAtoms) {
  RingInfo found;
  const RingInfo *rings = &mol.getRingInfo();
  if (!rings->isSssrOrBetter()) {
    symmetrizeSSSR(mol, found);
    rings = &found;
  }
  return bridgeheadAtomsIn(
      bridgeheadFinder(MolHandle(mol), rings, onlyWithAtoms), onlyWithAtoms);
}

}  // namespace MolOps

bool detail::isAtomBridgehead(const RDMol &mol, const RingInfo &rings,
                              atomindex_t atomIdx) {
  const auto atom = MolHandle(mol).getAtomWithIdx(atomIdx);
  if (atom.getDegree() < 3) {
    return false;
  }
  unsigned int numRingBonds = 0;
  for (const auto bondIdx : atom.bondDescriptors()) {
    if (rings.numBondRings(bondIdx)) {
      ++numRingBonds;
    }
  }
  if (numRingBonds < 3) {
    return false;
  }
  const auto bridgeheads =
      RDKit::MolOps::bridgeheadFinder(MolHandle(mol), &rings, {atomIdx});
  return std::ranges::any_of(bridgeheads, [atomIdx](const auto &bh) {
    return bh.atom1 == atomIdx || bh.atom2 == atomIdx;
  });
}
}  // namespace RDKit

std::ostream &operator<<(std::ostream &target,
                         const RDKit::MolOps::Bridgehead &bh) {
  target << "Bridgehead(atom1=" << bh.atom1 << ", atom2=" << bh.atom2
         << ", ring1=[";
  std::copy(bh.ring1.begin(), bh.ring1.end(),
            std::ostream_iterator<unsigned int>(target, ", "));
  target << "], ring2=[";
  std::copy(bh.ring2.begin(), bh.ring2.end(),
            std::ostream_iterator<unsigned int>(target, ", "));
  target << "])";
  return target;
}