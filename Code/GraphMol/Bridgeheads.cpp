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
#include <GraphMol/MolAccess.h>
#include <GraphMol/Shared/Bridgeheads.h>

#include <iostream>
#include <boost/dynamic_bitset.hpp>
#include <vector>
#include <set>
#include <algorithm>
#include <unordered_map>

namespace RDKit {
namespace MolOps {

namespace details {
// returns indices for all pairs of rings that share at least two bonds along
// with the shared bond indices
std::vector<
    std::pair<std::pair<unsigned int, unsigned int>, std::vector<unsigned int>>>
findRingPairs(const ROMol &mol, unsigned int minCommonBonds,
              const std::vector<unsigned int> &onlyWithAtoms) {
  return Shared::Bridgeheads::findRingPairs(mol, *mol.getRingInfo(),
                                            minCommonBonds, onlyWithAtoms);
}
}  // namespace details

std::vector<Bridgehead> findBridgeheads(
    ROMol &mol, const std::vector<unsigned int> &onlyWithAtoms) {
  // We don't get a complete list of all of the bridghead pairs unless we have
  // the symmetric set of smallest rings.
  if (!mol.getRingInfo()->isSymmSssr()) {
    MolOps::symmetrizeSSSR(mol);
  }
  return Shared::Bridgeheads::findBridgeheads(mol, *mol.getRingInfo(),
                                              onlyWithAtoms);
}

std::vector<unsigned int> findBridgeheadAtoms(
    const ROMol &mol, const std::vector<unsigned int> &onlyWithAtoms) {
  // We can find all of the bridgehead atoms with only the SSSR rings, we don't
  // need the symmetric set
  if (!mol.getRingInfo()->isSssrOrBetter()) {
    MolOps::findSSSR(mol);
  }
  auto bridgeheads = Shared::Bridgeheads::findBridgeheads(
      mol, *mol.getRingInfo(), onlyWithAtoms);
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

}  // namespace MolOps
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