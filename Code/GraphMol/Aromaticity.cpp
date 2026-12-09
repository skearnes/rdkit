//
//  Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/Rings.h>
#include <RDGeneral/types.h>
#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <set>
#include <unordered_set>
#include <vector>

#include <GraphMol/Shared/Aromaticity.h>

namespace RingUtils {
using namespace RDKit;

void pickFusedRings(int curr, const INT_INT_VECT_MAP &neighMap, INT_VECT &res,
                    boost::dynamic_bitset<> &done, int /* depth */) {
  // Use an explicit DFS stack instead of recursion. Large fused systems can
  // contain thousands of rings, which overflows the comparatively small
  // default thread stack on Windows.
  auto pos = neighMap.find(curr);
  PRECONDITION(pos != neighMap.end(), "bad argument");
  done[curr] = 1;
  res.push_back(curr);

  // Each entry stores a ring index and the next neighbor to visit. Advancing
  // neighbors one at a time preserves the preorder traversal of the old
  // recursive implementation.
  std::vector<std::pair<int, unsigned>> stack;
  stack.emplace_back(curr, 0);
  while (!stack.empty()) {
    auto &[ringIdx, nextNeighbor] = stack.back();
    const auto &neighs = neighMap.find(ringIdx)->second;
    if (nextNeighbor == neighs.size()) {
      // No more neighbors to visit for this ring
      stack.pop_back();
      continue;
    }

    const auto neigh = neighs[nextNeighbor];

    // this advances the "neighbor to visit" index in the current
    // element in the stack (note that nextNeighbor is a reference,
    // and that we haven't popped the stack!)
    ++nextNeighbor;

    if (done[neigh]) {
      continue;
    }

    // We haven't seen this ring yet, so add it to the stack
    pos = neighMap.find(neigh);
    CHECK_INVARIANT(pos != neighMap.end(), "neighboring ring not found");
    done[neigh] = 1;
    res.push_back(neigh);
    stack.emplace_back(neigh, 0);
  }
}

void makeRingNeighborMap(const VECT_INT_VECT &brings,
                         INT_INT_VECT_MAP &neighMap, unsigned int maxSize,
                         unsigned int maxOverlapSize) {
  auto nrings = rdcast<int>(brings.size());
  int i, j;
  INT_VECT ring1;

  for (i = 0; i < nrings; ++i) {
    // create an empty INT_VECT at neighMap[i] if it does not yet exist
    neighMap[i];
    if (maxSize && brings[i].size() > maxSize) {
      continue;
    }
    ring1 = brings[i];
    for (j = i + 1; j < nrings; ++j) {
      if (maxSize && brings[j].size() > maxSize) {
        continue;
      }
      INT_VECT inter;
      Intersect(ring1, brings[j], inter);
      if (inter.size() > 0 &&
          (!maxOverlapSize || inter.size() <= maxOverlapSize)) {
        neighMap[i].push_back(j);
        neighMap[j].push_back(i);
      }
    }
  }
}

VECT_INT_VECT findFusedRingSystems(const VECT_INT_VECT &rings) {
  const auto nRings = rdcast<int>(rings.size());

  // Union-find over ring indices. Each set is labeled by its lowest ring
  // index, so systems come out ordered by their first ring.
  INT_VECT parent(nRings);
  std::iota(parent.begin(), parent.end(), 0);
  auto findRoot = [&parent](int ringIdx) {
    while (parent[ringIdx] != ringIdx) {
      parent[ringIdx] = parent[parent[ringIdx]];
      ringIdx = parent[ringIdx];
    }
    return ringIdx;
  };

  // for each atom/bond, the first ring containing it
  INT_VECT firstRingWith;
  for (int ringIdx = 0; ringIdx < nRings; ++ringIdx) {
    for (auto idx : rings[ringIdx]) {
      if (idx >= rdcast<int>(firstRingWith.size())) {
        firstRingWith.resize(idx + 1, -1);
      }
      if (firstRingWith[idx] < 0) {
        firstRingWith[idx] = ringIdx;
      } else {
        const auto root1 = findRoot(ringIdx);
        const auto root2 = findRoot(firstRingWith[idx]);
        parent[std::max(root1, root2)] = std::min(root1, root2);
      }
    }
  }

  VECT_INT_VECT res;
  INT_VECT systemIdx(nRings, -1);
  for (int ringIdx = 0; ringIdx < nRings; ++ringIdx) {
    auto &sysIdx = systemIdx[findRoot(ringIdx)];
    if (sysIdx < 0) {
      sysIdx = rdcast<int>(res.size());
      res.emplace_back();
    }
    res[sysIdx].push_back(ringIdx);
  }
  return res;
}

}  // end of namespace RingUtils

namespace RDKit {
namespace Shared::Aromaticity {
namespace {
// The hydrogens become explicit.
template <>
struct AromaticHydrogens<RWMol> {
  static void fixCount(RWMol &, Atom *atom, unsigned int numHs) {
    atom->setNumExplicitHs(numHs);
    atom->calcImplicitValence(false);
  }
};
}  // namespace
}  // namespace Shared::Aromaticity

namespace MolOps {
int countAtomElec(const Atom *at) {
  PRECONDITION(at, "bad atom");
  return Shared::Aromaticity::countDonatableElectrons(at->getOwningMol(), at);
}

void setMMFFAromaticity(RWMol &mol) {
  Shared::Aromaticity::setMMFFAromaticity(mol);
}

int setAromaticity(RWMol &mol, AromaticityModel model, int (*func)(RWMol &)) {
  return Shared::Aromaticity::setAromaticity(mol, model, func);
}
}  // namespace MolOps
}  // namespace RDKit
