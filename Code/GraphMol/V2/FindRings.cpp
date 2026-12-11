//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/Rings.h>
#include <GraphMol/Shared/FindRings.h>
#include <GraphMol/Shared/MolHandles.h>

#include <vector>

namespace RDKit::Shared::FindRings {
namespace {
template <>
VECT_INT_VECT molFrags(const v2::RDMol &mol) {
  const MolHandle molecule(mol);
  const unsigned int nats = molecule.getNumAtoms();
  std::vector<int> mapping(nats, -1);
  int numFrags = 0;
  std::vector<atomindex_t> stack;
  for (atomindex_t start = 0; start < nats; ++start) {
    if (mapping[start] >= 0) {
      continue;
    }
    mapping[start] = numFrags;
    stack.push_back(start);
    while (!stack.empty()) {
      const auto curr = stack.back();
      stack.pop_back();
      for (const auto nbr : molecule.getAtomWithIdx(curr).neighbors()) {
        if (mapping[nbr.getIdx()] < 0) {
          mapping[nbr.getIdx()] = numFrags;
          stack.push_back(nbr.getIdx());
        }
      }
    }
    ++numFrags;
  }
  VECT_INT_VECT frags(numFrags);
  for (unsigned int i = 0; i < nats; ++i) {
    frags[mapping[i]].push_back(i);
  }
  return frags;
}
}  // namespace
}  // namespace RDKit::Shared::FindRings

namespace RingUtils {
void convertToBonds(const VECT_INT_VECT &res, VECT_INT_VECT &brings,
                    const RDKit::v2::RDMol &mol) {
  RDKit::Shared::FindRings::ringsToBonds(res, brings, mol);
}
}  // namespace RingUtils

namespace RDKit::v2::MolOps {
int findSSSR(RDMol &mol, VECT_INT_VECT *res, bool includeDativeBonds,
             bool includeHydrogenBonds) {
  if (!res) {
    VECT_INT_VECT rings;
    return findSSSR(mol, rings, includeDativeBonds, includeHydrogenBonds);
  } else {
    return findSSSR(mol, (*res), includeDativeBonds, includeHydrogenBonds);
  }
}

int findSSSR(RDMol &mol, VECT_INT_VECT &res, bool includeDativeBonds,
             bool includeHydrogenBonds) {
  return RDKit::Shared::FindRings::findSSSR(mol, res, includeDativeBonds,
                                            includeHydrogenBonds);
}

int symmetrizeSSSR(RDMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
    throw ValueErrorException(
        "v2 has no legacy ring finding: use the RDL or DEFAULT algorithm");
  }
  return RDKit::Shared::FindRings::symmetrizeSSSR(
      mol, res, algorithm, recalcSSSR, includeDativeBonds,
      includeHydrogenBonds);
}

void fastFindRings(RDMol &mol) {
  RDKit::Shared::FindRings::fastFindRings(mol);
}

void fastFindRings(const RDMol &mol, RingInfo &ringInfo) {
  RDKit::Shared::FindRings::fastFindRings(mol, ringInfo);
}

int symmetrizeSSSR(const RDMol &mol, RingInfo &ringInfo,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  VECT_INT_VECT res;
  return RDKit::Shared::FindRings::symmetrizeSSSR(
      mol, ringInfo, res, true, includeDativeBonds, includeHydrogenBonds);
}

void findRingFamilies(RDMol &mol, bool includeDativeBonds,
                      bool includeHydrogenBonds) {
  RDKit::Shared::FindRings::findRingFamilies(mol, includeDativeBonds,
                                            includeHydrogenBonds);
}
}  // namespace RDKit::v2::MolOps
