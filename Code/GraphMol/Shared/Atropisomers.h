//
//  Copyright (C) 2004-2021 Tad hurst/CDD  and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Atropisomers.h
//! The body of cleanupAtropisomerStereoGroups, as a template over the
//! molecule type. Atropisomers.cpp builds it for v1's molecules and
//! V2/Atropisomers.cpp for v2's; each includes its MolAccessor specialization
//! first. The namespace is not Shared::Atropisomers, which would hide
//! RDKit::Atropisomers from the other Shared namespaces.
#ifndef RD_SHARED_ATROPISOMERS_H
#define RD_SHARED_ATROPISOMERS_H

#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>

#include <algorithm>
#include <ranges>
#include <utility>
#include <vector>

namespace RDKit::Shared::AtropisomerCleanup {
using BondStereo = Bond::BondStereo;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol>
void cleanupAtropisomerStereoGroups(Mol &mol) {
  using A = MolAccessor<Mol>;
  const auto numGroups = A::numStereoGroups(mol);
  if (!numGroups) {
    return;
  }
  using AtomRef =
      std::ranges::range_value_t<decltype(A::stereoGroupAtoms(mol, 0))>;
  using BondRef =
      std::ranges::range_value_t<decltype(A::stereoGroupBonds(mol, 0))>;
  auto newGroups = A::newStereoGroups(mol);
  for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
    std::vector<AtomRef> okatoms;
    std::vector<BondRef> okbonds;

    for (const auto atom : A::stereoGroupAtoms(mol, groupIdx)) {
      bool foundAtrop = false;
      for (const auto bond : A::atomBonds(mol, atom)) {
        if (A::bondStereo(mol, bond) == BondStereo::STEREOATROPCCW ||
            A::bondStereo(mol, bond) == BondStereo::STEREOATROPCW) {
          foundAtrop = true;
          if (std::find(okbonds.begin(), okbonds.end(), bond) ==
              okbonds.end()) {
            okbonds.push_back(bond);
          }
        }
      }

      if (!foundAtrop) {
        okatoms.push_back(atom);
      }
    }

    if (okbonds.empty()) {
      A::copyStereoGroup(mol, groupIdx, newGroups);
    } else {
      A::addStereoGroup(newGroups, A::stereoGroupType(mol, groupIdx),
                        std::move(okatoms), std::move(okbonds));
    }
  }
  A::setStereoGroups(mol, std::move(newGroups));
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerCleanup

#endif
