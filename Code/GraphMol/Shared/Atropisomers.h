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
//! The bodies of cleanupAtropisomerStereoGroups and
//! getAtropisomerAtomsAndBonds, as templates over the molecule type.
//! Atropisomers.cpp builds them for v1's molecules and V2/Atropisomers.cpp for
//! v2's; each includes its MolAccessor specialization first. The namespace is
//! not Shared::Atropisomers, which would hide RDKit::Atropisomers from the
//! other Shared namespaces.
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

namespace RDKit::Shared::AtropisomerBonds {
namespace {
//! The body of Atropisomers::getAtropisomerAtomsAndBonds: each end atom of
//! \c bond with its other bonds, the bond to the lower-indexed neighbor first
//! when there are two. Returns false if an end has no other bond.
template <class Mol, class BondRef, class AtomAndBonds>
bool getAtropisomerAtomsAndBonds(const Mol &mol, BondRef bond,
                                 AtomAndBonds atomsAndBondVects[2]) {
  using A = MolAccessor<Mol>;
  atomsAndBondVects[0].first = A::beginAtom(mol, bond);
  atomsAndBondVects[1].first = A::endAtom(mol, bond);

  for (int bondAtomIndex = 0; bondAtomIndex < 2; ++bondAtomIndex) {
    auto &[atom, bonds] = atomsAndBondVects[bondAtomIndex];
    for (const auto nbrBond : A::atomBonds(mol, atom)) {
      if (nbrBond == bond) {
        continue;  // a bond is NOT its own neighbor
      }
      bonds.push_back(nbrBond);
    }
    if (bonds.empty()) {
      return false;  // no neighbor bonds found
    }

    // make sure the bond with the lowest atom is first
    const auto atomIdx = A::atomIndex(mol, atom);
    if (bonds.size() == 2 && A::otherAtomIndex(mol, bonds[1], atomIdx) <
                                 A::otherAtomIndex(mol, bonds[0], atomIdx)) {
      std::swap(bonds[0], bonds[1]);
    }
  }

  return true;
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerBonds

#endif
