//
//  Copyright (C) 2004-2024 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Chirality.h
//! The bodies of cleanupStereoGroups and cleanupChirality, as templates over
//! the molecule type. Chirality.cpp builds them for v1's molecules and
//! V2/Chirality.cpp for v2's; each includes its MolAccessor specialization
//! first. The namespace is not Shared::Chirality, which would hide
//! RDKit::Chirality from the other Shared namespaces.
#ifndef RD_SHARED_CHIRALITY_H
#define RD_SHARED_CHIRALITY_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>

#include <ranges>
#include <utility>
#include <vector>

namespace RDKit::Shared::ChiralityCleanup {
using BondStereo = Bond::BondStereo;
using ChiralType = Atom::ChiralType;
using HybridizationType = Atom::HybridizationType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol>
void cleanupStereoGroups(Mol &mol) {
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
    bool keep = true;
    for (const auto atom : A::stereoGroupAtoms(mol, groupIdx)) {
      if (A::chiralTag(mol, atom) == ChiralType::CHI_UNSPECIFIED) {
        keep = false;
      } else {
        okatoms.push_back(atom);
      }
    }
    for (const auto bond : A::stereoGroupBonds(mol, groupIdx)) {
      if (A::bondStereo(mol, bond) != BondStereo::STEREOATROPCCW &&
          A::bondStereo(mol, bond) != BondStereo::STEREOATROPCW) {
        keep = false;
      } else {
        okbonds.push_back(bond);
      }
    }

    if (keep) {
      A::copyStereoGroup(mol, groupIdx, newGroups);
    } else if (!okatoms.empty()) {
      A::addStereoGroup(newGroups, A::stereoGroupType(mol, groupIdx),
                        std::move(okatoms), std::move(okbonds),
                        A::stereoGroupReadId(mol, groupIdx));
    }
  }
  A::setStereoGroups(mol, std::move(newGroups));
}

// removes chirality markers from sp and sp2 hybridized centers:
template <class Mol>
void cleanupChirality(Mol &mol) {
  using A = MolAccessor<Mol>;
  bool needCleanupStereoGroups = false;
  for (const auto atom : A::atoms(mol)) {
    switch (A::chiralTag(mol, atom)) {
      case ChiralType::CHI_TETRAHEDRAL_CW:
      case ChiralType::CHI_TETRAHEDRAL_CCW:
        if (A::hybridization(mol, atom) != HybridizationType::SP3) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        }
        break;

      case ChiralType::CHI_TETRAHEDRAL:
        if (A::hybridization(mol, atom) != HybridizationType::SP3) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        } else if (A::chiralPermutation(mol, atom) > 2) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;

      case ChiralType::CHI_SQUAREPLANAR: {
        const auto degree = A::totalDegree(mol, atom);
        if (degree < 2 || degree > 4) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
        } else if (A::chiralPermutation(mol, atom) > 3) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;
      }

      case ChiralType::CHI_TRIGONALBIPYRAMIDAL: {
        const auto degree = A::totalDegree(mol, atom);
        if (degree < 2 || degree > 5) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
        } else if (A::chiralPermutation(mol, atom) > 20) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;
      }

      case ChiralType::CHI_OCTAHEDRAL: {
        const auto degree = A::totalDegree(mol, atom);
        if (degree < 2 || degree > 6) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
        } else if (A::chiralPermutation(mol, atom) > 30) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;
      }

      default:
        /* ??? Handle other types in future.  */
        break;
    }
  }
  if (needCleanupStereoGroups) {
    cleanupStereoGroups(mol);
  }
}
}  // namespace
}  // namespace RDKit::Shared::ChiralityCleanup

#endif
