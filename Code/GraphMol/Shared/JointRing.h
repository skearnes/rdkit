//
//  Copyright (C) 2026 ETH Zurich
//  Created by: Katharina Buchthal
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/JointRing.h
//! The body of collectJRConstraints, as a template over the molecule type.
//! JointRing.cpp builds it for v1's molecules; it includes its MolAccessor
//! specialization first.
#ifndef RD_SHARED_JOINTRING_H
#define RD_SHARED_JOINTRING_H

#include <GraphMol/JointRing.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/types.h>

#include <vector>

namespace RDKit::Shared::JointRings {
// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
//! The body of collectJRConstraints: for each joint ring ID, the atoms that
//! name it as joint and as excluded.
template <class Mol>
std::vector<JointRingConstraint> collectJRConstraints(const Mol &mol) {
  using A = MolAccessor<Mol>;
  std::vector<JointRingConstraint> jrToAtomIdx;
  auto transfer = [&jrToAtomIdx](const auto &b, const auto value,
                                 const bool exclude = false) {
    for (const auto idx : b) {
      if (idx >= jrToAtomIdx.size()) {
        jrToAtomIdx.resize(idx + 1u);
      }
      if (exclude) {
        jrToAtomIdx[idx].excluded.emplace_back(value);
      } else {
        jrToAtomIdx[idx].joint.emplace_back(value);
      }
    }
  };
  for (const auto atom : A::atoms(mol)) {
    JointRingIds jrIndices;
    if (!A::atomPropIfPresent(mol, atom, common_properties::_CXJointRingIDs,
                              jrIndices)) {
      continue;
    }
    const unsigned int atomIdx = A::atomIndex(mol, atom);
    transfer(jrIndices.joint, atomIdx);
    transfer(jrIndices.excluded, atomIdx, true);
  }
  return jrToAtomIdx;
}
}  // namespace
}  // namespace RDKit::Shared::JointRings

#endif
