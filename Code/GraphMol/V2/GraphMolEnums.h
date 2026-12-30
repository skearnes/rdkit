//
//  Copyright (C) 2025 NVIDIA Corporation & Affiliates and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#pragma once

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>

#include <cstdint>

namespace RDKit::v2 {

//! v1's atom enums, and NeighborType
namespace AtomEnums {
using HybridizationType = RDKit::Atom::HybridizationType;
using ChiralType = RDKit::Atom::ChiralType;

//! Which of an atom's neighbors a count includes.
enum class NeighborType : std::uint8_t {
  //! Atoms in the graph.
  EXPLICIT,
  //! Implicit hydrogens, which are not in the graph.
  IMPLICIT,
  //! Both.
  ALL
};
}  // namespace AtomEnums

//! v1's bond enums
namespace BondEnums {
using BondType = RDKit::Bond::BondType;
using BondDir = RDKit::Bond::BondDir;
using BondStereo = RDKit::Bond::BondStereo;
}  // namespace BondEnums

}  // namespace RDKit::v2
