//
//  Copyright (C) 2021 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file GenericGroups/Shared/GenericGroups.h
//! The body of GenericGroups::convertGenericQueriesToSubstanceGroups, as a
//! template over the molecule type. GenericGroups.cpp builds it for v1's
//! molecules; it includes its handle specializations first.
#ifndef RD_SHARED_GENERICGROUPS_H
#define RD_SHARED_GENERICGROUPS_H

#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/types.h>

#include <string>
#include <utility>

namespace RDKit::Shared::GenericGroups {
// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
//! The body of GenericGroups::convertGenericQueriesToSubstanceGroups: adds a
//! superatom group labeled with each atom's generic query label, and clears
//! the label.
template <class Mol>
void convertGenericQueriesToSubstanceGroups(Mol &mol) {
  const MolHandle molecule(mol);
  for (const auto atom : molecule.atoms()) {
    std::string label;
    if (atom.getPropIfPresent(common_properties::_QueryAtomGenericLabel,
                              label)) {
      auto sg = molecule.newSubstanceGroup("SUP");
      sg.setProp("LABEL", label);
      sg.addAtomWithIdx(atom.getIdx());
      molecule.addSubstanceGroup(std::move(sg));
      atom.clearProp(common_properties::_QueryAtomGenericLabel);
    }
  }
}
}  // namespace
}  // namespace RDKit::Shared::GenericGroups

#endif
