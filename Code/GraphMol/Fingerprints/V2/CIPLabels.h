//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/CIPLabels.h
//! The stereo information that the chirality options of v2's fingerprints
//! read: CIPLabeler's labels, stored on the molecule, as v1's read them
//! without legacy stereo perception. v1 assigns what a molecule lacks: its
//! stereochemistry, on a copy, and its labels, in place. v2 raises there,
//! since its generators take a const molecule: the caller assigns the
//! stereochemistry with v2::MolOps::assignStereochemistry and the labels with
//! v2's CIPLabeler.
#ifndef RD_V2_FINGERPRINTS_CIPLABELS_H
#define RD_V2_FINGERPRINTS_CIPLABELS_H

#include <GraphMol/V2/PropToken.h>
#include <GraphMol/V2/RDMol.h>
#include <RDGeneral/Exceptions.h>

#include <cstdint>
#include <string>

namespace RDKit::v2::detail {

//! Raises ValueErrorException for a molecule without its stereochemistry,
//! which v1 would assign on a copy.
inline void requireStereochemistry(const RDMol &mol) {
  if (!mol.getIsStereochemDone()) {
    throw ValueErrorException(
        "the chirality options need the molecule's stereochemistry "
        "assigned: assign it first with v2's assignStereochemistry");
  }
}

//! Raises ValueErrorException for a molecule without _CIPComputed, whose
//! labels v1 would assign with CIPLabeler.
inline void requireCIPLabels(const RDMol &mol) {
  if (!mol.hasProp(common_properties::_CIPComputedToken)) {
    throw ValueErrorException(
        "the chirality options need CIPLabeler's labels: assign them first "
        "with v2's CIPLabeler");
  }
}

//! The atom's stored CIP label, or an empty string.
inline std::string atomCIPCode(const RDMol &mol, atomindex_t atom) {
  std::string code;
  mol.getAtomPropIfPresent(common_properties::_CIPCodeToken, atom, code);
  return code;
}

//! The bond's stored CIP label, or an empty string.
inline std::string bondCIPCode(const RDMol &mol, std::uint32_t bond) {
  std::string code;
  mol.getBondPropIfPresent(common_properties::_CIPCodeToken, bond, code);
  return code;
}

}  // namespace RDKit::v2::detail

#endif
