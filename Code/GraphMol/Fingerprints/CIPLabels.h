//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file CIPLabels.h
//! How the fingerprints' chirality options get a molecule's CIP labels. This
//! header is internal to the library.
#ifndef RD_FINGERPRINTS_CIPLABELS_H
#define RD_FINGERPRINTS_CIPLABELS_H

#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/V2/RDMol.h>
#include <RDGeneral/Exceptions.h>

namespace RDKit::detail {

//! Whether the labels are CIPLabeler's. An ROMol's are legacy stereo
//! perception's when that is on; an RDMol ignores that setting.
inline bool usesCIPLabeler(const ROMol &) {
  return !Chirality::getUseLegacyStereoPerception();
}
inline bool usesCIPLabeler(const v2::RDMol &) { return true; }

//! Labels an ROMol that CIPLabeler has not labeled.
inline void ensureCIPLabels(const ROMol &mol) {
  if (!mol.hasProp(common_properties::_CIPComputed)) {
    CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
  }
}
//! Raises ValueErrorException for an RDMol without labels, which its caller
//! assigns, since the fingerprints leave the molecule as it is.
inline void ensureCIPLabels(const v2::RDMol &mol) {
  if (!mol.hasProp(common_properties::_CIPComputed)) {
    throw ValueErrorException(
        "the chirality options need CIPLabeler's labels: assign them first "
        "with v2's CIPLabeler");
  }
}

}  // namespace RDKit::detail

#endif
