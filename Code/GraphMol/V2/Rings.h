//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/Rings.h
//! Rings.h's ring utilities for v2::RDMol.
#ifndef RD_V2_RINGS_H
#define RD_V2_RINGS_H

#include <GraphMol/Rings.h>
#include <RDGeneral/export.h>

namespace RDKit {
class RingInfo;
}  // namespace RDKit

namespace RDKit::v2 {
class RDMol;

namespace MolOps {
//! Finds \c mol's rings as fastFindRings does, into \c ringInfo, leaving
//! the molecule's own ring info as it is.
RDKIT_GRAPHMOLV2_EXPORT void fastFindRings(const RDMol &mol,
                                           RingInfo &ringInfo);

//! Finds \c mol's rings as symmetrizeSSSR does, into \c ringInfo, leaving
//! the molecule's own ring info as it is.
/*!
  \return the number of rings found
*/
RDKIT_GRAPHMOLV2_EXPORT int symmetrizeSSSR(const RDMol &mol, RingInfo &ringInfo,
                                           bool includeDativeBonds = false,
                                           bool includeHydrogenBonds = false);
}  // namespace MolOps
}  // namespace RDKit::v2

namespace RingUtils {
//! Converts each ring from atom indices to bond indices, as Rings.h's
//! overload for ROMol does.
RDKIT_GRAPHMOLV2_EXPORT void convertToBonds(const VECT_INT_VECT &res,
                                          VECT_INT_VECT &brings,
                                          const RDKit::v2::RDMol &mol);
}  // namespace RingUtils

#endif
