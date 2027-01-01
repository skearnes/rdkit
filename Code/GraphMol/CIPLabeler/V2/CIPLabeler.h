//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file CIPLabeler/V2/CIPLabeler.h
//! CIPLabeler for v2's molecules: the labels, and the errors it raises, are
//! v1's; see GraphMol/CIPLabeler/CIPLabeler.h.
#ifndef RD_V2_CIPLABELER_H
#define RD_V2_CIPLABELER_H

#include <GraphMol/CIPLabeler/CIPLabeler.h>

namespace RDKit::v2::CIPLabeler {
using RDKit::CIPLabeler::assignCIPLabels;
}  // namespace RDKit::v2::CIPLabeler

#endif
