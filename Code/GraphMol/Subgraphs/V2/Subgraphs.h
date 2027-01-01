//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Subgraphs/V2/Subgraphs.h
//! The overloads of Subgraphs.h's functions that take v2's molecule, by their
//! v2 names.
#ifndef RD_SUBGRAPHS_V2_SUBGRAPHS_H
#define RD_SUBGRAPHS_V2_SUBGRAPHS_H

#include <GraphMol/Subgraphs/Subgraphs.h>

namespace RDKit::v2 {
using RDKit::findAllPathsOfLengthN;
using RDKit::findAllPathsOfLengthsMtoN;
using RDKit::findAllSubgraphsOfLengthN;
using RDKit::findAllSubgraphsOfLengthsMtoN;
}  // namespace RDKit::v2

#endif
