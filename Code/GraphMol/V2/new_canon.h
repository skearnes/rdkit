//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/new_canon.h
//! Canonical atom ranking for v2::RDMol, as new_canon.h's for ROMol.
#ifndef RD_V2_NEW_CANON_H
#define RD_V2_NEW_CANON_H

#include <GraphMol/new_canon.h>

namespace RDKit::v2 {
namespace Canon {
using RDKit::Canon::rankFragmentAtoms;
using RDKit::Canon::rankMolAtoms;
}  // namespace Canon
}  // namespace RDKit::v2

#endif
