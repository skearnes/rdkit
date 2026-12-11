//
//  Copyright (C) 2002-2021 Greg Landrum and T5 Informatics GmbH
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#pragma once

#include <GraphMol/SubstanceGroup.h>

#include <string>

namespace RDKit {
class RWMol;

namespace SGroupWriting {
//! The V2000 property lines for the molecule's substance groups.
const std::string GetMolFileSGroupInfo(const RWMol &mol);

//! The V3000 lines for one substance group, numbered \c idx. The order of the
//! labels is defined in the spec.
const std::string GetV3000MolFileSGroupLines(const unsigned int idx,
                                             const SubstanceGroup &sgroup);
}  // namespace SGroupWriting
}  // namespace RDKit
