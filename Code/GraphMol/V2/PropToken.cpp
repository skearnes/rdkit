//
//  Copyright (C) 2025 NVIDIA Corporation & Affiliates and other RDKit
//  contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/PropToken.h>

namespace RDKit::v2::common_properties {
const PropToken _chiralPermutationToken = PropToken(_chiralPermutation);
const PropToken _MolFileBondEndPtsToken = PropToken(_MolFileBondEndPts);
const PropToken _MolFileBondAttachToken = PropToken(_MolFileBondAttach);
const PropToken molAtomMapNumberToken = PropToken(molAtomMapNumber);
const PropToken _CIPCodeToken = PropToken(_CIPCode);
const PropToken _CIPComputedToken = PropToken(_CIPComputed);
}  // namespace RDKit::v2::common_properties
