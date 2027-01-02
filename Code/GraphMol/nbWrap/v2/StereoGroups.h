//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_PYTHON_STEREOGROUPS_H
#define RD_V2_PYTHON_STEREOGROUPS_H

#include <nanobind/nanobind.h>

#include "MolHolder.h"

namespace RDKit::python {

//! Binds v2's StereoGroup, the functions that make stereo groups and set their
//! IDs, and the Mol methods that return and replace them.
void defineStereoGroups(nanobind::module_ &m, nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::python

#endif
