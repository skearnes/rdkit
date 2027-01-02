//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_PYTHON_CONFORMERS_H
#define RD_V2_PYTHON_CONFORMERS_H

#include <nanobind/nanobind.h>

#include "MolHolder.h"

namespace RDKit::python {

//! Binds v2's Conformer and adds the Mol methods that return, add, and remove
//! conformers.
void defineConformers(nanobind::module_ &m, nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::python

#endif
