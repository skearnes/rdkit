//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_PYTHON_ATOMBOND_H
#define RD_V2_PYTHON_ATOMBOND_H

#include <nanobind/nanobind.h>

#include "MolHolder.h"

namespace RDKit::v2::python {

//! Binds v2.Atom, v2.Bond, and their enums, and adds the Mol methods that
//! return them.
void defineAtomsAndBonds(nanobind::module_ &m,
                         nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::v2::python

#endif
