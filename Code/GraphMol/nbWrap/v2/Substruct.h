//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file Substruct.h

  \brief Python methods that search a v2 Mol for a substructure.
*/
#ifndef RD_V2_PYTHON_SUBSTRUCT_H
#define RD_V2_PYTHON_SUBSTRUCT_H

#include <nanobind/nanobind.h>

#include "MolHolder.h"

namespace RDKit::python {

//! Adds the search methods to v2's Mol.
void defineSubstructureSearch(nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::python

#endif
