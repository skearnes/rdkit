//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_PYTHON_MOLSUPPLIERS_H
#define RD_V2_PYTHON_MOLSUPPLIERS_H

#include <nanobind/nanobind.h>

namespace RDKit::python {

//! Binds SDMolSupplier and ForwardSDMolSupplier, which read SD files as v2's
//! Mols.
void defineMolSuppliers(nanobind::module_ &m);

}  // namespace RDKit::python

#endif
