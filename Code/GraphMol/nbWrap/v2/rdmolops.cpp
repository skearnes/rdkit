//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <nanobind/nanobind.h>

#include "MolHolder.h"

namespace nb = nanobind;

NB_MODULE(rdmolops, m) {
  m.doc() = "RDKit v2's molecule operations, with v1's Python names.";
  nb::module_::import_("rdkit.Chem.v2.rdchem");
}
