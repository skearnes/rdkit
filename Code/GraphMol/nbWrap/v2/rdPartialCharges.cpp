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

#include <GraphMol/PartialCharges/GasteigerCharges.h>
#include <GraphMol/RDMol.h>

#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

NB_MODULE(rdPartialCharges, m) {
  m.doc() =
      "RDKit v2's partial charges, with v1's Python names. The function takes a "
      "v2 molecule, and gives the values that v1's gives.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");

  m.def(
      "ComputeGasteigerCharges",
      [](RDKit::python::MolHolder &holder, int nIter,
         bool throwOnParamFailure) {
        RDKit::python::writeMol(holder, [&](RDKit::RDMol &mol) {
          RDKit::computeGasteigerCharges(mol, nIter, throwOnParamFailure);
        });
      },
      "mol"_a, "nIter"_a = 12, "throwOnParamFailure"_a = false,
      "Computes the atoms' Gasteiger charges, with the iterative procedure of "
      "Gasteiger and Marsili (Tetrahedron vol 36, 3219-3228 (1980)).\n\n"
      "Sets each atom's computed property _GasteigerCharge to its charge, and "
      "_GasteigerHCharge to the total charge of its implicit hydrogens.\n\n"
      "nIter is the number of iterations. throwOnParamFailure raises "
      "ValueError for an atom that has no parameters, and leaves the molecule "
      "as it was. Without it, such an atom's parameters are zero, which leaves "
      "the atom out of the iterations.");
}
