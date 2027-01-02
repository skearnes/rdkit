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

  \brief Python methods that search a v2 Mol for a substructure, and the
  parameters of a search.
*/
#ifndef RD_V2_PYTHON_SUBSTRUCT_H
#define RD_V2_PYTHON_SUBSTRUCT_H

#include <nanobind/nanobind.h>

#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/Exceptions.h>

#include "MolHolder.h"

namespace RDKit::python {

//! Returns the parameters for a search that runs without the GIL.
//! \throws ValueErrorException if \c params has a Python function.
inline RDMolSubstructMatchParameters toRDMolParameters(
    const SubstructMatchParameters &params) {
  if (params.extraFinalCheck || params.extraAtomCheck ||
      params.extraBondCheck) {
    throw ValueErrorException(
        "The functions set by setExtraFinalCheck, setExtraAtomCheckFunc, and "
        "setExtraBondCheckFunc take v1 molecules, atoms, and bonds, so a "
        "search of a v2 Mol cannot call them. Search ToV1() instead.");
  }
  return params;
}

//! Adds the search methods to v2's Mol.
void defineSubstructureSearch(nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::python

#endif
