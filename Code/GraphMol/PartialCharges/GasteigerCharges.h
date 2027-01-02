//
//  Copyright (C) 2003-2011 Rational Discovery LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#ifndef _RD_GASTEIGERCHARGES_H
#define _RD_GASTEIGERCHARGES_H

#include <vector>

namespace RDKit {
class ROMol;
class RDMol;
RDKIT_PARTIALCHARGES_EXPORT void computeGasteigerCharges(
    const ROMol *mol, int nIter = 12, bool throwOnParamFailure = false);
RDKIT_PARTIALCHARGES_EXPORT void computeGasteigerCharges(
    const ROMol &mol, int nIter = 12, bool throwOnParamFailure = false);
RDKIT_PARTIALCHARGES_EXPORT void computeGasteigerCharges(
    const ROMol &mol, std::vector<double> &charges, int nIter = 12,
    bool throwOnParamFailure = false);

//! Calculates the charges and stores them on the atoms.
RDKIT_PARTIALCHARGES_EXPORT void computeGasteigerCharges(
    RDMol &mol, int nIter = 12, bool throwOnParamFailure = false);
//! Calculates the charges and stores nothing on the molecule. \c hCharges, if
//! not null, receives the total charge of each atom's implicit hydrogens.
RDKIT_PARTIALCHARGES_EXPORT void computeGasteigerCharges(
    const RDMol &mol, std::vector<double> &charges, int nIter = 12,
    bool throwOnParamFailure = false, std::vector<double> *hCharges = nullptr);
}  // namespace RDKit

#endif
