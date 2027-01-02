//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file DescriptorTemplates.h
//! What the templates behind the descriptors of ROMol and RDMol share. Not for
//! client code.
#ifndef RD_DESCRIPTORTEMPLATES_H
#define RD_DESCRIPTORTEMPLATES_H

#include <GraphMol/MolAccess.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDMolAccess.h>

#include <type_traits>
#include <vector>

namespace RDKit::Descriptors::detail {

//! Whether the functions store their results on a const \c Mol, and return the
//! stored ones unless forced to calculate them.
template <class Mol>
constexpr bool storesResults = std::is_same_v<std::remove_const_t<Mol>, ROMol>;

//! The topological distance matrix. The ROMol stores it under a name that
//! starts with \c prefix, which can be null.
inline const double *getDistanceMat(const ROMol &mol, bool useBO,
                                    const char *prefix, std::vector<double> &) {
  const bool useAtomWts = false;
  const bool force = true;
  return MolOps::getDistanceMat(mol, useBO, useAtomWts, force, prefix);
}
//! \overload
//! \c matrix holds the result.
inline const double *getDistanceMat(const RDMol &mol, bool useBO, const char *,
                                    std::vector<double> &matrix) {
  matrix = MolOps::getDistanceMat(mol, useBO);
  return matrix.data();
}

}  // namespace RDKit::Descriptors::detail

#endif
