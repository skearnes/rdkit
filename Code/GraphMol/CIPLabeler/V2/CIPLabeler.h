//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file CIPLabeler/V2/CIPLabeler.h
//! CIPLabeler for v2's molecules: the labels, and the errors it raises, are
//! v1's; see GraphMol/CIPLabeler/CIPLabeler.h.
#ifndef RD_V2_CIPLABELER_H
#define RD_V2_CIPLABELER_H

#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <RDGeneral/export.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit::v2 {
class RDMol;

namespace CIPLabeler {

//! Assigns CIP labels to the molecule's stereocenters and stereo bonds.
/*!
  Labels the atoms with tetrahedral chiral tags, the double bonds with a
  defined stereo, and the atropisomer bonds, as v1's assignCIPLabels does.

  \param mol the molecule to label. The labels go in the _CIPCode property
    of each atom and bond, the order of the ranked neighbors in
    _CIPNeighborOrder, and the molecule gets a computed _CIPComputed.
  \param maxRecursiveIterations the most recursive comparisons the labeling
    may make, or zero for no limit. Raises
    RDKit::CIPLabeler::MaxIterationsExceeded past it.
*/
RDKIT_CIPLABELERV2_EXPORT void assignCIPLabels(
    RDMol &mol, unsigned int maxRecursiveIterations = 0);

//! Assigns CIP labels to the selected atoms and bonds.
/*!
  \param mol the molecule to label.
  \param atoms a bit for each atom, set for those to label. Unselected
    stereocenters may still be used to label a selected one, but keep their
    labels.
  \param bonds a bit for each bond, set for those to label.
  \param maxRecursiveIterations as for the overload without a selection.

  Sets _CIPComputed only when every atom and bond is selected.
*/
RDKIT_CIPLABELERV2_EXPORT void assignCIPLabels(
    RDMol &mol, const boost::dynamic_bitset<> &atoms,
    const boost::dynamic_bitset<> &bonds,
    unsigned int maxRecursiveIterations = 0);

}  // namespace CIPLabeler
}  // namespace RDKit::v2

#endif
