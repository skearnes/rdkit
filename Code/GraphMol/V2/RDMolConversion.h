//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file RDMolConversion.h

  \brief Conversion between RDMol and ROMol.

  These let a v1 function run on an RDMol until it accepts one directly.
  Both directions keep the order of atoms, bonds, conformers, and each
  atom's bonds, so indices in a result refer to the same atoms and bonds in
  either molecule.

  Carried over: atoms, bonds, bond stereo atoms, atom and bond flags,
  conformers, molecule, atom, and bond properties with their computed flags,
  stereo groups, substance groups, ring information with ring families,
  monomer information, bookmarks, and whether stereochemistry has been
  assigned. An atom's valence cache is copied when the source atom's cache is
  set, so a cache that recomputing would change, as after setAromaticity,
  stays as it was.

  A v1 atom with noImplicit, or with explicit hydrogens, becomes an atom whose
  implicit hydrogen count is fixed at its v1 total; toRWMol writes a fixed
  count as explicit hydrogens with noImplicit. A v1 atom with explicit
  hydrogens and without noImplicit therefore comes back with noImplicit.

  Query atoms and bonds, and atoms with macro atom information, have no
  RDMol counterpart here; converting a molecule that has them throws
  ValueErrorException.
*/
#pragma once

#include <RDGeneral/export.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/RWMol.h>

namespace RDKit::v2 {

//! Returns an RDMol with the same contents as \c mol.
/*!
  \throws ValueErrorException if \c mol has query atoms or bonds, an atom
  with macro atom information, or a conformer whose ID does not fit in an
  int32_t.
*/
RDKIT_GRAPHMOLV2_EXPORT RDMol toRDMol(const ROMol &mol);

//! Returns an RWMol with the same contents as \c mol.
/*!
  ROMol merges absolute stereo groups, so several in \c mol become one.

  \throws ValueErrorException if \c mol has query atoms or bonds, or an atom
  whose bonds are not in index order, which ROMol cannot represent.
*/
RDKIT_GRAPHMOLV2_EXPORT RWMol toRWMol(const RDMol &mol);

}  // namespace RDKit::v2
