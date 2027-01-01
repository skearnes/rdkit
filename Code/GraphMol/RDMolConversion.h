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

  These let an ROMol function run on an RDMol until it accepts one directly.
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

  An ROMol's atom with noImplicit, or with explicit hydrogens, becomes an atom
  whose implicit hydrogen count is fixed at its ROMol total; toRWMol writes a
  fixed count as explicit hydrogens with noImplicit. An ROMol's atom with
  explicit hydrogens and without noImplicit therefore comes back with
  noImplicit.

  Queries keep their class, values, negation, description, and type label, and
  read each value with the function that their description names. The matches
  that ROMol stores in a recursive query are not copied.

  Atoms with macro atom information have no RDMol counterpart here; converting a
  molecule that has them throws ValueErrorException.
*/
#pragma once

#include <RDGeneral/export.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RWMol.h>

namespace RDKit {

//! Returns an RDMol with the same contents as \c mol.
/*!
  \throws ValueErrorException if \c mol has a query whose class or description
  is not one of RDKit's, an atom with macro atom information, or a conformer
  whose ID does not fit in an int32_t.
*/
RDKIT_GRAPHMOL_EXPORT RDMol toRDMol(const ROMol &mol);

//! Returns an RWMol with the same contents as \c mol.
/*!
  ROMol merges absolute stereo groups, so several in \c mol become one.

  \throws ValueErrorException if \c mol has a query whose class or description
  is not one of RDKit's, or an atom whose bonds are not in index order, which
  ROMol cannot represent.
*/
RDKIT_GRAPHMOL_EXPORT RWMol toRWMol(const RDMol &mol);

}  // namespace RDKit
