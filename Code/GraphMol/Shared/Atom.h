//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Atom.h
//! The body of numPiElectrons, a template over the molecule type. Atom.cpp
//! builds it for ROMol and V2/Atom.cpp for v2's molecule, each after
//! including its MolAccessor specialization. The namespace is Atoms because
//! one named Atom would hide RDKit::Atom from the other shared bodies.
#ifndef RD_SHARED_ATOM_H
#define RD_SHARED_ATOM_H

#include <GraphMol/Atom.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Invariant.h>

namespace RDKit::Shared::Atoms {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The body of numPiElectrons: 1 for an aromatic atom, 0 for an sp3 one, and
//! otherwise the explicit valence less the atom's explicit hydrogens and the
//! bonds that contribute to its valence.
template <class Mol, class AtomRef>
unsigned int numPiElectrons(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  unsigned int res = 0;
  if (A::atomIsAromatic(mol, atom)) {
    res = 1;
  } else if (A::hybridization(mol, atom) != Atom::SP3) {
    auto val = static_cast<unsigned int>(A::explicitValence(mol, atom));
    unsigned int physical_bonds = A::numExplicitHs(mol, atom);
    for (const auto bond : A::atomBonds(mol, atom)) {
      if (A::valenceContrib(mol, bond, atom) != 0.0) {
        ++physical_bonds;
      }
    }
    CHECK_INVARIANT(val >= physical_bonds,
                    "explicit valence exceeds atom degree");
    res = val - physical_bonds;
  }
  return res;
}

}  // namespace
}  // namespace RDKit::Shared::Atoms

#endif
