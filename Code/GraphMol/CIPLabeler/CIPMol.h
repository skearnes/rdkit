//
//
//  Copyright (C) 2020 Schrödinger, LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#pragma once

#include <memory>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/Shared/MolHandles.h>

#include "Descriptor.h"
#include "Mancude.h"

namespace RDKit {

namespace CIPLabeler {
using Shared::AtomHandle;
using Shared::BondHandle;
using Shared::MolHandle;

template <class Mol>
class CIPMol {
 public:
  CIPMol() = delete;

  explicit CIPMol(Mol &mol);

  // Average atomic number with other atoms that are in an
  // aromatic ring with this one.
  const FractionalAtomicNum &getFractionalAtomicNum(AtomHandle<Mol> atom);

  unsigned getNumAtoms() const;

  unsigned getNumBonds() const;

  AtomHandle<Mol> getAtom(int idx) const;

  auto atoms() const { return MolHandle(d_mol).atoms(); }

  BondHandle<Mol> getBond(int idx) const;

  auto getBonds(AtomHandle<Mol> atom) const {
    PRECONDITION(atom, "bad atom")
    return atom->bonds();
  }

  auto getNeighbors(AtomHandle<Mol> atom) const {
    PRECONDITION(atom, "bad atom")
    return atom->neighbors();
  }

  bool isInRing(BondHandle<Mol> bond) const;

  // Integer bond order of a kekulized molecule
  // Dative bonds get bond order 0.
  int getBondOrder(BondHandle<Mol> bond);

 private:
  Mol &d_mol;
  std::vector<RDKit::Bond::BondType> d_kekulized_bonds;
  std::vector<FractionalAtomicNum> d_atomnums;
  std::vector<BondHandle<Mol>> d_bonds;
};

}  // namespace CIPLabeler
}  // namespace RDKit
