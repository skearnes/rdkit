//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file RDMolStackElem.h
//! The element of an RDMol's canonical traversal.
#include <RDGeneral/export.h>
#ifndef RD_RDMOLSTACKELEM_H
#define RD_RDMOLSTACKELEM_H

#include <GraphMol/Canon.h>
#include <GraphMol/RDMolAccess.h>

namespace RDKit::Canon {
//! Canon::MolStackElem with a handle in place of each pointer.
class RDMolStackElem {
  using AtomHandle = Shared::AtomHandle<RDMol>;
  using BondHandle = Shared::BondHandle<RDMol>;

 public:
  explicit RDMolStackElem(AtomHandle atom) : type(MOL_STACK_ATOM), obj(atom) {}
  //! A bond, entered from the atom with index \c idx.
  RDMolStackElem(BondHandle bond, int idx)
      : type(MOL_STACK_BOND), obj(bond), number(idx) {}
  //! A ring closure.
  explicit RDMolStackElem(int idx)
      : type(MOL_STACK_RING), obj(AtomHandle()), number(idx) {}
  //! A branch opening, for "(", or closing, for ")".
  RDMolStackElem(const char *chr, int idx)
      : type(chr[0] == '(' ? MOL_STACK_BRANCH_OPEN : MOL_STACK_BRANCH_CLOSE),
        obj(AtomHandle()),
        number(idx) {}

  MolStackTypes type;
  //! The atom or bond, for an element of its type.
  union Object {
    explicit Object(AtomHandle atom) : atom(atom) {}
    explicit Object(BondHandle bond) : bond(bond) {}
    AtomHandle atom;
    BondHandle bond;
  } obj;
  //! As Canon::MolStackElem::number.
  int number = -1;
};
}  // namespace RDKit::Canon

#endif
