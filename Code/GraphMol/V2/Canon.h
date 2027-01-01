//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file V2/Canon.h
  The stack element of an RDMol's canonical traversal, and the overloads of
  v1's Canon functions that take an RDMol, by their v2 names.
*/
#include <RDGeneral/export.h>
#ifndef RD_V2_CANON_H
#define RD_V2_CANON_H

#include <GraphMol/Canon.h>
#include <GraphMol/V2/MolAccess.h>

namespace RDKit::v2 {
namespace detail {
//! Canon::MolStackElem with a handle in place of each pointer.
class MolStackElem {
  using AtomHandle = Shared::AtomHandle<RDMol>;
  using BondHandle = Shared::BondHandle<RDMol>;

 public:
  explicit MolStackElem(AtomHandle atom)
      : type(RDKit::Canon::MOL_STACK_ATOM), obj(atom) {}
  //! A bond, entered from the atom with index \c idx.
  MolStackElem(BondHandle bond, int idx)
      : type(RDKit::Canon::MOL_STACK_BOND), obj(bond), number(idx) {}
  //! A ring closure.
  explicit MolStackElem(int idx)
      : type(RDKit::Canon::MOL_STACK_RING), obj(AtomHandle()), number(idx) {}
  //! A branch opening, for "(", or closing, for ")".
  MolStackElem(const char *chr, int idx)
      : type(chr[0] == '(' ? RDKit::Canon::MOL_STACK_BRANCH_OPEN
                           : RDKit::Canon::MOL_STACK_BRANCH_CLOSE),
        obj(AtomHandle()),
        number(idx) {}

  RDKit::Canon::MolStackTypes type;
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
}  // namespace detail

namespace Canon {
using RDKit::Canon::canonicalizeEnhancedStereo;
using RDKit::Canon::canonicalizeFragment;
}  // namespace Canon
}  // namespace RDKit::v2

#endif
