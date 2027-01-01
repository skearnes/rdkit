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

#include <GraphMol/MolAccess.h>
#include <GraphMol/V2/MolAccess.h>

#include "Rule4c.h"

namespace RDKit {
namespace CIPLabeler {

namespace {
int ord(Descriptor lab) {
  switch (lab) {
    case Descriptor::m:
    case Descriptor::r:
      return 2;
    case Descriptor::p:
    case Descriptor::s:
      return 1;
    default:
      return 0;
  }
}
}  // namespace

template <class Mol>
Rule4c<Mol>::Rule4c() = default;

template <class Mol>
int Rule4c<Mol>::compare(const Edge *a, const Edge *b) const {
  // m vs p
  int aOrdinal = ord(getBondLabel(a));
  int bOrdinal = ord(getBondLabel(b));
  int cmp = three_way_comparison(aOrdinal, bOrdinal);
  if (cmp != 0) {
    return cmp;
  }
  // r vs s
  aOrdinal = ord(a->getEnd()->getAux());
  bOrdinal = ord(b->getEnd()->getAux());
  return three_way_comparison(aOrdinal, bOrdinal);
}

template class Rule4c<ROMol>;
template class Rule4c<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
