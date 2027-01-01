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

#include "Rule6.h"

#include "../Digraph.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
Rule6<Mol>::Rule6() = default;

template <class Mol>
int Rule6<Mol>::compare(const Edge *a, const Edge *b) const {
  const auto &digraph = a->getBeg()->getDigraph();
  const auto &ref = digraph->getRule6Ref();
  if (ref == nullptr) {
    return 0;
  }
  const auto &aAtom = a->getEnd()->getAtom();
  const auto &bAtom = b->getEnd()->getAtom();
  if (ref == aAtom && ref != bAtom) {
    return +2;  // a is ref (has priority and Rule 6 follows Rule 5)
  } else if (ref != aAtom && ref == bAtom) {
    return -2;  // b is ref (has priority and Rule 6 follows Rule 5)
  }
  return 0;
}

template class Rule6<ROMol>;
template class Rule6<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
