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

#include "Rule3.h"

namespace RDKit {
namespace CIPLabeler {

namespace {
int ord(Descriptor lab) {
  switch (lab) {
    case Descriptor::E:
      return 1;
    case Descriptor::Z:
      return 2;
    default:
      return 0;
  }
}
}  // namespace

template <class Mol>
Rule3<Mol>::Rule3() = default;

template <class Mol>
int Rule3<Mol>::compare(const Edge *a, const Edge *b) const {
  return three_way_comparison(ord(a->getEnd()->getAux()),
                              ord(b->getEnd()->getAux()));
}

template class Rule3<ROMol>;
template class Rule3<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
