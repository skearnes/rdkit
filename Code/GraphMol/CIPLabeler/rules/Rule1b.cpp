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

#include "Rule1b.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
Rule1b<Mol>::Rule1b() = default;

template <class Mol>
int Rule1b<Mol>::compare(const Edge *a, const Edge *b) const {
  if (IUPAC_2013) {
    return -three_way_comparison(a->getEnd()->getDistance(),
                                 b->getEnd()->getDistance());
  } else {
    if (a->getEnd()->isSet(Node::RING_DUPLICATE) &&
        b->getEnd()->isSet(Node::RING_DUPLICATE)) {
      return -three_way_comparison(a->getEnd()->getDistance(),
                                   b->getEnd()->getDistance());
    } else {
      if (a->getEnd()->isSet(Node::RING_DUPLICATE) &&
          !b->getEnd()->isSet(Node::RING_DUPLICATE)) {
        return +1;
      }
      if (!a->getEnd()->isSet(Node::RING_DUPLICATE) &&
          b->getEnd()->isSet(Node::RING_DUPLICATE)) {
        return -1;
      }
      return 0;
    }
  }
}

template class Rule1b<ROMol>;
template class Rule1b<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
