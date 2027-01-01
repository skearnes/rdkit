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

#include "Rule1a.h"
#include "../Mancude.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
Rule1a<Mol>::Rule1a() = default;

// CIP Rule 1a: Higher atomic number precedes lower.
template <class Mol>
int Rule1a<Mol>::compare(const Edge *a, const Edge *b) const {
  const auto afrac = a->getEnd()->getAtomicNumFraction();
  const auto bfrac = b->getEnd()->getAtomicNumFraction();

  return three_way_comparison(afrac, bfrac);
}

template class Rule1a<ROMol>;
template class Rule1a<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
