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
//! \file CIPLabeler/Shared/rules/Rule3.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE3_H
#define RD_SHARED_CIPLABELER_RULE3_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * <b>Sequence Rule 3</b>
 * <i>"‘seqcis’ (‘Z’) precedes ‘seqtrans’ (‘E’) and this order precedes
 * nonstereogenic double bonds"</i>
 *
 */
template <class Mol>
class Rule3 : public SequenceRule<Mol> {
 public:
  Rule3() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    return three_way_comparison(ord(a->getEnd()->getAux()),
                                ord(b->getEnd()->getAux()));
  }

 private:
  static int ord(Descriptor lab) {
    switch (lab) {
      case Descriptor::E:
        return 1;
      case Descriptor::Z:
        return 2;
      default:
        return 0;
    }
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
