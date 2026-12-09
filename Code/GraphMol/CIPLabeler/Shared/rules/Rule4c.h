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
//! \file CIPLabeler/Shared/rules/Rule4c.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE4C_H
#define RD_SHARED_CIPLABELER_RULE4C_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * <b>Sequence Rule 4c</b>
 * <i>‘r’ precedes ‘s’ and ‘m’ precedes ‘p’</i>
 *
 */
template <class Mol>
class Rule4c : public SequenceRule<Mol> {
 public:
  Rule4c() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    // m vs p
    int aOrdinal = ord(this->getBondLabel(a));
    int bOrdinal = ord(this->getBondLabel(b));
    int cmp = three_way_comparison(aOrdinal, bOrdinal);
    if (cmp != 0) {
      return cmp;
    }
    // r vs s
    aOrdinal = ord(a->getEnd()->getAux());
    bOrdinal = ord(b->getEnd()->getAux());
    return three_way_comparison(aOrdinal, bOrdinal);
  }

 private:
  static int ord(Descriptor lab) {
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
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
