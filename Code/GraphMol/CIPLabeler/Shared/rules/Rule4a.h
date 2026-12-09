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
//! \file CIPLabeler/Shared/rules/Rule4a.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE4A_H
#define RD_SHARED_CIPLABELER_RULE4A_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * <b>Sequence Rule 4a</b>
 * <i>Chiral stereogenic units precede pseudoasymmetric stereogenic
 *    units and these precede nonstereogenic units.</i>
 *
 */
template <class Mol>
class Rule4a : public SequenceRule<Mol> {
 public:
  Rule4a() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    int aOrdinal = ord(this->getBondLabel(a));
    int bOrdinal = ord(this->getBondLabel(b));
    int cmp = three_way_comparison(aOrdinal, bOrdinal);
    if (cmp != 0) {
      return cmp;
    }
    aOrdinal = ord(a->getEnd()->getAux());
    bOrdinal = ord(b->getEnd()->getAux());
    return three_way_comparison(aOrdinal, bOrdinal);
  }

 private:
  static int ord(Descriptor lab) {
    switch (lab) {
      case Descriptor::UNKNOWN:
      case Descriptor::ns:
      case Descriptor::NONE:
        return 0;
      case Descriptor::r:
      case Descriptor::s:
      case Descriptor::m:
      case Descriptor::p:
      case Descriptor::E:
      case Descriptor::Z:
        return 1;
      case Descriptor::R:
      case Descriptor::S:
      case Descriptor::M:
      case Descriptor::P:
      case Descriptor::seqTrans:
      case Descriptor::seqCis:
        return 2;
      default:
        throw std::logic_error("Invalid stereo descriptor");
    }
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
