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
//! \file CIPLabeler/Shared/rules/Rule6.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE6_H
#define RD_SHARED_CIPLABELER_RULE6_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * <b>Sequence Rule 6 (proposed)</b>
 */
template <class Mol>
class Rule6 : public SequenceRule<Mol> {
 public:
  Rule6() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    const auto &digraph = a->getBeg()->getDigraph();
    const auto &ref = digraph->getRule6Ref();
    if (ref == digraph->getMol().noAtom()) {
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
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
