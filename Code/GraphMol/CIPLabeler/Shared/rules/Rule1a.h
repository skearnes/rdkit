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
//! \file CIPLabeler/Shared/rules/Rule1a.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE1A_H
#define RD_SHARED_CIPLABELER_RULE1A_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
// CIP Rule 1a: Higher atomic number precedes lower.
template <class Mol>
class Rule1a : public SequenceRule<Mol> {
 public:
  Rule1a() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    const auto afrac = a->getEnd()->getAtomicNumFraction();
    const auto bfrac = b->getEnd()->getAtomicNumFraction();

    return three_way_comparison(afrac, bfrac);
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
