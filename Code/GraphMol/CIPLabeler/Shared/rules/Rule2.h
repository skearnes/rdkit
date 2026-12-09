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
//! \file CIPLabeler/Shared/rules/Rule2.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE2_H
#define RD_SHARED_CIPLABELER_RULE2_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * <b>Sequence Rule 2</b>
 * <i>"Higher atomic mass number precedes lower."</i>
 *
 * To resolve the ambiguity of what the "atomic mass"
 * is in case of duplicate nodes, isotpes, etc, this is
 * implmemented as the "proposed" rule 2 from the original
 * paper:
 *
 * <i>"Higher mass precedes lower mass, where mass is defined
 * in the case of a duplicate node as 0, an atom with isotope
 * indicated as its exact isotopic mass, and in all other
 * cases as the element’s atomic weight."</i>
 */
template <class Mol>
class Rule2 : public SequenceRule<Mol> {
 public:
  Rule2() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    auto a_end = a->getEnd();
    auto b_end = b->getEnd();

    auto aAtomNum = a_end->getAtomicNum();
    auto bAtomNum = b_end->getAtomicNum();

    if (aAtomNum == 0 && bAtomNum == 0) {
      return 0;
    } else if (aAtomNum == 0 || bAtomNum == 0) {
      // This should be caught by Rule 1a, but just in case
      return three_way_comparison(aAtomNum, bAtomNum);
    }

    auto aMassNum = a_end->getMassNum();
    auto bMassNum = b_end->getMassNum();
    if (aMassNum == 0u && bMassNum == 0u) {
      return 0;
    }

    auto aweight = a_end->getAtomicMass();
    auto bweight = b_end->getAtomicMass();

    return three_way_comparison(aweight, bweight);
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
