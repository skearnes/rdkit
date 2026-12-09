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
//! \file CIPLabeler/Shared/rules/Rule1b.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE1B_H
#define RD_SHARED_CIPLABELER_RULE1B_H

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * <b>Sequence Rule 1b</b>
 * <i>"A duplicate atom node whose corresponding nonduplicated atom
 * node is the root or is closer to the root ranks higher than
 * a duplicate atom node whose corresponding nonduplicated atom
 * node is farther from the root."</i>
 *
 */
template <class Mol>
class Rule1b : public SequenceRule<Mol> {
 public:
  Rule1b() = default;

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    if (IUPAC_2013) {
      return -three_way_comparison(a->getEnd()->getDistance(),
                                   b->getEnd()->getDistance());
    } else {
      if (a->getEnd()->isSet(Node<Mol>::RING_DUPLICATE) &&
          b->getEnd()->isSet(Node<Mol>::RING_DUPLICATE)) {
        return -three_way_comparison(a->getEnd()->getDistance(),
                                     b->getEnd()->getDistance());
      } else {
        if (a->getEnd()->isSet(Node<Mol>::RING_DUPLICATE) &&
            !b->getEnd()->isSet(Node<Mol>::RING_DUPLICATE)) {
          return +1;
        }
        if (!a->getEnd()->isSet(Node<Mol>::RING_DUPLICATE) &&
            b->getEnd()->isSet(Node<Mol>::RING_DUPLICATE)) {
          return -1;
        }
        return 0;
      }
    }
  }

 private:
  static const bool IUPAC_2013 = false;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
