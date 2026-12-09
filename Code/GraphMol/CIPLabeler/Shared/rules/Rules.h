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
//! \file CIPLabeler/Shared/rules/Rules.h
//! A sequence of CIPLabeler's rules, as a template over the molecule type; see
//! CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULES_H
#define RD_SHARED_CIPLABELER_RULES_H

#include <initializer_list>
#include <vector>

#include <RDGeneral/Invariant.h>

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
template <class Mol>
class Rules : public SequenceRule<Mol> {
 public:
  Rules() = delete;

  Rules(std::initializer_list<SequenceRule<Mol> *> &&rules) {
    for (auto &rule : rules) {
      add(rule);
    }
  }

  ~Rules() override {
    for (auto &rule : d_rules) {
      delete rule;
    }
  }

  int getNumSubRules() const { return d_rules.size(); }

  int compare(const Edge<Mol> *o1, const Edge<Mol> *o2) const override {
    // Try using each rules. The rules will expand the search exhaustively
    // to all child substituents
    for (const auto &rule : d_rules) {
      // compare expands exhaustively across the whole graph
      int value = rule->recursiveCompare(o1, o2);
      if (value != 0) {
        return value;
      }
    }
    return 0;
  }

  int getComparision(const Edge<Mol> *a, const Edge<Mol> *b,
                     bool /* unused */) const override {
    // Try using each rules. The rules will expand the search exhaustively
    // to all child substituents
    for (const auto &rule : d_rules) {
      // compare expands exhaustively across the whole graph
      int value = rule->recursiveCompare(a, b);
      if (value != 0) {
        return value;
      }
    }
    return 0;
  }

 private:
  void add(SequenceRule<Mol> *rule) {
    PRECONDITION(rule != nullptr, "null rule provided");
    d_rules.push_back(rule);
    rule->setSorter(new Sort<Mol>(d_rules));
  }

  std::vector<const SequenceRule<Mol> *> d_rules;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
