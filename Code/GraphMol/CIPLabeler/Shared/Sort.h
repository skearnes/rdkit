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
//! \file CIPLabeler/Shared/Sort.h
//! CIPLabeler's sort of substituents, as a template over the molecule type;
//! see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_SORT_H
#define RD_SHARED_CIPLABELER_SORT_H

#include <utility>
#include <vector>

#include <GraphMol/CIPLabeler/Priority.h>

#include "Edge.h"
#include "Node.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
using RDKit::CIPLabeler::Priority;

template <class Mol>
class SequenceRule;

/**
 * A simple insertion sort for substituents. The number of substituents is not
 * likely to be large enough that doing a merge sort would make a difference
 */
template <class Mol>
class Sort {
 public:
  Sort(const SequenceRule<Mol> *comparator) : d_rules{comparator} {}

  Sort(std::vector<const SequenceRule<Mol> *> comparators)
      : d_rules{std::move(comparators)} {}

  const std::vector<const SequenceRule<Mol> *> &getRules() const {
    return d_rules;
  }

  Priority prioritize(const Node<Mol> *node, std::vector<Edge<Mol> *> &edges,
                      bool deep = true) const {
    bool unique = true;
    int numPseudoAsym = 0;

    for (auto i = 0u; i < edges.size(); ++i) {
      for (auto j = i; j > 0; --j) {
        int cmp = compareSubstituents(node, edges[j - 1], edges[j], deep);

        if (cmp < -1 || cmp > +1) {
          ++numPseudoAsym;
        }

        if (cmp < 0) {
          std::swap(edges[j], edges[j - 1]);
        } else {
          if (cmp == 0) {
            unique = false;
          }
          break;
        }
      }
    }

    return {unique, numPseudoAsym == 1};
  }

  std::vector<std::vector<Edge<Mol> *>> getGroups(
      const std::vector<Edge<Mol> *> &sorted) const {
    // would be nice to have this integrated whilst sorting - may provide a
    // small speed increase but as most of our lists are small we take use
    // ugly sort then group approach
    std::vector<std::vector<Edge<Mol> *>> groups;

    Edge<Mol> *prev = nullptr;
    for (auto *edge : sorted) {
      if (prev == nullptr ||
          compareSubstituents(prev->getBeg(), prev, edge, true) != 0) {
        groups.emplace_back();
      }
      prev = edge;
      groups.back().push_back(edge);
    }

    return groups;
  }

 private:
  const std::vector<const SequenceRule<Mol> *> d_rules;

  int compareSubstituents(const Node<Mol> *node, const Edge<Mol> *a,
                          const Edge<Mol> *b, bool deep) const {
    // ensure 'out' edges are moved to the front
    if (!a->isBeg(node) && b->isBeg(node)) {
      return +1;
    } else if (a->isBeg(node) && !b->isBeg(node)) {
      return -1;
    }

    for (const auto &rule : d_rules) {
      int cmp = rule->getComparision(a, b, deep);
      if (cmp != 0) {
        return cmp;
      }
    }
    return 0;
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
