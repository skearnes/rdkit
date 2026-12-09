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
//! \file CIPLabeler/Shared/rules/SequenceRule.h
//! The base of CIPLabeler's rules, as a template over the molecule type; see
//! CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_SEQUENCERULE_H
#define RD_SHARED_CIPLABELER_SEQUENCERULE_H

#include <memory>
#include <stdexcept>
#include <vector>

#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/CIPLabeler/Descriptor.h>
#include <GraphMol/CIPLabeler/rules/Pairlist.h>
#include <RDGeneral/ControlCHandler.h>

#include "../Edge.h"
#include "../Node.h"
#include "../Sort.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
using RDKit::CIPLabeler::MaxIterationsExceeded;
using RDKit::CIPLabeler::PairList;

template <typename T>
inline int three_way_comparison(const T &x, const T &y) {
  return x < y ? -1 : (x == y ? 0 : 1);
}

// The chiral centers in current rdkit examples that can be resolved using only
// the constitutional rules average about 8 iterations (the highest count is
// 1039, in one of the examples in the CIP validation suite). We use 2000 as
// threshold to allow some margin.
constexpr unsigned int constitutionalRuleTimeout = 2000;

// How many more recursive comparisons the labeling may make, overall and in
// the preliminary pass with the constitutional rules.
struct IterationBudget {
  void reset(unsigned int maxRecursiveIterations) {
    hasGlobalLimit = maxRecursiveIterations != 0;
    remainingGlobal = maxRecursiveIterations;
    inPreliminaryPass = false;
    remainingPreliminary = 0;
  }

  void beginPreliminaryPass() {
    inPreliminaryPass = true;
    remainingPreliminary = constitutionalRuleTimeout;
  }

  void endPreliminaryPass() {
    inPreliminaryPass = false;
    remainingPreliminary = 0;
  }

  bool consume() {
    if ((inPreliminaryPass && remainingPreliminary == 0) ||
        (hasGlobalLimit && remainingGlobal == 0)) {
      return false;
    }
    if (inPreliminaryPass) {
      --remainingPreliminary;
    }
    if (hasGlobalLimit) {
      --remainingGlobal;
    }
    return true;
  }

  bool hasGlobalLimit = false;
  unsigned int remainingGlobal = 0;
  bool inPreliminaryPass = false;
  unsigned int remainingPreliminary = 0;
};

// One budget per thread, and per file that includes this header.
thread_local IterationBudget iterationBudget;

template <class Mol>
class SequenceRule {
 public:
  SequenceRule() : dp_sorter{new Sort<Mol>(this)} {}

  virtual ~SequenceRule() = default;

  Descriptor getBondLabel(const Edge<Mol> *edge) const {
    if (edge->getBond() == edge->getBeg()->getDigraph()->getMol().noBond()) {
      return Descriptor::NONE;
    }
    Descriptor label = edge->getAux();
    if (label != Descriptor::NONE) {
      return label;
    }
    return label;
  }

  int getComparision(const Edge<Mol> *a, const Edge<Mol> *b) const {
    return getComparision(a, b, true);
  }

  virtual int getComparision(const Edge<Mol> *a, const Edge<Mol> *b,
                             bool deep) const {
    return deep ? recursiveCompare(a, b) : compare(a, b);
  }

  virtual const Sort<Mol> *getSorter() const { return dp_sorter.get(); }

  int recursiveCompare(const Edge<Mol> *a, const Edge<Mol> *b) const {
    if (!iterationBudget.consume()) {
      throw MaxIterationsExceeded();
    }
    if (ControlCHandler::getGotSignal()) {
      throw ControlCCaught();
    }

    int cmp = compare(a, b);
    if (cmp != 0) {
      return cmp;
    }

    auto aQueue = std::vector<const Edge<Mol> *>({a});
    auto bQueue = std::vector<const Edge<Mol> *>({b});

    for (auto pos = 0u; pos < aQueue.size() && pos < bQueue.size(); ++pos) {
      a = aQueue[pos];
      b = bQueue[pos];

      auto as = a->getEnd()->getEdges();
      auto bs = b->getEnd()->getEdges();

      // shallow sort first of all
      sort(a->getEnd(), as, false);
      sort(b->getEnd(), bs, false);

      int sizediff = three_way_comparison(static_cast<int>(as.size()),
                                          static_cast<int>(bs.size()));

      {
        auto aIt = as.begin();
        auto bIt = bs.begin();
        for (; aIt != as.end() && bIt != bs.end(); ++aIt, ++bIt) {
          Node<Mol> *aNode = a->getEnd();
          Node<Mol> *bNode = b->getEnd();
          Edge<Mol> *aEdge = *aIt;
          Edge<Mol> *bEdge = *bIt;

          if (areUpEdges(aNode, bNode, aEdge, bEdge)) {
            continue;
          }

          cmp = compare(aEdge, bEdge);
          if (cmp != 0) {
            return cmp;
          }
        }
      }

      if (sizediff != 0) {
        return sizediff;
      }

      sort(a->getEnd(), as);
      sort(b->getEnd(), bs);

      {
        auto aIt = as.begin();
        auto bIt = bs.begin();
        for (; aIt != as.end() && bIt != bs.end(); ++aIt, ++bIt) {
          Node<Mol> *aNode = a->getEnd();
          Node<Mol> *bNode = b->getEnd();
          Edge<Mol> *aEdge = *aIt;
          Edge<Mol> *bEdge = *bIt;

          if (areUpEdges(aNode, bNode, aEdge, bEdge)) {
            continue;
          }

          cmp = compare(aEdge, bEdge);
          if (cmp != 0) {
            return cmp;
          }

          aQueue.push_back(aEdge);
          bQueue.push_back(bEdge);
        }
      }
    }
    return 0;
  }

  void setSorter(const Sort<Mol> *sorter) { dp_sorter.reset(sorter); }

  Priority sort(const Node<Mol> *node, std::vector<Edge<Mol> *> &edges,
                bool deep) const {
    return getSorter()->prioritize(node, edges, deep);
  }

  Priority sort(const Node<Mol> *node, std::vector<Edge<Mol> *> &edges) const {
    return sort(node, edges, true);
  }

  virtual int compare(const Edge<Mol> *a, const Edge<Mol> *b) const = 0;

 protected:
  std::unique_ptr<const Sort<Mol>> dp_sorter = nullptr;

 private:
  bool areUpEdges(Node<Mol> *aNode, Node<Mol> *bNode, Edge<Mol> *aEdge,
                  Edge<Mol> *bEdge) const {
    // step over 'up' edges
    if (aEdge->isEnd(aNode)) {
      // if b is 'down' something's not right!
      if (!bEdge->isEnd(bNode)) {
        throw std::runtime_error("Something unexpected!");
      }
      return true;
    }
    return false;
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
