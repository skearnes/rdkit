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
//! \file CIPLabeler/Shared/rules/Rule4b.h
//! A CIPLabeler rule, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_RULE4B_H
#define RD_SHARED_CIPLABELER_RULE4B_H

#include <algorithm>
#include <list>
#include <stdexcept>
#include <vector>

#include <RDGeneral/Invariant.h>

#include "SequenceRule.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
/**
 * A descriptor pair rule. This rule defines that like descriptor pairs have
 * priority over unlike descriptor pairs.
 *
 */
template <class Mol>
class Rule4b : public SequenceRule<Mol> {
 public:
  Rule4b() = default;

  Rule4b(Descriptor ref) : d_ref{ref} {}

  int compare(const Edge<Mol> *a, const Edge<Mol> *b) const override {
    const auto &aBeg = a->getBeg();
    const auto &aEnd = a->getEnd();
    const auto &bBeg = b->getBeg();
    const auto &bEnd = b->getEnd();
    if (aBeg->getDigraph()->getCurrentRoot() != aBeg ||
        bBeg->getDigraph()->getCurrentRoot() != bBeg) {
      if (d_ref == Descriptor::NONE) {
        return 0;
      }
      Descriptor aDesc = aEnd->getAux();
      Descriptor bDesc = bEnd->getAux();
      if (aDesc != Descriptor::NONE && bDesc != Descriptor::NONE &&
          aDesc != Descriptor::ns && bDesc != Descriptor::ns) {
        bool alike = PairList::ref(d_ref) == PairList::ref(aDesc);
        bool blike = PairList::ref(d_ref) == PairList::ref(bDesc);
        if (alike && !blike) {
          return +1;
        }
        if (blike && !alike) {
          return -1;
        }
      }
      return 0;
    } else {
      auto list1 = newPairLists(getReferenceDescriptors(aEnd));

      auto list2 = newPairLists(getReferenceDescriptors(bEnd));

      if (list1.empty() != list2.empty()) {
        throw std::runtime_error(
            "Substituents should be topologically equivalent!");
      }
      if (list1.size() == 1) {
        return comparePairs(aEnd, bEnd, list1[0].getRefDescriptor(),
                            list2[0].getRefDescriptor());
      } else if (list1.size() > 1) {
        for (auto &plist : list1) {
          fillPairs(aEnd, plist);
        }
        for (auto &plist : list2) {
          fillPairs(bEnd, plist);
        }

        std::sort(list1.rbegin(), list1.rend());
        std::sort(list2.rbegin(), list2.rend());

        for (auto i = 0u; i < list1.size(); ++i) {
          int cmp = list1[i].compareTo(list2[i]);
          if (cmp != 0) {
            return cmp;
          }
        }
      }
      return 0;
    }
  }

 private:
  const Descriptor d_ref = Descriptor::NONE;

  std::vector<Descriptor> getReferenceDescriptors(Node<Mol> *node) const {
    std::vector<Descriptor> result;
    auto prev = initialLevel(node);
    while (!prev.empty()) {
      for (const auto &nodes : prev) {
        if (getReference(nodes, result)) {
          return result;
        }
      }
      prev = getNextLevel(prev);
    }
    return {};
  }
  bool hasDescriptors(Node<Mol> *node) const {
    auto queue = std::list<Node<Mol> *>({node});

    for (const auto &node : queue) {
      if (node->getAux() != Descriptor::NONE) {
        return true;
      }
      for (const auto &e : node->getEdges()) {
        if (e->getEnd() == node) {
          continue;
        }
        if (this->getBondLabel(e) != Descriptor::NONE) {
          return true;
        }
        queue.push_back(e->getEnd());
      }
    }
    return false;
  }
  bool getReference(const std::vector<Node<Mol> *> &nodes,
                    std::vector<Descriptor> &result) const {
    int right = 0;
    int left = 0;
    for (const auto &node : nodes) {
      auto desc = node->getAux();
      switch (desc) {
        case Descriptor::NONE:
          continue;
        case Descriptor::R:
        case Descriptor::M:
        case Descriptor::seqCis:
          ++right;
          break;
        case Descriptor::S:
        case Descriptor::P:
        case Descriptor::seqTrans:
          ++left;
          break;
        default:
          break;
      }
    }
    if (right + left == 0) {
      return false;
    } else if (right > left) {
      result.push_back(Descriptor::R);
      return true;
    } else if (right < left) {
      result.push_back(Descriptor::S);
      return true;
    } else {
      result.push_back(Descriptor::R);
      result.push_back(Descriptor::S);
      return true;
    }
  }
  std::vector<std::vector<Node<Mol> *>> initialLevel(Node<Mol> *node) const {
    return {{node}};
  }
  std::vector<std::vector<Node<Mol> *>> getNextLevel(
      const std::vector<std::vector<Node<Mol> *>> &prevLevel) const {
    std::vector<std::vector<Node<Mol> *>> nextLevel;
    nextLevel.reserve(4 * prevLevel.size());

    for (const auto &prev : prevLevel) {
      std::vector<std::vector<std::vector<Edge<Mol> *>>> tmp;
      for (const auto &node : prev) {
        auto edges = node->getNonTerminalOutEdges();
        this->sort(node, edges);
        tmp.push_back(this->getSorter()->getGroups(edges));
      }

      // check sizes
      unsigned int size = 0;
      if (!tmp.empty()) {
        size = tmp.front().size();
        for (const auto &groups : tmp) {
          if (size != groups.size()) {
            throw std::runtime_error("Something unexpected!");
          }
        }
      }

      for (unsigned int i = 0; i < size; ++i) {
        std::vector<Node<Mol> *> eq;
        for (const auto &aTmp : tmp) {
          auto tmpNodes = toNodeList(aTmp[i]);
          eq.insert(eq.end(), tmpNodes.begin(), tmpNodes.end());
        }
        if (!eq.empty()) {
          nextLevel.push_back(eq);
        }
      }
    }
    return nextLevel;
  }
  std::vector<Node<Mol> *> toNodeList(
      const std::vector<Edge<Mol> *> &eqEdges) const {
    std::vector<Node<Mol> *> eqNodes;
    eqNodes.reserve(eqEdges.size());
    for (const auto &edge : eqEdges) {
      eqNodes.push_back(edge->getEnd());
    }
    return eqNodes;
  }
  std::vector<PairList> newPairLists(
      const std::vector<Descriptor> &descriptors) const {
    std::vector<PairList> pairs;
    pairs.reserve(descriptors.size());
    for (Descriptor descriptor : descriptors) {
      pairs.emplace_back(descriptor);
    }
    return pairs;
  }
  void fillPairs(Node<Mol> *beg, PairList &plist) const {
    const Rule4b replacement_rule(plist.getRefDescriptor());
    const auto &sorter = getRefSorter(&replacement_rule);
    auto queue = std::list<Node<Mol> *>({beg});

    for (const auto &node : queue) {
      plist.add(node->getAux());
      auto edges = node->getEdges();
      sorter.prioritize(node, edges);
      for (const auto &edge : edges) {
        if (edge->isBeg(node) && !edge->getEnd()->isTerminal()) {
          queue.push_back(edge->getEnd());
        }
      }
    }
  }
  int comparePairs(Node<Mol> *a, Node<Mol> *b, Descriptor refA,
                   Descriptor refB) const {
    const Rule4b replacementA(refA);
    const Rule4b replacementB(refB);
    const auto &aSorter = getRefSorter(&replacementA);
    const auto &bSorter = getRefSorter(&replacementB);
    auto aQueue = std::vector<Node<Mol> *>({a});
    auto bQueue = std::vector<Node<Mol> *>({b});

    for (auto pos = 0u; pos < aQueue.size() && pos < bQueue.size(); ++pos) {
      const auto aNode = aQueue[pos];
      const auto bNode = bQueue[pos];

      const auto &desA = PairList::ref(aNode->getAux());
      const auto &desB = PairList::ref(bNode->getAux());

      if (desA == refA && desB != refB) {
        return +1;
      } else if (desA != refA && desB == refB) {
        return -1;
      }

      auto edges = aNode->getEdges();
      aSorter.prioritize(aNode, edges);
      for (const auto &edge : edges) {
        if (edge->isBeg(aNode) && !edge->getEnd()->isTerminal()) {
          aQueue.push_back(edge->getEnd());
        }
      }

      edges = bNode->getEdges();
      bSorter.prioritize(bNode, edges);
      for (const auto &edge : edges) {
        if (edge->isBeg(bNode) && !edge->getEnd()->isTerminal()) {
          bQueue.push_back(edge->getEnd());
        }
      }
    }
    return 0;
  }
  Sort<Mol> getRefSorter(const SequenceRule<Mol> *replacement_rule) const {
    const auto &rules = this->getSorter()->getRules();

    CHECK_INVARIANT(std::find(rules.begin(), rules.end(), this) != rules.end(),
                    "Rule4b instance not in rule set");

    std::vector<const SequenceRule<Mol> *> new_rules;
    new_rules.reserve(rules.size());
    for (const auto &rule : rules) {
      if (this != rule) {
        new_rules.push_back(rule);
      }
    }
    new_rules.push_back(replacement_rule);
    return {new_rules};
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
