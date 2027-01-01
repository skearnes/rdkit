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
#pragma once

#include <vector>

#include "SequenceRule.h"

namespace RDKit {
namespace CIPLabeler {

/**
 * A descriptor pair rule. This rule defines that like descriptor pairs have
 * priority over unlike descriptor pairs.
 *
 */
template <class Mol>
class Rule4b : public SequenceRule<Mol> {
  using SequenceRule = CIPLabeler::SequenceRule<Mol>;
  using Node = CIPLabeler::Node<Mol>;
  using Edge = CIPLabeler::Edge<Mol>;
  using Sort = CIPLabeler::Sort<Mol>;

 public:
  using SequenceRule::getBondLabel;
  using SequenceRule::getSorter;
  using SequenceRule::sort;

  Rule4b();

  Rule4b(Descriptor ref);

  int compare(const Edge *a, const Edge *b) const override;

 private:
  const Descriptor d_ref = Descriptor::NONE;

  std::vector<Descriptor> getReferenceDescriptors(Node *node) const;

  bool hasDescriptors(Node *node) const;

  bool getReference(const std::vector<Node *> &nodes,
                    std::vector<Descriptor> &result) const;

  std::vector<std::vector<Node *>> initialLevel(Node *node) const;

  std::vector<std::vector<Node *>> getNextLevel(
      const std::vector<std::vector<Node *>> &prevLevel) const;

  std::vector<Node *> toNodeList(const std::vector<Edge *> &eqEdges) const;

  std::vector<PairList> newPairLists(
      const std::vector<Descriptor> &descriptors) const;

  void fillPairs(Node *beg, PairList &plist) const;

  int comparePairs(Node *a, Node *b, Descriptor refA, Descriptor refB) const;

  Sort getRefSorter(const SequenceRule *replacement_rule) const;
};

}  // namespace CIPLabeler
}  // namespace RDKit
