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
//! \file CIPLabeler/Shared/Edge.h
//! An edge of CIPLabeler's digraph, as a template over the molecule type; see
//! CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_EDGE_H
#define RD_SHARED_CIPLABELER_EDGE_H

#include <stdexcept>
#include <utility>

#include <GraphMol/CIPLabeler/Descriptor.h>
#include <RDGeneral/Invariant.h>

#include "CIPMol.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
using RDKit::CIPLabeler::Descriptor;

template <class Mol>
class Node;

template <class Mol>
class Edge {
 public:
  Edge() = delete;
  Edge(const Edge &) = delete;
  Edge &operator=(const Edge &) = delete;

  Edge(Node<Mol> *beg, Node<Mol> *end, BondRef<Mol> bond)
      : dp_beg{beg}, dp_end{end}, dp_bond{bond} {}

  Node<Mol> *getOther(const Node<Mol> *node) const {
    PRECONDITION(node, "bad node")

    if (isBeg(node)) {
      return getEnd();
    } else if (isEnd(node)) {
      return getBeg();
    } else {
      throw std::runtime_error("Not an end-point of this edge!");
    }
  }

  Node<Mol> *getBeg() const { return dp_beg; }

  Node<Mol> *getEnd() const { return dp_end; }

  BondRef<Mol> getBond() const { return dp_bond; }

  Descriptor getAux() const { return d_aux; }

  bool isBeg(const Node<Mol> *node) const { return node == dp_beg; }

  bool isEnd(const Node<Mol> *node) const { return node == dp_end; }

  void setAux(Descriptor aux) { d_aux = std::move(aux); }

  void flip() { std::swap(dp_beg, dp_end); }

 private:
  Node<Mol> *dp_beg;
  Node<Mol> *dp_end;

  // The bond, or no bond for the edge to an implicit hydrogen.
  BondRef<Mol> dp_bond;
  Descriptor d_aux = Descriptor::NONE;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
