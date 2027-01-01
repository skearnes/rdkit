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

#include <GraphMol/Shared/MolHandles.h>

#include "Descriptor.h"

namespace RDKit {

namespace CIPLabeler {
using Shared::BondHandle;

template <class Mol>
class Node;

template <class Mol>
class Edge {
  using Node = CIPLabeler::Node<Mol>;

 public:
  Edge() = delete;
  Edge(const Edge &) = delete;
  Edge &operator=(const Edge &) = delete;

  Edge(Node *beg, Node *end, BondHandle<Mol> bond);

  Node *getOther(const Node *node) const;

  Node *getBeg() const;

  Node *getEnd() const;

  BondHandle<Mol> getBond() const;

  Descriptor getAux() const;

  bool isBeg(const Node *node) const;

  bool isEnd(const Node *node) const;

  void setAux(Descriptor aux);

  void flip();

 private:
  Node *dp_beg;
  Node *dp_end;
  BondHandle<Mol> dp_bond;
  Descriptor d_aux = Descriptor::NONE;
};

}  // namespace CIPLabeler
}  // namespace RDKit
