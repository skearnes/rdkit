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
#include <GraphMol/MolAccess.h>
#include <GraphMol/V2/MolAccess.h>

#include <stdexcept>

#include <RDGeneral/Invariant.h>

#include "Edge.h"
#include "Node.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
Edge<Mol>::Edge(Node *beg, Node *end, BondHandle<Mol> bond)
    : dp_beg{beg}, dp_end{end}, dp_bond{bond} {}

template <class Mol>
Node<Mol> *Edge<Mol>::getOther(const Node *node) const {
  PRECONDITION(node, "bad node")

  if (isBeg(node)) {
    return getEnd();
  } else if (isEnd(node)) {
    return getBeg();
  } else {
    throw std::runtime_error("Not an end-point of this edge!");
  }
}

template <class Mol>
Node<Mol> *Edge<Mol>::getBeg() const {
  return dp_beg;
}

template <class Mol>
Node<Mol> *Edge<Mol>::getEnd() const {
  return dp_end;
}

template <class Mol>
BondHandle<Mol> Edge<Mol>::getBond() const {
  return dp_bond;
}

template <class Mol>
Descriptor Edge<Mol>::getAux() const {
  return d_aux;
}

template <class Mol>
bool Edge<Mol>::isBeg(const Node *node) const {
  return node == dp_beg;
}

template <class Mol>
bool Edge<Mol>::isEnd(const Node *node) const {
  return node == dp_end;
}

template <class Mol>
void Edge<Mol>::setAux(Descriptor aux) {
  d_aux = std::move(aux);
}

template <class Mol>
void Edge<Mol>::flip() {
  std::swap(dp_beg, dp_end);
}

template class Edge<ROMol>;
template class Edge<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
