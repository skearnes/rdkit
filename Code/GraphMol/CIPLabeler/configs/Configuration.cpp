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

#include "Configuration.h"

#include "../Priority.h"
#include "../rules/Rules.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
Edge<Mol> *Configuration<Mol>::findInternalEdge(
    const std::vector<Edge *> &edges, AtomHandle<Mol> f1, AtomHandle<Mol> f2) {
  for (const auto &edge : edges) {
    if (edge->getBeg()->isDuplicate() || edge->getEnd()->isDuplicate()) {
      continue;
    }
    if (isInternalEdge(edge, f1, f2)) {
      return edge;
    }
  }
  return nullptr;
}

template <class Mol>
bool Configuration<Mol>::isInternalEdge(const Edge *edge, AtomHandle<Mol> f1,
                                        AtomHandle<Mol> f2) {
  const auto &beg = edge->getBeg();
  const auto &end = edge->getEnd();
  if (f1 == beg->getAtom() && f2 == end->getAtom()) {
    return true;
  } else if (f1 == end->getAtom() && f2 == beg->getAtom()) {
    return true;
  }
  return false;
}

template <class Mol>
void Configuration<Mol>::removeInternalEdges(std::vector<Edge *> &edges,
                                             AtomHandle<Mol> f1,
                                             AtomHandle<Mol> f2) {
  std::vector<Edge *> new_edges;
  for (auto &&e : edges) {
    if (!isInternalEdge(e, f1, f2)) {
      new_edges.push_back(std::move(e));
    }
  }
  std::swap(edges, new_edges);
}

template <class Mol>
bool Configuration<Mol>::isDuplicateOrHydrogenEdge(const Edge *edge) {
  return edge->getBeg()->isDuplicateOrH() || edge->getEnd()->isDuplicateOrH();
}

template <class Mol>
void Configuration<Mol>::removeDuplicatesAndHs(std::vector<Edge *> &edges) {
  std::vector<Edge *> new_edges;
  for (auto &&e : edges) {
    if (!isDuplicateOrHydrogenEdge(e)) {
      new_edges.push_back(std::move(e));
    }
  }
  edges = std::move(new_edges);
}

template <class Mol>
void Configuration<Mol>::setCarriers(std::vector<AtomHandle<Mol>> &&carriers) {
  d_carriers = std::move(carriers);
}

template <class Mol>
Configuration<Mol>::Configuration(CIPMol &mol, AtomHandle<Mol> focus)
    : d_foci{focus}, d_digraph{mol, focus} {};

template <class Mol>
Configuration<Mol>::Configuration(CIPMol &mol,
                                  std::vector<AtomHandle<Mol>> &&foci,
                                  bool atropisomerMode)
    : d_foci{std::move(foci)}, d_digraph{mol, d_foci[0], atropisomerMode} {}

template <class Mol>
Configuration<Mol>::~Configuration() = default;

template <class Mol>
AtomHandle<Mol> Configuration<Mol>::getFocus() const {
  return d_foci[0];
}

template <class Mol>
const std::vector<AtomHandle<Mol>> &Configuration<Mol>::getFoci() const {
  return d_foci;
}

template <class Mol>
const std::vector<AtomHandle<Mol>> &Configuration<Mol>::getCarriers() const {
  return d_carriers;
}

template <class Mol>
Digraph<Mol> &Configuration<Mol>::getDigraph() {
  return d_digraph;
}

template <class Mol>
Descriptor Configuration<Mol>::label(Node *node, Digraph &digraph,
                                     const Rules &comp) {
  (void)node;
  (void)digraph;
  (void)comp;

  return Descriptor::UNKNOWN;
}

template class Configuration<ROMol>;
template class Configuration<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
