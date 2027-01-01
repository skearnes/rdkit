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

#include <vector>

#include "Digraph.h"
#include "Edge.h"
#include "Node.h"
#include "CIPMol.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
Node<Mol> *Node<Mol>::newTerminalChild(int idx, AtomHandle<Mol> atom,
                                       uint8_t flags) const {
  int new_dist = flags & DUPLICATE ? d_visit[idx] : d_dist + 1;
  std::vector<std::uint32_t> new_visit;

  if (flags & BOND_DUPLICATE) {
    const auto &frac = dp_g->getMol().getFractionalAtomicNum(dp_atom);
    if (frac.isAveraged()) {
      return &dp_g->addNode(std::move(new_visit), atom, frac.value(), new_dist,
                            flags);
    }
  }

  auto atomic_num = atom ? atom->getAtomicNum() : 1;
  return &dp_g->addNode(std::move(new_visit), atom, atomic_num, new_dist,
                        flags);
}

template <class Mol>
Node<Mol>::Node(Digraph *g, std::vector<std::uint32_t> &&visit,
                AtomHandle<Mol> atom, boost::rational<int> &&frac, int dist,
                uint8_t flags)
    : dp_g{g},
      dp_atom{atom},
      d_dist{dist},
      d_atomic_num{std::move(frac)},
      d_flags{flags},
      d_visit{std::move(visit)} {
  if (d_flags & DUPLICATE) {
    d_edges.reserve(4);
    d_atomic_mass = 0.;
  } else {
    const auto &table = RDKit::PeriodicTable::getTable();
    auto atomic_number = getAtomicNum();
    auto isotope = getMassNum();
    if (isotope == 0u) {
      d_atomic_mass = table->getAtomicWeight(atomic_number);
    } else {
      d_atomic_mass = table->getMassForIsotope(atomic_number, isotope);
      // Fall back to the isotope number if we can't get the mass
      if (atomic_number != 0 && d_atomic_mass == 0.0) {
        d_atomic_mass = isotope;
      }
    }
  }
  if (d_visit.empty() || d_flags & DUPLICATE) {
    d_flags |= EXPANDED;
  }
}

template <class Mol>
Digraph<Mol> *Node<Mol>::getDigraph() const {
  return dp_g;
}

template <class Mol>
AtomHandle<Mol> Node<Mol>::getAtom() const {
  return dp_atom;
}

template <class Mol>
unsigned int Node<Mol>::getAtomIdx() const {
  if (isSet(IMPL_HYDROGEN)) {
    return Atom::NOATOM;
  }

  return dp_atom->getIdx();
}

template <class Mol>
int Node<Mol>::getDistance() const {
  return d_dist;
}

template <class Mol>
boost::rational<int> Node<Mol>::getAtomicNumFraction() const {
  return d_atomic_num;
}

template <class Mol>
int Node<Mol>::getAtomicNum() const {
  if (dp_atom == nullptr) {
    return 1;
  }
  return dp_atom->getAtomicNum();
};

template <class Mol>
unsigned Node<Mol>::getMassNum() const {
  if (dp_atom == nullptr || isDuplicate()) {
    return 0u;
  }
  return dp_atom->getIsotope();
}

template <class Mol>
double Node<Mol>::getAtomicMass() const {
  return d_atomic_mass;
}

template <class Mol>
Descriptor Node<Mol>::getAux() const {
  return d_aux;
}

template <class Mol>
bool Node<Mol>::isSet(uint8_t mask) const {
  return mask & d_flags;
}

template <class Mol>
bool Node<Mol>::isDuplicate() const {
  return d_flags & DUPLICATE;
}

template <class Mol>
bool Node<Mol>::isDuplicateOrH() const {
  return d_flags & DUPLICATE_OR_H;
}

template <class Mol>
bool Node<Mol>::isTerminal() const {
  return d_visit.empty() || (isExpanded() && d_edges.size() == 1);
}

template <class Mol>
bool Node<Mol>::isExpanded() const {
  return d_flags & EXPANDED;
}

template <class Mol>
bool Node<Mol>::isVisited(int idx) const {
  return d_visit[idx] != 0;
}

template <class Mol>
Node<Mol> *Node<Mol>::newChild(int idx, AtomHandle<Mol> atom) const {
  auto new_visit = d_visit;
  new_visit[idx] = d_dist + 1;
  auto atomic_num = atom ? atom->getAtomicNum() : 1;
  return &dp_g->addNode(std::move(new_visit), atom, atomic_num, d_dist + 1, 0);
}

template <class Mol>
Node<Mol> *Node<Mol>::newBondDuplicateChild(int idx,
                                            AtomHandle<Mol> atom) const {
  return newTerminalChild(idx, atom, BOND_DUPLICATE);
}

template <class Mol>
Node<Mol> *Node<Mol>::newRingDuplicateChild(int idx,
                                            AtomHandle<Mol> atom) const {
  return newTerminalChild(idx, atom, RING_DUPLICATE);
}

template <class Mol>
Node<Mol> *Node<Mol>::newImplicitHydrogenChild() const {
  return newTerminalChild(-1, nullptr, IMPL_HYDROGEN);
}

template <class Mol>
void Node<Mol>::add(Edge *e) {
  d_edges.push_back(e);
}

template <class Mol>
void Node<Mol>::setAux(Descriptor desc) {
  d_aux = desc;
}

template <class Mol>
const std::vector<Edge<Mol> *> &Node<Mol>::getEdges() {
  if (!isExpanded()) {
    d_flags |= EXPANDED;
    dp_g->expand(this);
  }
  return d_edges;
}

template <class Mol>
std::vector<Edge<Mol> *> Node<Mol>::getEdges(AtomHandle<Mol> end) {
  std::vector<Edge *> res;
  for (auto &edge : getEdges()) {
    if (edge->getEnd()->isDuplicate()) {
      continue;
    };
    if (end == edge->getBeg()->getAtom() || end == edge->getEnd()->getAtom()) {
      res.push_back(edge);
    }
  }
  return res;
}

template <class Mol>
std::vector<Edge<Mol> *> Node<Mol>::getNonTerminalOutEdges() {
  std::vector<Edge *> edges;
  for (auto &edge : getEdges()) {
    if (edge->isBeg(this) && !edge->getEnd()->isTerminal()) {
      edges.push_back(edge);
    }
  }
  return edges;
}

template class Node<ROMol>;
template class Node<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
