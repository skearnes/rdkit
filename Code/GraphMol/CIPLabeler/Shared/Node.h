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
//! \file CIPLabeler/Shared/Node.h
//! A node of CIPLabeler's digraph, as a template over the molecule type; see
//! CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_NODE_H
#define RD_SHARED_CIPLABELER_NODE_H

#include <cstdint>
#include <utility>
#include <vector>

#include <GraphMol/Atom.h>
#include <GraphMol/CIPLabeler/Descriptor.h>
#include <GraphMol/PeriodicTable.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/rational.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include "CIPMol.h"
#include "Edge.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
template <class Mol>
class Digraph;

template <class Mol>
class Node {
 public:
  /**
   * Flag indicates whether the node has been expanded.
   */
  static constexpr uint8_t EXPANDED = 0x1;

  /**
   * Flag indicates whether the node was duplicated
   * at a ring closure.
   */
  static constexpr uint8_t RING_DUPLICATE = 0x2;

  /**
   * Flag indicates whether the node was duplicated
   * at a bond with order &gt; 1.
   */
  static constexpr uint8_t BOND_DUPLICATE = 0x4;

  /**
   * Mask to check if a node is duplicated.
   */
  static constexpr uint8_t DUPLICATE = RING_DUPLICATE | BOND_DUPLICATE;

  /**
   * Node was created for an implicit hydrogen,
   * the 'atom' value will be no atom.
   */
  static constexpr uint8_t IMPL_HYDROGEN = 0x8;

  /**
   * Mask to check if a node is duplicated or created for an implicit H (not a
   * primary node).
   */
  static constexpr uint8_t DUPLICATE_OR_H =
      RING_DUPLICATE | BOND_DUPLICATE | IMPL_HYDROGEN;

  Node() = delete;
  Node(const Node &) = delete;
  Node &operator=(const Node &) = delete;

  Node(Digraph<Mol> *g, std::vector<std::uint32_t> &&visit, AtomRef<Mol> atom,
       boost::rational<int> &&frac, int dist, uint8_t flags)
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

  Digraph<Mol> *getDigraph() const { return dp_g; }

  AtomRef<Mol> getAtom() const { return dp_atom; }

  unsigned int getAtomIdx() const {
    if (isSet(IMPL_HYDROGEN)) {
      return Atom::NOATOM;
    }
    return dp_g->getMol().atom(dp_atom).getIdx();
  }

  int getDistance() const { return d_dist; }

  boost::rational<int> getAtomicNumFraction() const { return d_atomic_num; }

  int getAtomicNum() const {
    const auto &mol = dp_g->getMol();
    if (dp_atom == mol.noAtom()) {
      return 1;
    }
    return mol.atom(dp_atom).getAtomicNum();
  }

  unsigned getMassNum() const {
    const auto &mol = dp_g->getMol();
    if (dp_atom == mol.noAtom() || isDuplicate()) {
      return 0u;
    }
    return mol.atom(dp_atom).getIsotope();
  }

  double getAtomicMass() const { return d_atomic_mass; }

  Descriptor getAux() const { return d_aux; }

  bool isSet(uint8_t mask) const { return mask & d_flags; }

  bool isDuplicate() const { return d_flags & DUPLICATE; }

  bool isDuplicateOrH() const { return d_flags & DUPLICATE_OR_H; }

  bool isTerminal() const {
    return d_visit.empty() || (isExpanded() && d_edges.size() == 1);
  }

  bool isExpanded() const { return d_flags & EXPANDED; }

  bool isVisited(int idx) const { return d_visit[idx] != 0; }

  Node *newChild(int idx, AtomRef<Mol> atom) const {
    const auto &mol = dp_g->getMol();
    auto new_visit = d_visit;
    new_visit[idx] = d_dist + 1;
    auto atomic_num = atom != mol.noAtom() ? mol.atom(atom).getAtomicNum() : 1;
    return &dp_g->addNode(std::move(new_visit), atom, atomic_num, d_dist + 1,
                          0);
  }

  Node *newBondDuplicateChild(int idx, AtomRef<Mol> atom) const {
    return newTerminalChild(idx, atom, BOND_DUPLICATE);
  }

  Node *newRingDuplicateChild(int idx, AtomRef<Mol> atom) const {
    return newTerminalChild(idx, atom, RING_DUPLICATE);
  }

  Node *newImplicitHydrogenChild() const {
    return newTerminalChild(-1, dp_g->getMol().noAtom(), IMPL_HYDROGEN);
  }

  void add(Edge<Mol> *e) { d_edges.push_back(e); }

  void setAux(Descriptor desc) { d_aux = desc; }

  // Expands the node on first use, which adds nodes to the digraph.
  const std::vector<Edge<Mol> *> &getEdges() {
    if (!isExpanded()) {
      d_flags |= EXPANDED;
      dp_g->expand(this);
    }
    return d_edges;
  }

  std::vector<Edge<Mol> *> getEdges(AtomRef<Mol> end) {
    std::vector<Edge<Mol> *> res;
    for (auto &edge : getEdges()) {
      if (edge->getEnd()->isDuplicate()) {
        continue;
      };
      if (end == edge->getBeg()->getAtom() ||
          end == edge->getEnd()->getAtom()) {
        res.push_back(edge);
      }
    }
    return res;
  }

  std::vector<Edge<Mol> *> getNonTerminalOutEdges() {
    std::vector<Edge<Mol> *> edges;
    for (auto &edge : getEdges()) {
      if (edge->isBeg(this) && !edge->getEnd()->isTerminal()) {
        edges.push_back(edge);
      }
    }
    return edges;
  }

 private:
  Digraph<Mol> *dp_g;
  AtomRef<Mol> dp_atom;
  int d_dist;
  boost::rational<int> d_atomic_num;
  double d_atomic_mass;
  Descriptor d_aux = Descriptor::NONE;
  uint8_t d_flags = 0x0;
  std::vector<Edge<Mol> *> d_edges;
  std::vector<std::uint32_t> d_visit;

  Node *newTerminalChild(int idx, AtomRef<Mol> atom, uint8_t flags) const {
    auto &mol = dp_g->getMol();
    int new_dist = flags & DUPLICATE ? d_visit[idx] : d_dist + 1;
    std::vector<std::uint32_t> new_visit;
    if (flags & BOND_DUPLICATE) {
      const auto &frac = mol.getFractionalAtomicNum(dp_atom);
      if (frac.isAveraged()) {
        return &dp_g->addNode(std::move(new_visit), atom, frac.value(),
                              new_dist, flags);
      }
    }
    auto atomic_num = atom != mol.noAtom() ? mol.atom(atom).getAtomicNum() : 1;
    return &dp_g->addNode(std::move(new_visit), atom, atomic_num, new_dist,
                          flags);
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
