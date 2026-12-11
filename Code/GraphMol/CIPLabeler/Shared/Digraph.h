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
//! \file CIPLabeler/Shared/Digraph.h
//! CIPLabeler's digraph, as a template over the molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_DIGRAPH_H
#define RD_SHARED_CIPLABELER_DIGRAPH_H

#include <algorithm>
#include <cstdint>
#include <list>
#include <sstream>
#include <vector>

#include <GraphMol/CIPLabeler/TooManyNodesException.h>
#include <RDGeneral/Invariant.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/rational.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include "CIPMol.h"
#include "Edge.h"
#include "Node.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
using RDKit::CIPLabeler::TooManyNodesException;

/**
 * A class to hold directed acyclic graphs representing the molecule.
 *
 * The root of the DAG is one of the foci of the configuration for
 * which the label is being calculated. The tmproot may be set to
 * other nodes that may become relevant in the calculation.
 *
 */
template <class Mol>
class Digraph {
 public:
  Digraph() = delete;
  Digraph(const Digraph &) = delete;
  Digraph &operator=(const Digraph &) = delete;

  Digraph(CIPMol<Mol> &mol, AtomRef<Mol> atom, bool atropisomerMode = false)
      : d_mol{mol}, dp_rule6Ref{mol.noAtom()} {
    PRECONDITION(atom != mol.noAtom(), "cannot init digraph on no atom")
    auto visit = std::vector<std::uint32_t>(d_mol.getNumAtoms());
    visit[d_mol.atom(atom).getIdx()] = 1;

    auto dist = 1;
    auto flags = 0x0;

    auto atomic_num = d_mol.atom(atom).getAtomicNum();
    dp_root = &addNode(std::move(visit), atom, atomic_num, dist, flags);
    dp_origin = dp_root;
    d_atropisomerMode = atropisomerMode;
  }

  CIPMol<Mol> &getMol() const { return d_mol; }

  Node<Mol> *getOriginalRoot() const { return dp_origin; }

  Node<Mol> *getCurrentRoot() const { return dp_root; }

  int getNumNodes() const { return d_nodes.size(); }

  /**
   * Get all nodes which refer to `atom` in order of
   * distance from the root.
   */
  std::vector<Node<Mol> *> getNodes(AtomRef<Mol> atom) const {
    std::vector<Node<Mol> *> result;
    std::vector<Node<Mol> *> queue = {getCurrentRoot()};

    for (size_t i = 0; i < queue.size(); ++i) {
      auto node = queue[i];

      if (atom == node->getAtom()) {
        result.push_back(node);
      }
      for (const auto &e : node->getEdges()) {
        if (!e->isBeg(node)) {
          continue;
        }
        queue.push_back(e->getEnd());
      }
    }
    return result;
  }

  /**
   * Access the reference atom for Rule 6 (if one is set).
   */
  AtomRef<Mol> getRule6Ref() const { return dp_rule6Ref; }

  /**
   * Used exclusively for Rule 6, we set one atom as the reference.
   * @param ref reference atom
   */
  void setRule6Ref(AtomRef<Mol> ref) { dp_rule6Ref = ref; }

  /**
   * Sets the root node of this digraph by flipping the directions
   * of edges as required.
   *
   * This is more efficient than building a new Digraph, but is
   * only valid for neighboring Nodes.
   *
   * @param newroot the new root
   */
  void changeRoot(Node<Mol> *newroot) {
    std::vector<Edge<Mol> *> toflip;
    auto queue = std::list<Node<Mol> *>({newroot});
    for (const auto &node : queue) {
      for (const auto &e : node->getEdges()) {
        if (e->isEnd(node)) {
          toflip.push_back(e);
          queue.push_back(e->getBeg());
        }
      }
    }
    for (auto &e : toflip) {
      e->flip();
    }
    dp_root = newroot;
  }

  void expand(Node<Mol> *beg) {
    const auto atom = beg->getAtom();
    const auto &edges = beg->getEdges();
    const auto prev = edges.size() > 0 && !edges[0]->isBeg(beg)
                          ? edges[0]->getBond()
                          : d_mol.noBond();

    if constexpr (MAX_NODE_DIST > 0) {
      if (beg->getDistance() > MAX_NODE_DIST) {
        return;
      }
    }

    // create 'explicit' nodes
    for (const auto bond : d_mol.getBonds(atom)) {
      const auto nbr =
          d_mol.bond(bond).getOtherAtom(d_mol.atom(atom)).descriptor();
      const int nbrIdx = d_mol.atom(nbr).getIdx();
      const int bord = d_mol.getBondOrder(bond);
      const int virtual_nodes = bord - 1;

      if (!beg->isVisited(nbrIdx)) {
        auto end = beg->newChild(nbrIdx, nbr);
        addEdge(beg, bond, end);

        // duplicate nodes for bond orders (except for root atoms...)
        // for example >S=O
        if (dp_origin != beg || d_atropisomerMode) {
          if (d_mol.atom(atom).getFormalCharge() < 0 &&
              d_mol.getFractionalAtomicNum(atom).isAveraged()) {
            end = beg->newBondDuplicateChild(nbrIdx, nbr);
            addEdge(beg, bond, end);
          } else {
            for (int i = 0; i < virtual_nodes; ++i) {
              end = beg->newBondDuplicateChild(nbrIdx, nbr);
              addEdge(beg, bond, end);
            }
          }
        }
      } else if (bond == prev) {  // bond order expansion (backwards)
        if (dp_origin->getAtom() != nbr || d_atropisomerMode) {
          for (int i = 0; i < virtual_nodes; ++i) {
            auto end = beg->newBondDuplicateChild(nbrIdx, nbr);
            addEdge(beg, bond, end);
          }
        }
      } else {  // ring closures
        auto end = beg->newRingDuplicateChild(nbrIdx, nbr);
        addEdge(beg, bond, end);

        if (d_mol.atom(atom).getFormalCharge() < 0 &&
            d_mol.getFractionalAtomicNum(atom).isAveraged()) {
          end = beg->newBondDuplicateChild(nbrIdx, nbr);
          addEdge(beg, bond, end);
        } else {
          for (int i = 0; i < virtual_nodes; ++i) {
            end = beg->newBondDuplicateChild(nbrIdx, nbr);
            addEdge(beg, bond, end);
          }
        }
      }
    }

    // Create implicit hydrogen nodes
    const int hcnt = d_mol.atom(atom).getTotalNumHs();
    for (int i = 0; i < hcnt; ++i) {
      auto end = beg->newImplicitHydrogenChild();
      addEdge(beg, d_mol.noBond(), end);
    }
  }

  Node<Mol> &addNode(std::vector<std::uint32_t> &&visit, AtomRef<Mol> atom,
                     boost::rational<int> &&frac, int dist, uint8_t flags) {
    if constexpr (MAX_NODE_COUNT > 0) {
      if (d_nodes.size() >= MAX_NODE_COUNT) {
        std::stringstream errmsg;
        errmsg << "Digraph generation failed: more than " << MAX_NODE_COUNT
               << " nodes found.";
        throw TooManyNodesException(errmsg.str());
      }
    }

    d_nodes.emplace_back(this, std::move(visit), atom, std::move(frac), dist,
                         flags);

    return d_nodes.back();
  }

  // Has `atom` been seen yet?
  bool seenAtom(AtomRef<Mol> atom) const {
    return std::ranges::any_of(
        d_nodes, [&](const auto &n) { return n.getAtom() == atom; });
  }

 private:
  static constexpr int MAX_NODE_COUNT = 100000;
  static constexpr int MAX_NODE_DIST = 0;

  CIPMol<Mol> &d_mol;

  // The node from which the Digraph is first initialized.
  // It matches the atom that is being labeled.
  Node<Mol> *dp_origin = nullptr;

  // in atropisomer mode, we expand the two atoms of the atrop bond
  bool d_atropisomerMode = false;

  // The current root of the Digraph
  Node<Mol> *dp_root = nullptr;

  AtomRef<Mol> dp_rule6Ref;

  // We can't store these in a vector, as adding new items will
  // cause it to reallocate and invalidate the references
  std::list<Node<Mol>> d_nodes;
  std::list<Edge<Mol>> d_edges;

  void addEdge(Node<Mol> *beg, BondRef<Mol> bond, Node<Mol> *end) {
    d_edges.emplace_back(beg, end, bond);
    auto &e = d_edges.back();
    beg->add(&e);
    end->add(&e);
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
