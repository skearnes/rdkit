//
// Digraph is the core data structure for determining
// Cahn–Ingold–Prelog (CIP) chirality of a molecule.
//
// It's a "directed graph" - meaning that each bond
// has a start and an end. For CIP determination,
// the start points back towards the atom that is
// being labelled.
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

#include <cstdint>
#include <list>
#include <vector>

#include <GraphMol/Shared/MolHandles.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/rational.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include "TooManyNodesException.h"

namespace RDKit {

namespace CIPLabeler {
using Shared::AtomHandle;
using Shared::BondHandle;

template <class Mol>
class Node;
template <class Mol>
class Edge;
template <class Mol>
class CIPMol;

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
  using CIPMol = CIPLabeler::CIPMol<Mol>;
  using Node = CIPLabeler::Node<Mol>;
  using Edge = CIPLabeler::Edge<Mol>;

 public:
  Digraph() = delete;
  Digraph(const Digraph &) = delete;
  Digraph &operator=(const Digraph &) = delete;

  Digraph(CIPMol &mol, AtomHandle<Mol> atom, bool atropsomerMode = false);
  Digraph(CIPMol &&mol, AtomHandle<Mol> atom,
          bool atropsomerMode = false) = delete;
  Digraph(const CIPMol &&mol, AtomHandle<Mol> atom,
          bool atropsomerMode = false) = delete;

  CIPMol &getMol() const;

  Node *getOriginalRoot() const;

  Node *getCurrentRoot() const;

  int getNumNodes() const;

  /**
   * Get all nodes which refer to `atom` in order of
   * distance from the root.
   */
  std::vector<Node *> getNodes(AtomHandle<Mol> atom) const;

  /**
   * Access the reference atom for Rule 6 (if one is set).
   */
  AtomHandle<Mol> getRule6Ref() const;

  /**
   * Used exclusively for Rule 6, we set one atom as the reference.
   * @param ref reference atom
   */
  void setRule6Ref(AtomHandle<Mol> ref);

  /**
   * Sets the root node of this digraph by flipping the directions
   * of edges as required.
   *
   * This is more efficient than building a new Digraph, but is
   * only valid for neighboring Nodes.
   *
   * @param newroot the new root
   */
  void changeRoot(Node *newroot);

  void expand(Node *beg);

  Node &addNode(std::vector<std::uint32_t> &&visit, AtomHandle<Mol> atom,
                boost::rational<int> &&frac, int dist, uint8_t flags);

  // Has `atom` been seen yet?
  bool seenAtom(AtomHandle<Mol> atom) const;

 private:
  CIPMol &d_mol;

  // The node from which the Digraph is first initialized.
  // It matches the atom that is being labeled.
  Node *dp_origin = nullptr;

  // in atropisomer mode, we expand the two atoms of the atrop bond

  bool d_atropisomerMode = false;

  // The current root of the Digraph
  Node *dp_root = nullptr;

  AtomHandle<Mol> dp_rule6Ref = nullptr;

  // We can't store these in a vector, as adding new items will
  // cause it to reallocate and invalidate the references
  std::list<Node> d_nodes;
  std::list<Edge> d_edges;

  void addEdge(Node *beg, BondHandle<Mol> bond, Node *end);
};

}  // namespace CIPLabeler
}  // namespace RDKit
