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
//! \file CIPLabeler/Shared/configs/Tetrahedral.h
//! A CIPLabeler stereo configuration, as a template over the molecule
//! type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_TETRAHEDRAL_H
#define RD_SHARED_CIPLABELER_TETRAHEDRAL_H

#include <stdexcept>
#include <utility>
#include <vector>

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/types.h>

#include "Configuration.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
template <class Mol>
class Tetrahedral : public Configuration<Mol> {
 public:
  Tetrahedral() = delete;

  Tetrahedral(CIPMol<Mol> &mol, AtomRef<Mol> focus)
      : Configuration<Mol>(mol, focus) {
    CHECK_INVARIANT(focus != mol.noAtom(), "bad atom")
    CHECK_INVARIANT(
        mol.atom(focus).getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW ||
            mol.atom(focus).getChiralTag() == Atom::CHI_TETRAHEDRAL_CW,
        "bad config")

    std::vector<AtomRef<Mol>> carriers;
    carriers.reserve(4);
    for (auto nbr : mol.getNeighbors(focus)) {
      carriers.push_back(nbr);
    }
    if (carriers.size() < 2 || carriers.size() > 4) {
      return;
    }
    if (carriers.size() < 4) {
      // Implicit H -- use the central atom instead of a dummy H
      carriers.push_back(focus);
    }
    if (carriers.size() < 4) {
      // Trigonal pyramid centers with an implicit H need a phantom
      // atom as fourth carrier. This one must be represented differently
      // than the implicit H.
      carriers.push_back(mol.noAtom());
    }
    POSTCONDITION(carriers.size() == 4, "configuration must have 4 carriers");

    this->setCarriers(std::move(carriers));
  }

  void setPrimaryLabel(Descriptor desc) override {
    switch (desc) {
      case Descriptor::R:
      case Descriptor::S:
      case Descriptor::r:
      case Descriptor::s: {
        auto &mol = this->getMol();
        auto chiralAtom = this->getFocus();
        mol.atom(chiralAtom)
            .setProp(common_properties::_CIPCode, to_string(desc), false);
        mol.atom(chiralAtom)
            .setProp(common_properties::_CIPNeighborOrder, d_ranked_anchors,
                     true);
        return;
      }
      case Descriptor::seqTrans:
      case Descriptor::seqCis:
      case Descriptor::E:
      case Descriptor::Z:
      case Descriptor::M:
      case Descriptor::P:
      case Descriptor::m:
      case Descriptor::p:
      case Descriptor::SP_4:
      case Descriptor::TBPY_5:
      case Descriptor::OC_6:
        throw std::runtime_error(
            "Received a Descriptor that is not supported for atoms");
      default:
        throw std::runtime_error("Received an invalid Atom Descriptor");
    }
  }

  bool hasPrimaryLabel() const override {
    return this->getMol()
        .atom(this->getFocus())
        .hasProp(common_properties::_CIPCode);
  }

  Descriptor label(const Rules<Mol> &comp) override {
    auto &digraph = this->getDigraph();

    auto root = digraph.getOriginalRoot();
    if (digraph.getCurrentRoot() != root) {
      digraph.changeRoot(root);
    }

    return label(root, comp);
  }

  Descriptor label(Node<Mol> *node, Digraph<Mol> &digraph,
                   const Rules<Mol> &comp) override {
    digraph.changeRoot(node);
    return label(node, comp);
  }

 private:
  std::vector<unsigned int> d_ranked_anchors;

  Descriptor label(Node<Mol> *node, const Rules<Mol> &comp) {
    auto &mol = this->getMol();
    auto focus = this->getFocus();
    auto edges = node->getEdges();

    d_ranked_anchors.clear();

    // something not right!?! bad creation
    if (this->getCarriers().size() != 4 || edges.size() < 3) {
      return Descriptor::ns;
    }

    auto priority = comp.sort(node, edges);

    bool isUnique = priority.isUnique();
    if (!isUnique && edges.size() == 4) {
      if (comp.getNumSubRules() == 3) {
        return Descriptor::UNKNOWN;
      }
      auto partition = comp.getSorter()->getGroups(edges);
      if (partition.size() == 2) {
        node->getDigraph()->setRule6Ref(edges[1]->getEnd()->getAtom());
        priority = comp.sort(node, edges);
        node->getDigraph()->setRule6Ref(mol.noAtom());
      } else if (partition.size() == 1) {
        // S4 symmetric case
        node->getDigraph()->setRule6Ref(edges[0]->getEnd()->getAtom());
        comp.sort(node, edges);
        auto nbrs1 = std::vector<Edge<Mol> *>(edges.begin(), edges.end());

        node->getDigraph()->setRule6Ref(edges[1]->getEnd()->getAtom());
        priority = comp.sort(node, edges);

        node->getDigraph()->setRule6Ref(mol.noAtom());

        if (this->parity4(nbrs1, edges) == 1) {
          return Descriptor::UNKNOWN;
        }
      }
      if (!priority.isUnique()) {
        return Descriptor::UNKNOWN;
      }
    } else if (!isUnique) {
      return Descriptor::UNKNOWN;
    }

    auto ordered = std::vector<AtomRef<Mol>>(4, mol.noAtom());
    int idx = 0;
    d_ranked_anchors.reserve(4);
    for (const auto &edge : edges) {
      if (edge->getEnd()->isSet(Node<Mol>::BOND_DUPLICATE) ||
          edge->getEnd()->isSet(Node<Mol>::IMPL_HYDROGEN)) {
        continue;
      }

      if (idx < 0 || static_cast<size_t>(idx) >= ordered.size()) {
        throw std::runtime_error(
            "Could not calculate parity! invalid atom index");
      }
      auto atom = edge->getEnd()->getAtom();
      ordered[idx] = atom;

      // In this case we don't worry about implicit H (see Sp2Bond
      // and Atropisomer): chirality is positional, and we don't
      // know where the implicit H may be ("before" or "after" a
      // potential 1H with lower priority?), so we just ignore it
      // in the ranked neighbors list
      d_ranked_anchors.push_back(mol.atom(atom).getIdx());

      ++idx;
    }

    // if we are resolving a trigonal pyramid with an implicit H,
    // the 4th carrier will be no atom: we need to add a phantom
    // atom, which will always have the lowest priority, so that
    // it must be different than the representation of the implicit H.
    if (idx < 4) {
      ordered[idx] = focus;
    }

    int parity = this->parity4(ordered, this->getCarriers());

    if (parity == 0) {
      throw std::runtime_error("Could not calculate parity! Carrier mismatch");
    }

    auto config = mol.atom(focus).getChiralTag();
    if (parity == 1) {
      if (config == Atom::CHI_TETRAHEDRAL_CCW) {
        config = Atom::CHI_TETRAHEDRAL_CW;
      } else {
        config = Atom::CHI_TETRAHEDRAL_CCW;
      }
    }

    if (config == Atom::CHI_TETRAHEDRAL_CCW) {
      if (priority.isPseudoAsymetric()) {
        return Descriptor::s;
      } else {
        return Descriptor::S;
      }
    } else if (config == Atom::CHI_TETRAHEDRAL_CW) {
      if (priority.isPseudoAsymetric()) {
        return Descriptor::r;
      } else {
        return Descriptor::R;
      }
    }

    return Descriptor::UNKNOWN;
  }
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
