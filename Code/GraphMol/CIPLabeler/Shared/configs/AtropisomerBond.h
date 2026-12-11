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
//! \file CIPLabeler/Shared/configs/AtropisomerBond.h
//! A CIPLabeler stereo configuration, as a template over the molecule
//! type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_ATROPISOMERBOND_H
#define RD_SHARED_CIPLABELER_ATROPISOMERBOND_H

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
class AtropisomerBond : public Configuration<Mol> {
 public:
  AtropisomerBond() = delete;

  AtropisomerBond(CIPMol<Mol> &mol, BondRef<Mol> bond, AtomRef<Mol> startAtom,
                  AtomRef<Mol> endAtom, Bond::BondStereo cfg)
      : Configuration<Mol>(mol, {startAtom, endAtom}, true),
        dp_bond{bond},
        d_cfg{cfg} {
    CHECK_INVARIANT(startAtom != mol.noAtom() && endAtom != mol.noAtom(),
                    "bad foci")
    CHECK_INVARIANT(
        d_cfg == Bond::STEREOATROPCW || d_cfg == Bond::STEREOATROPCCW,
        "bad config")

    AtomRef<Mol> atom1;
    AtomRef<Mol> atom2;
    if (!mol.atropisomerAnchors(bond, atom1, atom2)) {
      return;  // not an atropisomer
    }

    std::vector<AtomRef<Mol>> anchors{atom1, atom2};

    this->setCarriers(std::move(anchors));
  }

  void setPrimaryLabel(Descriptor desc) override {
    switch (desc) {
      case Descriptor::M:
      case Descriptor::P:
      case Descriptor::m:
      case Descriptor::p: {
        auto &mol = this->getMol();
        mol.bond(dp_bond).setProp(common_properties::_CIPCode, to_string(desc),
                                  false);
        mol.bond(dp_bond).setProp(common_properties::_CIPNeighborOrder,
                                  d_ranked_anchors, true);
        return;
      }
      case Descriptor::R:
      case Descriptor::S:
      case Descriptor::r:
      case Descriptor::s:
      case Descriptor::SP_4:
      case Descriptor::TBPY_5:
      case Descriptor::OC_6:
      case Descriptor::seqTrans:
      case Descriptor::E:
      case Descriptor::seqCis:
      case Descriptor::Z:
        throw std::runtime_error(
            "Received a Descriptor that is not supported for atropisomer bonds");
      default:
        throw std::runtime_error("Received an invalid Bond Descriptor");
    }
  }

  bool hasPrimaryLabel() const override {
    return this->getMol().bond(dp_bond).hasProp(common_properties::_CIPCode);
  }

  Descriptor label(const Rules<Mol> &comp) override {
    auto &digraph = this->getDigraph();
    auto root1 = digraph.getOriginalRoot();
    if (digraph.getCurrentRoot() != root1) {
      digraph.changeRoot(root1);
    }

    return label(root1, digraph, comp);
  }

  Descriptor label(Node<Mol> *root1, Digraph<Mol> &digraph,
                   const Rules<Mol> &comp) override {
    const auto &focus1 = this->getFoci()[0];
    const auto &focus2 = this->getFoci()[1];

    const bool is_constitutional = comp.getNumSubRules() == 3;

    d_ranked_anchors.clear();

    const auto &internal =
        this->findInternalEdge(root1->getEdges(), focus1, focus2);
    if (internal == nullptr) {
      return Descriptor::UNKNOWN;
    }
    const auto &root2 = internal->getOther(root1);

    auto edges1 = root1->getEdges();
    auto edges2 = root2->getEdges();
    this->removeInternalEdges(edges1, focus1, focus2);
    this->removeInternalEdges(edges2, focus1, focus2);

    this->removeDuplicatesAndHs(edges1);
    this->removeDuplicatesAndHs(edges2);

    if (this->getCarriers().size() != 2 || edges1.empty() || edges2.empty()) {
      return Descriptor::ns;
    }

    auto carriers = std::vector<AtomRef<Mol>>(this->getCarriers());
    auto config = d_cfg;

    if (root1->getAtom() == focus2) {
      std::swap(carriers[0], carriers[1]);
    }

    digraph.changeRoot(root1);
    const auto &priority1 = comp.sort(root1, edges1);
    if (!priority1.isUnique() && !is_constitutional) {
      return Descriptor::UNKNOWN;
    }
    // swap
    if (edges1.size() > 1 && carriers[0] == edges1[1]->getEnd()->getAtom()) {
      if (config == Bond::STEREOATROPCCW) {
        config = Bond::STEREOATROPCW;
      } else {
        config = Bond::STEREOATROPCCW;
      }
    }
    digraph.changeRoot(root2);
    const auto &priority2 = comp.sort(root2, edges2);
    if (!priority2.isUnique() || !priority1.isUnique()) {
      return Descriptor::UNKNOWN;
    }
    // swap
    if (edges2.size() > 1 && carriers[1] == edges2[1]->getEnd()->getAtom()) {
      if (config == Bond::STEREOATROPCCW) {
        config = Bond::STEREOATROPCW;
      } else {
        config = Bond::STEREOATROPCCW;
      }
    }

    {
      // This is mostly the same as in Sp2Bonds, but I doubt the anchors will be
      // implicit Hs in this case.

      // At this point, edges1 and edges2 are sorted by priority starting from
      // this node. Record that now! - they may be resorted after processing
      // other nodes.

      // As weird as it seems, these may actually be implicit Hs: Rule 2
      // in the paper on which this code is based states that,
      // in CIP ranks, H > 1H, so implicit H actually has a higher
      // priority than 1H (!!!). getAtomIdx() returns Atom::NOATOM
      // if that is the case.
      auto carrier1_idx = edges1[0]->getEnd()->getAtomIdx();
      auto carrier2_idx = edges2[0]->getEnd()->getAtomIdx();

      // Make sure the stereo atoms are in the right order
      if (edges1[0]->getBeg()->getAtom() == focus1) {
        d_ranked_anchors.assign({carrier1_idx, carrier2_idx});
      } else if (edges2[0]->getBeg()->getAtom() == focus1) {
        d_ranked_anchors.assign({carrier2_idx, carrier1_idx});
      }
    }
    if (config == Bond::STEREOATROPCCW) {
      if (priority1.isPseudoAsymetric() != priority2.isPseudoAsymetric()) {
        return Descriptor::m;
      } else {
        return Descriptor::M;
      }
    } else if (config == Bond::STEREOATROPCW) {
      if (priority1.isPseudoAsymetric() != priority2.isPseudoAsymetric()) {
        return Descriptor::p;
      } else {
        return Descriptor::P;
      }
    }
    return Descriptor::UNKNOWN;
  }

 private:
  BondRef<Mol> dp_bond;

  // bond->getStereo() can return both E/Z or CIS/TRANS,
  // so we cache CIS/TRANS we found.
  Bond::BondStereo d_cfg;

  std::vector<unsigned int> d_ranked_anchors;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
