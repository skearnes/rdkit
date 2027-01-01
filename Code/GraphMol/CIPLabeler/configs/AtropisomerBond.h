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

#include "Configuration.h"

namespace RDKit {
namespace CIPLabeler {
using Shared::AtomHandle;
using Shared::BondHandle;

template <class Mol>
class AtropisomerBond : public Configuration<Mol> {
  using Configuration = CIPLabeler::Configuration<Mol>;
  using CIPMol = CIPLabeler::CIPMol<Mol>;
  using Node = CIPLabeler::Node<Mol>;
  using Digraph = CIPLabeler::Digraph<Mol>;
  using Rules = CIPLabeler::Rules<Mol>;
  using Configuration::findInternalEdge;
  using Configuration::removeDuplicatesAndHs;
  using Configuration::removeInternalEdges;
  using Configuration::setCarriers;

 public:
  using Configuration::getCarriers;
  using Configuration::getDigraph;
  using Configuration::getFoci;

  AtropisomerBond() = delete;

  AtropisomerBond(CIPMol &mol, BondHandle<Mol> bond, AtomHandle<Mol> startAtom,
                  AtomHandle<Mol> endAtom, Bond::BondStereo cfg);

  void setPrimaryLabel(Descriptor desc) override;

  bool hasPrimaryLabel() const override;

  Descriptor label(const Rules &comp) override;

  Descriptor label(Node *root1, Digraph &digraph, const Rules &comp) override;

 private:
  BondHandle<Mol> dp_bond;

  // bond->getStereo() can return both E/Z or CIS/TRANS,
  // so we cache CIS/TRANS we found.
  Bond::BondStereo d_cfg;

  std::vector<unsigned int> d_ranked_anchors;
};

}  // namespace CIPLabeler
}  // namespace RDKit
