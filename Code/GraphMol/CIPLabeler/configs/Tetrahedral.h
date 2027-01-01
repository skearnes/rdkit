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

template <class Mol>
class Tetrahedral : public Configuration<Mol> {
  using Configuration = CIPLabeler::Configuration<Mol>;
  using CIPMol = CIPLabeler::CIPMol<Mol>;
  using Node = CIPLabeler::Node<Mol>;
  using Edge = CIPLabeler::Edge<Mol>;
  using Digraph = CIPLabeler::Digraph<Mol>;
  using Rules = CIPLabeler::Rules<Mol>;
  using Configuration::setCarriers;

 public:
  using Configuration::getCarriers;
  using Configuration::getDigraph;
  using Configuration::getFocus;
  using Configuration::parity4;

  Tetrahedral() = delete;

  Tetrahedral(CIPMol &mol, AtomHandle<Mol> focus);

  void setPrimaryLabel(Descriptor desc) override;

  bool hasPrimaryLabel() const override;

  Descriptor label(const Rules &comp) override;

  Descriptor label(Node *node, Digraph &digraph, const Rules &comp) override;

 private:
  Descriptor label(Node *node, const Rules &comp);

  std::vector<unsigned int> d_ranked_anchors;
};

}  // namespace CIPLabeler
}  // namespace RDKit
