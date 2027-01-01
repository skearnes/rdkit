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

#include "SequenceRule.h"

namespace RDKit {
namespace CIPLabeler {

// CIP Rule 1a: Higher atomic number precedes lower.
template <class Mol>
class Rule1a : public SequenceRule<Mol> {
  using SequenceRule = CIPLabeler::SequenceRule<Mol>;
  using Edge = CIPLabeler::Edge<Mol>;

 public:
  Rule1a();

  int compare(const Edge *a, const Edge *b) const override;
};

}  // namespace CIPLabeler
}  // namespace RDKit
