//
//  Copyright (C) 2002-2018 Greg Landrum and T5 Informatics GmbH
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include "FileParsers.h"
#include "MolSGroupWriting.h"
#include <GraphMol/MolAccess.h>
#include <GraphMol/FileParsers/Shared/MolSGroupWrite.h>

namespace RDKit {
namespace SGroupWriting {

const std::string GetMolFileSGroupInfo(const RWMol &mol) {
  return Shared::SGroupWriting::GetMolFileSGroupInfo(mol);
}

const std::string GetV3000MolFileSGroupLines(const unsigned int idx,
                                             const SubstanceGroup &sgroup) {
  return Shared::SGroupWriting::GetV3000MolFileSGroupLines(idx, sgroup);
}

}  // namespace SGroupWriting
}  // namespace RDKit
