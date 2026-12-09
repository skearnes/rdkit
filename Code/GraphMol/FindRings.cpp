//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDKitBase.h>
#include <GraphMol/Rings.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Shared/FindRings.h>
#include <RDGeneral/utils.h>

#include <vector>

namespace RDKit::Shared::FindRings {
namespace {
template <>
VECT_INT_VECT molFrags(const ROMol &mol) {
  VECT_INT_VECT frags;
  MolOps::getMolFrags(mol, frags);
  return frags;
}
}  // namespace
}  // namespace RDKit::Shared::FindRings

namespace RingUtils {
void convertToBonds(const INT_VECT &ring, INT_VECT &bondRing,
                    const RDKit::ROMol &mol) {
  RDKit::Shared::FindRings::ringToBonds(ring, bondRing, mol);
}

void convertToBonds(const VECT_INT_VECT &res, VECT_INT_VECT &brings,
                    const RDKit::ROMol &mol) {
  RDKit::Shared::FindRings::ringsToBonds(res, brings, mol);
}
}  // end of namespace RingUtils

namespace RDKit {
namespace MolOps {

namespace details {
  bool ringComparer(const std::vector<int> &v1, const std::vector<int> &v2) {
    if (v1.size() == v2.size()) {
      return v1 < v2;
    }
    return v1.size() < v2.size();
  }
}

void setUseLegacyRingFinding(bool val) {
  if (val) {
    setenv(MolOps::useLegacyRingFindingEnvVar, "1", 1);
  } else {
    setenv(MolOps::useLegacyRingFindingEnvVar, "0", 1);
  }
}
bool getUseLegacyRingFinding() {
  return getValFromEnvironment(MolOps::useLegacyRingFindingEnvVar,
                               MolOps::useLegacyRingFindingDefaultVal);
}

int findSSSR(const ROMol &mol, VECT_INT_VECT *res, bool includeDativeBonds,
             bool includeHydrogenBonds) {
  if (!res) {
    VECT_INT_VECT rings;
    return findSSSR(mol, rings, includeDativeBonds, includeHydrogenBonds);
  } else {
    return findSSSR(mol, (*res), includeDativeBonds, includeHydrogenBonds);
  }
}

int findSSSR(const ROMol &mol, VECT_INT_VECT &res, bool includeDativeBonds,
             bool includeHydrogenBonds) {
  return Shared::FindRings::findSSSR(mol, res, includeDativeBonds,
                                     includeHydrogenBonds);
}

int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  return Shared::FindRings::symmetrizeSSSR(mol, res, algorithm, recalcSSSR,
                                          includeDativeBonds,
                                          includeHydrogenBonds);
}

void fastFindRings(const ROMol &mol) {
  Shared::FindRings::fastFindRings(mol);
}

void findRingFamilies(const ROMol &mol, bool includeDativeBonds,
                      bool includeHydrogenBonds) {
  Shared::FindRings::findRingFamilies(mol, includeDativeBonds,
                                     includeHydrogenBonds);
}
}  // namespace MolOps

}  // namespace RDKit
