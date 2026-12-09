//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/FingerprintUtil.h
//! The bodies of FingerprintUtil.h's functions that v2's generators also run,
//! templates over the molecule type. FingerprintUtil.cpp builds them for
//! ROMol and v2's generators for v2's molecule, each after including its
//! MolAccessor specialization.
#ifndef RD_SHARED_FINGERPRINTUTIL_H
#define RD_SHARED_FINGERPRINTUTIL_H

#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/hash/hash.hpp>

#include <cstdint>
#include <vector>

namespace RDKit::Shared::FingerprintUtil {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The body of MorganFingerprints::getConnectivityInvariants.
template <class Mol>
void getConnectivityInvariants(const Mol &mol, std::vector<uint32_t> &invars,
                               bool includeRingMembership) {
  using A = MolAccessor<Mol>;
  unsigned int nAtoms = A::numAtoms(mol);
  PRECONDITION(invars.size() >= nAtoms, "vector too small");
  gboost::hash<std::vector<uint32_t>> vectHasher;
  for (unsigned int i = 0; i < nAtoms; ++i) {
    const auto atom = A::atomWithIndex(mol, i);
    std::vector<uint32_t> components;
    components.push_back(A::atomicNum(mol, atom));
    components.push_back(A::totalDegree(mol, atom));
    components.push_back(A::totalNumHsWithNeighbors(mol, atom));
    components.push_back(A::formalCharge(mol, atom));
    int deltaMass = static_cast<int>(
        A::mass(mol, atom) -
        PeriodicTable::getTable()->getAtomicWeight(A::atomicNum(mol, atom)));
    components.push_back(deltaMass);

    if (includeRingMembership && A::ringInfo(mol)->numAtomRings(i)) {
      components.push_back(1);
    }
    invars[i] = vectHasher(components);
  }
}  // end of getConnectivityInvariants()

}  // namespace
}  // namespace RDKit::Shared::FingerprintUtil

#endif
