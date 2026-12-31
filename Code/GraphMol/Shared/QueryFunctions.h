//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/QueryFunctions.h
//! The bodies of QueryOps.h's functions that read the value a query tests from
//! an atom or bond, as templates over the atom or bond type. QueryOps.cpp
//! builds them for v1's molecules, after including MolAccess.h.
//!
//! Those that read only the atom or bond take a handle, or v1's Atom or Bond,
//! which has the same members and may belong to no molecule. Those that read
//! the graph or the rings take a handle.
//!
//! queryIsAtomBridgehead has no body here: a handle has it as a member.
#ifndef RD_SHARED_QUERYFUNCTIONS_H
#define RD_SHARED_QUERYFUNCTIONS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/types.h>

#include <cmath>
#include <limits>

namespace RDKit::Shared::QueryFunctions {
// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
// -------------------------------------------------
// The atom itself: a handle or v1's Atom.

template <class A>
int queryAtomAromatic(const A &at) {
  return at.getIsAromatic();
}
template <class A>
int queryAtomAliphatic(const A &at) {
  return !at.getIsAromatic();
}
template <class A>
int queryAtomExplicitDegree(const A &at) {
  return at.getDegree();
}
template <class A>
int queryAtomTotalDegree(const A &at) {
  return at.getTotalDegree();
}
template <class A>
int queryAtomHCount(const A &at) {
  return at.getTotalNumHs(true);
}
template <class A>
int queryAtomImplicitHCount(const A &at) {
  return at.getTotalNumHs(false);
}
template <class A>
int queryAtomHasImplicitH(const A &at) {
  return at.getTotalNumHs(false) > 0;
}
template <class A>
int queryAtomImplicitValence(const A &at) {
  return at.getValence(Atom::ValenceType::IMPLICIT);
}
template <class A>
int queryAtomExplicitValence(const A &at) {
  return at.getValence(Atom::ValenceType::EXPLICIT) - at.getNumExplicitHs();
}
template <class A>
int queryAtomTotalValence(const A &at) {
  return at.getTotalValence();
}
template <class A>
int queryAtomUnsaturated(const A &at) {
  return at.getTotalDegree() < at.getTotalValence();
}
template <class A>
int queryAtomNum(const A &at) {
  return at.getAtomicNum();
}
template <class A>
int queryAtomType(const A &at) {
  return makeAtomType(at.getAtomicNum(), at.getIsAromatic());
}
template <class A>
int queryAtomMass(const A &at) {
  return static_cast<int>(
      std::round(massIntegerConversionFactor * at.getMass()));
}
template <class A>
int queryAtomIsotope(const A &at) {
  return static_cast<int>(at.getIsotope());
}
template <class A>
int queryAtomFormalCharge(const A &at) {
  return at.getFormalCharge();
}
template <class A>
int queryAtomNegativeFormalCharge(const A &at) {
  return -at.getFormalCharge();
}
template <class A>
int queryAtomHybridization(const A &at) {
  return at.getHybridization();
}
template <class A>
int queryAtomNumRadicalElectrons(const A &at) {
  return at.getNumRadicalElectrons();
}
template <class A>
int queryAtomHasChiralTag(const A &at) {
  return at.getChiralTag() != Atom::CHI_UNSPECIFIED;
}
template <class A>
int queryAtomMissingChiralTag(const A &at) {
  return at.getChiralTag() == Atom::CHI_UNSPECIFIED &&
         at.hasProp(common_properties::_ChiralityPossible);
}

// -------------------------------------------------
// The atom's neighbors.

//! The number of the atom's neighbors that \c accept returns true for.
template <class Mol, class Predicate>
int countNeighbors(const AtomHandle<Mol> &at, Predicate accept) {
  int res = 0;
  for (const auto nbr : at.neighbors()) {
    if (accept(nbr)) {
      ++res;
    }
  }
  return res;
}
//! Whether \c accept returns true for one of the atom's neighbors.
template <class Mol, class Predicate>
int hasNeighbor(const AtomHandle<Mol> &at, Predicate accept) {
  for (const auto nbr : at.neighbors()) {
    if (accept(nbr)) {
      return 1;
    }
  }
  return 0;
}
template <class A>
bool isHeteroatom(const A &at) {
  return at.getAtomicNum() != 6 && at.getAtomicNum() != 1;
}
template <class A>
bool isAliphaticHeteroatom(const A &at) {
  return !at.getIsAromatic() && isHeteroatom(at);
}

//! D and T are treated as "non-hydrogen" here
template <class Mol>
int queryAtomNonHydrogenDegree(const AtomHandle<Mol> &at) {
  return countNeighbors(at, [](const auto &nbr) {
    return nbr.getAtomicNum() != 1 || nbr.getIsotope() > 1;
  });
}
//! D and T are not treated as heavy atoms here
template <class Mol>
int queryAtomHeavyAtomDegree(const AtomHandle<Mol> &at) {
  return countNeighbors(at,
                        [](const auto &nbr) { return nbr.getAtomicNum() > 1; });
}
template <class Mol>
int queryAtomHasHeteroatomNbrs(const AtomHandle<Mol> &at) {
  return hasNeighbor(at, [](const auto &nbr) { return isHeteroatom(nbr); });
}
template <class Mol>
int queryAtomNumHeteroatomNbrs(const AtomHandle<Mol> &at) {
  return countNeighbors(at, [](const auto &nbr) { return isHeteroatom(nbr); });
}
template <class Mol>
int queryAtomHasAliphaticHeteroatomNbrs(const AtomHandle<Mol> &at) {
  return hasNeighbor(
      at, [](const auto &nbr) { return isAliphaticHeteroatom(nbr); });
}
template <class Mol>
int queryAtomNumAliphaticHeteroatomNbrs(const AtomHandle<Mol> &at) {
  return countNeighbors(
      at, [](const auto &nbr) { return isAliphaticHeteroatom(nbr); });
}

// -------------------------------------------------
// The bond itself: a handle or v1's Bond.

template <class B>
int queryBondOrder(const B &bond) {
  return static_cast<int>(bond.getBondType());
}
template <class B>
int queryBondIsSingleOrAromatic(const B &bond) {
  const auto type = bond.getBondType();
  return type == Bond::SINGLE || type == Bond::AROMATIC;
}
template <class B>
int queryBondIsDoubleOrAromatic(const B &bond) {
  const auto type = bond.getBondType();
  return type == Bond::DOUBLE || type == Bond::AROMATIC;
}
template <class B>
int queryBondIsSingleOrDouble(const B &bond) {
  const auto type = bond.getBondType();
  return type == Bond::SINGLE || type == Bond::DOUBLE;
}
template <class B>
int queryBondIsSingleOrDoubleOrAromatic(const B &bond) {
  const auto type = bond.getBondType();
  return type == Bond::SINGLE || type == Bond::DOUBLE || type == Bond::AROMATIC;
}
template <class B>
int queryBondDir(const B &bond) {
  return static_cast<int>(bond.getBondDir());
}
template <class B>
int queryBondHasStereo(const B &bond) {
  return bond.getStereo() > Bond::STEREONONE;
}

// -------------------------------------------------
// The rings, which the molecule must already have found.

//! The rings of the atom's or bond's molecule.
template <class H>
const RingInfo &ringsOf(const H &atomOrBond) {
  return *MolHandle(atomOrBond.mol()).getRingInfo();
}

template <class Mol>
int queryIsAtomInNRings(const AtomHandle<Mol> &at) {
  return ringsOf(at).numAtomRings(at.getIdx());
}
template <class Mol>
int queryIsAtomInRing(const AtomHandle<Mol> &at) {
  return ringsOf(at).numAtomRings(at.getIdx()) != 0;
}
template <class Mol>
int queryAtomHasRingBond(const AtomHandle<Mol> &at) {
  const auto &rings = ringsOf(at);
  for (const auto bond : at.bonds()) {
    if (rings.numBondRings(bond.getIdx())) {
      return 1;
    }
  }
  return 0;
}
template <class Mol>
int queryAtomRingBondCount(const AtomHandle<Mol> &at) {
  const auto &rings = ringsOf(at);
  int res = 0;
  for (const auto bond : at.bonds()) {
    if (rings.numBondRings(bond.getIdx())) {
      ++res;
    }
  }
  return res;
}
template <class Mol>
int queryAtomMinRingSize(const AtomHandle<Mol> &at) {
  return ringsOf(at).minAtomRingSize(at.getIdx());
}
//! \c tgt if the atom is in a ring of that size, or 0.
template <class Mol>
int queryAtomIsInRingOfSize(const AtomHandle<Mol> &at, int tgt) {
  return ringsOf(at).isAtomInRingOfSize(at.getIdx(), tgt) ? tgt : 0;
}
//! The body of QueryOps.h's overload for a range of sizes, which describes the
//! result.
template <class Mol>
int queryAtomIsInRingOfSize(const AtomHandle<Mol> &at, int lower, int upper,
                            bool lowerOpen, bool upperOpen) {
  const auto &rings = ringsOf(at);
  const auto &atomRings = rings.atomRings();
  for (const auto ringIdx : rings.atomMembers(at.getIdx())) {
    const auto ringSize = static_cast<int>(atomRings[ringIdx].size());
    if ((ringSize > lower || (ringSize == lower && !lowerOpen)) &&
        (upper < 0 ||
         (ringSize < upper || (ringSize == upper && !upperOpen)))) {
      return ringSize;
    }
  }
  // we didn't find it, return a result that's not in the acceptable range:
  if (lower > -1) {
    return -1;
  } else if (upper > -1) {
    return std::numeric_limits<int>::max();
  } else {
    return 0;
  }
}

template <class Mol>
int queryIsBondInNRings(const BondHandle<Mol> &bond) {
  return ringsOf(bond).numBondRings(bond.getIdx());
}
template <class Mol>
int queryIsBondInRing(const BondHandle<Mol> &bond) {
  return ringsOf(bond).numBondRings(bond.getIdx()) != 0;
}
template <class Mol>
int queryBondMinRingSize(const BondHandle<Mol> &bond) {
  return ringsOf(bond).minBondRingSize(bond.getIdx());
}
//! \c tgt if the bond is in a ring of that size, or 0.
template <class Mol>
int queryBondIsInRingOfSize(const BondHandle<Mol> &bond, int tgt) {
  return ringsOf(bond).isBondInRingOfSize(bond.getIdx(), tgt) ? tgt : 0;
}
}  // namespace
}  // namespace RDKit::Shared::QueryFunctions

#endif
