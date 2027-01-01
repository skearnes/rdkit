//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/QueryFunctions.h
//! v2's versions of QueryOps.h's functions that read the value a query tests
//! from an atom or bond, under v1's names. They read v1's members through the
//! handles, and catch_rdmol_queries.cpp compares each with v1's.
//!
//! queryIsAtomBridgehead is not here: the atom handle has it as a member.
#ifndef RD_V2_QUERYFUNCTIONS_H
#define RD_V2_QUERYFUNCTIONS_H

#include <GraphMol/QueryOps.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/V2/MolAccess.h>
#include <RDGeneral/types.h>

#include <cmath>
#include <limits>

namespace RDKit::v2::QueryFunctions {
// -------------------------------------------------
// The atom itself.

inline int queryAtomAromatic(const ConstAtomHandle &at) {
  return at.getIsAromatic();
}
inline int queryAtomAliphatic(const ConstAtomHandle &at) {
  return !at.getIsAromatic();
}
inline int queryAtomExplicitDegree(const ConstAtomHandle &at) {
  return at.getDegree();
}
inline int queryAtomTotalDegree(const ConstAtomHandle &at) {
  return at.getTotalDegree();
}
inline int queryAtomHCount(const ConstAtomHandle &at) {
  return at.getTotalNumHs(true);
}
inline int queryAtomImplicitHCount(const ConstAtomHandle &at) {
  return at.getTotalNumHs(false);
}
inline int queryAtomHasImplicitH(const ConstAtomHandle &at) {
  return at.getTotalNumHs(false) > 0;
}
inline int queryAtomImplicitValence(const ConstAtomHandle &at) {
  return at.getValence(Atom::ValenceType::IMPLICIT);
}
inline int queryAtomExplicitValence(const ConstAtomHandle &at) {
  return at.getValence(Atom::ValenceType::EXPLICIT) - at.getNumExplicitHs();
}
inline int queryAtomTotalValence(const ConstAtomHandle &at) {
  return at.getTotalValence();
}
inline int queryAtomUnsaturated(const ConstAtomHandle &at) {
  return at.getTotalDegree() < at.getTotalValence();
}
inline int queryAtomNum(const ConstAtomHandle &at) { return at.getAtomicNum(); }
inline int queryAtomType(const ConstAtomHandle &at) {
  return makeAtomType(at.getAtomicNum(), at.getIsAromatic());
}
inline int queryAtomMass(const ConstAtomHandle &at) {
  return static_cast<int>(
      std::round(massIntegerConversionFactor * at.getMass()));
}
inline int queryAtomIsotope(const ConstAtomHandle &at) {
  return static_cast<int>(at.getIsotope());
}
inline int queryAtomFormalCharge(const ConstAtomHandle &at) {
  return at.getFormalCharge();
}
inline int queryAtomNegativeFormalCharge(const ConstAtomHandle &at) {
  return -at.getFormalCharge();
}
inline int queryAtomHybridization(const ConstAtomHandle &at) {
  return at.getHybridization();
}
inline int queryAtomNumRadicalElectrons(const ConstAtomHandle &at) {
  return at.getNumRadicalElectrons();
}
inline int queryAtomHasChiralTag(const ConstAtomHandle &at) {
  return at.getChiralTag() != Atom::CHI_UNSPECIFIED;
}
inline int queryAtomMissingChiralTag(const ConstAtomHandle &at) {
  return at.getChiralTag() == Atom::CHI_UNSPECIFIED &&
         at.hasProp(common_properties::_ChiralityPossible);
}

// -------------------------------------------------
// The atom's neighbors.

//! The number of the atom's neighbors that \c accept returns true for.
template <class Predicate>
int countNeighbors(const ConstAtomHandle &at, Predicate accept) {
  int res = 0;
  for (const auto nbr : at.neighbors()) {
    if (accept(nbr)) {
      ++res;
    }
  }
  return res;
}
//! Whether \c accept returns true for one of the atom's neighbors.
template <class Predicate>
int hasNeighbor(const ConstAtomHandle &at, Predicate accept) {
  for (const auto nbr : at.neighbors()) {
    if (accept(nbr)) {
      return 1;
    }
  }
  return 0;
}
inline bool isHeteroatom(const ConstAtomHandle &at) {
  return at.getAtomicNum() != 6 && at.getAtomicNum() != 1;
}
inline bool isAliphaticHeteroatom(const ConstAtomHandle &at) {
  return !at.getIsAromatic() && isHeteroatom(at);
}

//! D and T are treated as "non-hydrogen" here
inline int queryAtomNonHydrogenDegree(const ConstAtomHandle &at) {
  return countNeighbors(at, [](const auto &nbr) {
    return nbr.getAtomicNum() != 1 || nbr.getIsotope() > 1;
  });
}
//! D and T are not treated as heavy atoms here
inline int queryAtomHeavyAtomDegree(const ConstAtomHandle &at) {
  return countNeighbors(at,
                        [](const auto &nbr) { return nbr.getAtomicNum() > 1; });
}
inline int queryAtomHasHeteroatomNbrs(const ConstAtomHandle &at) {
  return hasNeighbor(at, [](const auto &nbr) { return isHeteroatom(nbr); });
}
inline int queryAtomNumHeteroatomNbrs(const ConstAtomHandle &at) {
  return countNeighbors(at, [](const auto &nbr) { return isHeteroatom(nbr); });
}
inline int queryAtomHasAliphaticHeteroatomNbrs(const ConstAtomHandle &at) {
  return hasNeighbor(
      at, [](const auto &nbr) { return isAliphaticHeteroatom(nbr); });
}
inline int queryAtomNumAliphaticHeteroatomNbrs(const ConstAtomHandle &at) {
  return countNeighbors(
      at, [](const auto &nbr) { return isAliphaticHeteroatom(nbr); });
}

// -------------------------------------------------
// The bond itself.

inline int queryBondOrder(const ConstBondHandle &bond) {
  return static_cast<int>(bond.getBondType());
}
inline int queryBondIsSingleOrAromatic(const ConstBondHandle &bond) {
  const auto type = bond.getBondType();
  return type == Bond::SINGLE || type == Bond::AROMATIC;
}
inline int queryBondIsDoubleOrAromatic(const ConstBondHandle &bond) {
  const auto type = bond.getBondType();
  return type == Bond::DOUBLE || type == Bond::AROMATIC;
}
inline int queryBondIsSingleOrDouble(const ConstBondHandle &bond) {
  const auto type = bond.getBondType();
  return type == Bond::SINGLE || type == Bond::DOUBLE;
}
inline int queryBondIsSingleOrDoubleOrAromatic(const ConstBondHandle &bond) {
  const auto type = bond.getBondType();
  return type == Bond::SINGLE || type == Bond::DOUBLE || type == Bond::AROMATIC;
}
inline int queryBondDir(const ConstBondHandle &bond) {
  return static_cast<int>(bond.getBondDir());
}
inline int queryBondHasStereo(const ConstBondHandle &bond) {
  return bond.getStereo() > Bond::STEREONONE;
}

// -------------------------------------------------
// The rings, which the molecule must already have found.

//! The rings of the atom's or bond's molecule.
template <class H>
const RingInfo &ringsOf(const H &atomOrBond) {
  return atomOrBond.mol().getRingInfo();
}

inline int queryIsAtomInNRings(const ConstAtomHandle &at) {
  return ringsOf(at).numAtomRings(at.getIdx());
}
inline int queryIsAtomInRing(const ConstAtomHandle &at) {
  return ringsOf(at).numAtomRings(at.getIdx()) != 0;
}
inline int queryAtomHasRingBond(const ConstAtomHandle &at) {
  const auto &rings = ringsOf(at);
  for (const auto bond : at.bonds()) {
    if (rings.numBondRings(bond.getIdx())) {
      return 1;
    }
  }
  return 0;
}
inline int queryAtomRingBondCount(const ConstAtomHandle &at) {
  const auto &rings = ringsOf(at);
  int res = 0;
  for (const auto bond : at.bonds()) {
    if (rings.numBondRings(bond.getIdx())) {
      ++res;
    }
  }
  return res;
}
inline int queryAtomMinRingSize(const ConstAtomHandle &at) {
  return ringsOf(at).minAtomRingSize(at.getIdx());
}
//! \c tgt if the atom is in a ring of that size, or 0.
inline int queryAtomIsInRingOfSize(const ConstAtomHandle &at, int tgt) {
  return ringsOf(at).isAtomInRingOfSize(at.getIdx(), tgt) ? tgt : 0;
}
//! The body of QueryOps.h's overload for a range of sizes, which describes the
//! result.
inline int queryAtomIsInRingOfSize(const ConstAtomHandle &at, int lower,
                                   int upper, bool lowerOpen, bool upperOpen) {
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

inline int queryIsBondInNRings(const ConstBondHandle &bond) {
  return ringsOf(bond).numBondRings(bond.getIdx());
}
inline int queryIsBondInRing(const ConstBondHandle &bond) {
  return ringsOf(bond).numBondRings(bond.getIdx()) != 0;
}
inline int queryBondMinRingSize(const ConstBondHandle &bond) {
  return ringsOf(bond).minBondRingSize(bond.getIdx());
}
//! \c tgt if the bond is in a ring of that size, or 0.
inline int queryBondIsInRingOfSize(const ConstBondHandle &bond, int tgt) {
  return ringsOf(bond).isBondInRingOfSize(bond.getIdx(), tgt) ? tgt : 0;
}
}  // namespace RDKit::v2::QueryFunctions

#endif
