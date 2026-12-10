//
//  Copyright (C) 2001-2021 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Canon.h
//! The body of Canon::canonicalizeFragment, the traversal that orders a
//! fragment's atoms and bonds for writing, and of
//! Canon::chiralAtomNeedsTagInversion and Canon::canonicalizeEnhancedStereo,
//! as templates over the molecule type.
//! Canon.cpp builds them for v1's molecules; it includes its MolAccessor
//! specialization first. The namespace is not Shared::Canon, which would hide
//! RDKit::Canon from the other Shared namespaces.
//!
//! The traversal fills a stack whose elements it builds and reads through
//! MolStackOps: Canon::MolStackElem for v1's molecules. It writes bond
//! directions, bond stereo, chiral tags, and the properties
//! _TraversalStartPoint, _TraversalRingClosureBond, _brokenChirality, and
//! _chiralPermutation to the molecule it traverses.
#ifndef RD_SHARED_CANON_H
#define RD_SHARED_CANON_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Canon.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/FindStereo.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/hash/hash.hpp>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <queue>
#include <ranges>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <vector>

// Define as 1 before including this header to check the bond direction
// counts after canonicalizing double bonds, which helps develop and debug
// double bond stereo.
#ifndef RD_CANON_EXTRA_CHECKS
#define RD_CANON_EXTRA_CHECKS 0
#endif

namespace RDKit::Shared::CanonTraversal {

//! Builds and reads the elements of the traversal's stack, of type Elem.
template <class Elem>
struct MolStackOps;

template <>
struct MolStackOps<Canon::MolStackElem> {
  static Canon::MolStackElem atom(Atom *atom) {
    return Canon::MolStackElem(atom);
  }
  //! A bond, entered from the atom with index \c atomIdx.
  static Canon::MolStackElem bond(Bond *bond, int atomIdx) {
    return Canon::MolStackElem(bond, atomIdx);
  }
  static Canon::MolStackElem ringClosure(int ringIdx) {
    return Canon::MolStackElem(ringIdx);
  }
  //! A branch opening, for "(", or closing, for ")".
  static Canon::MolStackElem branch(const char *chr, int branchIdx) {
    return Canon::MolStackElem(chr, branchIdx);
  }
  static Atom *atomOf(const Canon::MolStackElem &elem) { return elem.obj.atom; }
  static Bond *bondOf(const Canon::MolStackElem &elem) { return elem.obj.bond; }
};

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol, class BondRef>
bool canSetDoubleBondStereo(const Mol &mol, BondRef bond) {
  const auto bondType = MolAccessor<Mol>::bondType(mol, bond);
  return bondType == Bond::SINGLE || bondType == Bond::AROMATIC ||
         isDative(bondType);
}

template <class Mol, class BondRef>
bool canHaveDirection(const Mol &mol, BondRef bond) {
  const auto bondType = MolAccessor<Mol>::bondType(mol, bond);
  return bondType == Bond::SINGLE || bondType == Bond::AROMATIC;
}

template <class Mol, class BondRef>
bool isCanonicalizableStereoDoubleBond(const Mol &mol, BondRef bond) {
  using A = MolAccessor<Mol>;
  const auto stereo = A::bondStereo(mol, bond);
  return A::bondType(mol, bond) == Bond::DOUBLE && stereo >= Bond::STEREOZ &&
         stereo <= Bond::STEREOTRANS && A::stereoAtoms(mol, bond).size() == 2;
}

constexpr Bond::BondDir flipStereoBondDir(Bond::BondDir bondDir) {
  switch (bondDir) {
    case Bond::ENDUPRIGHT:
      return Bond::ENDDOWNRIGHT;
    case Bond::ENDDOWNRIGHT:
      return Bond::ENDUPRIGHT;
    default:
      return bondDir;
  }
}

#if RD_CANON_EXTRA_CHECKS
template <class Mol>
void checkDirCounts(const Mol &mol, const std::vector<int8_t> &bondDirCounts,
                    const std::vector<int8_t> &atomDirCounts) {
  using A = MolAccessor<Mol>;
  // atoms at the end of double bonds can only have 2 bonds with directions
  for (auto atomCount : atomDirCounts) {
    if (atomCount < 0 || atomCount > 2) {
      throw ValueErrorException(
          "inconsistent stereochemistry: atom with more than 2 direction bonds");
    }
  }

  std::vector<int8_t> numDblBondsPerAtom(A::numAtoms(mol), 0);
  for (const auto bond : A::bonds(mol)) {
    if (A::bondType(mol, bond) == Bond::DOUBLE &&
        A::bondStereo(mol, bond) > Bond::STEREOANY) {
      for (auto atomIdx :
           {A::beginAtomIndex(mol, bond), A::endAtomIndex(mol, bond)}) {
        if (atomDirCounts[atomIdx]) {
          ++numDblBondsPerAtom[atomIdx];
        }
      }
    }
  }

  for (const auto bond : A::bonds(mol)) {
    // typical value is 2; can be higher in rare cases with directly
    // adjacent stereo bonds.
    auto maxBondCount = numDblBondsPerAtom[A::beginAtomIndex(mol, bond)] +
                        numDblBondsPerAtom[A::endAtomIndex(mol, bond)];
    auto bondCount = bondDirCounts[A::bondIndex(mol, bond)];
    if (bondCount < 0 || bondCount > maxBondCount) {
      throw ValueErrorException(
          "inconsistent stereochemistry: bond with more than 2 direction bonds");
    }
  }
}
#endif

inline void logInconsistentBondDirsWarning(unsigned int idx) {
  auto msg =
      std::string(
          "Conflicting single bond directions around double bond at index ") +
      std::to_string(idx) + ".\n  Stereochemistry may be incorrect.";
  BOOST_LOG(rdWarningLog) << msg << std::endl;

#if RD_CANON_EXTRA_CHECKS
  CHECK_INVARIANT(false, msg);
#endif
}

template <class Mol, class BondRef>
void setDirectionFromNeighboringBond(Mol &mol, BondRef sourceBond,
                                     bool isSourceBondFlipped,
                                     BondRef targetBond,
                                     bool isTargetBondFlipped) {
  using A = MolAccessor<Mol>;
  auto dir = A::bondDir(mol, sourceBond);

  // By default, both bonds on the same side of the double bond
  // should have opposite directions, but this can change if
  // one (and only one) of the bonds is flipped (if both were
  // flipped, the flips in the direction would cancel out).
  if (isSourceBondFlipped == isTargetBondFlipped) {
    dir = flipStereoBondDir(dir);
  }

  A::setBondDir(mol, targetBond, dir);
}

template <class Mol, class AtomRef, class BondRef>
Bond::BondDir getReferenceDirection(const Mol &mol, BondRef dblBond,
                                    AtomRef refAtom, AtomRef targetAtom,
                                    BondRef refControllingBond,
                                    bool refIsFlipped, BondRef targetBond,
                                    bool targetIsFlipped) {
  using A = MolAccessor<Mol>;
  Bond::BondDir dir = Bond::NONE;
  const auto stereo = A::bondStereo(mol, dblBond);
  if (stereo == Bond::STEREOE || stereo == Bond::STEREOTRANS) {
    dir = A::bondDir(mol, refControllingBond);
  } else if (stereo == Bond::STEREOZ || stereo == Bond::STEREOCIS) {
    dir = flipStereoBondDir(A::bondDir(mol, refControllingBond));
  }
  CHECK_INVARIANT(dir != Bond::NONE, "stereo not set");

  // If we're not looking at the bonds used to determine the
  // stereochemistry, we need to flip the setting on the other bond:
  const INT_VECT &stereoAtoms = A::stereoAtoms(mol, dblBond);

  if (A::degree(mol, refAtom) == 3 &&
      std::ranges::find(stereoAtoms, static_cast<int>(A::otherAtomIndex(
                                         mol, refControllingBond,
                                         A::atomIndex(mol, refAtom)))) ==
          stereoAtoms.end()) {
    dir = flipStereoBondDir(dir);
  }
  if (A::degree(mol, targetAtom) == 3 &&
      std::ranges::find(stereoAtoms,
                        static_cast<int>(A::otherAtomIndex(
                            mol, targetBond, A::atomIndex(mol, targetAtom)))) ==
          stereoAtoms.end()) {
    dir = flipStereoBondDir(dir);
  }

  // XOR: flips will cancel out if we do both
  if (refIsFlipped != targetIsFlipped) {
    dir = flipStereoBondDir(dir);
  }

  return dir;
}

template <class Mol, class AtomRef, class BondRef>
bool fixConflictAcrossDoubleBond(const Mol &mol, BondRef dblBond, AtomRef atom,
                                 BondRef firstBond, bool firstIsFlipped,
                                 BondRef secondBond, bool secondIsFlipped,
                                 AtomRef refAtom, BondRef refBond,
                                 bool refIsFlipped,
                                 std::vector<int8_t> &bondDirCounts,
                                 std::vector<int8_t> &atomDirCounts) {
  using A = MolAccessor<Mol>;
  for (const auto &[bond, isFlipped] :
       {std::make_pair(firstBond, firstIsFlipped),
        std::make_pair(secondBond, secondIsFlipped)}) {
    // TODO(skearnes/rdkit#89): the direction dropped for either candidate
    // is firstBond's, which leaves firstBond without one when it is the
    // candidate that agrees with the reference.
    const auto otherBond = firstBond;
    auto otherIdx = A::otherAtomIndex(mol, otherBond, A::atomIndex(mol, atom));
    auto canOtherDirBeRemoved = atomDirCounts[otherIdx] == 2;

    if (!canOtherDirBeRemoved) {
      continue;
    }

    auto expectedAtom2Dir = getReferenceDirection(
        mol, dblBond, refAtom, atom, refBond, refIsFlipped, bond, isFlipped);
    if (expectedAtom2Dir == A::bondDir(mol, bond)) {
      bondDirCounts[A::bondIndex(mol, otherBond)] = 0;
      --atomDirCounts[A::atomIndex(mol, atom)];
      --atomDirCounts[otherIdx];
      return true;
    }
  }
  return false;
}

template <class Mol, class AtomRef, class BondRef>
bool handleDirConflictsAcrossDoubleBond(
    const Mol &mol, BondRef dblBond, AtomRef atom1, bool atom1DirsAreConsistent,
    BondRef firstFromAtom1, bool isFirstFromAtom1Flipped,
    BondRef secondFromAtom1, bool isSecondFromAtom1Flipped, AtomRef atom2,
    bool atom2DirsAreConsistent, BondRef firstFromAtom2,
    bool isFirstFromAtom2Flipped, BondRef secondFromAtom2,
    bool isSecondFromAtom2Flipped, std::vector<int8_t> &bondDirCounts,
    std::vector<int8_t> &atomDirCounts) {
  using A = MolAccessor<Mol>;
  PRECONDITION(atom1DirsAreConsistent || A::hasBond(secondFromAtom1),
               "bad second bond");
  PRECONDITION(atom2DirsAreConsistent || A::hasBond(secondFromAtom2),
               "bad second bond");

  if (atom1DirsAreConsistent && atom2DirsAreConsistent) {
    // The directions on each side are consistent, so if they are also
    // consistent across the double bond, then all is good. But if they
    // are incompatible with the double bond's stereo label there's
    // nothing we can do to fix the situation.
    auto expectedFirstFromAtom2Dir = getReferenceDirection(
        mol, dblBond, atom1, atom2, firstFromAtom1, isFirstFromAtom1Flipped,
        firstFromAtom2, isFirstFromAtom2Flipped);
    return expectedFirstFromAtom2Dir == A::bondDir(mol, firstFromAtom2);

  } else if (!atom2DirsAreConsistent && atom1DirsAreConsistent) {
    // atom2 has conflicting directions, which means we must have a
    // secondFromAtom2. We don't know anything about secondFromAtom1:
    // it might be present or not, but we don't care about it, since
    // we know it is not problematic.
    return fixConflictAcrossDoubleBond(
        mol, dblBond, atom2, firstFromAtom2, isFirstFromAtom2Flipped,
        secondFromAtom2, isSecondFromAtom2Flipped, atom1, firstFromAtom1,
        isFirstFromAtom1Flipped, bondDirCounts, atomDirCounts);

  } else if (!atom1DirsAreConsistent && atom2DirsAreConsistent) {
    // atom1 has conflicting directions, which means we must have a
    // secondFromAtom1. We don't know anything about secondFromAtom2:
    // it might be present or not, but we don't care about it, since
    // we know it is not problematic.
    return fixConflictAcrossDoubleBond(
        mol, dblBond, atom1, firstFromAtom1, isFirstFromAtom1Flipped,
        secondFromAtom1, isSecondFromAtom1Flipped, atom2, firstFromAtom2,
        isFirstFromAtom2Flipped, bondDirCounts, atomDirCounts);

  } else {
    // This is the tricky one. We have conflicts on both sides,
    // which means we must have both secondFromAtom1 and secondFromAtom2.
    // We need to check which directions can be removed, and which need
    // to be removed to end up with a valid across-double-bond configuration.

    auto atom1Bonds = {
        std::make_pair(firstFromAtom1, isFirstFromAtom1Flipped),
        std::make_pair(secondFromAtom1, isSecondFromAtom1Flipped)};
    auto atom2Bonds = {
        std::make_pair(firstFromAtom2, isFirstFromAtom2Flipped),
        std::make_pair(secondFromAtom2, isSecondFromAtom2Flipped)};
    for (const auto &[atom1Bond, atom1BondisFlipped] : atom1Bonds) {
      for (const auto &[atom2Bond, atom2BondisFlipped] : atom2Bonds) {
        auto expectedAtom2Dir = getReferenceDirection(
            mol, dblBond, atom1, atom2, atom1Bond, atom1BondisFlipped,
            atom2Bond, atom2BondisFlipped);
        if (expectedAtom2Dir == A::bondDir(mol, atom2Bond)) {
          // We have found a combination of directions that are consistent with
          // the double bond's stereo label. Now we need to check if we can
          // remove the other two directions to fix the conflict.

          auto atom1OtherBond =
              (atom1Bond == firstFromAtom1 ? secondFromAtom1 : firstFromAtom1);
          auto atom1OtherIdx =
              A::otherAtomIndex(mol, atom1OtherBond, A::atomIndex(mol, atom1));
          auto canAtom1OtherDirBeRemoved = atomDirCounts[atom1OtherIdx] == 2;
          if (!canAtom1OtherDirBeRemoved) {
            continue;
          }

          auto atom2OtherBond =
              (atom2Bond == firstFromAtom2 ? secondFromAtom2 : firstFromAtom2);
          auto atom2OtherIdx =
              A::otherAtomIndex(mol, atom2OtherBond, A::atomIndex(mol, atom2));
          if (atom1OtherIdx == atom2OtherIdx) {
            // unlikely, but not impossible, so just in case...
            continue;
          }

          auto canAtom2OtherDirBeRemoved = atomDirCounts[atom2OtherIdx] == 2;
          if (!canAtom2OtherDirBeRemoved) {
            continue;
          }

          bondDirCounts[A::bondIndex(mol, atom1OtherBond)] = 0;
          --atomDirCounts[A::atomIndex(mol, atom1)];
          --atomDirCounts[atom1OtherIdx];

          bondDirCounts[A::bondIndex(mol, atom2OtherBond)] = 0;
          --atomDirCounts[A::atomIndex(mol, atom2)];
          --atomDirCounts[atom2OtherIdx];

          return true;
        }
      }
    }
  }

  return false;
}

template <class Mol, class BondRef>
bool sameSideDirsAreCompatible(const Mol &mol, BondRef firstBond,
                               BondRef secondBond, bool isFirstBondFlipped,
                               bool isSecondBondFlipped) {
  using A = MolAccessor<Mol>;
  auto dirsShouldMatch = isFirstBondFlipped != isSecondBondFlipped;
  auto dirsMatch = A::bondDir(mol, firstBond) == A::bondDir(mol, secondBond);

  return dirsMatch == dirsShouldMatch;
}

template <class Mol, class AtomRef>
bool isUnsaturated(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  for (const auto bond : A::atomBonds(mol, atom)) {
    // can't just check for single bonds, because dative bonds also have an
    // order of 1
    if (A::bondTypeAsDouble(mol, bond) > 1) {
      return true;
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool atomHasFourthValence(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  if (A::numExplicitHs(mol, atom) == 1 ||
      (!A::atomNeedsUpdatePropertyCache(mol, atom) &&
       A::implicitValence(mol, atom) == 1)) {
    return true;
  }
  // the SMARTS [C@@H] produces an atom with a H query, but we also
  // need to treat this like an explicit H for chirality purposes
  // This was Github #1489
  return A::hasSingleHQuery(mol, atom);
}

//! The body of Canon::chiralAtomNeedsTagInversion.
template <class Mol, class AtomRef>
bool chiralAtomNeedsTagInversion(const Mol &mol, AtomRef atom, bool isAtomFirst,
                                 size_t numClosures) {
  using A = MolAccessor<Mol>;
  bool hasFourthValence = atomHasFourthValence(mol, atom);
  return A::degree(mol, atom) == 3 &&
         ((isAtomFirst && hasFourthValence) ||
          (!hasFourthValence && numClosures == 1 && !isUnsaturated(mol, atom)));
}

template <class Mol, class BondRef>
void canonicalizeDoubleBond(Mol &mol, BondRef dblBond,
                            const UINT_VECT &bondVisitOrders,
                            const UINT_VECT &atomVisitOrders,
                            std::vector<int8_t> &bondDirCounts,
                            std::vector<int8_t> &atomDirCounts) {
  using A = MolAccessor<Mol>;
  PRECONDITION(A::bondType(mol, dblBond) == Bond::DOUBLE, "bad bond order");
  PRECONDITION(A::bondStereo(mol, dblBond) > Bond::STEREOANY,
               "bad bond stereo");
  PRECONDITION(A::stereoAtoms(mol, dblBond).size() >= 2,
               "bad bond stereo atoms");
  PRECONDITION(atomVisitOrders[A::beginAtomIndex(mol, dblBond)] > 0 ||
                   atomVisitOrders[A::endAtomIndex(mol, dblBond)] > 0,
               "neither end atom traversed");

  auto atom1 = A::beginAtom(mol, dblBond);
  auto atom2 = A::endAtom(mol, dblBond);
  // we only worry about double bonds that begin and end at atoms
  // of degree 2 or 3:
  if ((A::degree(mol, atom1) != 2 && A::degree(mol, atom1) != 3) ||
      (A::degree(mol, atom2) != 2 && A::degree(mol, atom2) != 3)) {
    return;
  }
  // ensure that atom1 is the lower numbered atom of the double bond (the one
  // traversed first)
  if (atomVisitOrders[A::beginAtomIndex(mol, dblBond)] >=
      atomVisitOrders[A::endAtomIndex(mol, dblBond)]) {
    std::swap(atom1, atom2);
  }

  auto firstFromAtom1 = A::noBond(mol);
  auto secondFromAtom1 = A::noBond(mol);
  auto firstFromAtom2 = A::noBond(mol);
  auto secondFromAtom2 = A::noBond(mol);

  // -------------------------------------------------------
  // find the lowest visit order bonds from each end and determine
  // if anything is already constraining our choice of directions:
  bool dir1Set = false, dir2Set = false;

  auto findNeighborBonds = [&mol, &dblBond, &bondDirCounts, &bondVisitOrders](
                               auto atom, auto &firstNeighborBond,
                               auto &secondNeighborBond, auto &dirSet) {
    auto firstVisitOrder = A::numBonds(mol) + 1;
    for (const auto bond : A::atomBonds(mol, atom)) {
      if (bond == dblBond || !canSetDoubleBondStereo(mol, bond)) {
        continue;
      }

      auto bondIdx = A::bondIndex(mol, bond);
      if (bondDirCounts[bondIdx] > 0) {
        dirSet = true;
      }
      if (!A::hasBond(firstNeighborBond) ||
          bondVisitOrders[bondIdx] < firstVisitOrder) {
        if (A::hasBond(firstNeighborBond)) {
          secondNeighborBond = firstNeighborBond;
        }
        firstNeighborBond = bond;
        firstVisitOrder = bondVisitOrders[bondIdx];
      } else {
        secondNeighborBond = bond;
      }
    }
  };

  findNeighborBonds(atom1, firstFromAtom1, secondFromAtom1, dir1Set);
  findNeighborBonds(atom2, firstFromAtom2, secondFromAtom2, dir2Set);

  // Make sure we found everything we need to find.
  //   This really shouldn't be a problem, but molecules can end up in odd
  //   states; for example, allenes can end up here. Instead of checking for
  //   them explicitly, exit early in any such possible state.
  if (!A::hasBond(firstFromAtom1) || !A::hasBond(firstFromAtom2)) {
    return;
  }

  // We interpret double bonds like this (this is a TRANS bond,
  // a CIS one would be similar, but both anchors would be either
  // above or below the double bond):
  //
  //   anchor1
  //          |
  //           atom1 === atom2
  //                          |
  //                           anchor2
  //
  // When parsing a SMILES, we expect anchor1 to come before atom1,
  // and atom2 before anchor2. But that is not always the case.
  // Inverting the order has effects on the bond directions, so
  // we define the variables below to help us find the right direction
  // for the bond directions. These are interpreted as follows:
  //
  // - firstFromAtom1 and secondFromAtom1 are considered "flipped" if
  // the anchor would come after the double bond start atom1, e.g.
  // in the SMILES C(\N)(/O)=C(/N)\O they are both flipped. Note
  // that, with this definition secondFromAtom1 is usually "flipped".
  //
  const auto atom1Idx = A::atomIndex(mol, atom1);
  const auto atom2Idx = A::atomIndex(mol, atom2);
  auto isRingClosure = [&mol](auto bond) {
    return A::hasBondProp(mol, bond,
                          common_properties::_TraversalRingClosureBond);
  };

  bool isFirstFromAtom1Flipped = [&]() {
    auto anchorIdx = A::otherAtomIndex(mol, firstFromAtom1, atom1Idx);
    return (atomVisitOrders[atom1Idx] < atomVisitOrders[anchorIdx]) !=
           isRingClosure(firstFromAtom1);
  }();

  bool isSecondFromAtom1Flipped = [&]() {
    if (!A::hasBond(secondFromAtom1)) {
      return false;
    }
    auto anchorIdx = A::otherAtomIndex(mol, secondFromAtom1, atom1Idx);
    return (atomVisitOrders[atom1Idx] < atomVisitOrders[anchorIdx]) !=
           isRingClosure(secondFromAtom1);
  }();

  // - firstFromAtom2 and secondFromAtom2 are considered "flipped" if
  // the anchor atom comes before the double bond end atom2 (I think
  // this always requires rings to be involved). An example of firstFromAtom2
  //  being flipped would be the C atom in "C\N=2" in C=c1s/c2n(c1=O)CCCCC\N=2

  bool isFirstFromAtom2Flipped = [&]() {
    auto anchorIdx = A::otherAtomIndex(mol, firstFromAtom2, atom2Idx);
    return (atomVisitOrders[anchorIdx] < atomVisitOrders[atom2Idx]) !=
           isRingClosure(firstFromAtom2);
  }();

  bool isSecondFromAtom2Flipped = [&]() {
    if (!A::hasBond(secondFromAtom2)) {
      return false;
    }
    auto anchorIdx = A::otherAtomIndex(mol, secondFromAtom2, atom2Idx);
    return (atomVisitOrders[anchorIdx] < atomVisitOrders[atom2Idx]) !=
           isRingClosure(secondFromAtom2);
  }();

  // Both directions are already set. Update accounting
  // and check if both directions on each side are set.
  // We hit this in cases with cycles like CO/C1=C/C=C\C=C/C=N\1.
  if (dir1Set && dir2Set) {
    // Check that directions on atom1 side are present and consistent
    auto atom1DirsAreConsistent = true;
    if (A::hasBond(secondFromAtom1)) {
      if (!bondDirCounts[A::bondIndex(mol, firstFromAtom1)]) {
        setDirectionFromNeighboringBond(
            mol, secondFromAtom1, isSecondFromAtom1Flipped, firstFromAtom1,
            isFirstFromAtom1Flipped);
      } else if (!bondDirCounts[A::bondIndex(mol, secondFromAtom1)]) {
        setDirectionFromNeighboringBond(
            mol, firstFromAtom1, isFirstFromAtom1Flipped, secondFromAtom1,
            isSecondFromAtom1Flipped);
      } else {
        atom1DirsAreConsistent = sameSideDirsAreCompatible(
            mol, firstFromAtom1, secondFromAtom1, isFirstFromAtom1Flipped,
            isSecondFromAtom1Flipped);
      }

      bondDirCounts[A::bondIndex(mol, secondFromAtom1)] += 1;
      atomDirCounts[atom1Idx] += 1;
    }
    bondDirCounts[A::bondIndex(mol, firstFromAtom1)] += 1;
    atomDirCounts[atom1Idx] += 1;

    // Check that directions on atom2 side are present and consistent
    auto atom2DirsAreConsistent = true;
    if (A::hasBond(secondFromAtom2)) {
      if (!bondDirCounts[A::bondIndex(mol, firstFromAtom2)]) {
        setDirectionFromNeighboringBond(
            mol, secondFromAtom2, isSecondFromAtom2Flipped, firstFromAtom2,
            isFirstFromAtom2Flipped);
      } else if (!bondDirCounts[A::bondIndex(mol, secondFromAtom2)]) {
        setDirectionFromNeighboringBond(
            mol, firstFromAtom2, isFirstFromAtom2Flipped, secondFromAtom2,
            isSecondFromAtom2Flipped);
      } else {
        atom2DirsAreConsistent = sameSideDirsAreCompatible(
            mol, firstFromAtom2, secondFromAtom2, isFirstFromAtom2Flipped,
            isSecondFromAtom2Flipped);
      }

      bondDirCounts[A::bondIndex(mol, secondFromAtom2)] += 1;
      atomDirCounts[atom2Idx] += 1;
    }
    bondDirCounts[A::bondIndex(mol, firstFromAtom2)] += 1;
    atomDirCounts[atom2Idx] += 1;

    // Finally, check that directions across the double bond are consistent
    // with what we see on each end of the double bond
    if (!handleDirConflictsAcrossDoubleBond(
            mol, dblBond, atom1, atom1DirsAreConsistent, firstFromAtom1,
            isFirstFromAtom1Flipped, secondFromAtom1, isSecondFromAtom1Flipped,
            atom2, atom2DirsAreConsistent, firstFromAtom2,
            isFirstFromAtom2Flipped, secondFromAtom2, isSecondFromAtom2Flipped,
            bondDirCounts, atomDirCounts)) {
      logInconsistentBondDirsWarning(A::bondIndex(mol, dblBond));
    }

    return;
  }

  bool setFromBond1 = true;
  auto atom1ControllingBond = firstFromAtom1;
  auto atom2ControllingBond = firstFromAtom2;
  if (!dir1Set && !dir2Set) {
    // ----------------------------------
    // nothing has touched our bonds so far, so set the
    // directions to "arbitrary" values:

    // the bond we came in on becomes ENDUPRIGHT:
    auto atom1Dir = Bond::ENDUPRIGHT;
    A::setBondDir(mol, firstFromAtom1, atom1Dir);

    bondDirCounts[A::bondIndex(mol, firstFromAtom1)] += 1;
    atomDirCounts[atom1Idx] += 1;

  } else if (!dir2Set) {
    // at least one of the bonds on atom1 has its directionality set already:
    if (bondDirCounts[A::bondIndex(mol, firstFromAtom1)] > 0) {
      // The first bond's direction has been set at some earlier point:
      bondDirCounts[A::bondIndex(mol, firstFromAtom1)] += 1;
      atomDirCounts[atom1Idx] += 1;

      if (A::hasBond(secondFromAtom1) &&
          bondDirCounts[A::bondIndex(mol, secondFromAtom1)]) {
        // both bonds have their directionalities set, check if
        // they are compatible.
        if (!sameSideDirsAreCompatible(mol, firstFromAtom1, secondFromAtom1,
                                       isFirstFromAtom1Flipped,
                                       isSecondFromAtom1Flipped)) {
          // If the directions are incompatible, there's nothing we can do here,
          // as we don't have a reference on the other side of the bond to help
          // us figure out which one is wrong. Just log a warning and move on.
          logInconsistentBondDirsWarning(A::bondIndex(mol, dblBond));
        }

        bondDirCounts[A::bondIndex(mol, secondFromAtom1)] += 1;
        atomDirCounts[atom1Idx] += 1;
      }
    } else {
      // the second bond must be present and setting the direction:
      CHECK_INVARIANT(A::hasBond(secondFromAtom1), "inconsistent state");
      CHECK_INVARIANT(bondDirCounts[A::bondIndex(mol, secondFromAtom1)] > 0,
                      "inconsistent state");

      setDirectionFromNeighboringBond(mol, secondFromAtom1,
                                      isSecondFromAtom1Flipped, firstFromAtom1,
                                      isFirstFromAtom1Flipped);

      // acknowledge that secondFromAtom1 is relevant for this bond,
      // and prevent removeRedundantBondDirSpecs from removing this
      // direction.
      bondDirCounts[A::bondIndex(mol, secondFromAtom1)] += 1;

      bondDirCounts[A::bondIndex(mol, firstFromAtom1)] += 1;
      atomDirCounts[atom1Idx] += 2;
      atom1ControllingBond = secondFromAtom1;
    }
  } else {
    // dir2 has been set, and dir1 hasn't: we're dealing with a stereochem
    // specification on a ring double bond:
    setFromBond1 = false;
    // at least one of the bonds on atom2 has its directionality set already:
    if (bondDirCounts[A::bondIndex(mol, firstFromAtom2)] > 0) {
      // The second bond's direction has been set at some earlier point:
      bondDirCounts[A::bondIndex(mol, firstFromAtom2)] += 1;
      atomDirCounts[atom2Idx] += 1;

      if (A::hasBond(secondFromAtom2) &&
          bondDirCounts[A::bondIndex(mol, secondFromAtom2)]) {
        // both bonds have their directionalities set, check if
        // they are compatible.
        if (!sameSideDirsAreCompatible(mol, firstFromAtom2, secondFromAtom2,
                                       isFirstFromAtom2Flipped,
                                       isSecondFromAtom2Flipped)) {
          // If the directions are incompatible, there's nothing we can do here,
          // as we don't have a reference on the other side of the bond to help
          // us figure out which one is wrong. Just log a warning and move on.
          logInconsistentBondDirsWarning(A::bondIndex(mol, dblBond));
        }

        bondDirCounts[A::bondIndex(mol, secondFromAtom2)] += 1;
        atomDirCounts[atom2Idx] += 1;
      }

    } else {
      // the second bond must be present and setting the direction:
      CHECK_INVARIANT(A::hasBond(secondFromAtom2), "inconsistent state");
      CHECK_INVARIANT(bondDirCounts[A::bondIndex(mol, secondFromAtom2)] > 0,
                      "inconsistent state");

      setDirectionFromNeighboringBond(mol, secondFromAtom2,
                                      isSecondFromAtom2Flipped, firstFromAtom2,
                                      isFirstFromAtom2Flipped);

      // acknowledge that secondFromAtom2 is relevant for this bond,
      // and prevent removeRedundantBondDirSpecs from removing this
      // direction.
      bondDirCounts[A::bondIndex(mol, secondFromAtom2)] += 1;

      bondDirCounts[A::bondIndex(mol, firstFromAtom2)] += 1;
      atomDirCounts[atom2Idx] += 2;
      atom2ControllingBond = secondFromAtom2;
    }
  }  // end of the ring stereochemistry if

  // now set the directionality on the other side:
  if (setFromBond1) {
    auto isControllingAtomFlipped =
        (atom1ControllingBond == firstFromAtom1 ? isFirstFromAtom1Flipped
                                                : isSecondFromAtom1Flipped);

    auto atom2Dir = getReferenceDirection(
        mol, dblBond, atom1, atom2, atom1ControllingBond,
        isControllingAtomFlipped, firstFromAtom2, isFirstFromAtom2Flipped);

    A::setBondDir(mol, firstFromAtom2, atom2Dir);

    bondDirCounts[A::bondIndex(mol, firstFromAtom2)] += 1;
    atomDirCounts[atom2Idx] += 1;
  } else {
    auto isControllingAtomFlipped =
        (atom2ControllingBond == firstFromAtom2 ? isFirstFromAtom2Flipped
                                                : isSecondFromAtom2Flipped);
    auto atom1Dir = getReferenceDirection(
        mol, dblBond, atom2, atom1, atom2ControllingBond,
        isControllingAtomFlipped, firstFromAtom1, isFirstFromAtom1Flipped);

    A::setBondDir(mol, firstFromAtom1, atom1Dir);

    bondDirCounts[A::bondIndex(mol, firstFromAtom1)] += 1;
    atomDirCounts[atom1Idx] += 1;
  }

  // -----------------------------------
  //
  // Check if there are other bonds from atoms 1 and 2 that need
  // to have their directionalities set:
  ///
  if (A::degree(mol, atom1) == 3 && A::hasBond(secondFromAtom1)) {
    if (!bondDirCounts[A::bondIndex(mol, secondFromAtom1)]) {
      setDirectionFromNeighboringBond(mol, firstFromAtom1,
                                      isFirstFromAtom1Flipped, secondFromAtom1,
                                      isSecondFromAtom1Flipped);
      bondDirCounts[A::bondIndex(mol, secondFromAtom1)] += 1;
      atomDirCounts[atom1Idx] += 1;
    }
  }

  if (A::degree(mol, atom2) == 3 && A::hasBond(secondFromAtom2)) {
    if (!bondDirCounts[A::bondIndex(mol, secondFromAtom2)]) {
      setDirectionFromNeighboringBond(mol, firstFromAtom2,
                                      isFirstFromAtom2Flipped, secondFromAtom2,
                                      isSecondFromAtom2Flipped);
      bondDirCounts[A::bondIndex(mol, secondFromAtom2)] += 1;
      atomDirCounts[atom2Idx] += 1;
    }
  }
}

template <class Mol, class Stack>
void canonicalizeDoubleBonds(Mol &mol, const UINT_VECT &bondVisitOrders,
                             const UINT_VECT &atomVisitOrders,
                             std::vector<int8_t> &bondDirCounts,
                             std::vector<int8_t> &atomDirCounts,
                             const Stack &molStack) {
  using A = MolAccessor<Mol>;
  using Ops = MolStackOps<typename Stack::value_type>;
  using BondRef = decltype(A::bondWithIndex(mol, 0u));
  // start by removing the current directions on single bonds
  // around double bonds. At the same time, we build a prioritized
  // queue to decide the order in which we will canonicalize bonds.

  // We want to start with bonds with the most neighboring stereo
  // bonds, and in case of ties, start with the bond that has
  // the lowest position in the molStack

  auto getNeighboringStereoBond = [&mol](auto dblBndAtom,
                                         auto nbrBnd) -> BondRef {
    auto otherAtom = A::otherAtom(mol, nbrBnd, dblBndAtom);
    for (const auto bond : A::atomBonds(mol, otherAtom)) {
      if (bond != nbrBnd && isCanonicalizableStereoDoubleBond(mol, bond)) {
        return bond;
      }
    }
    return A::noBond(mol);
  };

  std::greater<const unsigned int &> molStackComparer;
  std::less<const unsigned int &> numStereoNbrsComparer;

  std::unordered_map<BondRef, std::vector<BondRef>> stereoBondNbrs;
  auto compareBondPriority = [&mol, &stereoBondNbrs, &bondVisitOrders,
                              &molStackComparer, &numStereoNbrsComparer](
                                 BondRef aBnd, BondRef bBnd) {
    const auto aNumStereoNbrs = stereoBondNbrs[aBnd].size();
    const auto bNumStereoNbrs = stereoBondNbrs[bBnd].size();

    if (aNumStereoNbrs == bNumStereoNbrs) {
      return molStackComparer(bondVisitOrders[A::bondIndex(mol, aBnd)],
                              bondVisitOrders[A::bondIndex(mol, bBnd)]);
    }
    return numStereoNbrsComparer(aNumStereoNbrs, bNumStereoNbrs);
  };

  std::priority_queue<BondRef, std::vector<BondRef>,
                      decltype(compareBondPriority)>
      q{compareBondPriority};

  for (auto &msI : molStack) {
    if (msI.type != Canon::MOL_STACK_BOND) {
      // not a bond, skip it
      continue;
    }

    const auto bond = Ops::bondOf(msI);
    Bond::BondDir dir = A::bondDir(mol, bond);
    if (dir == Bond::ENDDOWNRIGHT || dir == Bond::ENDUPRIGHT) {
      A::setBondDir(mol, bond, Bond::NONE);
    }

    if (!isCanonicalizableStereoDoubleBond(mol, bond) ||
        std::ranges::any_of(A::stereoAtoms(mol, bond),
                            [&atomVisitOrders](const auto &atomIdx) {
                              return !atomVisitOrders[atomIdx];
                            })) {
      // not a bond that can have stereo or that needs canonicalization
      // or one of the stereo atoms has not been traversed
      A::setBondStereo(mol, bond, Bond::STEREONONE);
      A::clearStereoAtoms(mol, bond);
      continue;
    }

    auto &currentNbrs = stereoBondNbrs[bond];
    for (const auto dblBondAtom :
         {A::beginAtom(mol, bond), A::endAtom(mol, bond)}) {
      for (const auto nbrBond : A::atomBonds(mol, dblBondAtom)) {
        if (!canHaveDirection(mol, nbrBond)) {
          continue;
        }
        auto nbrDblBnd = getNeighboringStereoBond(dblBondAtom, nbrBond);
        if (A::hasBond(nbrDblBnd)) {
          currentNbrs.push_back(nbrDblBnd);
        }
      }
    }
    std::ranges::sort(currentNbrs, [&mol, &molStackComparer, &bondVisitOrders](
                                       BondRef aBnd, BondRef bBnd) {
      // Reversing the bonds is intentional: molStackComparer
      // is a std::greater comparer (priority queue returns
      // the highest element), but here we want to sort in
      // increasing order, so we want a std::less comparer,
      // which can be achieved by reversing the std::greater
      // because we can have no ties here
      return molStackComparer(bondVisitOrders[A::bondIndex(mol, bBnd)],
                              bondVisitOrders[A::bondIndex(mol, aBnd)]);
    });

    q.emplace(bond);
  }

  // Now that we have bonds in the order we want to handle them,
  // do the canonicalization
  std::vector<bool> seen_bonds(A::numBonds(mol));
  while (!q.empty()) {
    const auto bond = q.top();
    q.pop();
    if (seen_bonds[A::bondIndex(mol, bond)]) {
      continue;
    }

    std::queue<BondRef> connectedBondsQ;
    connectedBondsQ.push(bond);

    while (!connectedBondsQ.empty()) {
      const auto currentBond = connectedBondsQ.front();
      connectedBondsQ.pop();
      const auto currentIdx = A::bondIndex(mol, currentBond);
      if (seen_bonds[currentIdx] || !bondVisitOrders[currentIdx]) {
        continue;
      }
      if (!isCanonicalizableStereoDoubleBond(mol, currentBond)) {
        A::setBondStereo(mol, currentBond, Bond::STEREONONE);
        A::clearStereoAtoms(mol, currentBond);
        seen_bonds[currentIdx] = true;
        continue;
      }

      canonicalizeDoubleBond(mol, currentBond, bondVisitOrders, atomVisitOrders,
                             bondDirCounts, atomDirCounts);
      seen_bonds[currentIdx] = true;
      for (auto nbrStereoBnd : stereoBondNbrs[currentBond]) {
        if (!seen_bonds[A::bondIndex(mol, nbrStereoBnd)]) {
          connectedBondsQ.push(nbrStereoBnd);
        }
      }
    }
  }

#if RD_CANON_EXTRA_CHECKS
  checkDirCounts(mol, bondDirCounts, atomDirCounts);
#endif
}

//! The offset, scaled by \c scale, that \c bond adds to the rank of the
//! neighbor it leads to: less for a higher bond order, or the hash of the
//! bond's symbol in \c bondSymbols.
template <class Mol, class BondRef>
unsigned int ringBondRankOffset(const Mol &mol, BondRef bond,
                                const std::vector<std::string> *bondSymbols,
                                unsigned int scale) {
  using A = MolAccessor<Mol>;
  if (!bondSymbols) {
    return static_cast<int>(Canon::MAX_BONDTYPE - A::bondType(mol, bond)) *
           scale;
  }
  const std::string &symb = (*bondSymbols)[A::bondIndex(mol, bond)];
  std::uint32_t hsh = gboost::hash_range(symb.begin(), symb.end());
  return (hsh % Canon::MAX_NATOMS) * scale;
}

// finds cycles
template <class Mol>
void dfsFindCycles(Mol &mol, int atomIdx, int inBondIdx,
                   std::vector<Canon::AtomColors> &colors,
                   const UINT_VECT &ranks, VECT_INT_VECT &atomRingClosures,
                   const boost::dynamic_bitset<> *bondsInPlay,
                   const std::vector<std::string> *bondSymbols, bool doRandom) {
  using A = MolAccessor<Mol>;
  using BondRef = decltype(A::bondWithIndex(mol, 0u));
  using Canon::MAX_BONDTYPE;
  using Canon::MAX_NATOMS;
  const auto atom = A::atomWithIndex(mol, atomIdx);
  const auto rings = A::ringInfo(mol);

  colors[atomIdx] = Canon::GREY_NODE;

  // ---------------------
  //
  //  Build the list of possible destinations from here
  //
  // ---------------------
  std::vector<std::tuple<int, int, BondRef>> possibles;
  possibles.reserve(A::degree(mol, atom));

  for (const auto theBond : A::atomBonds(mol, atom)) {
    const auto bondIdx = A::bondIndex(mol, theBond);
    if (bondsInPlay && !(*bondsInPlay)[bondIdx]) {
      continue;
    }
    if (inBondIdx < 0 || bondIdx != static_cast<unsigned int>(inBondIdx)) {
      int otherIdx = A::otherAtomIndex(mol, theBond, atomIdx);
      auto rank = ranks[otherIdx];
      // ---------------------
      //
      // things are a bit more complicated if we are sitting on a
      // ring atom. we would like to traverse first to the
      // ring-closure atoms, then to atoms outside the ring first,
      // then to atoms in the ring that haven't already been visited
      // (non-ring-closure atoms).
      //
      //  Here's how the black magic works:
      //   - non-ring atom neighbors have their original ranks
      //   - ring atom neighbors have this added to their ranks:
      //       (MAX_BONDTYPE - bondOrder)*MAX_NATOMS*MAX_NATOMS
      //   - ring-closure neighbors lose a factor of:
      //       (MAX_BONDTYPE+1)*MAX_NATOMS*MAX_NATOMS
      //
      //  This tactic biases us to traverse to non-ring neighbors first,
      //  original ordering if bond orders are all equal... crafty, neh?
      //
      // ---------------------
      if (!doRandom) {
        if (colors[otherIdx] == Canon::GREY_NODE) {
          rank -= static_cast<int>(MAX_BONDTYPE + 1) * MAX_NATOMS * MAX_NATOMS;
          rank += ringBondRankOffset(mol, theBond, bondSymbols, MAX_NATOMS);
        } else if (rings->numBondRings(bondIdx)) {
          rank += ringBondRankOffset(mol, theBond, bondSymbols,
                                     MAX_NATOMS * MAX_NATOMS);
        }
      } else {
        // randomize the rank
        rank = getRandomGenerator()();
      }
      possibles.emplace_back(rank, otherIdx, theBond);
    }
  }

  // ---------------------
  //
  //  Sort on ranks
  //
  // ---------------------
  std::sort(possibles.begin(), possibles.end(),
            [](const auto &arg1, const auto &arg2) {
              return std::get<0>(arg1) < std::get<0>(arg2);
            });

  // ---------------------
  //
  //  Now work the children
  //
  // ---------------------
  for (auto &possible : possibles) {
    int possibleIdx = std::get<1>(possible);
    const auto bond = std::get<2>(possible);
    switch (colors[possibleIdx]) {
      case Canon::WHITE_NODE:
        // -----
        // we haven't seen this node at all before, traverse
        // -----
        dfsFindCycles(mol, possibleIdx, A::bondIndex(mol, bond), colors, ranks,
                      atomRingClosures, bondsInPlay, bondSymbols, doRandom);
        break;
      case Canon::GREY_NODE:
        // -----
        // we've seen this, but haven't finished it (we're finishing a ring)
        // -----
        atomRingClosures[possibleIdx].push_back(A::bondIndex(mol, bond));
        atomRingClosures[atomIdx].push_back(A::bondIndex(mol, bond));
        break;
      default:
        // -----
        // this node has been finished. don't do anything.
        // -----
        break;
    }
  }
  colors[atomIdx] = Canon::BLACK_NODE;
}

template <class Mol, class Stack>
void dfsBuildStack(Mol &mol, int atomIdx, int inBondIdx,
                   std::vector<Canon::AtomColors> &colors,
                   const UINT_VECT &ranks,
                   boost::dynamic_bitset<> &cyclesAvailable, Stack &molStack,
                   VECT_INT_VECT &atomRingClosures,
                   std::vector<INT_LIST> &atomTraversalBondOrder,
                   const boost::dynamic_bitset<> *bondsInPlay,
                   const std::vector<std::string> *bondSymbols, bool doRandom) {
  using A = MolAccessor<Mol>;
  using Ops = MolStackOps<typename Stack::value_type>;
  using BondRef = decltype(A::bondWithIndex(mol, 0u));
  using Canon::MAX_NATOMS;
  const auto atom = A::atomWithIndex(mol, atomIdx);
  const auto rings = A::ringInfo(mol);
  boost::dynamic_bitset<> seenFromHere(A::numAtoms(mol));

  seenFromHere.set(atomIdx);
  molStack.push_back(Ops::atom(atom));
  colors[atomIdx] = Canon::GREY_NODE;

  INT_LIST travList;
  if (inBondIdx >= 0) {
    travList.push_back(inBondIdx);
  }

  // ---------------------
  //
  //  Add any ring closures
  //
  // ---------------------
  if (!atomRingClosures[atomIdx].empty()) {
    std::vector<unsigned int> ringsClosed;
    for (auto bIdx : atomRingClosures[atomIdx]) {
      travList.push_back(bIdx);
      const auto bond = A::bondWithIndex(mol, bIdx);
      seenFromHere.set(A::otherAtomIndex(mol, bond, atomIdx));
      unsigned int ringIdx = std::numeric_limits<unsigned int>::max();
      if (A::bondPropIfPresent(mol, bond,
                               common_properties::_TraversalRingClosureBond,
                               ringIdx)) {
        // this is end of the ring closure
        // we can just pull the ring index from the bond itself:
        molStack.push_back(Ops::bond(bond, atomIdx));
        molStack.push_back(Ops::ringClosure(ringIdx));
        // don't make the ring digit immediately available again: we don't want
        // to have the same
        // ring digit opening and closing rings on an atom.
        ringsClosed.push_back(ringIdx - 1);
      } else {
        // this is the beginning of the ring closure, we need to come up with a
        // ring index:
        auto lowestRingIdx = cyclesAvailable.find_first();
        if (lowestRingIdx == boost::dynamic_bitset<>::npos) {
          throw ValueErrorException(
              "Too many rings open at once. SMILES cannot be generated.");
        }
        cyclesAvailable.set(lowestRingIdx, false);
        ++lowestRingIdx;
        A::setBondProp(mol, bond, common_properties::_TraversalRingClosureBond,
                       static_cast<unsigned int>(lowestRingIdx), false);
        molStack.push_back(Ops::ringClosure(static_cast<int>(lowestRingIdx)));
      }
    }
    for (auto ringIdx : ringsClosed) {
      cyclesAvailable.set(ringIdx);
    }
  }

  // ---------------------
  //
  //  Build the list of possible destinations from here
  //
  // ---------------------
  std::vector<std::tuple<int, int, BondRef>> possibles;
  possibles.reserve(A::degree(mol, atom));
  for (const auto theBond : A::atomBonds(mol, atom)) {
    const auto bondIdx = A::bondIndex(mol, theBond);
    if (bondsInPlay && !(*bondsInPlay)[bondIdx]) {
      continue;
    }
    if (inBondIdx < 0 || bondIdx != static_cast<unsigned int>(inBondIdx)) {
      int otherIdx = A::otherAtomIndex(mol, theBond, atomIdx);
      // ---------------------
      //
      // This time we skip the ring-closure atoms (we did them
      // above); we want to traverse first to atoms outside the ring
      // then to atoms in the ring that haven't already been visited
      // (non-ring-closure atoms).
      //
      // otherwise it's the same ranking logic as above
      //
      // ---------------------
      if (colors[otherIdx] != Canon::WHITE_NODE || seenFromHere[otherIdx]) {
        // ring closure or finished atom... skip it.
        continue;
      }
      auto rank = ranks[otherIdx];
      if (!doRandom) {
        if (rings->numBondRings(bondIdx)) {
          rank += ringBondRankOffset(mol, theBond, bondSymbols,
                                     MAX_NATOMS * MAX_NATOMS);
        }
      } else {
        // randomize the rank
        rank = getRandomGenerator()();
      }

      possibles.emplace_back(rank, otherIdx, theBond);
    }
  }

  // ---------------------
  //
  //  Sort on ranks
  //
  // ---------------------
  std::sort(possibles.begin(), possibles.end(),
            [](const auto &arg1, const auto &arg2) {
              return std::get<0>(arg1) < std::get<0>(arg2);
            });

  // ---------------------
  //
  //  Now work the children
  //
  // ---------------------
  for (auto possiblesIt = possibles.begin(); possiblesIt != possibles.end();
       ++possiblesIt) {
    int possibleIdx = std::get<1>(*possiblesIt);
    if (colors[possibleIdx] != Canon::WHITE_NODE) {
      // we're either done or it's a ring-closure, which we already processed...
      // this test isn't strictly required, because we only added WHITE notes to
      // the possibles list, but it seems logical to document it
      continue;
    }
    const auto bond = std::get<2>(*possiblesIt);
    const auto bondIdx = A::bondIndex(mol, bond);
    // ww might have some residual data from earlier calls, clean that up:
    A::clearAtomProp(mol, A::atomWithIndex(mol, possibleIdx),
                     common_properties::_TraversalBondIndexOrder);
    travList.push_back(bondIdx);
    if (possiblesIt + 1 != possibles.end()) {
      // we're branching
      molStack.push_back(
          Ops::branch("(", rdcast<int>(possiblesIt - possibles.begin())));
    }
    molStack.push_back(Ops::bond(bond, atomIdx));
    dfsBuildStack(mol, possibleIdx, bondIdx, colors, ranks, cyclesAvailable,
                  molStack, atomRingClosures, atomTraversalBondOrder,
                  bondsInPlay, bondSymbols, doRandom);
    if (possiblesIt + 1 != possibles.end()) {
      molStack.push_back(
          Ops::branch(")", rdcast<int>(possiblesIt - possibles.begin())));
    }
  }

  atomTraversalBondOrder[atomIdx] = travList;
  colors[atomIdx] = Canon::BLACK_NODE;
}

template <class Mol, class Stack>
void canonicalDFSTraversal(Mol &mol, int atomIdx, int inBondIdx,
                           std::vector<Canon::AtomColors> &colors,
                           const UINT_VECT &ranks, Stack &molStack,
                           VECT_INT_VECT &atomRingClosures,
                           std::vector<INT_LIST> &atomTraversalBondOrder,
                           const boost::dynamic_bitset<> *bondsInPlay,
                           const std::vector<std::string> *bondSymbols,
                           bool doRandom) {
  using A = MolAccessor<Mol>;
  PRECONDITION(colors.size() >= A::numAtoms(mol), "vector too small");
  PRECONDITION(ranks.size() >= A::numAtoms(mol), "vector too small");
  PRECONDITION(atomRingClosures.size() >= A::numAtoms(mol), "vector too small");
  PRECONDITION(atomTraversalBondOrder.size() >= A::numAtoms(mol),
               "vector too small");
  PRECONDITION(!bondsInPlay || bondsInPlay->size() >= A::numBonds(mol),
               "bondsInPlay too small");
  PRECONDITION(!bondSymbols || bondSymbols->size() >= A::numBonds(mol),
               "bondSymbols too small");

  std::vector<Canon::AtomColors> tcolors(colors.begin(), colors.end());
  dfsFindCycles(mol, atomIdx, inBondIdx, tcolors, ranks, atomRingClosures,
                bondsInPlay, bondSymbols, doRandom);

  boost::dynamic_bitset<> cyclesAvailable(Canon::MAX_CYCLES);
  cyclesAvailable.set();
  dfsBuildStack(mol, atomIdx, inBondIdx, colors, ranks, cyclesAvailable,
                molStack, atomRingClosures, atomTraversalBondOrder, bondsInPlay,
                bondSymbols, doRandom);
}

template <class Mol, class BondRef, class AtomRef>
void clearBondDirs(Mol &mol, BondRef refBond, AtomRef fromAtom,
                   std::vector<int8_t> &bondDirCounts,
                   std::vector<int8_t> &atomDirCounts) {
  using A = MolAccessor<Mol>;
  PRECONDITION(bondDirCounts.size() >= A::numBonds(mol), "bad dirCount size");

  auto clearDirection = [&mol, &atomDirCounts, &bondDirCounts](
                            BondRef bond, AtomRef fromAtom) {
    const auto bondIdx = A::bondIndex(mol, bond);
    --bondDirCounts[bondIdx];
    if (!bondDirCounts[bondIdx]) {
      A::setBondDir(mol, bond, Bond::NONE);
      const auto fromIdx = A::atomIndex(mol, fromAtom);
      --atomDirCounts[fromIdx];
      if (auto otherIdx = A::otherAtomIndex(mol, bond, fromIdx);
          atomDirCounts[otherIdx]) {
        --atomDirCounts[otherIdx];
      }
    }
  };

  const auto refIdx = A::bondIndex(mol, refBond);
  for (const auto oBond : A::atomBonds(mol, fromAtom)) {
    if (oBond != refBond && canHaveDirection(mol, oBond)) {
      if ((bondDirCounts[A::bondIndex(mol, oBond)] >= bondDirCounts[refIdx]) &&
          atomDirCounts[A::beginAtomIndex(mol, oBond)] != 1 &&
          atomDirCounts[A::endAtomIndex(mol, oBond)] != 1) {
        clearDirection(oBond, fromAtom);
      } else if (atomDirCounts[A::beginAtomIndex(mol, refBond)] != 1 &&
                 atomDirCounts[A::endAtomIndex(mol, refBond)] != 1) {
        // we found a neighbor that could have directionality set,
        // but it had a lower bondDirCount than us, so we must
        // need to be adjusted:
        clearDirection(refBond, fromAtom);
      }
      break;
    }
  }
}

// CanonicalizeDoubleBonds tries to add as many directions as possible
// to stereo double bonds, but some of these may coerce STEREONONE or
// STEREOANY into stereo just because they are "in the wrong place",
// in the middle of direction bonds of neighboring stereo bonds. Here
// we try to fix some of them (we probably can't fix all) before
// removing redundant ones in removeRedundantBondDirSpecs.
template <class Mol, class Stack>
void removeUnwantedBondDirSpecs(Mol &mol, Stack &molStack,
                                std::vector<int8_t> &bondDirCounts,
                                std::vector<int8_t> &atomDirCounts,
                                std::vector<unsigned int> &bondVisitOrders) {
  using A = MolAccessor<Mol>;
  using Ops = MolStackOps<typename Stack::value_type>;
  using BondRef = decltype(A::bondWithIndex(mol, 0u));
  PRECONDITION(bondDirCounts.size() >= A::numBonds(mol), "bad dirCount size");

  for (auto &msI : molStack) {
    if (msI.type != Canon::MOL_STACK_BOND) {
      continue;
    }

    const auto stackBond = Ops::bondOf(msI);
    if (A::bondType(mol, stackBond) != Bond::DOUBLE ||
        A::bondStereo(mol, stackBond) > Bond::STEREOANY) {
      continue;
    }

    auto firstAtom = A::beginAtom(mol, stackBond);
    auto secondAtom = A::endAtom(mol, stackBond);
    if (A::degree(mol, firstAtom) == 1 || A::degree(mol, secondAtom) == 1) {
      // One side of the bond does not have any neighbors. There's no way for
      // this double bond to have stereo!
      continue;
    }

    std::vector<BondRef> removalCandidates;

    // Look at the first side of the non-stereo double bond

    for (const auto bond : A::atomBonds(mol, firstAtom)) {
      if (bondDirCounts[A::bondIndex(mol, bond)]) {
        removalCandidates.push_back(bond);
      }
    }
    if (removalCandidates.empty()) {
      // No bonds with direction on this side, so this non-stereo
      // bond won't be coerced into stereo.
      continue;
    }

    if (atomDirCounts[A::atomIndex(mol, firstAtom)]) {
      // We only keep atomDirCounts for atoms at the end of a stereo double
      // bond. This means that if an end of this non-stereo double bond has
      // a dir count, then both bonds have this atom in common (like the
      // two bonds in S=P(=N\C)/C have P in common), and we can't remove
      // the direction from that side, as it will remove stereo from the
      // stereo bond too.
      removalCandidates.clear();
    }

    // Now look at the other side

    uint8_t candidatesOnSecondEnd = 0;
    for (const auto bond : A::atomBonds(mol, secondAtom)) {
      if (bondDirCounts[A::bondIndex(mol, bond)]) {
        removalCandidates.push_back(bond);
        ++candidatesOnSecondEnd;
      }
    }

    if (candidatesOnSecondEnd == 0) {
      // No bonds with direction on this side, so this non-stereo
      // bond won't be coerced into stereo.
      continue;
    }

    if (atomDirCounts[A::atomIndex(mol, secondAtom)]) {
      // If we got here, and can't remove bonds on this side, this probably
      // means there's nothing we can do, and this bond will be coerced
      // into stereo.
      continue;
    }

    // Sort by position in the molStack, prefer the bond closest to the start
    std::ranges::sort(removalCandidates,
                      [&mol, &bondVisitOrders](const auto &a, const auto &b) {
                        return bondVisitOrders[A::bondIndex(mol, a)] <
                               bondVisitOrders[A::bondIndex(mol, b)];
                      });

    for (auto candidateBond : removalCandidates) {
      auto otherAtom = A::noAtom(mol);
      if (A::beginAtom(mol, candidateBond) == firstAtom ||
          A::endAtom(mol, candidateBond) == firstAtom) {
        otherAtom = A::otherAtom(mol, candidateBond, firstAtom);
      } else if (A::beginAtom(mol, candidateBond) == secondAtom ||
                 A::endAtom(mol, candidateBond) == secondAtom) {
        otherAtom = A::otherAtom(mol, candidateBond, secondAtom);
      } else {
        CHECK_INVARIANT(false, "inconsistent bond ends");
      }

      // to be able to remove the bond, the "other end", the atom that
      // is part of a stereo double bond, must have 2 directions, so that
      // that bond keeps stereo even if we remove one of the directions.
      const auto otherIdx = A::atomIndex(mol, otherAtom);
      if (atomDirCounts[otherIdx] == 2) {
        bondDirCounts[A::bondIndex(mol, candidateBond)] = 0;
        A::setBondDir(mol, candidateBond, Bond::NONE);
        atomDirCounts[otherIdx] -= 1;
        break;
      }
    }
  }
}

template <class Mol, class Stack>
void removeRedundantBondDirSpecs(Mol &mol, Stack &molStack,
                                 std::vector<int8_t> &bondDirCounts,
                                 std::vector<int8_t> &atomDirCounts) {
  using A = MolAccessor<Mol>;
  using Ops = MolStackOps<typename Stack::value_type>;
  PRECONDITION(bondDirCounts.size() >= A::numBonds(mol), "bad dirCount size");

  auto clearBondDirsFromAtom = [&mol, &bondDirCounts, &atomDirCounts](
                                   auto tBond, auto atom) {
    if (atomDirCounts[A::atomIndex(mol, atom)] < 2) {
      // if atom doesn't have 2 directional bonds, even if is a double
      // bond end, it won't have a redundant bond direction we can remove
      // so no point in checking further.
      return;
    }

    for (const auto bond : A::atomBonds(mol, atom)) {
      if (bond != tBond && A::bondType(mol, bond) == Bond::DOUBLE &&
          A::bondStereo(mol, bond) > Bond::STEREOANY) {
        clearBondDirs(mol, tBond, atom, bondDirCounts, atomDirCounts);
        return;
      }
    }
  };

  // find bonds that have directions indicated that are redundant:
  for (auto &msI : molStack) {
    if (msI.type != Canon::MOL_STACK_BOND) {
      continue;
    }
    const auto tBond = Ops::bondOf(msI);
    const auto canonBeginAtom = A::atomWithIndex(mol, msI.number);
    const auto canonEndAtom =
        A::atomWithIndex(mol, A::otherAtomIndex(mol, tBond, msI.number));
    if (canHaveDirection(mol, tBond) &&
        bondDirCounts[A::bondIndex(mol, tBond)]) {
      clearBondDirsFromAtom(tBond, canonBeginAtom);
      clearBondDirsFromAtom(tBond, canonEndAtom);
    } else if (A::bondDir(mol, tBond) != Bond::NONE) {
      // we aren't supposed to have a direction set, but we do:
      A::setBondDir(mol, tBond, Bond::NONE);
    }
  }
}

// insert (-1) for hydrogens or missing ligands, where these are placed
// depends on if it is the first atom or not
inline void insertImplicitNbors(INT_LIST &bonds, const Atom::ChiralType tag,
                                const bool firstAtom) {
  unsigned int ref_max = Chirality::getMaxNbors(tag);
  if (bonds.size() < ref_max) {
    if (firstAtom) {
      bonds.insert(bonds.begin(), ref_max - bonds.size(), -1);
    } else {
      bonds.insert(++bonds.begin(), ref_max - bonds.size(), -1);
    }
  }
}

//! The body of Canon::canonicalizeFragment for the atoms in \c atomsInPlay.
template <class Mol, class Stack>
void canonicalizeFragment(Mol &mol, int atomIdx,
                          std::vector<Canon::AtomColors> &colors,
                          const std::vector<unsigned int> &ranks,
                          Stack &molStack,
                          const boost::dynamic_bitset<> *atomsInPlay,
                          const boost::dynamic_bitset<> *bondsInPlay,
                          const std::vector<std::string> *bondSymbols,
                          bool doIsomericSmiles, bool doRandom,
                          bool doChiralInversions) {
  using A = MolAccessor<Mol>;
  using Ops = MolStackOps<typename Stack::value_type>;
  PRECONDITION(colors.size() >= A::numAtoms(mol), "vector too small");
  PRECONDITION(ranks.size() >= A::numAtoms(mol), "vector too small");
  PRECONDITION(!atomsInPlay || atomsInPlay->size() >= A::numAtoms(mol),
               "atomsInPlay too small");
  PRECONDITION(!bondsInPlay || bondsInPlay->size() >= A::numBonds(mol),
               "bondsInPlay too small");
  PRECONDITION(!bondSymbols || bondSymbols->size() >= A::numBonds(mol),
               "bondSymbols too small");
  unsigned int nAtoms = A::numAtoms(mol);

  // make sure that we've done the stereo perception:
  if (!A::isStereochemDone(mol)) {
    A::assignStereochemistry(mol, false);
  }

  // we need ring information; make sure findSSSR has been called before
  // if not call now
  // NOTE: if called from the SMARTS code, the ring info will be set to SSSR,
  // but no ring infor in actually set
  if (!A::ringInfo(mol)->isSymmSssr()) {
    A::findSSSR(mol);
  }
  A::setAtomProp(mol, A::atomWithIndex(mol, atomIdx),
                 common_properties::_TraversalStartPoint, true, false);

  VECT_INT_VECT atomRingClosures(nAtoms);
  std::vector<INT_LIST> atomTraversalBondOrder(nAtoms);
  canonicalDFSTraversal(mol, atomIdx, -1, colors, ranks, molStack,
                        atomRingClosures, atomTraversalBondOrder, bondsInPlay,
                        bondSymbols, doRandom);

  CHECK_INVARIANT(!molStack.empty(), "Empty stack.");
  CHECK_INVARIANT(molStack.begin()->type == Canon::MOL_STACK_ATOM,
                  "Corrupted stack. First element should be an atom.");

  // collect some information about traversal order on chiral atoms
  boost::dynamic_bitset<> numSwapsChiralAtoms(nAtoms);
  std::vector<int> atomPermutationIndices(nAtoms, 0);
  if (doIsomericSmiles) {
    for (const auto atom : A::atoms(mol)) {
      const auto idx = A::atomIndex(mol, atom);
      if (atomsInPlay && !(*atomsInPlay)[idx]) {
        continue;
      }
      if (A::chiralTag(mol, atom) != Atom::CHI_UNSPECIFIED) {
        // check if all of this atom's bonds are in play
        for (const auto bnd : A::atomBonds(mol, atom)) {
          if (bondsInPlay && !(*bondsInPlay)[A::bondIndex(mol, bnd)]) {
            A::setAtomProp(mol, atom, common_properties::_brokenChirality, true,
                           false);
            break;
          }
        }
        if (A::hasAtomProp(mol, atom, common_properties::_brokenChirality)) {
          continue;
        }

        // Extra check needed if/when @AL1/@AL2 supported
        if (FindStereo::isAtomPotentialTetrahedralCenter(mol, *A::ringInfo(mol),
                                                         atom) ||
            A::hasNonTetrahedralStereo(mol, atom)) {
          int perm = 0;
          if (A::hasNonTetrahedralStereo(mol, atom)) {
            A::signedChiralPermutationIfPresent(mol, atom, perm);
          }

          const unsigned int firstIdx =
              A::atomIndex(mol, Ops::atomOf(*molStack.begin()));
          const bool firstInPart = idx == firstIdx;

          // Check if the atom can be chiral, and if chirality needs inversion
          const INT_LIST &trueOrder = atomTraversalBondOrder[idx];

          // We have to make sure that trueOrder contains all the
          // bonds, even if they won't be written to the SMILES
          int nSwaps = 0;
          if (trueOrder.size() < A::degree(mol, atom)) {
            INT_LIST tOrder = trueOrder;
            for (const auto bnd : A::atomBonds(mol, atom)) {
              int bndIdx = A::bondIndex(mol, bnd);
              if (std::find(trueOrder.begin(), trueOrder.end(), bndIdx) ==
                  trueOrder.end()) {
                tOrder.push_back(bndIdx);
              }
            }
            if (!perm) {
              nSwaps = A::perturbationOrder(mol, atom, tOrder);
            } else {
              insertImplicitNbors(tOrder, A::chiralTag(mol, atom), firstInPart);
              perm = A::chiralPermutationForOrder(mol, atom, tOrder);
            }
          } else {
            if (!perm) {
              nSwaps = A::perturbationOrder(mol, atom, trueOrder);
            } else {
              INT_LIST tOrder = trueOrder;
              insertImplicitNbors(tOrder, A::chiralTag(mol, atom), firstInPart);
              perm = A::chiralPermutationForOrder(mol, atom, tOrder);
            }
          }

          // in future this should be moved up and simplified, there should not
          // be an option to not do chiral inversions
          if (doChiralInversions &&
              CanonTraversal::chiralAtomNeedsTagInversion(
                  mol, atom, firstInPart, atomRingClosures[idx].size())) {
            // This is a special case. Here's an example:
            //   Our internal representation of a chiral center is equivalent
            //   to:
            //     [C@](F)(O)(C)[H]
            //   we'll be dumping it without the H, which entails a
            //   reordering:
            //     [C@@H](F)(O)C
            ++nSwaps;
          }
          if (nSwaps % 2) {
            numSwapsChiralAtoms.set(idx);
          }
          atomPermutationIndices[idx] = perm;
        }
      }
    }
  }

  std::vector<unsigned int> atomVisitOrders(A::numAtoms(mol), 0);
  std::vector<unsigned int> bondVisitOrders(A::numBonds(mol), 0);

  unsigned int pos =
      1;  // start at 1 since we use 0 to detect unvisited atoms/bonds
  for (const auto &msI : molStack) {
    if (msI.type == Canon::MOL_STACK_ATOM) {
      atomVisitOrders[A::atomIndex(mol, Ops::atomOf(msI))] = pos;
    } else if (msI.type == Canon::MOL_STACK_BOND) {
      const auto bond = Ops::bondOf(msI);
      bondVisitOrders[A::bondIndex(mol, bond)] = pos;
      auto dir = A::bondDir(mol, bond);
      if (dir == Bond::ENDDOWNRIGHT || dir == Bond::ENDUPRIGHT) {
        A::setBondDir(mol, bond, Bond::NONE);
      }
    }
    ++pos;
  }

  std::vector<int8_t> bondDirCounts(A::numBonds(mol), 0);
  std::vector<int8_t> atomDirCounts(nAtoms, 0);
  canonicalizeDoubleBonds(mol, bondVisitOrders, atomVisitOrders, bondDirCounts,
                          atomDirCounts, molStack);

  // traverse the stack and canonicalize atoms with (ring) stereochemistry
  if (doIsomericSmiles) {
    boost::dynamic_bitset<> ringStereoChemAdjusted(nAtoms);
    for (auto &msI : molStack) {
      if (msI.type != Canon::MOL_STACK_ATOM) {
        continue;
      }
      const auto atom = Ops::atomOf(msI);
      if (A::chiralTag(mol, atom) == Atom::CHI_UNSPECIFIED ||
          A::hasAtomProp(mol, atom, common_properties::_brokenChirality)) {
        continue;
      }
      const auto idx = A::atomIndex(mol, atom);
      INT_VECT ringStereoAtoms;
      size_t sgidx = 0;
      if (A::atomPropIfPresent(mol, atom, common_properties::_ringStereoAtoms,
                               ringStereoAtoms)) {
        // FIX: handle stereogroups here too
        if (!ringStereoChemAdjusted[idx]) {
          A::setChiralTag(mol, atom, Atom::CHI_TETRAHEDRAL_CCW);
          ringStereoChemAdjusted.set(idx);
        }
        for (auto nbrV : ringStereoAtoms) {
          int nbrIdx = abs(nbrV) - 1;
          // Adjust the chirality flag of the ring stereo atoms according to
          // the first one
          if (!ringStereoChemAdjusted[nbrIdx] &&
              atomVisitOrders[nbrIdx] > atomVisitOrders[idx]) {
            const auto nbr = A::atomWithIndex(mol, nbrIdx);
            A::setChiralTag(mol, nbr, A::chiralTag(mol, atom));
            if (nbrV < 0) {
              A::invertChirality(mol, nbr);
            }
            // Odd number of swaps for first chiral ring atom --> needs to be
            // swapped but we want to retain chirality
            if (numSwapsChiralAtoms[idx]) {
              // Odd number of swaps for chiral ring neighbor --> needs to be
              // swapped but we want to retain chirality
              if (!numSwapsChiralAtoms[nbrIdx]) {
                A::invertChirality(mol, nbr);
              }
            }
            // Even number of swaps for first chiral ring atom --> don't need
            // to be swapped
            else {
              // Odd number of swaps for chiral ring neighbor --> needs to be
              // swapped
              if (numSwapsChiralAtoms[nbrIdx]) {
                A::invertChirality(mol, nbr);
              }
            }
            ringStereoChemAdjusted.set(nbrIdx);
          }
        }
      } else if (A::atomPropIfPresent(mol, atom, "_stereoGroup", sgidx) &&
                 A::numStereoGroups(mol) > sgidx) {
        // make sure that the reference atom in the stereogroup is CCW
        bool swapIt = A::chiralTag(mol, atom) == Atom::CHI_TETRAHEDRAL_CW;
        if (swapIt) {
          A::invertChirality(mol, atom);
        }
        if (swapIt || numSwapsChiralAtoms[idx]) {
          for (const auto at : A::stereoGroupAtoms(mol, sgidx)) {
            if (at == atom) {
              continue;
            }
            A::invertChirality(mol, at);
          }
        }

      } else {
        if (A::chiralTag(mol, atom) == Atom::CHI_TETRAHEDRAL_CW ||
            A::chiralTag(mol, atom) == Atom::CHI_TETRAHEDRAL_CCW) {
          if ((numSwapsChiralAtoms[idx])) {
            A::invertChirality(mol, atom);
          }
        } else if (atomPermutationIndices[idx]) {
          A::setSignedChiralPermutation(mol, atom, atomPermutationIndices[idx]);
        }
      }
    }
  }
  removeUnwantedBondDirSpecs(mol, molStack, bondDirCounts, atomDirCounts,
                             bondVisitOrders);

  removeRedundantBondDirSpecs(mol, molStack, bondDirCounts, atomDirCounts);

#if RD_CANON_EXTRA_CHECKS
  checkDirCounts(mol, bondDirCounts, atomDirCounts);
#endif
}

//! The body of Canon::canonicalizeFragment for the atoms that the bonds in
//! \c bondsInPlay join, or for every atom without \c bondsInPlay.
template <class Mol, class Stack>
void canonicalizeFragment(Mol &mol, int atomIdx,
                          std::vector<Canon::AtomColors> &colors,
                          const std::vector<unsigned int> &ranks,
                          Stack &molStack,
                          const boost::dynamic_bitset<> *bondsInPlay,
                          const std::vector<std::string> *bondSymbols,
                          bool doIsomericSmiles, bool doRandom,
                          bool doChiralInversions) {
  using A = MolAccessor<Mol>;
  boost::dynamic_bitset<> atomsInPlay(A::numAtoms(mol));
  if (!bondsInPlay) {
    // if we weren't given a bondsInPlay, then all bonds are in play, so we need
    // to set both those and the atomsInPlay here:
    atomsInPlay.set();
  } else {
    for (const auto bnd : A::bonds(mol)) {
      if ((*bondsInPlay)[A::bondIndex(mol, bnd)]) {
        atomsInPlay.set(A::beginAtomIndex(mol, bnd));
        atomsInPlay.set(A::endAtomIndex(mol, bnd));
      }
    }
  }
  CanonTraversal::canonicalizeFragment(
      mol, atomIdx, colors, ranks, molStack, &atomsInPlay, bondsInPlay,
      bondSymbols, doIsomericSmiles, doRandom, doChiralInversions);
}

//! The body of Canon::canonicalizeEnhancedStereo, given the atom ranks.
//! Absolute groups are kept as they are. Each AND or OR group's atoms and
//! bonds are sorted by rank, and the whole group is inverted unless its
//! first atom, or else its first bond, is counterclockwise. The group's first
//! atom gets the property _stereoGroup, holding the group's index. The new
//! groups get no IDs, so that IDs are reassigned in canonical order.
template <class Mol>
void canonicalizeEnhancedStereo(Mol &mol,
                                const std::vector<unsigned int> &atomRanks) {
  using A = MolAccessor<Mol>;
  const unsigned int numGroups = A::numStereoGroups(mol);
  auto newGroups = A::newStereoGroups(mol);
  size_t numNewGroups = 0;
  for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
    const auto groupType = A::stereoGroupType(mol, groupIdx);
    if (groupType == StereoGroupType::STEREO_ABSOLUTE) {
      A::copyStereoGroup(mol, groupIdx, newGroups);
      ++numNewGroups;
      continue;
    }

    const auto &groupAtoms = A::stereoGroupAtoms(mol, groupIdx);
    std::vector<std::remove_cvref_t<decltype(*groupAtoms.begin())>> sgAtoms(
        groupAtoms.begin(), groupAtoms.end());
    std::sort(sgAtoms.begin(), sgAtoms.end(),
              [&mol, &atomRanks](const auto at1, const auto at2) {
                return atomRanks.at(A::atomIndex(mol, at1)) <
                       atomRanks.at(A::atomIndex(mol, at2));
              });

    // a bond sorts by its higher-ranked atom, then by its lower-ranked one
    const auto &groupBonds = A::stereoGroupBonds(mol, groupIdx);
    std::vector<std::remove_cvref_t<decltype(*groupBonds.begin())>> sgBonds(
        groupBonds.begin(), groupBonds.end());
    std::sort(sgBonds.begin(), sgBonds.end(),
              [&mol, &atomRanks](const auto bd1, const auto bd2) {
                unsigned int bd1at1 = atomRanks.at(A::beginAtomIndex(mol, bd1));
                unsigned int bd1at2 = atomRanks.at(A::endAtomIndex(mol, bd1));
                unsigned int bd2at1 = atomRanks.at(A::beginAtomIndex(mol, bd2));
                unsigned int bd2at2 = atomRanks.at(A::endAtomIndex(mol, bd2));
                if (bd1at1 < bd1at2) {
                  std::swap(bd1at1, bd1at2);
                }
                if (bd2at1 < bd2at2) {
                  std::swap(bd2at1, bd2at2);
                }
                if (bd1at1 != bd2at1) {
                  return bd1at1 < bd2at1;
                }
                return bd1at2 < bd2at2;
              });

    // counterclockwise is the canonical state of the group's reference, its
    // lowest-ranked atom or, without atoms, its lowest-ranked bond
    auto foundRefState = Atom::ChiralType::CHI_TETRAHEDRAL_CCW;
    if (!sgAtoms.empty()) {
      foundRefState = A::chiralTag(mol, sgAtoms.front());
    } else if (!sgBonds.empty()) {
      foundRefState =
          A::bondStereo(mol, sgBonds.front()) == Bond::STEREOATROPCCW
              ? Atom::ChiralType::CHI_TETRAHEDRAL_CCW
              : Atom::ChiralType::CHI_TETRAHEDRAL_CW;
    }
    if (foundRefState != Atom::ChiralType::CHI_TETRAHEDRAL_CCW) {
      for (const auto atom : sgAtoms) {
        A::invertChirality(mol, atom);
      }
      for (const auto bond : sgBonds) {
        const auto stereo = A::bondStereo(mol, bond);
        if (stereo == Bond::STEREOATROPCW) {
          A::setBondStereo(mol, bond, Bond::STEREOATROPCCW);
        } else if (stereo == Bond::STEREOATROPCCW) {
          A::setBondStereo(mol, bond, Bond::STEREOATROPCW);
        }
      }
    }

    if (!sgAtoms.empty()) {
      A::setAtomProp(mol, sgAtoms.front(), "_stereoGroup", numNewGroups, true);
    }
    A::addStereoGroup(newGroups, groupType, std::move(sgAtoms),
                      std::move(sgBonds));
    ++numNewGroups;
  }
  A::setStereoGroups(mol, std::move(newGroups));
}
}  // namespace
}  // namespace RDKit::Shared::CanonTraversal

#endif
