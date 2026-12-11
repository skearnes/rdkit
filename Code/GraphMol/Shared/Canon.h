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
//! Canon.cpp builds them for v1's molecules; it includes its handle
//! specializations first. The namespace is not Shared::Canon, which would hide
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
#include <GraphMol/Shared/MolHandles.h>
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
template <class Mol>
bool canSetDoubleBondStereo(BondHandle<Mol> bond) {
  const auto bondType = bond.getBondType();
  return bondType == Bond::SINGLE || bondType == Bond::AROMATIC ||
         isDative(bondType);
}

template <class Mol>
bool canHaveDirection(BondHandle<Mol> bond) {
  const auto bondType = bond.getBondType();
  return bondType == Bond::SINGLE || bondType == Bond::AROMATIC;
}

template <class Mol, class BondRef>
bool isCanonicalizableStereoDoubleBond(const Mol &mol, BondRef bondDescriptor) {
  const BondHandle<const Mol> bond(mol, bondDescriptor);
  const auto stereo = bond.getStereo();
  return bond.getBondType() == Bond::DOUBLE && stereo >= Bond::STEREOZ &&
         stereo <= Bond::STEREOTRANS && bond.getStereoAtoms().size() == 2;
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
  const MolHandle molecule(mol);
  // atoms at the end of double bonds can only have 2 bonds with directions
  for (auto atomCount : atomDirCounts) {
    if (atomCount < 0 || atomCount > 2) {
      throw ValueErrorException(
          "inconsistent stereochemistry: atom with more than 2 direction bonds");
    }
  }

  std::vector<int8_t> numDblBondsPerAtom(molecule.getNumAtoms(), 0);
  for (const auto bond : molecule.bonds()) {
    if (bond.getBondType() == Bond::DOUBLE &&
        bond.getStereo() > Bond::STEREOANY) {
      for (auto atomIdx : {bond.getBeginAtomIdx(), bond.getEndAtomIdx()}) {
        if (atomDirCounts[atomIdx]) {
          ++numDblBondsPerAtom[atomIdx];
        }
      }
    }
  }

  for (const auto bond : molecule.bonds()) {
    // typical value is 2; can be higher in rare cases with directly
    // adjacent stereo bonds.
    auto maxBondCount = numDblBondsPerAtom[bond.getBeginAtomIdx()] +
                        numDblBondsPerAtom[bond.getEndAtomIdx()];
    auto bondCount = bondDirCounts[bond.getIdx()];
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

template <class Mol>
void setDirectionFromNeighboringBond(BondHandle<Mol> sourceBond,
                                     bool isSourceBondFlipped,
                                     BondHandle<Mol> targetBond,
                                     bool isTargetBondFlipped) {
  auto dir = sourceBond.getBondDir();

  // By default, both bonds on the same side of the double bond
  // should have opposite directions, but this can change if
  // one (and only one) of the bonds is flipped (if both were
  // flipped, the flips in the direction would cancel out).
  if (isSourceBondFlipped == isTargetBondFlipped) {
    dir = flipStereoBondDir(dir);
  }

  targetBond.setBondDir(dir);
}

template <class Mol, class AtomRef, class BondRef>
Bond::BondDir getReferenceDirection(
    const Mol &mol, BondRef dblBondDescriptor, AtomRef refAtomDescriptor,
    AtomRef targetAtomDescriptor, BondRef refControllingBondDescriptor,
    bool refIsFlipped, BondRef targetBondDescriptor, bool targetIsFlipped) {
  const BondHandle<const Mol> dblBond(mol, dblBondDescriptor);
  const AtomHandle<const Mol> refAtom(mol, refAtomDescriptor);
  const AtomHandle<const Mol> targetAtom(mol, targetAtomDescriptor);
  const BondHandle<const Mol> refControllingBond(mol,
                                                 refControllingBondDescriptor);
  const BondHandle<const Mol> targetBond(mol, targetBondDescriptor);
  Bond::BondDir dir = Bond::NONE;
  const auto stereo = dblBond.getStereo();
  if (stereo == Bond::STEREOE || stereo == Bond::STEREOTRANS) {
    dir = refControllingBond.getBondDir();
  } else if (stereo == Bond::STEREOZ || stereo == Bond::STEREOCIS) {
    dir = flipStereoBondDir(refControllingBond.getBondDir());
  }
  CHECK_INVARIANT(dir != Bond::NONE, "stereo not set");

  // If we're not looking at the bonds used to determine the
  // stereochemistry, we need to flip the setting on the other bond:
  const auto &stereoAtoms = dblBond.getStereoAtoms();

  if (refAtom.getDegree() == 3 &&
      std::ranges::find(stereoAtoms,
                        static_cast<int>(refControllingBond.getOtherAtomIdx(
                            refAtom.getIdx()))) == stereoAtoms.end()) {
    dir = flipStereoBondDir(dir);
  }
  if (targetAtom.getDegree() == 3 &&
      std::ranges::find(stereoAtoms,
                        static_cast<int>(targetBond.getOtherAtomIdx(
                            targetAtom.getIdx()))) == stereoAtoms.end()) {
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
  for (const auto &[bond, isFlipped] :
       {std::make_pair(firstBond, firstIsFlipped),
        std::make_pair(secondBond, secondIsFlipped)}) {
    // TODO(skearnes/rdkit#89): the direction dropped for either candidate
    // is firstBond's, which leaves firstBond without one when it is the
    // candidate that agrees with the reference.
    const auto otherBond = BondHandle<const Mol>(mol, firstBond);
    auto otherIdx =
        otherBond.getOtherAtomIdx(AtomHandle<const Mol>(mol, atom).getIdx());
    auto canOtherDirBeRemoved = atomDirCounts[otherIdx] == 2;

    if (!canOtherDirBeRemoved) {
      continue;
    }

    auto expectedAtom2Dir = getReferenceDirection(
        mol, dblBond, refAtom, atom, refBond, refIsFlipped, bond, isFlipped);
    if (expectedAtom2Dir == BondHandle<const Mol>(mol, bond).getBondDir()) {
      bondDirCounts[otherBond.getIdx()] = 0;
      --atomDirCounts[AtomHandle<const Mol>(mol, atom).getIdx()];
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
  PRECONDITION(
      atom1DirsAreConsistent || secondFromAtom1 != MolHandle<Mol>::noBond(),
      "bad second bond");
  PRECONDITION(
      atom2DirsAreConsistent || secondFromAtom2 != MolHandle<Mol>::noBond(),
      "bad second bond");

  if (atom1DirsAreConsistent && atom2DirsAreConsistent) {
    // The directions on each side are consistent, so if they are also
    // consistent across the double bond, then all is good. But if they
    // are incompatible with the double bond's stereo label there's
    // nothing we can do to fix the situation.
    auto expectedFirstFromAtom2Dir = getReferenceDirection(
        mol, dblBond, atom1, atom2, firstFromAtom1, isFirstFromAtom1Flipped,
        firstFromAtom2, isFirstFromAtom2Flipped);
    return expectedFirstFromAtom2Dir ==
           BondHandle<const Mol>(mol, firstFromAtom2).getBondDir();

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
        if (expectedAtom2Dir ==
            BondHandle<const Mol>(mol, atom2Bond).getBondDir()) {
          // We have found a combination of directions that are consistent with
          // the double bond's stereo label. Now we need to check if we can
          // remove the other two directions to fix the conflict.

          auto atom1OtherBond = BondHandle<const Mol>(
              mol,
              atom1Bond == firstFromAtom1 ? secondFromAtom1 : firstFromAtom1);
          auto atom1OtherIdx = atom1OtherBond.getOtherAtomIdx(
              AtomHandle<const Mol>(mol, atom1).getIdx());
          auto canAtom1OtherDirBeRemoved = atomDirCounts[atom1OtherIdx] == 2;
          if (!canAtom1OtherDirBeRemoved) {
            continue;
          }

          auto atom2OtherBond = BondHandle<const Mol>(
              mol,
              atom2Bond == firstFromAtom2 ? secondFromAtom2 : firstFromAtom2);
          auto atom2OtherIdx = atom2OtherBond.getOtherAtomIdx(
              AtomHandle<const Mol>(mol, atom2).getIdx());
          if (atom1OtherIdx == atom2OtherIdx) {
            // unlikely, but not impossible, so just in case...
            continue;
          }

          auto canAtom2OtherDirBeRemoved = atomDirCounts[atom2OtherIdx] == 2;
          if (!canAtom2OtherDirBeRemoved) {
            continue;
          }

          bondDirCounts[atom1OtherBond.getIdx()] = 0;
          --atomDirCounts[AtomHandle<const Mol>(mol, atom1).getIdx()];
          --atomDirCounts[atom1OtherIdx];

          bondDirCounts[atom2OtherBond.getIdx()] = 0;
          --atomDirCounts[AtomHandle<const Mol>(mol, atom2).getIdx()];
          --atomDirCounts[atom2OtherIdx];

          return true;
        }
      }
    }
  }

  return false;
}

template <class Mol>
bool sameSideDirsAreCompatible(BondHandle<Mol> firstBond,
                               BondHandle<Mol> secondBond,
                               bool isFirstBondFlipped,
                               bool isSecondBondFlipped) {
  auto dirsShouldMatch = isFirstBondFlipped != isSecondBondFlipped;
  auto dirsMatch = firstBond.getBondDir() == secondBond.getBondDir();

  return dirsMatch == dirsShouldMatch;
}

template <class Mol, class AtomRef>
bool isUnsaturated(const Mol &mol, AtomRef atom) {
  for (const auto bond : AtomHandle<const Mol>(mol, atom).bonds()) {
    // can't just check for single bonds, because dative bonds also have an
    // order of 1
    if (bond.getBondTypeAsDouble() > 1) {
      return true;
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool atomHasFourthValence(const Mol &mol, AtomRef atomDescriptor) {
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  if (atom.getNumExplicitHs() == 1 ||
      (!atom.needsUpdatePropertyCache() &&
       atom.getValence(Atom::ValenceType::IMPLICIT) == 1)) {
    return true;
  }
  // the SMARTS [C@@H] produces an atom with a H query, but we also
  // need to treat this like an explicit H for chirality purposes
  // This was Github #1489
  return atom.hasSingleHQuery();
}

//! The body of Canon::chiralAtomNeedsTagInversion.
template <class Mol, class AtomRef>
bool chiralAtomNeedsTagInversion(const Mol &mol, AtomRef atom, bool isAtomFirst,
                                 size_t numClosures) {
  bool hasFourthValence = atomHasFourthValence(mol, atom);
  return AtomHandle<const Mol>(mol, atom).getDegree() == 3 &&
         ((isAtomFirst && hasFourthValence) ||
          (!hasFourthValence && numClosures == 1 && !isUnsaturated(mol, atom)));
}

template <class Mol>
void canonicalizeDoubleBond(BondHandle<Mol> dblBond,
                            const UINT_VECT &bondVisitOrders,
                            const UINT_VECT &atomVisitOrders,
                            std::vector<int8_t> &bondDirCounts,
                            std::vector<int8_t> &atomDirCounts) {
  auto &mol = dblBond.mol();
  PRECONDITION(dblBond.getBondType() == Bond::DOUBLE, "bad bond order");
  PRECONDITION(dblBond.getStereo() > Bond::STEREOANY, "bad bond stereo");
  PRECONDITION(dblBond.getStereoAtoms().size() >= 2, "bad bond stereo atoms");
  PRECONDITION(atomVisitOrders[dblBond.getBeginAtomIdx()] > 0 ||
                   atomVisitOrders[dblBond.getEndAtomIdx()] > 0,
               "neither end atom traversed");

  auto atom1 = dblBond.getBeginAtom();
  auto atom2 = dblBond.getEndAtom();
  // we only worry about double bonds that begin and end at atoms
  // of degree 2 or 3:
  if ((atom1.getDegree() != 2 && atom1.getDegree() != 3) ||
      (atom2.getDegree() != 2 && atom2.getDegree() != 3)) {
    return;
  }
  // ensure that atom1 is the lower numbered atom of the double bond (the one
  // traversed first)
  if (atomVisitOrders[dblBond.getBeginAtomIdx()] >=
      atomVisitOrders[dblBond.getEndAtomIdx()]) {
    std::swap(atom1, atom2);
  }

  auto firstFromAtom1Descriptor = MolHandle<Mol>::noBond();
  auto secondFromAtom1Descriptor = MolHandle<Mol>::noBond();
  auto firstFromAtom2Descriptor = MolHandle<Mol>::noBond();
  auto secondFromAtom2Descriptor = MolHandle<Mol>::noBond();

  // -------------------------------------------------------
  // find the lowest visit order bonds from each end and determine
  // if anything is already constraining our choice of directions:
  bool dir1Set = false, dir2Set = false;

  auto findNeighborBonds = [&mol, &dblBond, &bondDirCounts, &bondVisitOrders](
                               auto atom, auto &firstNeighborBond,
                               auto &secondNeighborBond, auto &dirSet) {
    auto firstVisitOrder = MolHandle(mol).getNumBonds() + 1;
    for (const auto bond : atom.bonds()) {
      if (bond.descriptor() == dblBond.descriptor() ||
          !canSetDoubleBondStereo(bond)) {
        continue;
      }

      auto bondIdx = bond.getIdx();
      if (bondDirCounts[bondIdx] > 0) {
        dirSet = true;
      }
      if (firstNeighborBond == MolHandle<Mol>::noBond() ||
          bondVisitOrders[bondIdx] < firstVisitOrder) {
        if (firstNeighborBond != MolHandle<Mol>::noBond()) {
          secondNeighborBond = firstNeighborBond;
        }
        firstNeighborBond = bond.descriptor();
        firstVisitOrder = bondVisitOrders[bondIdx];
      } else {
        secondNeighborBond = bond.descriptor();
      }
    }
  };

  findNeighborBonds(atom1, firstFromAtom1Descriptor, secondFromAtom1Descriptor,
                    dir1Set);
  findNeighborBonds(atom2, firstFromAtom2Descriptor, secondFromAtom2Descriptor,
                    dir2Set);

  // Make sure we found everything we need to find.
  //   This really shouldn't be a problem, but molecules can end up in odd
  //   states; for example, allenes can end up here. Instead of checking for
  //   them explicitly, exit early in any such possible state.
  if (firstFromAtom1Descriptor == MolHandle<Mol>::noBond() ||
      firstFromAtom2Descriptor == MolHandle<Mol>::noBond()) {
    return;
  }
  const auto firstFromAtom1 = BondHandle<Mol>(mol, firstFromAtom1Descriptor);
  const auto secondFromAtom1 = BondHandle<Mol>(mol, secondFromAtom1Descriptor);
  const auto firstFromAtom2 = BondHandle<Mol>(mol, firstFromAtom2Descriptor);
  const auto secondFromAtom2 = BondHandle<Mol>(mol, secondFromAtom2Descriptor);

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
  const auto atom1Idx = atom1.getIdx();
  const auto atom2Idx = atom2.getIdx();
  auto isRingClosure = [](auto bond) {
    return bond.hasProp(common_properties::_TraversalRingClosureBond);
  };

  bool isFirstFromAtom1Flipped = [&]() {
    auto anchorIdx = firstFromAtom1.getOtherAtomIdx(atom1Idx);
    return (atomVisitOrders[atom1Idx] < atomVisitOrders[anchorIdx]) !=
           isRingClosure(firstFromAtom1);
  }();

  bool isSecondFromAtom1Flipped = [&]() {
    if (!secondFromAtom1) {
      return false;
    }
    auto anchorIdx = secondFromAtom1.getOtherAtomIdx(atom1Idx);
    return (atomVisitOrders[atom1Idx] < atomVisitOrders[anchorIdx]) !=
           isRingClosure(secondFromAtom1);
  }();

  // - firstFromAtom2 and secondFromAtom2 are considered "flipped" if
  // the anchor atom comes before the double bond end atom2 (I think
  // this always requires rings to be involved). An example of firstFromAtom2
  //  being flipped would be the C atom in "C\N=2" in C=c1s/c2n(c1=O)CCCCC\N=2

  bool isFirstFromAtom2Flipped = [&]() {
    auto anchorIdx = firstFromAtom2.getOtherAtomIdx(atom2Idx);
    return (atomVisitOrders[anchorIdx] < atomVisitOrders[atom2Idx]) !=
           isRingClosure(firstFromAtom2);
  }();

  bool isSecondFromAtom2Flipped = [&]() {
    if (!secondFromAtom2) {
      return false;
    }
    auto anchorIdx = secondFromAtom2.getOtherAtomIdx(atom2Idx);
    return (atomVisitOrders[anchorIdx] < atomVisitOrders[atom2Idx]) !=
           isRingClosure(secondFromAtom2);
  }();

  // Both directions are already set. Update accounting
  // and check if both directions on each side are set.
  // We hit this in cases with cycles like CO/C1=C/C=C\C=C/C=N\1.
  if (dir1Set && dir2Set) {
    // Check that directions on atom1 side are present and consistent
    auto atom1DirsAreConsistent = true;
    if (secondFromAtom1) {
      if (!bondDirCounts[firstFromAtom1.getIdx()]) {
        setDirectionFromNeighboringBond(
            secondFromAtom1, isSecondFromAtom1Flipped, firstFromAtom1,
            isFirstFromAtom1Flipped);
      } else if (!bondDirCounts[secondFromAtom1.getIdx()]) {
        setDirectionFromNeighboringBond(firstFromAtom1, isFirstFromAtom1Flipped,
                                        secondFromAtom1,
                                        isSecondFromAtom1Flipped);
      } else {
        atom1DirsAreConsistent = sameSideDirsAreCompatible(
            firstFromAtom1, secondFromAtom1, isFirstFromAtom1Flipped,
            isSecondFromAtom1Flipped);
      }

      bondDirCounts[secondFromAtom1.getIdx()] += 1;
      atomDirCounts[atom1Idx] += 1;
    }
    bondDirCounts[firstFromAtom1.getIdx()] += 1;
    atomDirCounts[atom1Idx] += 1;

    // Check that directions on atom2 side are present and consistent
    auto atom2DirsAreConsistent = true;
    if (secondFromAtom2) {
      if (!bondDirCounts[firstFromAtom2.getIdx()]) {
        setDirectionFromNeighboringBond(
            secondFromAtom2, isSecondFromAtom2Flipped, firstFromAtom2,
            isFirstFromAtom2Flipped);
      } else if (!bondDirCounts[secondFromAtom2.getIdx()]) {
        setDirectionFromNeighboringBond(firstFromAtom2, isFirstFromAtom2Flipped,
                                        secondFromAtom2,
                                        isSecondFromAtom2Flipped);
      } else {
        atom2DirsAreConsistent = sameSideDirsAreCompatible(
            firstFromAtom2, secondFromAtom2, isFirstFromAtom2Flipped,
            isSecondFromAtom2Flipped);
      }

      bondDirCounts[secondFromAtom2.getIdx()] += 1;
      atomDirCounts[atom2Idx] += 1;
    }
    bondDirCounts[firstFromAtom2.getIdx()] += 1;
    atomDirCounts[atom2Idx] += 1;

    // Finally, check that directions across the double bond are consistent
    // with what we see on each end of the double bond
    if (!handleDirConflictsAcrossDoubleBond(
            mol, dblBond.descriptor(), atom1.descriptor(),
            atom1DirsAreConsistent, firstFromAtom1.descriptor(),
            isFirstFromAtom1Flipped, secondFromAtom1.descriptor(),
            isSecondFromAtom1Flipped, atom2.descriptor(),
            atom2DirsAreConsistent, firstFromAtom2.descriptor(),
            isFirstFromAtom2Flipped, secondFromAtom2.descriptor(),
            isSecondFromAtom2Flipped, bondDirCounts, atomDirCounts)) {
      logInconsistentBondDirsWarning(dblBond.getIdx());
    }

    return;
  }

  bool setFromBond1 = true;
  auto atom1ControllingBond = firstFromAtom1Descriptor;
  auto atom2ControllingBond = firstFromAtom2Descriptor;
  if (!dir1Set && !dir2Set) {
    // ----------------------------------
    // nothing has touched our bonds so far, so set the
    // directions to "arbitrary" values:

    // the bond we came in on becomes ENDUPRIGHT:
    auto atom1Dir = Bond::ENDUPRIGHT;
    firstFromAtom1.setBondDir(atom1Dir);

    bondDirCounts[firstFromAtom1.getIdx()] += 1;
    atomDirCounts[atom1Idx] += 1;

  } else if (!dir2Set) {
    // at least one of the bonds on atom1 has its directionality set already:
    if (bondDirCounts[firstFromAtom1.getIdx()] > 0) {
      // The first bond's direction has been set at some earlier point:
      bondDirCounts[firstFromAtom1.getIdx()] += 1;
      atomDirCounts[atom1Idx] += 1;

      if (secondFromAtom1 && bondDirCounts[secondFromAtom1.getIdx()]) {
        // both bonds have their directionalities set, check if
        // they are compatible.
        if (!sameSideDirsAreCompatible(firstFromAtom1, secondFromAtom1,
                                       isFirstFromAtom1Flipped,
                                       isSecondFromAtom1Flipped)) {
          // If the directions are incompatible, there's nothing we can do here,
          // as we don't have a reference on the other side of the bond to help
          // us figure out which one is wrong. Just log a warning and move on.
          logInconsistentBondDirsWarning(dblBond.getIdx());
        }

        bondDirCounts[secondFromAtom1.getIdx()] += 1;
        atomDirCounts[atom1Idx] += 1;
      }
    } else {
      // the second bond must be present and setting the direction:
      CHECK_INVARIANT(secondFromAtom1, "inconsistent state");
      CHECK_INVARIANT(bondDirCounts[secondFromAtom1.getIdx()] > 0,
                      "inconsistent state");

      setDirectionFromNeighboringBond(secondFromAtom1, isSecondFromAtom1Flipped,
                                      firstFromAtom1, isFirstFromAtom1Flipped);

      // acknowledge that secondFromAtom1 is relevant for this bond,
      // and prevent removeRedundantBondDirSpecs from removing this
      // direction.
      bondDirCounts[secondFromAtom1.getIdx()] += 1;

      bondDirCounts[firstFromAtom1.getIdx()] += 1;
      atomDirCounts[atom1Idx] += 2;
      atom1ControllingBond = secondFromAtom1Descriptor;
    }
  } else {
    // dir2 has been set, and dir1 hasn't: we're dealing with a stereochem
    // specification on a ring double bond:
    setFromBond1 = false;
    // at least one of the bonds on atom2 has its directionality set already:
    if (bondDirCounts[firstFromAtom2.getIdx()] > 0) {
      // The second bond's direction has been set at some earlier point:
      bondDirCounts[firstFromAtom2.getIdx()] += 1;
      atomDirCounts[atom2Idx] += 1;

      if (secondFromAtom2 && bondDirCounts[secondFromAtom2.getIdx()]) {
        // both bonds have their directionalities set, check if
        // they are compatible.
        if (!sameSideDirsAreCompatible(firstFromAtom2, secondFromAtom2,
                                       isFirstFromAtom2Flipped,
                                       isSecondFromAtom2Flipped)) {
          // If the directions are incompatible, there's nothing we can do here,
          // as we don't have a reference on the other side of the bond to help
          // us figure out which one is wrong. Just log a warning and move on.
          logInconsistentBondDirsWarning(dblBond.getIdx());
        }

        bondDirCounts[secondFromAtom2.getIdx()] += 1;
        atomDirCounts[atom2Idx] += 1;
      }

    } else {
      // the second bond must be present and setting the direction:
      CHECK_INVARIANT(secondFromAtom2, "inconsistent state");
      CHECK_INVARIANT(bondDirCounts[secondFromAtom2.getIdx()] > 0,
                      "inconsistent state");

      setDirectionFromNeighboringBond(secondFromAtom2, isSecondFromAtom2Flipped,
                                      firstFromAtom2, isFirstFromAtom2Flipped);

      // acknowledge that secondFromAtom2 is relevant for this bond,
      // and prevent removeRedundantBondDirSpecs from removing this
      // direction.
      bondDirCounts[secondFromAtom2.getIdx()] += 1;

      bondDirCounts[firstFromAtom2.getIdx()] += 1;
      atomDirCounts[atom2Idx] += 2;
      atom2ControllingBond = secondFromAtom2Descriptor;
    }
  }  // end of the ring stereochemistry if

  // now set the directionality on the other side:
  if (setFromBond1) {
    auto isControllingAtomFlipped =
        (atom1ControllingBond == firstFromAtom1Descriptor
             ? isFirstFromAtom1Flipped
             : isSecondFromAtom1Flipped);

    auto atom2Dir = getReferenceDirection(
        mol, dblBond.descriptor(), atom1.descriptor(), atom2.descriptor(),
        atom1ControllingBond, isControllingAtomFlipped,
        firstFromAtom2.descriptor(), isFirstFromAtom2Flipped);

    firstFromAtom2.setBondDir(atom2Dir);

    bondDirCounts[firstFromAtom2.getIdx()] += 1;
    atomDirCounts[atom2Idx] += 1;
  } else {
    auto isControllingAtomFlipped =
        (atom2ControllingBond == firstFromAtom2Descriptor
             ? isFirstFromAtom2Flipped
             : isSecondFromAtom2Flipped);
    auto atom1Dir = getReferenceDirection(
        mol, dblBond.descriptor(), atom2.descriptor(), atom1.descriptor(),
        atom2ControllingBond, isControllingAtomFlipped,
        firstFromAtom1.descriptor(), isFirstFromAtom1Flipped);

    firstFromAtom1.setBondDir(atom1Dir);

    bondDirCounts[firstFromAtom1.getIdx()] += 1;
    atomDirCounts[atom1Idx] += 1;
  }

  // -----------------------------------
  //
  // Check if there are other bonds from atoms 1 and 2 that need
  // to have their directionalities set:
  ///
  if (atom1.getDegree() == 3 && secondFromAtom1) {
    if (!bondDirCounts[secondFromAtom1.getIdx()]) {
      setDirectionFromNeighboringBond(firstFromAtom1, isFirstFromAtom1Flipped,
                                      secondFromAtom1,
                                      isSecondFromAtom1Flipped);
      bondDirCounts[secondFromAtom1.getIdx()] += 1;
      atomDirCounts[atom1Idx] += 1;
    }
  }

  if (atom2.getDegree() == 3 && secondFromAtom2) {
    if (!bondDirCounts[secondFromAtom2.getIdx()]) {
      setDirectionFromNeighboringBond(firstFromAtom2, isFirstFromAtom2Flipped,
                                      secondFromAtom2,
                                      isSecondFromAtom2Flipped);
      bondDirCounts[secondFromAtom2.getIdx()] += 1;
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
  const MolHandle molecule(mol);
  using Ops = MolStackOps<typename Stack::value_type>;
  using BondRef = BondDescriptor<Mol>;
  // start by removing the current directions on single bonds
  // around double bonds. At the same time, we build a prioritized
  // queue to decide the order in which we will canonicalize bonds.

  // We want to start with bonds with the most neighboring stereo
  // bonds, and in case of ties, start with the bond that has
  // the lowest position in the molStack

  auto getNeighboringStereoBond = [&mol](auto dblBndAtom,
                                         auto nbrBnd) -> BondRef {
    auto otherAtom = nbrBnd.getOtherAtom(dblBndAtom);
    for (const auto bond : otherAtom.bonds()) {
      if (bond.descriptor() != nbrBnd.descriptor() &&
          isCanonicalizableStereoDoubleBond(mol, bond.descriptor())) {
        return bond.descriptor();
      }
    }
    return MolHandle<Mol>::noBond();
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
      return molStackComparer(
          bondVisitOrders[BondHandle<Mol>(mol, aBnd).getIdx()],
          bondVisitOrders[BondHandle<Mol>(mol, bBnd).getIdx()]);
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

    const auto bondDescriptor = Ops::bondOf(msI);
    const auto bond = BondHandle<Mol>(mol, bondDescriptor);
    Bond::BondDir dir = bond.getBondDir();
    if (dir == Bond::ENDDOWNRIGHT || dir == Bond::ENDUPRIGHT) {
      bond.setBondDir(Bond::NONE);
    }

    if (!isCanonicalizableStereoDoubleBond(mol, bondDescriptor) ||
        std::ranges::any_of(bond.getStereoAtoms(),
                            [&atomVisitOrders](const auto &atomIdx) {
                              return !atomVisitOrders[atomIdx];
                            })) {
      // not a bond that can have stereo or that needs canonicalization
      // or one of the stereo atoms has not been traversed
      bond.setStereo(Bond::STEREONONE);
      bond.clearStereoAtoms();
      continue;
    }

    auto &currentNbrs = stereoBondNbrs[bondDescriptor];
    for (const auto dblBondAtomDescriptor :
         {bond.getBeginAtom().descriptor(), bond.getEndAtom().descriptor()}) {
      const auto dblBondAtom = AtomHandle<Mol>(mol, dblBondAtomDescriptor);
      for (const auto nbrBond : dblBondAtom.bonds()) {
        if (!canHaveDirection(nbrBond)) {
          continue;
        }
        auto nbrDblBnd = getNeighboringStereoBond(dblBondAtom, nbrBond);
        if (nbrDblBnd != MolHandle<Mol>::noBond()) {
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
      return molStackComparer(
          bondVisitOrders[BondHandle<Mol>(mol, bBnd).getIdx()],
          bondVisitOrders[BondHandle<Mol>(mol, aBnd).getIdx()]);
    });

    q.emplace(bondDescriptor);
  }

  // Now that we have bonds in the order we want to handle them,
  // do the canonicalization
  std::vector<bool> seen_bonds(molecule.getNumBonds());
  while (!q.empty()) {
    const auto bond = q.top();
    q.pop();
    if (seen_bonds[BondHandle<Mol>(mol, bond).getIdx()]) {
      continue;
    }

    std::queue<BondRef> connectedBondsQ;
    connectedBondsQ.push(bond);

    while (!connectedBondsQ.empty()) {
      const auto currentBondDescriptor = connectedBondsQ.front();
      const auto currentBond = BondHandle<Mol>(mol, currentBondDescriptor);
      connectedBondsQ.pop();
      const auto currentIdx = currentBond.getIdx();
      if (seen_bonds[currentIdx] || !bondVisitOrders[currentIdx]) {
        continue;
      }
      if (!isCanonicalizableStereoDoubleBond(mol, currentBondDescriptor)) {
        currentBond.setStereo(Bond::STEREONONE);
        currentBond.clearStereoAtoms();
        seen_bonds[currentIdx] = true;
        continue;
      }

      canonicalizeDoubleBond(currentBond, bondVisitOrders, atomVisitOrders,
                             bondDirCounts, atomDirCounts);
      seen_bonds[currentIdx] = true;
      for (auto nbrStereoBnd : stereoBondNbrs[currentBondDescriptor]) {
        if (!seen_bonds[BondHandle<Mol>(mol, nbrStereoBnd).getIdx()]) {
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
template <class Mol>
unsigned int ringBondRankOffset(BondHandle<Mol> bond,
                                const std::vector<std::string> *bondSymbols,
                                unsigned int scale) {
  if (!bondSymbols) {
    return static_cast<int>(Canon::MAX_BONDTYPE - bond.getBondType()) * scale;
  }
  const std::string &symb = (*bondSymbols)[bond.getIdx()];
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
  const MolHandle molecule(mol);
  using Canon::MAX_BONDTYPE;
  using Canon::MAX_NATOMS;
  const auto atom = molecule.getAtomWithIdx(atomIdx);
  const auto rings = molecule.getRingInfo();

  colors[atomIdx] = Canon::GREY_NODE;

  // ---------------------
  //
  //  Build the list of possible destinations from here
  //
  // ---------------------
  std::vector<std::tuple<int, int, BondDescriptor<Mol>>> possibles;
  possibles.reserve(atom.getDegree());

  for (const auto theBond : atom.bonds()) {
    const auto bondIdx = theBond.getIdx();
    if (bondsInPlay && !(*bondsInPlay)[bondIdx]) {
      continue;
    }
    if (inBondIdx < 0 || bondIdx != static_cast<unsigned int>(inBondIdx)) {
      int otherIdx = theBond.getOtherAtomIdx(atomIdx);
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
          rank += ringBondRankOffset(theBond, bondSymbols, MAX_NATOMS);
        } else if (rings->numBondRings(bondIdx)) {
          rank +=
              ringBondRankOffset(theBond, bondSymbols, MAX_NATOMS * MAX_NATOMS);
        }
      } else {
        // randomize the rank
        rank = getRandomGenerator()();
      }
      possibles.emplace_back(rank, otherIdx, theBond.descriptor());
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
    const auto bond = BondHandle<Mol>(mol, std::get<2>(possible));
    switch (colors[possibleIdx]) {
      case Canon::WHITE_NODE:
        // -----
        // we haven't seen this node at all before, traverse
        // -----
        dfsFindCycles(mol, possibleIdx, bond.getIdx(), colors, ranks,
                      atomRingClosures, bondsInPlay, bondSymbols, doRandom);
        break;
      case Canon::GREY_NODE:
        // -----
        // we've seen this, but haven't finished it (we're finishing a ring)
        // -----
        atomRingClosures[possibleIdx].push_back(bond.getIdx());
        atomRingClosures[atomIdx].push_back(bond.getIdx());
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
  const MolHandle molecule(mol);
  using Ops = MolStackOps<typename Stack::value_type>;
  using Canon::MAX_NATOMS;
  const auto atom = molecule.getAtomWithIdx(atomIdx);
  const auto rings = molecule.getRingInfo();
  boost::dynamic_bitset<> seenFromHere(molecule.getNumAtoms());

  seenFromHere.set(atomIdx);
  molStack.push_back(Ops::atom(atom.descriptor()));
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
      const auto bond = molecule.getBondWithIdx(bIdx);
      seenFromHere.set(bond.getOtherAtomIdx(atomIdx));
      unsigned int ringIdx = std::numeric_limits<unsigned int>::max();
      if (bond.getPropIfPresent(common_properties::_TraversalRingClosureBond,
                                ringIdx)) {
        // this is end of the ring closure
        // we can just pull the ring index from the bond itself:
        molStack.push_back(Ops::bond(bond.descriptor(), atomIdx));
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
        bond.setProp(common_properties::_TraversalRingClosureBond,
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
  std::vector<std::tuple<int, int, BondDescriptor<Mol>>> possibles;
  possibles.reserve(atom.getDegree());
  for (const auto theBond : atom.bonds()) {
    const auto bondIdx = theBond.getIdx();
    if (bondsInPlay && !(*bondsInPlay)[bondIdx]) {
      continue;
    }
    if (inBondIdx < 0 || bondIdx != static_cast<unsigned int>(inBondIdx)) {
      int otherIdx = theBond.getOtherAtomIdx(atomIdx);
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
          rank +=
              ringBondRankOffset(theBond, bondSymbols, MAX_NATOMS * MAX_NATOMS);
        }
      } else {
        // randomize the rank
        rank = getRandomGenerator()();
      }

      possibles.emplace_back(rank, otherIdx, theBond.descriptor());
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
    const auto bond = BondHandle<Mol>(mol, std::get<2>(*possiblesIt));
    const auto bondIdx = bond.getIdx();
    // ww might have some residual data from earlier calls, clean that up:
    molecule.getAtomWithIdx(possibleIdx)
        .clearProp(common_properties::_TraversalBondIndexOrder);
    travList.push_back(bondIdx);
    if (possiblesIt + 1 != possibles.end()) {
      // we're branching
      molStack.push_back(
          Ops::branch("(", rdcast<int>(possiblesIt - possibles.begin())));
    }
    molStack.push_back(Ops::bond(bond.descriptor(), atomIdx));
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
  const MolHandle molecule(mol);
  PRECONDITION(colors.size() >= molecule.getNumAtoms(), "vector too small");
  PRECONDITION(ranks.size() >= molecule.getNumAtoms(), "vector too small");
  PRECONDITION(atomRingClosures.size() >= molecule.getNumAtoms(),
               "vector too small");
  PRECONDITION(atomTraversalBondOrder.size() >= molecule.getNumAtoms(),
               "vector too small");
  PRECONDITION(!bondsInPlay || bondsInPlay->size() >= molecule.getNumBonds(),
               "bondsInPlay too small");
  PRECONDITION(!bondSymbols || bondSymbols->size() >= molecule.getNumBonds(),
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

template <class Mol>
void clearBondDirs(BondHandle<Mol> refBond, AtomHandle<Mol> fromAtom,
                   std::vector<int8_t> &bondDirCounts,
                   std::vector<int8_t> &atomDirCounts) {
  PRECONDITION(bondDirCounts.size() >= MolHandle(refBond.mol()).getNumBonds(),
               "bad dirCount size");

  auto clearDirection = [&atomDirCounts, &bondDirCounts](
                            BondHandle<Mol> bond, AtomHandle<Mol> fromAtom) {
    const auto bondIdx = bond.getIdx();
    --bondDirCounts[bondIdx];
    if (!bondDirCounts[bondIdx]) {
      bond.setBondDir(Bond::NONE);
      const auto fromIdx = fromAtom.getIdx();
      --atomDirCounts[fromIdx];
      if (auto otherIdx = bond.getOtherAtomIdx(fromIdx);
          atomDirCounts[otherIdx]) {
        --atomDirCounts[otherIdx];
      }
    }
  };

  const auto refIdx = refBond.getIdx();
  for (const auto oBond : fromAtom.bonds()) {
    if (oBond.descriptor() != refBond.descriptor() && canHaveDirection(oBond)) {
      if ((bondDirCounts[oBond.getIdx()] >= bondDirCounts[refIdx]) &&
          atomDirCounts[oBond.getBeginAtomIdx()] != 1 &&
          atomDirCounts[oBond.getEndAtomIdx()] != 1) {
        clearDirection(oBond, fromAtom);
      } else if (atomDirCounts[refBond.getBeginAtomIdx()] != 1 &&
                 atomDirCounts[refBond.getEndAtomIdx()] != 1) {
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
  const MolHandle molecule(mol);
  using Ops = MolStackOps<typename Stack::value_type>;
  PRECONDITION(bondDirCounts.size() >= molecule.getNumBonds(),
               "bad dirCount size");

  for (auto &msI : molStack) {
    if (msI.type != Canon::MOL_STACK_BOND) {
      continue;
    }

    const auto stackBond = BondHandle<Mol>(mol, Ops::bondOf(msI));
    if (stackBond.getBondType() != Bond::DOUBLE ||
        stackBond.getStereo() > Bond::STEREOANY) {
      continue;
    }

    auto firstAtom = stackBond.getBeginAtom();
    auto secondAtom = stackBond.getEndAtom();
    if (firstAtom.getDegree() == 1 || secondAtom.getDegree() == 1) {
      // One side of the bond does not have any neighbors. There's no way for
      // this double bond to have stereo!
      continue;
    }

    std::vector<BondDescriptor<Mol>> removalCandidates;

    // Look at the first side of the non-stereo double bond

    for (const auto bond : firstAtom.bonds()) {
      if (bondDirCounts[bond.getIdx()]) {
        removalCandidates.push_back(bond.descriptor());
      }
    }
    if (removalCandidates.empty()) {
      // No bonds with direction on this side, so this non-stereo
      // bond won't be coerced into stereo.
      continue;
    }

    if (atomDirCounts[firstAtom.getIdx()]) {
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
    for (const auto bond : secondAtom.bonds()) {
      if (bondDirCounts[bond.getIdx()]) {
        removalCandidates.push_back(bond.descriptor());
        ++candidatesOnSecondEnd;
      }
    }

    if (candidatesOnSecondEnd == 0) {
      // No bonds with direction on this side, so this non-stereo
      // bond won't be coerced into stereo.
      continue;
    }

    if (atomDirCounts[secondAtom.getIdx()]) {
      // If we got here, and can't remove bonds on this side, this probably
      // means there's nothing we can do, and this bond will be coerced
      // into stereo.
      continue;
    }

    // Sort by position in the molStack, prefer the bond closest to the start
    std::ranges::sort(removalCandidates, [&mol, &bondVisitOrders](
                                             const auto &a, const auto &b) {
      return bondVisitOrders[BondHandle<Mol>(mol, a).getIdx()] <
             bondVisitOrders[BondHandle<Mol>(mol, b).getIdx()];
    });

    for (auto candidateDescriptor : removalCandidates) {
      const auto candidateBond = BondHandle<Mol>(mol, candidateDescriptor);
      auto otherAtom = AtomHandle<Mol>(mol, molecule.noAtom());
      if (candidateBond.getBeginAtom().descriptor() == firstAtom.descriptor() ||
          candidateBond.getEndAtom().descriptor() == firstAtom.descriptor()) {
        otherAtom = candidateBond.getOtherAtom(firstAtom);
      } else if (candidateBond.getBeginAtom().descriptor() ==
                     secondAtom.descriptor() ||
                 candidateBond.getEndAtom().descriptor() ==
                     secondAtom.descriptor()) {
        otherAtom = candidateBond.getOtherAtom(secondAtom);
      } else {
        CHECK_INVARIANT(false, "inconsistent bond ends");
      }

      // to be able to remove the bond, the "other end", the atom that
      // is part of a stereo double bond, must have 2 directions, so that
      // that bond keeps stereo even if we remove one of the directions.
      const auto otherIdx = otherAtom.getIdx();
      if (atomDirCounts[otherIdx] == 2) {
        bondDirCounts[candidateBond.getIdx()] = 0;
        candidateBond.setBondDir(Bond::NONE);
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
  const MolHandle molecule(mol);
  using Ops = MolStackOps<typename Stack::value_type>;
  PRECONDITION(bondDirCounts.size() >= molecule.getNumBonds(),
               "bad dirCount size");

  auto clearBondDirsFromAtom = [&mol, &bondDirCounts, &atomDirCounts](
                                   auto tBondDescriptor, auto atomDescriptor) {
    const auto tBond = BondHandle<Mol>(mol, tBondDescriptor);
    const auto atom = AtomHandle<Mol>(mol, atomDescriptor);
    if (atomDirCounts[atom.getIdx()] < 2) {
      // if atom doesn't have 2 directional bonds, even if is a double
      // bond end, it won't have a redundant bond direction we can remove
      // so no point in checking further.
      return;
    }

    for (const auto bond : atom.bonds()) {
      if (bond.descriptor() != tBond.descriptor() &&
          bond.getBondType() == Bond::DOUBLE &&
          bond.getStereo() > Bond::STEREOANY) {
        clearBondDirs(tBond, atom, bondDirCounts, atomDirCounts);
        return;
      }
    }
  };

  // find bonds that have directions indicated that are redundant:
  for (auto &msI : molStack) {
    if (msI.type != Canon::MOL_STACK_BOND) {
      continue;
    }
    const auto tBond = BondHandle<Mol>(mol, Ops::bondOf(msI));
    const auto canonBeginAtom = molecule.getAtomWithIdx(msI.number);
    const auto canonEndAtom =
        molecule.getAtomWithIdx(tBond.getOtherAtomIdx(msI.number));
    if (canHaveDirection(tBond) && bondDirCounts[tBond.getIdx()]) {
      clearBondDirsFromAtom(tBond.descriptor(), canonBeginAtom.descriptor());
      clearBondDirsFromAtom(tBond.descriptor(), canonEndAtom.descriptor());
    } else if (tBond.getBondDir() != Bond::NONE) {
      // we aren't supposed to have a direction set, but we do:
      tBond.setBondDir(Bond::NONE);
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
  const MolHandle molecule(mol);
  using Ops = MolStackOps<typename Stack::value_type>;
  PRECONDITION(colors.size() >= molecule.getNumAtoms(), "vector too small");
  PRECONDITION(ranks.size() >= molecule.getNumAtoms(), "vector too small");
  PRECONDITION(!atomsInPlay || atomsInPlay->size() >= molecule.getNumAtoms(),
               "atomsInPlay too small");
  PRECONDITION(!bondsInPlay || bondsInPlay->size() >= molecule.getNumBonds(),
               "bondsInPlay too small");
  PRECONDITION(!bondSymbols || bondSymbols->size() >= molecule.getNumBonds(),
               "bondSymbols too small");
  unsigned int nAtoms = molecule.getNumAtoms();

  // make sure that we've done the stereo perception:
  if (!molecule.isStereochemDone()) {
    molecule.assignStereochemistry(false);
  }

  // we need ring information; make sure findSSSR has been called before
  // if not call now
  // NOTE: if called from the SMARTS code, the ring info will be set to SSSR,
  // but no ring infor in actually set
  if (!molecule.getRingInfo()->isSymmSssr()) {
    molecule.findSSSR();
  }
  molecule.getAtomWithIdx(atomIdx).setProp(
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
    for (const auto atom : molecule.atoms()) {
      const auto idx = atom.getIdx();
      if (atomsInPlay && !(*atomsInPlay)[idx]) {
        continue;
      }
      if (atom.getChiralTag() != Atom::CHI_UNSPECIFIED) {
        // check if all of this atom's bonds are in play
        for (const auto bnd : atom.bonds()) {
          if (bondsInPlay && !(*bondsInPlay)[bnd.getIdx()]) {
            atom.setProp(common_properties::_brokenChirality, true, false);
            break;
          }
        }
        if (atom.hasProp(common_properties::_brokenChirality)) {
          continue;
        }

        // Extra check needed if/when @AL1/@AL2 supported
        if (FindStereo::isAtomPotentialTetrahedralCenter(
                mol, *molecule.getRingInfo(), atom.descriptor()) ||
            atom.hasNonTetrahedralStereo()) {
          int perm = 0;
          if (atom.hasNonTetrahedralStereo()) {
            atom.signedChiralPermutationIfPresent(perm);
          }

          const unsigned int firstIdx =
              AtomHandle<Mol>(mol, Ops::atomOf(*molStack.begin())).getIdx();
          const bool firstInPart = idx == firstIdx;

          // Check if the atom can be chiral, and if chirality needs inversion
          const INT_LIST &trueOrder = atomTraversalBondOrder[idx];

          // We have to make sure that trueOrder contains all the
          // bonds, even if they won't be written to the SMILES
          int nSwaps = 0;
          if (trueOrder.size() < atom.getDegree()) {
            INT_LIST tOrder = trueOrder;
            for (const auto bnd : atom.bonds()) {
              int bndIdx = bnd.getIdx();
              if (std::find(trueOrder.begin(), trueOrder.end(), bndIdx) ==
                  trueOrder.end()) {
                tOrder.push_back(bndIdx);
              }
            }
            if (!perm) {
              nSwaps = atom.getPerturbationOrder(tOrder);
            } else {
              insertImplicitNbors(tOrder, atom.getChiralTag(), firstInPart);
              perm = atom.getChiralPermutation(tOrder);
            }
          } else {
            if (!perm) {
              nSwaps = atom.getPerturbationOrder(trueOrder);
            } else {
              INT_LIST tOrder = trueOrder;
              insertImplicitNbors(tOrder, atom.getChiralTag(), firstInPart);
              perm = atom.getChiralPermutation(tOrder);
            }
          }

          // in future this should be moved up and simplified, there should not
          // be an option to not do chiral inversions
          if (doChiralInversions && CanonTraversal::chiralAtomNeedsTagInversion(
                                        mol, atom.descriptor(), firstInPart,
                                        atomRingClosures[idx].size())) {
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

  std::vector<unsigned int> atomVisitOrders(molecule.getNumAtoms(), 0);
  std::vector<unsigned int> bondVisitOrders(molecule.getNumBonds(), 0);

  unsigned int pos =
      1;  // start at 1 since we use 0 to detect unvisited atoms/bonds
  for (const auto &msI : molStack) {
    if (msI.type == Canon::MOL_STACK_ATOM) {
      atomVisitOrders[AtomHandle<Mol>(mol, Ops::atomOf(msI)).getIdx()] = pos;
    } else if (msI.type == Canon::MOL_STACK_BOND) {
      const auto bond = BondHandle<Mol>(mol, Ops::bondOf(msI));
      bondVisitOrders[bond.getIdx()] = pos;
      auto dir = bond.getBondDir();
      if (dir == Bond::ENDDOWNRIGHT || dir == Bond::ENDUPRIGHT) {
        bond.setBondDir(Bond::NONE);
      }
    }
    ++pos;
  }

  std::vector<int8_t> bondDirCounts(molecule.getNumBonds(), 0);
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
      const auto atom = AtomHandle<Mol>(mol, Ops::atomOf(msI));
      if (atom.getChiralTag() == Atom::CHI_UNSPECIFIED ||
          atom.hasProp(common_properties::_brokenChirality)) {
        continue;
      }
      const auto idx = atom.getIdx();
      INT_VECT ringStereoAtoms;
      size_t sgidx = 0;
      if (atom.getPropIfPresent(common_properties::_ringStereoAtoms,
                                ringStereoAtoms)) {
        // FIX: handle stereogroups here too
        if (!ringStereoChemAdjusted[idx]) {
          atom.setChiralTag(Atom::CHI_TETRAHEDRAL_CCW);
          ringStereoChemAdjusted.set(idx);
        }
        for (auto nbrV : ringStereoAtoms) {
          int nbrIdx = abs(nbrV) - 1;
          // Adjust the chirality flag of the ring stereo atoms according to
          // the first one
          if (!ringStereoChemAdjusted[nbrIdx] &&
              atomVisitOrders[nbrIdx] > atomVisitOrders[idx]) {
            const auto nbr = molecule.getAtomWithIdx(nbrIdx);
            nbr.setChiralTag(atom.getChiralTag());
            if (nbrV < 0) {
              nbr.invertChirality();
            }
            // Odd number of swaps for first chiral ring atom --> needs to be
            // swapped but we want to retain chirality
            if (numSwapsChiralAtoms[idx]) {
              // Odd number of swaps for chiral ring neighbor --> needs to be
              // swapped but we want to retain chirality
              if (!numSwapsChiralAtoms[nbrIdx]) {
                nbr.invertChirality();
              }
            }
            // Even number of swaps for first chiral ring atom --> don't need
            // to be swapped
            else {
              // Odd number of swaps for chiral ring neighbor --> needs to be
              // swapped
              if (numSwapsChiralAtoms[nbrIdx]) {
                nbr.invertChirality();
              }
            }
            ringStereoChemAdjusted.set(nbrIdx);
          }
        }
      } else if (atom.getPropIfPresent("_stereoGroup", sgidx) &&
                 molecule.numStereoGroups() > sgidx) {
        // make sure that the reference atom in the stereogroup is CCW
        bool swapIt = atom.getChiralTag() == Atom::CHI_TETRAHEDRAL_CW;
        if (swapIt) {
          atom.invertChirality();
        }
        if (swapIt || numSwapsChiralAtoms[idx]) {
          for (const auto at : molecule.stereoGroupAtoms(sgidx)) {
            if (at == atom.descriptor()) {
              continue;
            }
            AtomHandle<Mol>(mol, at).invertChirality();
          }
        }

      } else {
        if (atom.getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ||
            atom.getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW) {
          if ((numSwapsChiralAtoms[idx])) {
            atom.invertChirality();
          }
        } else if (atomPermutationIndices[idx]) {
          atom.setSignedChiralPermutation(atomPermutationIndices[idx]);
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
  const MolHandle molecule(mol);
  boost::dynamic_bitset<> atomsInPlay(molecule.getNumAtoms());
  if (!bondsInPlay) {
    // if we weren't given a bondsInPlay, then all bonds are in play, so we need
    // to set both those and the atomsInPlay here:
    atomsInPlay.set();
  } else {
    for (const auto bnd : molecule.bonds()) {
      if ((*bondsInPlay)[bnd.getIdx()]) {
        atomsInPlay.set(bnd.getBeginAtomIdx());
        atomsInPlay.set(bnd.getEndAtomIdx());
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
  const MolHandle molecule(mol);
  const unsigned int numGroups = molecule.numStereoGroups();
  auto newGroups = molecule.newStereoGroups();
  size_t numNewGroups = 0;
  for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
    const auto groupType = molecule.stereoGroupType(groupIdx);
    if (groupType == StereoGroupType::STEREO_ABSOLUTE) {
      molecule.copyStereoGroup(groupIdx, newGroups);
      ++numNewGroups;
      continue;
    }

    const auto &groupAtoms = molecule.stereoGroupAtoms(groupIdx);
    std::vector<AtomDescriptor<Mol>> sgAtoms(groupAtoms.begin(),
                                             groupAtoms.end());
    std::sort(sgAtoms.begin(), sgAtoms.end(),
              [&mol, &atomRanks](const auto at1, const auto at2) {
                return atomRanks.at(AtomHandle<Mol>(mol, at1).getIdx()) <
                       atomRanks.at(AtomHandle<Mol>(mol, at2).getIdx());
              });

    // a bond sorts by its higher-ranked atom, then by its lower-ranked one
    const auto &groupBonds = molecule.stereoGroupBonds(groupIdx);
    std::vector<BondDescriptor<Mol>> sgBonds(groupBonds.begin(),
                                             groupBonds.end());
    std::sort(
        sgBonds.begin(), sgBonds.end(),
        [&mol, &atomRanks](const auto bd1Descriptor, const auto bd2Descriptor) {
          const auto bd1 = BondHandle<Mol>(mol, bd1Descriptor);
          const auto bd2 = BondHandle<Mol>(mol, bd2Descriptor);
          unsigned int bd1at1 = atomRanks.at(bd1.getBeginAtomIdx());
          unsigned int bd1at2 = atomRanks.at(bd1.getEndAtomIdx());
          unsigned int bd2at1 = atomRanks.at(bd2.getBeginAtomIdx());
          unsigned int bd2at2 = atomRanks.at(bd2.getEndAtomIdx());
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
      foundRefState = AtomHandle<Mol>(mol, sgAtoms.front()).getChiralTag();
    } else if (!sgBonds.empty()) {
      foundRefState = BondHandle<Mol>(mol, sgBonds.front()).getStereo() ==
                              Bond::STEREOATROPCCW
                          ? Atom::ChiralType::CHI_TETRAHEDRAL_CCW
                          : Atom::ChiralType::CHI_TETRAHEDRAL_CW;
    }
    if (foundRefState != Atom::ChiralType::CHI_TETRAHEDRAL_CCW) {
      for (const auto atom : sgAtoms) {
        AtomHandle<Mol>(mol, atom).invertChirality();
      }
      for (const auto bondDescriptor : sgBonds) {
        const auto bond = BondHandle<Mol>(mol, bondDescriptor);
        const auto stereo = bond.getStereo();
        if (stereo == Bond::STEREOATROPCW) {
          bond.setStereo(Bond::STEREOATROPCCW);
        } else if (stereo == Bond::STEREOATROPCCW) {
          bond.setStereo(Bond::STEREOATROPCW);
        }
      }
    }

    if (!sgAtoms.empty()) {
      AtomHandle<Mol>(mol, sgAtoms.front())
          .setProp("_stereoGroup", numNewGroups, true);
    }
    MolHandle<Mol>::addStereoGroup(newGroups, groupType, std::move(sgAtoms),
                                   std::move(sgBonds));
    ++numNewGroups;
  }
  molecule.setStereoGroups(std::move(newGroups));
}
}  // namespace
}  // namespace RDKit::Shared::CanonTraversal

#endif
