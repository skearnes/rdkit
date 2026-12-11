//
//  Copyright (C) 2004-2024 Greg Landrum, Tad Hurst/CDD, and other RDKit
//  contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/WedgeBonds.h
//! The bodies of Chirality::pickBondsToWedge, the atropisomer wedging it
//! runs, Chirality::reapplyMolBlockWedging, and the helpers they call, as
//! templates over the molecule type. WedgeBonds.cpp, Atropisomers.cpp, and
//! Chirality.cpp build them for v1's molecules; each includes its handle
//! specializations first. A conformer is a ConfRef the molecule handle reads,
//! which may name none.
//!
//! pickBondsToWedge and the atropisomer wedging set bond directions, swap the
//! atoms of the bonds they wedge, and find rings, so they take a molecule
//! they may edit. v1's entry points take a const molecule and cast it
//! (TODO(skearnes/rdkit#104)).
#ifndef RD_SHARED_WEDGEBONDS_H
#define RD_SHARED_WEDGEBONDS_H

#include <Geometry/point.h>
#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Rings.h>
#include <GraphMol/Shared/Atropisomers.h>
#include <GraphMol/Shared/FindStereo.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <climits>
#include <cmath>
#include <list>
#include <map>
#include <memory>
#include <numeric>
#include <ranges>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

namespace RDKit::Shared::Wedging {
using BondDir = Bond::BondDir;
using WedgeInfoMap = std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>>;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol, class BondRef>
bool canHaveDirection(const Mol &mol, BondRef bond) {
  const auto bondType = BondHandle<const Mol>(mol, bond).getBondType();
  return bondType == Bond::SINGLE || bondType == Bond::AROMATIC;
}

//! The body of Chirality::detail::hasUnknownStereoAnnotation.
template <class Mol, class BondRef>
bool hasUnknownStereoAnnotation(const Mol &mol, BondRef bondRef) {
  const BondHandle<const Mol> bond(mol, bondRef);
  int hasWigglyBond = 0;
  return bond.getBondDir() == BondDir::UNKNOWN ||
         (bond.getPropIfPresent(common_properties::_UnknownStereo,
                                hasWigglyBond) &&
          hasWigglyBond);
}

//! The body of Chirality::detail::isWigglyBond.
template <class Mol, class BondRef>
bool isWigglyBond(const Mol &mol, BondRef bondRef, unsigned int atomIdx) {
  const BondHandle<const Mol> bond(mol, bondRef);
  return bond.getBeginAtomIdx() == atomIdx &&
         bond.getBondType() == Bond::BondType::SINGLE &&
         hasUnknownStereoAnnotation(mol, bond.descriptor());
}

//! The body of MolOps::clearDirFlags.
template <class Mol>
void clearDirFlags(Mol &mol, bool onlyWedgeTypeBondDirs) {
  const MolHandle molecule(mol);
  for (auto bond : molecule.bonds()) {
    const auto dir = bond.getBondDir();
    if (dir == BondDir::UNKNOWN || dir == BondDir::EITHERDOUBLE) {
      bond.setProp(common_properties::_UnknownStereo, 1, false);
    }

    if (onlyWedgeTypeBondDirs == false ||
        (dir != BondDir::ENDDOWNRIGHT && dir != BondDir::ENDUPRIGHT)) {
      bond.setBondDir(BondDir::NONE);
    }
  }
}

template <class Mol, class AtomRef>
std::tuple<unsigned int, unsigned int, unsigned int> getDoubleBondPresence(
    const Mol &mol, AtomRef atom) {
  unsigned int hasDouble = 0;
  unsigned int hasKnownDouble = 0;
  unsigned int hasAnyDouble = 0;
  for (const auto bond : AtomHandle<const Mol>(mol, atom).bonds()) {
    if (bond.getBondType() == Bond::BondType::DOUBLE) {
      ++hasDouble;
      const auto stereo = bond.getStereo();
      if (stereo == Bond::BondStereo::STEREOANY) {
        ++hasAnyDouble;
      } else if (stereo > Bond::BondStereo::STEREOANY) {
        ++hasKnownDouble;
      }
    }
  }
  return std::make_tuple(hasDouble, hasKnownDouble, hasAnyDouble);
}

struct RingSystemInfo {
  RDGeom::Point3D center;
  bool hasBridgeWithInteriorAtom = false;
  std::vector<unsigned int> ringIndices;
};

// RingInfo identifies rings that share at least one bond, but it does not
// distinguish a single fused bond from a longer shared path. Return true when
// two rings share adjacent bonds: their common atom is an interior bridge atom.
template <class Mol>
bool ringsSharePathWithInteriorAtom(const Mol &mol,
                                    std::span<const int> firstRing,
                                    std::span<const int> secondRing) {
  const MolHandle molecule(mol);
  // Count only bonds that belong to both rings. Two such bonds incident on the
  // same atom are consecutive and make that atom interior to the shared path.
  std::vector<unsigned int> numIncidentSharedBonds(molecule.getNumAtoms());
  for (const auto bondIdx : firstRing) {
    if (std::find(secondRing.begin(), secondRing.end(), bondIdx) ==
        secondRing.end()) {
      continue;
    }
    const auto bond = molecule.getBondWithIdx(bondIdx);
    if (++numIncidentSharedBonds[bond.getBeginAtomIdx()] > 1 ||
        ++numIncidentSharedBonds[bond.getEndAtomIdx()] > 1) {
      return true;
    }
  }
  return false;
}

// Return all rings in the fused component containing bondIdx.
inline std::vector<unsigned int> getFusedRingSystem(RingInfo &ringInfo,
                                                    unsigned int bondIdx) {
  VECT_INT_VECT bondRings;
  for (const auto ring : ringInfo.bondRings()) {
    bondRings.emplace_back(ring.begin(), ring.end());
  }
  // all rings containing bondIdx are in the same system
  const auto ringIdx = ringInfo.bondMembers(bondIdx).front();
  for (const auto &fused : RingUtils::findFusedRingSystems(bondRings)) {
    if (std::ranges::find(fused, ringIdx) != fused.end()) {
      return {fused.begin(), fused.end()};
    }
  }
  return {};
}

template <class Mol>
bool ringSystemHasBridgeWithInteriorAtom(
    const Mol &mol, RingInfo &ringInfo,
    const std::vector<unsigned int> &ringIndices) {
  const auto bondRings = ringInfo.bondRings();
  for (const auto ringIdx : ringIndices) {
    // fusedRingNeighbors() is lazy and cached by RingInfo. Checking only those
    // pairs avoids repeating RingInfo's fused-ring discovery here.
    for (const auto neighborIdx : ringInfo.fusedRingNeighbors(ringIdx)) {
      if (neighborIdx <= ringIdx) {
        continue;  // inspect each pair once
      }
      if (ringsSharePathWithInteriorAtom(mol, bondRings[ringIdx],
                                         bondRings[neighborIdx])) {
        return true;
      }
    }
  }
  return false;
}

template <class Mol, class ConfRef>
RDGeom::Point3D getRingSystemCenter(
    const Mol &mol, const RingInfo &ringInfo,
    const std::vector<unsigned int> &ringIndices, ConfRef conf) {
  const MolHandle molecule(mol);
  // An atom shared by multiple rings contributes only once to the center.
  boost::dynamic_bitset<> ringAtoms(molecule.getNumAtoms());
  const auto atomRings = ringInfo.atomRings();
  for (const auto ringIdx : ringIndices) {
    for (const auto atomIdx : atomRings[ringIdx]) {
      ringAtoms.set(atomIdx);
    }
  }
  CHECK_INVARIANT(ringAtoms.any(), "a ring system must contain atoms");

  RDGeom::Point3D center;
  for (auto atomIdx = ringAtoms.find_first();
       atomIdx != boost::dynamic_bitset<>::npos;
       atomIdx = ringAtoms.find_next(atomIdx)) {
    auto pos = molecule.conformerAtomPos(conf, atomIdx);
    pos.z = 0.0;
    center += pos;
  }
  return center / static_cast<double>(ringAtoms.count());
}

// Collect the geometric and topological properties used to rank wedge bonds
// in the connected ring system containing bondIdx.
template <class Mol, class ConfRef>
RingSystemInfo getRingSystemInfo(Mol &mol, unsigned int bondIdx, ConfRef conf) {
  const MolHandle molecule(mol);
  PRECONDITION(molecule.hasConformer(conf) && !molecule.conformerIs3D(conf),
               "a 2D conformer is required");
  auto ringInfo = molecule.getRingInfo();
  PRECONDITION(ringInfo->numBondRings(bondIdx), "bond is not in a ring");

  auto ringIndices = getFusedRingSystem(*ringInfo, bondIdx);
  const auto hasBridgeWithInteriorAtom =
      ringSystemHasBridgeWithInteriorAtom(mol, *ringInfo, ringIndices);
  if (!hasBridgeWithInteriorAtom) {
    // The center is only used to rank inner bonds in bridged systems.
    return {{}, false, std::move(ringIndices)};
  }
  return {getRingSystemCenter(mol, *ringInfo, ringIndices, conf), true,
          std::move(ringIndices)};
}

template <class Mol, class ConfRef>
double bondMidpointDistanceToPoint(const Mol &mol, unsigned int bondIdx,
                                   ConfRef conf, const RDGeom::Point3D &point) {
  const MolHandle molecule(mol);
  const auto bond = molecule.getBondWithIdx(bondIdx);
  auto midpoint = (molecule.conformerAtomPos(conf, bond.getBeginAtomIdx()) +
                   molecule.conformerAtomPos(conf, bond.getEndAtomIdx())) /
                  2.0;
  midpoint.z = 0.0;
  return (midpoint - point).lengthSq();
}

struct WedgeCandidate {
  bool isRingBond;
  bool isInBridgedRingSystem;
  double distanceToRingCenter;
  int score;
  int bondIdx;
};

//! The body of Chirality::detail::countChiralNbrs.
template <class Mol>
std::pair<bool, INT_VECT> countChiralNbrs(const Mol &mol, int noNbrs) {
  const MolHandle molecule(mol);
  INT_VECT nChiralNbrs(molecule.getNumAtoms(), noNbrs);

  const auto isTetrahedral = [](Atom::ChiralType tag) {
    return tag == Atom::CHI_TETRAHEDRAL_CW || tag == Atom::CHI_TETRAHEDRAL_CCW;
  };
  // start by looking for bonds that are already wedged
  for (const auto bond : molecule.bonds()) {
    const auto dir = bond.getBondDir();
    if (dir == Bond::BEGINWEDGE || dir == Bond::BEGINDASH ||
        dir == Bond::UNKNOWN) {
      // wiggly bonds are claimed up front in pickBondsToWedge(), so one can
      // never become the wedge of the stereocenter at its wide end. Counting
      // it as that atom's wedge would leave the atom with none at all.
      if (isTetrahedral(bond.getBeginAtom().getChiralTag())) {
        nChiralNbrs[bond.getBeginAtomIdx()] = noNbrs + 1;
      } else if (dir != Bond::UNKNOWN &&
                 isTetrahedral(bond.getEndAtom().getChiralTag())) {
        nChiralNbrs[bond.getEndAtomIdx()] = noNbrs + 1;
      }
    }
  }

  // now rank atoms by the number of chiral neighbors or Hs they have:
  bool chiNbrs = false;
  for (const auto at : molecule.atoms()) {
    const auto atIdx = at.getIdx();
    if (nChiralNbrs[atIdx] > noNbrs) {
      continue;
    }
    if (!isTetrahedral(at.getChiralTag())) {
      continue;
    }
    nChiralNbrs[atIdx] = 0;
    chiNbrs = true;
    for (const auto nat : at.neighbors()) {
      if (nat.getAtomicNum() == 1) {
        // special case: it's an H... we weight these especially high:
        nChiralNbrs[atIdx] -= 10;
        continue;
      }
      if (!isTetrahedral(nat.getChiralTag())) {
        continue;
      }
      nChiralNbrs[atIdx] -= 1;
    }
  }
  return std::make_pair(chiNbrs, nChiralNbrs);
}

//! The body of Chirality::detail::determineBondWedgeState for a wedge drawn
//! from atom \c fromAtomIdx.
template <class Mol, class BondRef, class ConfRef>
BondDir determineBondWedgeState(const Mol &mol, BondRef bondRef,
                                unsigned int fromAtomIdx, ConfRef conf) {
  const MolHandle molecule(mol);
  const BondHandle<const Mol> bond(mol, bondRef);
  PRECONDITION(bond.getBondType() == Bond::SINGLE,
               "bad bond order for wedging");

  auto res = bond.getBondDir();
  if (!molecule.hasConformer(conf)) {
    return res;
  }

  auto atom = bond.getBeginAtom();
  auto bondAtom = bond.getEndAtom();
  if (bond.getBeginAtomIdx() != fromAtomIdx) {
    std::swap(atom, bondAtom);
  }
  const auto atomIdx = atom.getIdx();

  auto chiralType = atom.getChiralTag();
  TEST_ASSERT(chiralType == Atom::CHI_TETRAHEDRAL_CW ||
              chiralType == Atom::CHI_TETRAHEDRAL_CCW);

  // if we got this far, we really need to think about it:
  std::list<int> neighborBondIndices;
  std::list<double> neighborBondAngles;
  auto centerLoc = molecule.conformerAtomPos(conf, atomIdx);
  auto tmpPt = molecule.conformerAtomPos(conf, bondAtom.getIdx());
  centerLoc.z = 0.0;
  tmpPt.z = 0.0;

  RDGeom::Point3D refVect;
  try {
    refVect = centerLoc.directionVector(tmpPt);
  } catch (const std::runtime_error &) {
    // we have a problem with the reference bond;
    // it's probably that the center and the tmp atom overlap
    return res;
  }

  neighborBondIndices.push_back(bond.getIdx());
  neighborBondAngles.push_back(0.0);
  for (const auto nbrBond : atom.bonds()) {
    if (nbrBond != bond) {
      tmpPt = molecule.conformerAtomPos(conf, nbrBond.getOtherAtomIdx(atomIdx));
      tmpPt.z = 0.0;
      RDGeom::Point3D tmpVect;
      try {
        tmpVect = centerLoc.directionVector(tmpPt);
      } catch (const std::runtime_error &) {
        // we have a problem with the tmp bond;
        // it's probably that the atoms overlap
        return res;
      }
      auto angle = refVect.signedAngleTo(tmpVect);
      if (angle < 0.0) {
        angle += 2. * M_PI;
      }
      auto nbrIt = neighborBondIndices.begin();
      auto angleIt = neighborBondAngles.begin();
      // find the location of this neighbor in our angle-sorted list
      // of neighbors:
      while (angleIt != neighborBondAngles.end() && angle > (*angleIt)) {
        ++angleIt;
        ++nbrIt;
      }
      neighborBondAngles.insert(angleIt, angle);
      neighborBondIndices.insert(nbrIt, nbrBond.getIdx());
    }
  }

  // at this point, neighborBondIndices contains a list of bond
  // indices from the central atom.  They are arranged starting
  // at the reference bond in CCW order (based on the current
  // depiction).

  // we're starting from scratch... do the work!
  int nSwaps = atom.getPerturbationOrder(neighborBondIndices);

  // in the case of three-coordinated atoms we may have to worry about
  // the location of the implicit hydrogen - Issue 209
  // Check if we have one of these situation
  //
  //      0        1 0 2
  //      *         \*/
  //  1 - C - 2      C
  //
  // here the hydrogen will be between 1 and 2 and we need to add an
  // additional swap
  if (neighborBondAngles.size() == 3) {
    // three coordinated
    auto angleIt = neighborBondAngles.begin();
    ++angleIt;  // the first is the 0 (or reference bond - we will ignore
                // that
    double angle1 = (*angleIt);
    ++angleIt;
    double angle2 = (*angleIt);
    constexpr double angleTol =
        M_PI * 1.9 / 180.;  // just under 2 degrees tolerance, which is what we
                            // use when perceiving T-shaped geometries
    if (angle2 - angle1 >= (M_PI - angleTol)) {
      // we have the above situation
      nSwaps++;
    }
  }

  if (chiralType == Atom::CHI_TETRAHEDRAL_CCW) {
    if (nSwaps % 2 == 1) {
      res = Bond::BEGINDASH;
    } else {
      res = Bond::BEGINWEDGE;
    }
  } else {
    if (nSwaps % 2 == 1) {
      res = Bond::BEGINWEDGE;
    } else {
      res = Bond::BEGINDASH;
    }
  }

  return res;
}

//! The body of Chirality::detail::determineBondWedgeState for a bond that
//! \c wedgeBonds may have picked.
template <class Mol, class BondRef, class ConfRef>
BondDir determineBondWedgeState(const Mol &mol, BondRef bondRef,
                                const WedgeInfoMap &wedgeBonds, ConfRef conf) {
  const BondHandle<const Mol> bond(mol, bondRef);
  const int bid = bond.getIdx();
  auto wbi = wedgeBonds.find(bid);
  if (wbi == wedgeBonds.end()) {
    return bond.getBondDir();
  }

  if (wbi->second->getType() == Chirality::WedgeInfoType::WedgeInfoTypeChiral) {
    return determineBondWedgeState(mol, bond.descriptor(),
                                   wbi->second->getIdx(), conf);
  } else {
    // atropisomers and wiggly bonds carry their direction directly
    return wbi->second->getDir();
  }
}

//! The single-bond branch of Chirality::GetMolFileBondStereoInfo: the
//! direction to draw \c bond with, and whether the wedge starts at its end
//! atom.
template <class Mol, class BondRef, class ConfRef>
void getWedgeBondStereoInfo(const Mol &mol, BondRef bondRef,
                            const WedgeInfoMap &wedgeBonds, ConfRef conf,
                            BondDir &dir, bool &reverse) {
  const BondHandle<const Mol> bond(mol, bondRef);
  reverse = false;
  dir = determineBondWedgeState(mol, bond.descriptor(), wedgeBonds, conf);

  // if this bond needs to be wedged it is possible that this
  // wedging was determined by a chiral atom at the end of the
  // bond (instead of at the beginning). In this case we need to
  // reverse the begin and end atoms for the bond when we write
  // the mol file
  if ((dir == Bond::BEGINDASH) ||
      (dir == Bond::BEGINWEDGE || dir == Bond::UNKNOWN)) {
    auto wbi = wedgeBonds.find(bond.getIdx());
    if (wbi != wedgeBonds.end() &&
        wbi->second->getType() ==
            Chirality::WedgeInfoType::WedgeInfoTypeChiral &&
        static_cast<unsigned int>(wbi->second->getIdx()) !=
            bond.getBeginAtomIdx()) {
      reverse = true;
    }
  }
}

//! Whether the double or aromatic \c bond can be a stereo bond: neither of
//! its atoms has a single bond with a cis/trans direction, a wavy single bond
//! starting at it, or two single-bonded neighbors of equal rank.
template <class Mol, class BondRef>
bool canBeStereoBond(const Mol &mol, BondRef descriptor) {
  const BondHandle<const Mol> bond(mol, descriptor);
  const auto bondType = bond.getBondType();
  if (bondType != Bond::BondType::DOUBLE &&
      bondType != Bond::BondType::AROMATIC) {
    return false;
  }
  // v1's legacy stereo perception ranks atoms in _CIPRank
  bool useCIPRank = false;
  if constexpr (MolHandle<Mol>::hasLegacyModes) {
    useCIPRank = Chirality::getUseLegacyStereoPerception();
  }
  const auto &rankProp = useCIPRank ? common_properties::_CIPRank
                                    : common_properties::_ChiralAtomRank;
  const auto bondIdx = bond.getIdx();
  for (const auto atom : {bond.getBeginAtom(), bond.getEndAtom()}) {
    const auto atomIdx = atom.getIdx();
    std::vector<int> nbrRanks;
    for (const auto nbrBond : atom.bonds()) {
      if (nbrBond.getIdx() == bondIdx) {
        continue;  // a bond is NOT its own neighbor
      }

      if (nbrBond.getBondType() == Bond::SINGLE) {
        const auto nbrDir = nbrBond.getBondDir();
        // if a neighbor bond has a cis/trans direction, do NOT mark it as
        // double crossed
        if (nbrDir == BondDir::ENDUPRIGHT || nbrDir == BondDir::ENDDOWNRIGHT) {
          return false;
        }

        // if a neighbor has a wiggle bond, do NOT mark it as crossed (although
        // it is unknown
        if (nbrDir == BondDir::UNKNOWN &&
            nbrBond.getBeginAtomIdx() == atomIdx) {
          return false;
        }

        // if two neighbors have the same rank, this is not stereo
        const auto otherAtom = nbrBond.getOtherAtom(atom);
        int rank;
        if (!otherAtom.getPropIfPresent(rankProp, rank)) {
          rank = -1;
        }
        if (rank >= 0) {
          if (std::find(nbrRanks.begin(), nbrRanks.end(), rank) !=
              nbrRanks.end()) {
            return false;
          } else {
            nbrRanks.push_back(rank);
          }
        }
      }
    }
  }
  return true;
}

//! The body of Chirality::shouldBeACrossedBond, with the molecule's rings.
template <class Mol, class BondRef>
bool shouldBeACrossedBond(const Mol &mol, const RingInfo &rings,
                          BondRef descriptor) {
  const BondHandle<const Mol> bond(mol, descriptor);

  // double bond stereochemistry -
  // if the bond isn't specified, then it should go in the mol block
  // as "any", this was sf.net issue 2963522.
  // two caveats to this:
  // 1) if it's a ring bond, we'll only put the "any"
  //    in the mol block if the user specifically asked for it.
  //    Constantly seeing crossed bonds in rings, though maybe
  //    technically correct, is irritating.
  // 2) if it's a terminal bond (where there's no chance of
  //    stereochemistry anyway), we also skip the any.
  //    this was sf.net issue 3009756

  const auto stereo = bond.getStereo();
  if (stereo == Bond::STEREOANY) {
    // see if any of the neighbors have a wiggle bond - if so, do NOT make this
    // one a cross bond
    for (const auto atom : {bond.getBeginAtom(), bond.getEndAtom()}) {
      const auto atomIdx = atom.getIdx();
      for (const auto nbrBond : atom.bonds()) {
        if (nbrBond.getBondDir() == BondDir::UNKNOWN &&
            nbrBond.getBeginAtomIdx() == atomIdx) {
          return false;
        }
      }
    }

    return true;  // crossed double bond
  }
  if (stereo != Bond::BondStereo::STEREONONE) {
    return false;
  }

  // if it is in a ring it is not marked as stereo.
  // If either end is terminal, it is not stereo

  if (!FindStereo::isBondPotentialStereoBond(mol, rings, descriptor)) {
    return false;
  }
  // we don't know that it's explicitly unspecified (covered above with
  // the ==STEREOANY check)

  if (bond.getBondDir() == BondDir::EITHERDOUBLE) {
    return true;  // crossed double bond
  }

  const auto beginAtom = bond.getBeginAtom();
  const auto endAtom = bond.getEndAtom();
  if (beginAtom.getDegree() > 1 && endAtom.getDegree() > 1 &&
      (beginAtom.getTotalValence() - beginAtom.getTotalDegree()) == 1 &&
      (endAtom.getTotalValence() - endAtom.getTotalDegree()) == 1) {
    // we only do this if each atom only has one unsaturation
    // FIX: this is the fix for github #2649, but we will need to
    // change it once we start handling allenes properly

    if (canBeStereoBond(mol, descriptor)) {
      return true;  // crossed double bond
    }
  }

  return false;  // NOT crossed double bond
}

//! The V2000 bond line's stereo code for a bond direction.
inline int BondGetDirCode(const BondDir dir) {
  int res = 0;
  switch (dir) {
    case BondDir::NONE:
      res = 0;
      break;
    case BondDir::BEGINWEDGE:
      res = 1;
      break;
    case BondDir::BEGINDASH:
      res = 6;
      break;
    case BondDir::UNKNOWN:
      res = 4;
      break;
    case BondDir::EITHERDOUBLE:
      res = 3;
      break;
    default:
      break;
  }
  return res;
}

//! The body of Chirality::GetMolFileBondStereoInfo for a bond of \c mol, with
//! the molecule's rings: the V2000 stereo code for \c bond, and whether its
//! line names the end atom first.
template <class Mol, class BondRef, class ConfRef>
void getMolFileBondStereoInfo(const Mol &mol, const RingInfo &rings,
                              BondRef bond, const WedgeInfoMap &wedgeBonds,
                              ConfRef conf, int &dirCode, bool &reverse) {
  reverse = false;
  BondDir dir = BondDir::NONE;
  if (canHaveDirection(mol, bond)) {
    getWedgeBondStereoInfo(mol, bond, wedgeBonds, conf, dir, reverse);
  } else if (BondHandle<const Mol>(mol, bond).getBondType() == Bond::DOUBLE &&
             shouldBeACrossedBond(mol, rings, bond)) {
    dir = BondDir::EITHERDOUBLE;
  }
  dirCode = BondGetDirCode(dir);
}

//! The body of Chirality::detail::pickBondToWedge: the index of the bond to
//! wedge for \c atom, or -1 if there is none. With a 2D conformer, the bonds
//! of a bridged ring system rank by their distance from its center.
template <class Mol, class AtomRef, class ConfRef>
int pickBondToWedge(Mol &mol, AtomRef atomRef, const INT_VECT &nChiralNbrs,
                    const WedgeInfoMap &wedgeBonds, int noNbrs, ConfRef conf) {
  const MolHandle molecule(mol);
  // here is what we are going to do
  // - at each chiral center look for a bond that is begins at the atom and
  //   is not yet picked to be wedged for a different chiral center, preferring
  //   bonds to Hs
  // - if we do not find a bond that begins at the chiral center - we will take
  //   the first bond that is not yet picked by any other chiral centers
  // we use the orders calculated above to determine which order to do the
  // wedging

  // we need ring information; make sure findSSSR has been called before
  // if not call now
  if (!molecule.getRingInfo()->isSssrOrBetter()) {
    molecule.findSSSR();
  }
  const auto ringInfo = molecule.getRingInfo();
  const AtomHandle<const Mol> atom(mol, atomRef);
  const auto atomIdx = atom.getIdx();

  std::vector<WedgeCandidate> nbrScores;
  for (const auto bond : atom.bonds()) {
    // can only wedge single bonds:
    if (bond.getBondType() != Bond::SINGLE) {
      continue;
    }

    int bid = bond.getIdx();
    if (wedgeBonds.find(bid) == wedgeBonds.end()) {
      // very strong preference for Hs:
      const int oIdx = bond.getOtherAtomIdx(atomIdx);
      const auto oatom = molecule.getAtomWithIdx(oIdx);
      if (oatom.getAtomicNum() == 1) {
        // This score is lower than any value produced by the normal ranking.
        nbrScores.push_back({false, false, 0.0, -1000000, bid});
        continue;
      }
      // prefer lower atomic numbers with lower degrees and no specified
      // chirality:
      int nbrScore = oatom.getAtomicNum() + 100 * oatom.getDegree() +
                     1000 * ((oatom.getChiralTag() != Atom::CHI_UNSPECIFIED));
      // prefer neighbors that are nonchiral or have as few chiral neighbors
      // as possible:
      if (nChiralNbrs[oIdx] < noNbrs) {
        // the counts are negative, so we have to subtract them off
        nbrScore -= 100000 * nChiralNbrs[oIdx];
      }
      // prefer bonds to non-ring atoms:
      nbrScore += 10000 * ringInfo->numAtomRings(oIdx);
      // prefer non-ring bonds;
      nbrScore += 20000 * ringInfo->numBondRings(bid);
      // prefer bonds to atoms which don't have a double bond from them
      auto [hasDoubleBond, hasKnownDoubleBond, hasAnyDoubleBond] =
          getDoubleBondPresence(mol, oatom.descriptor());
      nbrScore += 11000 * hasDoubleBond;
      nbrScore += 12000 * hasKnownDoubleBond;
      nbrScore += 23000 * hasAnyDoubleBond;

      // if at all possible, do not go to marked attachment points
      // since they may well be removed when we write a mol block
      if (oatom.hasProp(common_properties::_fromAttachPoint)) {
        nbrScore += 500000;
      }
      const auto isRingBond = ringInfo->numBondRings(bid) != 0;
      nbrScores.push_back({isRingBond, false, 0.0, nbrScore, bid});
    }
  }
  // There's still one situation where this whole thing can fail: an unlucky
  // situation where all neighbors of all neighbors of an atom are chiral
  // and that atom ends up being the last one picked for stereochem
  // assignment. This also happens in cases where the chiral atom doesn't
  // have all of its neighbors (like when working with partially sanitized
  // fragments)
  //
  // We'll bail here by returning -1
  if (nbrScores.empty()) {
    return -1;
  }
  const auto allCandidatesAreRingBonds =
      std::all_of(nbrScores.begin(), nbrScores.end(),
                  [](const auto &score) { return score.isRingBond; });
  if (allCandidatesAreRingBonds && molecule.hasConformer(conf) &&
      !molecule.conformerIs3D(conf)) {
    const auto ringSystem =
        getRingSystemInfo(mol, nbrScores.front().bondIdx, conf);
    const auto allCandidatesAreInRingSystem = std::all_of(
        nbrScores.begin(), nbrScores.end(), [&](const auto &candidate) {
          const auto &candidateRings = ringInfo->bondMembers(candidate.bondIdx);
          CHECK_INVARIANT(!candidateRings.empty(),
                          "ring bond has no ring membership");
          return std::any_of(candidateRings.begin(), candidateRings.end(),
                             [&](const auto ringIdx) {
                               return std::find(ringSystem.ringIndices.begin(),
                                                ringSystem.ringIndices.end(),
                                                ringIdx) !=
                                      ringSystem.ringIndices.end();
                             });
        });

    // Spiro atoms have candidates in more than one fused ring system. There is
    // no common center for those systems, so retain the established scoring.
    if (allCandidatesAreInRingSystem && ringSystem.hasBridgeWithInteriorAtom) {
      for (auto &candidate : nbrScores) {
        candidate.isInBridgedRingSystem = true;
        candidate.distanceToRingCenter = bondMidpointDistanceToPoint(
            mol, candidate.bondIdx, conf, ringSystem.center);
      }
    }
  }
  const auto minPr = std::min_element(
      nbrScores.begin(), nbrScores.end(), [](const auto &lhs, const auto &rhs) {
        // Preserve the established scoring unless all candidates belong to a
        // single bridged ring system, where inner bonds are preferred.
        if (lhs.isInBridgedRingSystem != rhs.isInBridgedRingSystem) {
          return lhs.isInBridgedRingSystem;
        }
        if (lhs.isInBridgedRingSystem) {
          return std::tie(lhs.distanceToRingCenter, lhs.score, lhs.bondIdx) <
                 std::tie(rhs.distanceToRingCenter, rhs.score, rhs.bondIdx);
        }
        return std::tie(lhs.score, lhs.bondIdx) <
               std::tie(rhs.score, rhs.bondIdx);
      });
  return minPr->bondIdx;
}

//! The body of Chirality::pickBondsToWedge: a map from the index of each bond
//! to wedge to what the wedge marks.
template <class Mol, class ConfRef>
WedgeInfoMap pickBondsToWedge(Mol &mol, ConfRef conf) {
  const MolHandle molecule(mol);
  WedgeInfoMap wedgeInfo;

  // Claim the wiggly bonds first. They are stereo annotations in their own
  // right, so they have to be re-applied by wedgeMolBonds() and written out by
  // the mol file writers just like wedges and dashes are. Claiming them up
  // front also keeps pickBondToWedge() from handing one of them to a
  // neighboring chiral atom, which would silently discard the annotation.
  for (const auto bond : molecule.bonds()) {
    const auto beginIdx = bond.getBeginAtomIdx();
    if (!isWigglyBond(mol, bond.descriptor(), beginIdx)) {
      continue;
    }
    wedgeInfo[bond.getIdx()] =
        std::make_unique<Chirality::WedgeInfoWiggly>(beginIdx);
  }

  std::vector<unsigned int> indices(molecule.getNumAtoms());
  std::iota(indices.begin(), indices.end(), 0);
  constexpr int noNbrs = 100;
  auto [chiNbrs, nChiralNbrs] = countChiralNbrs(mol, noNbrs);
  if (chiNbrs) {
    std::sort(indices.begin(), indices.end(),
              [&nChiralNbrs = nChiralNbrs](auto i1, auto i2) {
                return nChiralNbrs[i1] < nChiralNbrs[i2];
              });
  }
  for (auto idx : indices) {
    if (nChiralNbrs[idx] > noNbrs) {
      continue;  // already have a wedged bond here
    }
    auto atom = molecule.getAtomWithIdx(idx);
    auto type = atom.getChiralTag();
    // the indices are ordered such that all chiral atoms come first. If
    // this has no chiral flag, we can stop the whole loop:
    if (type != Atom::CHI_TETRAHEDRAL_CW && type != Atom::CHI_TETRAHEDRAL_CCW) {
      break;
    }
    auto bnd1 = pickBondToWedge(mol, atom.descriptor(), nChiralNbrs, wedgeInfo,
                                noNbrs, conf);
    if (bnd1 >= 0) {
      wedgeInfo[bnd1] = std::make_unique<Chirality::WedgeInfoChiral>(idx);
    }
  }
  molecule.wedgeBondsFromAtropisomers(conf, wedgeInfo);

  return wedgeInfo;
}

//! Whether a wedge on \c b can mean something: its begin atom has a chiral
//! tag or another single bond that is an atropisomer bond.
template <class Mol, class BondRef>
bool wedgingHasChirality(const Mol &mol, BondRef b) {
  const auto atom = BondHandle<const Mol>(mol, b).getBeginAtom();
  if (atom.getChiralTag() != Atom::CHI_UNSPECIFIED) {
    return true;
  }

  // see if this is part of an atropisomer bond
  for (const auto bond2 : atom.bonds()) {
    if (bond2.getBondType() == Bond::BondType::SINGLE) {
      if (bond2.descriptor() == b) {
        continue;  // a bond is NOT its own neighbor
      }
      const auto stereo = bond2.getStereo();
      if (stereo == Bond::STEREOATROPCCW || stereo == Bond::STEREOATROPCW) {
        return true;
      }
    }
  }

  return false;
}

//! The body of Chirality::reapplyMolBlockWedging.
template <class Mol>
void reapplyMolBlockWedging(Mol &mol, bool allBondTypes, bool verify) {
  const MolHandle molecule(mol);
  clearDirFlags(mol, true);
  for (auto b : molecule.bonds()) {
    int explicit_unknown_stereo = -1;
    if (b.getPropIfPresent(common_properties::_UnknownStereo,
                           explicit_unknown_stereo) &&
        explicit_unknown_stereo) {
      b.setBondDir(Bond::UNKNOWN);
    }

    // if the bond is not a double bond, and it is not connected to an
    // atropisomer bond AND if the start atom  is not chiral, we will skip it -
    // it should not have a wedge or dash

    if (verify && (!canHaveDirection(mol, b.descriptor()) ||
                   !wedgingHasChirality(mol, b.descriptor()))) {
      continue;
    }

    int bond_dir = -1;
    if (b.getPropIfPresent(common_properties::_MolFileBondStereo, bond_dir)) {
      if (allBondTypes || canHaveDirection(mol, b.descriptor())) {
        if (bond_dir == 1) {
          b.setBondDir(Bond::BEGINWEDGE);
        } else if (bond_dir == 6) {
          b.setBondDir(Bond::BEGINDASH);
        }
      }
      if (b.getBondType() == Bond::DOUBLE) {
        if (bond_dir == 0 && b.getStereo() == Bond::STEREOANY) {
          b.setBondDir(Bond::NONE);
          b.setStereo(Bond::STEREONONE);
        } else if (bond_dir == 3) {
          b.setBondDir(Bond::EITHERDOUBLE);
          b.setStereo(Bond::STEREOANY);
        }
      }
    }
    int cfg = -1;
    b.getPropIfPresent(common_properties::_MolFileBondCfg, cfg);
    switch (cfg) {
      case 1:
        if (allBondTypes || canHaveDirection(mol, b.descriptor())) {
          b.setBondDir(Bond::BEGINWEDGE);
        }
        break;
      case 2:
        if (canHaveDirection(mol, b.descriptor())) {
          b.setBondDir(Bond::UNKNOWN);
        } else if (b.getBondType() == Bond::DOUBLE) {
          b.setBondDir(Bond::EITHERDOUBLE);
          b.setStereo(Bond::STEREOANY);
        }
        break;
      case 3:
        if (allBondTypes || canHaveDirection(mol, b.descriptor())) {
          b.setBondDir(Bond::BEGINDASH);
        }
        break;
      case 0:
      case -1:
        if (bond_dir == -1 && b.getBondType() == Bond::DOUBLE &&
            b.getStereo() == Bond::STEREOANY) {
          b.setBondDir(Bond::NONE);
          b.setStereo(Bond::STEREONONE);
        }
    }
  }
}
}  // namespace
}  // namespace RDKit::Shared::Wedging

namespace RDKit::Shared::AtropisomerWedging {
using BondDir = Bond::BondDir;
using Wedging::WedgeInfoMap;

namespace {
//! The wedge direction of bond \c whichBond at end \c whichEnd of an
//! atropisomer bond without coordinates. The convention is that the lowest
//! numbered atom of the atropisomer bond is down and the other straight up,
//! with the lowest numbered neighbor on the left at each end:
//!
//!              a      b
//!               \   /
//!                 c
//!                 |
//!                 d
//!               /   \.
//!              e      f
//!
//! where c > d, a < b, and e < f.
inline BondDir getBondDirForAtropisomerNoConf(Bond::BondStereo bondStereo,
                                              unsigned int whichEnd,
                                              unsigned int whichBond) {
  PRECONDITION(whichEnd <= 1, "whichEnd must be 0 or 1");
  PRECONDITION(whichBond <= 1, "whichBond must be 0 or 1");
  PRECONDITION(bondStereo == Bond::BondStereo::STEREOATROPCW ||
                   bondStereo == Bond::BondStereo::STEREOATROPCCW,
               "bondStereo must be BondAtropisomerCW or BondAtropisomerCCW");

  int flips = 0;
  if (bondStereo == Bond::BondStereo::STEREOATROPCW) {
    ++flips;
  }
  if (whichBond == 1) {
    ++flips;
  }
  if (whichEnd == 1) {
    ++flips;
  }

  return flips % 2 ? Bond::BEGINDASH : Bond::BEGINWEDGE;
}

inline BondDir getBondDirForAtropisomer2d(RDGeom::Point3D bondVecs[2],
                                          Bond::BondStereo bondStereo,
                                          unsigned int whichEnd,
                                          unsigned int whichBond) {
  PRECONDITION(whichEnd <= 1, "whichEnd must be 0 or 1");
  PRECONDITION(whichBond <= 1, "whichBond must be 0 or 1");
  PRECONDITION(bondStereo == Bond::BondStereo::STEREOATROPCW ||
                   bondStereo == Bond::BondStereo::STEREOATROPCCW,
               "bondStereo must be BondAtropisomerCW or BondAtropisomerCCW");

  int flips = 0;
  if (bondStereo == Bond::BondStereo::STEREOATROPCCW) {
    ++flips;
  }
  if (whichBond == 1) {
    ++flips;
  }
  if (whichEnd == 1) {
    ++flips;
  }
  if (bondVecs[1 - whichEnd].y < 0) {
    ++flips;  // if the OTHER end is negative for the low index bond vec, it
              // is a flip
  }

  return flips % 2 ? Bond::BEGINWEDGE : Bond::BEGINDASH;
}

//! For 3D the wedge or hash follows the z value of the bond vector. The
//! direction only marks which bonds are atropisomer bonds.
template <class Mol, class BondRef, class ConfRef>
BondDir getBondDirForAtropisomer3d(const Mol &mol, BondRef whichBond,
                                   ConfRef conf) {
  const MolHandle molecule(mol);
  const BondHandle<const Mol> bond(mol, whichBond);
  if ((molecule.conformerAtomPos(conf, bond.getEndAtomIdx()).z -
       molecule.conformerAtomPos(conf, bond.getBeginAtomIdx()).z) >
      AtropisomerDetection::REALLY_SMALL_BOND_LEN) {
    return Bond::BondDir::BEGINWEDGE;
  } else {
    return Bond::BondDir::BEGINDASH;
  }
}

//! Each end atom of \c bond with its other bonds, in the form
//! AtropisomerBonds::getAtropisomerAtomsAndBonds fills.
template <class Mol>
using AtomAndBonds =
    std::pair<AtomDescriptor<Mol>, std::vector<BondDescriptor<Mol>>>;

//! Whether a bond at either end of the atropisomer bond is wiggly.
template <class Mol, class AtomAndBondsT>
bool hasWigglyEndBond(const Mol &mol, const AtomAndBondsT atomAndBondVecs[2]) {
  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (const auto endBond : atomAndBondVecs[whichEnd].second) {
      if (Wedging::hasUnknownStereoAnnotation(mol, endBond)) {
        return true;
      }
    }
  }
  return false;
}

//! Makes the atom at the end of the atropisomer bond the begin atom of
//! \c bond, which the wedge or hash starts from.
template <class Mol, class BondRef, class AtomRef>
void startBondAt(Mol &mol, BondRef bondRef, AtomRef atom) {
  const BondHandle<Mol> bond(mol, bondRef);
  if (bond.getBeginAtom().descriptor() != atom) {
    bond.setEndAtom(bond.getBeginAtom());
    bond.setBeginAtom(AtomHandle<Mol>(mol, atom));
  }
}

template <class Mol, class BondRef>
void logNoGoodBond(const Mol &mol, BondRef bondRef) {
  const BondHandle<const Mol> bond(mol, bondRef);
  BOOST_LOG(rdWarningLog)
      << "Failed to find a good bond to set as UP or DOWN for an atropisomer - atoms are: "
      << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
}

template <class Mol, class BondRef>
void logUnexpectedWedge(const Mol &mol, BondRef bondRef) {
  const BondHandle<const Mol> bond(mol, bondRef);
  BOOST_LOG(rdWarningLog)
      << "Wedge or hash bond found on atropisomer where not expected - atoms are: "
      << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
}

template <class Mol, class BondRef>
bool wedgeBondFromAtropisomerOneBondNoConf(Mol &mol, BondRef bondRef,
                                           WedgeInfoMap &wedgeBonds) {
  const MolHandle molecule(mol);
  const BondHandle<Mol> bond(mol, bondRef);
  AtomAndBonds<Mol> atomAndBondVecs[2];
  if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(mol, bond.descriptor(),
                                                     atomAndBondVecs)) {
    return false;  // not an atropisomer
  }

  //  make sure we do not have wiggle bonds
  if (hasWigglyEndBond(mol, atomAndBondVecs)) {
    return false;  // not an atropisomer)
  }

  // first see if any candidate bond is already set to a wedge or hash
  // if so, we will use that bond as a wedge or hash

  std::vector<int> useBondsAtEnd[2];
  bool foundBondDir = false;

  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (unsigned int whichBond = 0;
         whichBond < atomAndBondVecs[whichEnd].second.size(); ++whichBond) {
      const BondHandle<Mol> endBond(
          mol, atomAndBondVecs[whichEnd].second[whichBond]);
      auto bondDir = endBond.getBondDir();

      // see if it is a wedge or hash and its origin is the atom in the
      // main bond

      if ((bondDir == Bond::BEGINWEDGE || bondDir == Bond::BEGINDASH) &&
          endBond.getBeginAtom().descriptor() ==
              atomAndBondVecs[whichEnd].first &&
          Wedging::canHaveDirection(mol, bond.descriptor())) {
        useBondsAtEnd[whichEnd].push_back(whichBond);
        foundBondDir = true;
      }
    }
  }

  if (foundBondDir) {
    for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
      for (const auto whichBond : useBondsAtEnd[whichEnd]) {
        BondHandle<Mol>(mol, atomAndBondVecs[whichEnd].second[whichBond])
            .setBondDir(getBondDirForAtropisomerNoConf(bond.getStereo(),
                                                       whichEnd, whichBond));
      }
    }

    return true;
  }

  // did not find a good bond dir - pick one to use
  // we would like to have one that is not in a ring, and will be a wedge

  const RingInfo *ri = molecule.getRingInfo();

  int bestBondEnd = -1, bestBondNumber = -1;
  bool bestBondIsSingle = false;
  unsigned int bestRingCount = INT_MAX;
  BondDir bestBondDir = Bond::BondDir::NONE;
  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (unsigned int whichBond = 0;
         whichBond < atomAndBondVecs[whichEnd].second.size(); ++whichBond) {
      const BondHandle<Mol> bondToTry(
          mol, atomAndBondVecs[whichEnd].second[whichBond]);

      if (!Wedging::canHaveDirection(mol, bondToTry.descriptor()) ||
          wedgeBonds.find(bondToTry.getIdx()) != wedgeBonds.end()) {
        continue;  // must be a single OR aromatic bond and not already
                   // spoken for by a chiral center
      }

      if (bondToTry.getBondDir() != Bond::BondDir::NONE) {
        if (bondToTry.getBeginAtom().descriptor() ==
            atomAndBondVecs[whichEnd].first) {
          logUnexpectedWedge(mol, bond.descriptor());
          return false;
        } else {
          continue;  // wedge or hash bond affecting the OTHER atom
                     // = perhaps a chiral center
        }
      }
      auto ringCount = ri->numBondRings(bondToTry.getIdx());
      const bool isSingle = bondToTry.getBondType() == Bond::BondType::SINGLE;
      if (ringCount > bestRingCount) {
        continue;
      }

      else if (ringCount < bestRingCount) {
        bestBondEnd = whichEnd;
        bestBondNumber = whichBond;
        bestRingCount = ringCount;
        bestBondIsSingle = isSingle;
        bestBondDir = getBondDirForAtropisomerNoConf(bond.getStereo(), whichEnd,
                                                     whichBond);
      } else if (bestBondIsSingle && !isSingle) {
        continue;

      } else if (!bestBondIsSingle && isSingle) {
        bestBondEnd = whichEnd;
        bestBondNumber = whichBond;
        bestRingCount = ringCount;
        bestBondIsSingle = true;
        bestBondDir = getBondDirForAtropisomerNoConf(bond.getStereo(), whichEnd,
                                                     whichBond);

      } else {
        auto bondDir = getBondDirForAtropisomerNoConf(bond.getStereo(),
                                                      whichEnd, whichBond);
        if (bestBondDir == Bond::BondDir::NONE ||
            (bestBondDir == Bond::BondDir::BEGINDASH &&
             bondDir == Bond::BondDir::BEGINWEDGE)) {
          bestBondEnd = whichEnd;
          bestBondNumber = whichBond;
          bestRingCount = ringCount;
          bestBondIsSingle = isSingle;
          bestBondDir = bondDir;
        }
      }
    }
  }

  if (bestBondEnd >= 0) {  // we found a good one
    // make sure the atoms on the bond are in the right order for the
    // wedge/hash the atom on the end of the main bond must be listed
    // first for the wedge/has bond

    const BondHandle<Mol> bestBond(
        mol, atomAndBondVecs[bestBondEnd].second[bestBondNumber]);
    startBondAt(mol, bestBond.descriptor(), atomAndBondVecs[bestBondEnd].first);

    bestBond.setBondDir(bestBondDir);

    wedgeBonds[bestBond.getIdx()] =
        std::make_unique<Chirality::WedgeInfoAtropisomer>(bond.getIdx(),
                                                          bestBondDir);
  } else {
    logNoGoodBond(mol, bond.descriptor());
    return false;
  }

  return true;
}

template <class Mol, class BondRef, class ConfRef>
bool wedgeBondFromAtropisomerOneBond2d(Mol &mol, BondRef bondRef, ConfRef conf,
                                       WedgeInfoMap &wedgeBonds) {
  const MolHandle molecule(mol);
  const BondHandle<Mol> bond(mol, bondRef);
  AtomAndBonds<Mol> atomAndBondVecs[2];
  if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(mol, bond.descriptor(),
                                                     atomAndBondVecs)) {
    return false;  // not an atropisomer
  }

  //  make sure we do not have wiggle bonds
  if (hasWigglyEndBond(mol, atomAndBondVecs)) {
    return false;  // not an atropisomer)
  }

  // create a frame of reference that has its X-axis along the atrop bond

  RDGeom::Point3D xAxis, yAxis, zAxis;

  if (!AtropisomerDetection::getBondFrameOfReference(
          mol, bond.descriptor(), conf, xAxis, yAxis, zAxis)) {
    // connot percieve atroisomer bond

    BOOST_LOG(rdWarningLog)
        << "Cound not get a frame of reference for an atropisomer bond - atoms are: "
        << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
    return false;
  }

  RDGeom::Point3D bondVecs[2];  // one bond vector from each end of the
                                // potential atropisome bond

  for (int bondAtomIndex = 0; bondAtomIndex < 2; ++bondAtomIndex) {
    // find a vector to represent the lowest numbered atom on each end
    // this vector is NOT the bond vector, but is y-value in the bond
    // frame or reference

    if (!AtropisomerDetection::getAtropIsomerEndVect(
            mol, atomAndBondVecs[bondAtomIndex], yAxis, zAxis, conf,
            bondVecs[bondAtomIndex])) {
      return false;
    }

    if (bondVecs[bondAtomIndex].length() <
        AtropisomerDetection::REALLY_SMALL_BOND_LEN) {
      // did not find a non-colinear bond

      BOOST_LOG(rdWarningLog)
          << "Failed to get a representative vector for the defining bond of an atropisomer - atoms are: "
          << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
      return false;
    }
  }

  // first see if any candidate bond is already set to a wedge or hash
  // if so, we will use that bond as a wedge or hash

  std::vector<int> useBondsAtEnd[2];
  bool foundBondDir = false;

  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (unsigned int whichBond = 0;
         whichBond < atomAndBondVecs[whichEnd].second.size(); ++whichBond) {
      const BondHandle<Mol> endBond(
          mol, atomAndBondVecs[whichEnd].second[whichBond]);
      auto bondDir = endBond.getBondDir();

      // see if it is a wedge or hash and its origin is the atom in the
      // main bond

      if ((bondDir == Bond::BEGINWEDGE || bondDir == Bond::BEGINDASH) &&
          endBond.getBeginAtom().descriptor() ==
              atomAndBondVecs[whichEnd].first &&
          Wedging::canHaveDirection(mol, bond.descriptor())) {
        useBondsAtEnd[whichEnd].push_back(whichBond);
        foundBondDir = true;
      }
    }
  }

  if (foundBondDir) {
    for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
      for (const auto whichBond : useBondsAtEnd[whichEnd]) {
        BondHandle<Mol>(mol, atomAndBondVecs[whichEnd].second[whichBond])
            .setBondDir(getBondDirForAtropisomer2d(bondVecs, bond.getStereo(),
                                                   whichEnd, whichBond));
      }
    }

    return true;
  }

  // did not find a good bond dir - pick one to use
  // we would like to have one that is in a ring, and will favor it being a
  // wedge

  // We favor rings here because wedging non-ring bonds makes it too likely that
  // we'll end up accidentally creating new atropisomeric bonds. This was github
  // issue 7371

  const RingInfo *ri = molecule.getRingInfo();

  int bestBondEnd = -1, bestBondNumber = -1;
  bool bestBondIsSingle = false;
  unsigned int bestRingCount = INT_MAX;
  unsigned int largestRingSize = 0;
  BondDir bestBondDir = Bond::BondDir::NONE;
  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (unsigned int whichBond = 0;
         whichBond < atomAndBondVecs[whichEnd].second.size(); ++whichBond) {
      const BondHandle<Mol> bondToTry(
          mol, atomAndBondVecs[whichEnd].second[whichBond]);
      const auto tryIdx = bondToTry.getIdx();

      if (!Wedging::canHaveDirection(mol, bondToTry.descriptor()) ||
          wedgeBonds.find(tryIdx) != wedgeBonds.end()) {
        continue;  // must be a single OR aromatic bond and not already
                   // spoken for by a chiral center
      }

      const auto tryDir = bondToTry.getBondDir();
      if (tryDir != Bond::BondDir::NONE) {
        if (bondToTry.getBeginAtom().descriptor() ==
            atomAndBondVecs[whichEnd].first) {
          if (tryDir == Bond::BEGINWEDGE || tryDir == Bond::BEGINDASH) {
            logUnexpectedWedge(mol, bond.descriptor());
            return false;
          } else {
            continue;  // probably a slash up or down for a double bond
          }
        } else {
          continue;  // wedge or hash bond affecting the OTHER atom
                     // = perhaps a chiral center
        }
      }
      auto ringCount = ri->numBondRings(tryIdx);
      unsigned int ringSize = 0;
      if (!ringCount) {
        ringCount = 10;
      } else {
        // we're going to prefer to put wedges in larger rings, but don't want
        // to end up wedging macrocyles if it's avoidable.
        ringSize = ri->minBondRingSize(tryIdx);
        if (ringSize > 8) {
          ringSize = 0;
        }
      }
      const bool isSingle = bondToTry.getBondType() == Bond::BondType::SINGLE;
      if (ringCount > bestRingCount) {
        continue;
      } else if (ringCount < bestRingCount || ringSize > largestRingSize) {
        bestBondEnd = whichEnd;
        bestBondNumber = whichBond;
        bestRingCount = ringCount;
        largestRingSize = ringSize;
        bestBondIsSingle = isSingle;
        bestBondDir = getBondDirForAtropisomer2d(bondVecs, bond.getStereo(),
                                                 whichEnd, whichBond);
      } else if (bestBondIsSingle && !isSingle) {
        continue;

      } else if (!bestBondIsSingle && isSingle) {
        bestBondEnd = whichEnd;
        bestBondNumber = whichBond;
        bestRingCount = ringCount;
        bestBondIsSingle = true;
        bestBondDir = getBondDirForAtropisomer2d(bondVecs, bond.getStereo(),
                                                 whichEnd, whichBond);

      } else {
        auto bondDir = getBondDirForAtropisomer2d(bondVecs, bond.getStereo(),
                                                  whichEnd, whichBond);
        if (bestBondDir == Bond::BondDir::NONE ||
            (bestBondDir == Bond::BondDir::BEGINDASH &&
             bondDir == Bond::BondDir::BEGINWEDGE)) {
          bestBondEnd = whichEnd;
          bestBondNumber = whichBond;
          bestRingCount = ringCount;
          bestBondIsSingle = isSingle;
          bestBondDir = bondDir;
        }
      }
    }
  }

  if (bestBondEnd >= 0) {
    // we found a good one
    // make sure the atoms on the bond are in the right order for the
    // wedge/hash the atom on the end of the main bond must be listed
    // first for the wedge/has bond

    const BondHandle<Mol> bestBond(
        mol, atomAndBondVecs[bestBondEnd].second[bestBondNumber]);
    startBondAt(mol, bestBond.descriptor(), atomAndBondVecs[bestBondEnd].first);
    bestBond.setBondDir(bestBondDir);

    wedgeBonds[bestBond.getIdx()] =
        std::make_unique<Chirality::WedgeInfoAtropisomer>(bond.getIdx(),
                                                          bestBondDir);

  } else {
    logNoGoodBond(mol, bond.descriptor());
    return false;
  }

  return true;
}

template <class Mol, class BondRef, class ConfRef>
bool wedgeBondFromAtropisomerOneBond3d(Mol &mol, BondRef bondRef, ConfRef conf,
                                       WedgeInfoMap &wedgeBonds) {
  const MolHandle molecule(mol);
  using BondT = std::remove_cvref_t<BondRef>;
  const BondHandle<Mol> bond(mol, bondRef);
  AtomAndBonds<Mol> atomAndBondVecs[2];
  if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(mol, bond.descriptor(),
                                                     atomAndBondVecs)) {
    return false;  // not an atropisomer
  }

  //  make sure we do not have wiggle bonds
  if (hasWigglyEndBond(mol, atomAndBondVecs)) {
    return false;  // not an atropisomer)
  }

  // first see if any candidate bond is already set to a wedge or hash
  // if so, we will use that bond as a wedge or hash

  std::vector<BondT> useBonds;

  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (const auto endBondRef : atomAndBondVecs[whichEnd].second) {
      const BondHandle<Mol> endBond(mol, endBondRef);
      auto bondDir = endBond.getBondDir();

      // see if it is a wedge or hash and its origin is the atom in the
      // main bond

      if ((bondDir == Bond::BEGINWEDGE || bondDir == Bond::BEGINDASH) &&
          endBond.getBeginAtom().descriptor() ==
              atomAndBondVecs[whichEnd].first &&
          Wedging::canHaveDirection(mol, endBond.descriptor())) {
        useBonds.push_back(endBondRef);
      }
    }
  }

  // the following may seem redundant, since we just found the useBonds
  // based on their bond dir PRESENCE, but this endures that the values are
  // correct.

  if (useBonds.size() > 0) {
    for (auto useBond : useBonds) {
      BondHandle<Mol>(mol, useBond)
          .setBondDir(getBondDirForAtropisomer3d(mol, useBond, conf));
    }

    return true;
  }

  // did not find a used bond dir - pick one to use
  // we would like to have one that is not in a ring, and will be a dash

  const RingInfo *ri = molecule.getRingInfo();

  BondT bestBond{};
  bool foundBestBond = false;
  int bestBondEnd = -1;
  unsigned int bestRingCount = UINT_MAX;
  unsigned int largestRingSize = 0;
  BondDir bestBondDir = Bond::BondDir::NONE;
  bool bestBondIsSingle = false;
  for (unsigned int whichEnd = 0; whichEnd < 2; ++whichEnd) {
    for (const auto bondToTryRef : atomAndBondVecs[whichEnd].second) {
      const BondHandle<Mol> bondToTry(mol, bondToTryRef);
      const auto tryIdx = bondToTry.getIdx();
      // cannot use a bond that is not single, nor if it is already slated
      // to be used for a chiral center

      if (!Wedging::canHaveDirection(mol, bondToTry.descriptor()) ||
          wedgeBonds.find(tryIdx) != wedgeBonds.end()) {
        continue;  // must be a single bond and not already spoken
                   // for by a chiral center
      }

      // make sure the atoms on the bond are in the right order for the
      // wedge/hash the atom on the end of the main bond must be listed
      // first
      startBondAt(mol, bondToTry.descriptor(), atomAndBondVecs[whichEnd].first);

      if (bondToTry.getBondDir() != Bond::BondDir::NONE) {
        if (bondToTry.getBeginAtom().descriptor() ==
            atomAndBondVecs[whichEnd].first) {
          logUnexpectedWedge(mol, bond.descriptor());
          return false;
        } else {
          continue;  // wedge or hash bond affecting the OTHER atom
                     // = perhaps a chiral center
        }
      }
      auto ringCount = ri->numBondRings(tryIdx);
      unsigned int ringSize = 0;
      if (!ringCount) {
        ringCount = 10;
      } else {
        // we're going to prefer to put wedges in larger rings, but don't want
        // to end up wedging macrocyles if it's avoidable.
        ringSize = ri->minBondRingSize(tryIdx);
        if (ringSize > 8) {
          ringSize = 0;
        }
      }
      const bool isSingle = bondToTry.getBondType() == Bond::BondType::SINGLE;
      if (ringCount > bestRingCount) {
        continue;
      } else if (ringCount < bestRingCount || ringSize > largestRingSize) {
        bestBond = bondToTry.descriptor();
        foundBestBond = true;
        bestBondEnd = whichEnd;
        bestRingCount = ringCount;
        largestRingSize = ringSize;
        bestBondIsSingle = isSingle;
        bestBondDir =
            getBondDirForAtropisomer3d(mol, bondToTry.descriptor(), conf);
      } else if (bestBondIsSingle && !isSingle) {
        continue;
      } else if (!bestBondIsSingle && isSingle) {
        bestBondEnd = whichEnd;
        bestBond = bondToTry.descriptor();
        foundBestBond = true;
        bestRingCount = ringCount;
        bestBondIsSingle = true;
        bestBondDir =
            getBondDirForAtropisomer3d(mol, bondToTry.descriptor(), conf);
      } else {
        auto bondDir =
            getBondDirForAtropisomer3d(mol, bondToTry.descriptor(), conf);
        if (bestBondDir == Bond::BondDir::NONE ||
            (bestBondDir == Bond::BondDir::BEGINDASH &&
             bondDir == Bond::BondDir::BEGINWEDGE)) {
          bestBond = bondToTry.descriptor();
          foundBestBond = true;
          bestBondEnd = whichEnd;
          bestRingCount = ringCount;
          bestBondIsSingle = isSingle;

          bestBondDir = bondDir;
        }
      }
    }
  }

  if (foundBestBond) {
    // we found a good one

    // make sure the atoms on the bond are in the right order for the
    // wedge/hash the atom on the end of the main bond must be listed
    // first for the wedge/has bond
    startBondAt(mol, bestBond, atomAndBondVecs[bestBondEnd].first);
    BondHandle<Mol>(mol, bestBond).setBondDir(bestBondDir);
    wedgeBonds[BondHandle<Mol>(mol, bestBond).getIdx()] =
        std::make_unique<Chirality::WedgeInfoAtropisomer>(bond.getIdx(),
                                                          bestBondDir);
  } else {
    logNoGoodBond(mol, bond.descriptor());
    return false;
  }

  return true;
}

//! The body of Atropisomers::wedgeBondsFromAtropisomers.
template <class Mol, class ConfRef>
void wedgeBondsFromAtropisomers(Mol &mol, ConfRef conf,
                                WedgeInfoMap &wedgeBonds) {
  const MolHandle molecule(mol);
  // WedgeBondFromAtropisomerOneBond 2d/3d requires ring bond counts
  if (!molecule.getRingInfo()->isSssrOrBetter()) {
    molecule.findSSSR();
  }

  for (auto bond : molecule.bonds()) {
    auto bondStereo = bond.getStereo();

    if (bond.getBondType() != Bond::BondType::SINGLE ||
        (bondStereo != Bond::BondStereo::STEREOATROPCW &&
         bondStereo != Bond::BondStereo::STEREOATROPCCW) ||
        bond.getBeginAtom().getTotalDegree() < 2 ||
        bond.getEndAtom().getTotalDegree() < 2 ||
        bond.getBeginAtom().getTotalDegree() > 3 ||
        bond.getEndAtom().getTotalDegree() > 3) {
      continue;
    }

    if (molecule.hasConformer(conf)) {
      if (molecule.conformerIs3D(conf)) {
        wedgeBondFromAtropisomerOneBond3d(mol, bond.descriptor(), conf,
                                          wedgeBonds);
      } else {
        wedgeBondFromAtropisomerOneBond2d(mol, bond.descriptor(), conf,
                                          wedgeBonds);
      }
    } else {  // no conformer
      wedgeBondFromAtropisomerOneBondNoConf(mol, bond.descriptor(), wedgeBonds);
    }
  }
}

//! The body of Atropisomers::getAllAtomIdsForStereoGroup: the indices of
//! \c groupAtoms, then of each atom of \c groupBonds with another bond that is
//! a wedge or hash or that \c wedgeBonds picked for an atropisomer.
template <class Mol, class AtomRange, class BondRange>
void getAllAtomIdsForStereoGroup(const Mol &mol, const AtomRange &groupAtoms,
                                 const BondRange &groupBonds,
                                 std::vector<unsigned int> &atomIds,
                                 const WedgeInfoMap &wedgeBonds) {
  atomIds.clear();
  for (const auto atom : groupAtoms) {
    atomIds.push_back(AtomHandle<const Mol>(mol, atom).getIdx());
  }

  for (const auto bondRef : groupBonds) {
    // figure out which atoms of the bond get wedge/hash indications
    // mark the atom with the wedge/hash

    const BondHandle<const Mol> bond(mol, bondRef);
    const auto bondIdx = bond.getIdx();
    for (auto atom : {bond.getBeginAtom(), bond.getEndAtom()}) {
      const auto atomIdx = atom.getIdx();
      for (const auto atomBond : atom.bonds()) {
        if (atomBond.getIdx() == bondIdx) {
          continue;
        }

        const auto dir = atomBond.getBondDir();
        const auto wbi = wedgeBonds.find(atomBond.getIdx());
        if (dir == Bond::BEGINWEDGE || dir == Bond::BEGINDASH ||
            (wbi != wedgeBonds.end() &&
             wbi->second->getType() ==
                 Chirality::WedgeInfoType::WedgeInfoTypeAtropisomer)) {
          if (std::find(atomIds.begin(), atomIds.end(), atomIdx) ==
              atomIds.end()) {
            atomIds.push_back(atomIdx);
          }
        }
      }
    }
  }
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerWedging

#endif
