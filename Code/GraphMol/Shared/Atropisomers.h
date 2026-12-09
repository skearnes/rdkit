//
//  Copyright (C) 2004-2021 Tad hurst/CDD  and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Atropisomers.h
//! The bodies of cleanupAtropisomerStereoGroups, getAtropisomerAtomsAndBonds,
//! and detectAtropisomerChirality, as templates over the molecule type.
//! Atropisomers.cpp builds them for v1's molecules and V2/Atropisomers.cpp for
//! v2's; each includes its MolAccessor specialization first. The namespace is
//! not Shared::Atropisomers, which would hide RDKit::Atropisomers from the
//! other Shared namespaces. A conformer is a ConfRef the accessor reads, which
//! may name none.
#ifndef RD_SHARED_ATROPISOMERS_H
#define RD_SHARED_ATROPISOMERS_H

#include <Geometry/point.h>
#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>

#include <algorithm>
#include <cmath>
#include <ranges>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit::Shared::AtropisomerCleanup {
using BondStereo = Bond::BondStereo;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol>
void cleanupAtropisomerStereoGroups(Mol &mol) {
  using A = MolAccessor<Mol>;
  const auto numGroups = A::numStereoGroups(mol);
  if (!numGroups) {
    return;
  }
  using AtomRef =
      std::ranges::range_value_t<decltype(A::stereoGroupAtoms(mol, 0))>;
  using BondRef =
      std::ranges::range_value_t<decltype(A::stereoGroupBonds(mol, 0))>;
  auto newGroups = A::newStereoGroups(mol);
  for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
    std::vector<AtomRef> okatoms;
    std::vector<BondRef> okbonds;

    for (const auto atom : A::stereoGroupAtoms(mol, groupIdx)) {
      bool foundAtrop = false;
      for (const auto bond : A::atomBonds(mol, atom)) {
        if (A::bondStereo(mol, bond) == BondStereo::STEREOATROPCCW ||
            A::bondStereo(mol, bond) == BondStereo::STEREOATROPCW) {
          foundAtrop = true;
          if (std::find(okbonds.begin(), okbonds.end(), bond) ==
              okbonds.end()) {
            okbonds.push_back(bond);
          }
        }
      }

      if (!foundAtrop) {
        okatoms.push_back(atom);
      }
    }

    if (okbonds.empty()) {
      A::copyStereoGroup(mol, groupIdx, newGroups);
    } else {
      A::addStereoGroup(newGroups, A::stereoGroupType(mol, groupIdx),
                        std::move(okatoms), std::move(okbonds));
    }
  }
  A::setStereoGroups(mol, std::move(newGroups));
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerCleanup

namespace RDKit::Shared::AtropisomerBonds {
namespace {
//! The body of Atropisomers::getAtropisomerAtomsAndBonds: each end atom of
//! \c bond with its other bonds, the bond to the lower-indexed neighbor first
//! when there are two. Returns false if an end has no other bond.
template <class Mol, class BondRef, class AtomAndBonds>
bool getAtropisomerAtomsAndBonds(const Mol &mol, BondRef bond,
                                 AtomAndBonds atomsAndBondVects[2]) {
  using A = MolAccessor<Mol>;
  atomsAndBondVects[0].first = A::beginAtom(mol, bond);
  atomsAndBondVects[1].first = A::endAtom(mol, bond);

  for (int bondAtomIndex = 0; bondAtomIndex < 2; ++bondAtomIndex) {
    auto &[atom, bonds] = atomsAndBondVects[bondAtomIndex];
    for (const auto nbrBond : A::atomBonds(mol, atom)) {
      if (nbrBond == bond) {
        continue;  // a bond is NOT its own neighbor
      }
      bonds.push_back(nbrBond);
    }
    if (bonds.empty()) {
      return false;  // no neighbor bonds found
    }

    // make sure the bond with the lowest atom is first
    const auto atomIdx = A::atomIndex(mol, atom);
    if (bonds.size() == 2 && A::otherAtomIndex(mol, bonds[1], atomIdx) <
                                 A::otherAtomIndex(mol, bonds[0], atomIdx)) {
      std::swap(bonds[0], bonds[1]);
    }
  }

  return true;
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerBonds

namespace RDKit::Shared::AtropisomerDetection {
using BondDir = Bond::BondDir;
using BondStereo = Bond::BondStereo;

namespace {
constexpr double REALLY_SMALL_BOND_LEN = 0.0000001;

inline bool isAtropisomerStereo(BondStereo stereo) {
  return stereo == BondStereo::STEREOATROPCW ||
         stereo == BondStereo::STEREOATROPCCW;
}

//! Sets \c xAxis along \c bond, from its begin atom to its end atom. For a 2D
//! conformer \c yAxis lies in the plane and \c zAxis is perpendicular to it;
//! for a 3D one they are arbitrary. Returns false if the bond has no length.
template <class Mol, class BondRef, class ConfRef>
bool getBondFrameOfReference(const Mol &mol, BondRef bond, ConfRef conf,
                             RDGeom::Point3D &xAxis, RDGeom::Point3D &yAxis,
                             RDGeom::Point3D &zAxis) {
  using A = MolAccessor<Mol>;
  xAxis = A::conformerAtomPos(mol, conf, A::endAtomIndex(mol, bond)) -
          A::conformerAtomPos(mol, conf, A::beginAtomIndex(mol, bond));
  if (xAxis.length() < REALLY_SMALL_BOND_LEN) {
    return false;  // bond len is xero
  }
  xAxis.normalize();
  if (!A::conformerIs3D(mol, conf)) {
    yAxis = RDGeom::Point3D(-xAxis.y, xAxis.x, 0);
    yAxis.normalize();
    zAxis = RDGeom::Point3D(0.0, 0.0, 1.0);
    return true;
  }

  // here for 3D conf

  if (fabs(xAxis.x) > REALLY_SMALL_BOND_LEN ||
      fabs(xAxis.y) > REALLY_SMALL_BOND_LEN) {
    zAxis = RDGeom::Point3D(
        0, 0, 1);  // since X or Y value of the new x xaxis is NOT 0, this
                   // new temp z axis cannnot be colinear with it
  } else {
    zAxis = RDGeom::Point3D(1, 0, 0);  // since the new x axis is exactly along
                                       // the (old) z axis, this new temp z axis
                                       // is NOT colinear with it
  }

  yAxis = zAxis.crossProduct(xAxis);
  zAxis = xAxis.crossProduct(yAxis);
  yAxis.normalize();
  zAxis.normalize();

  return true;
}

//! Sets \c bondVec to the normalized projection, onto the plane of \c yAxis
//! and \c zAxis, of the first bond out of one end of an atropisomer bond, or
//! the opposite of the second's when the first is collinear with the
//! atropisomer bond. Returns false, with a warning, if the end's two bonds are
//! on the same side or both are collinear.
template <class Mol, class AtomAndBonds, class ConfRef>
bool getAtropIsomerEndVect(const Mol &mol, const AtomAndBonds &atomAndBondVec,
                           const RDGeom::Point3D &yAxis,
                           const RDGeom::Point3D &zAxis, ConfRef conf,
                           RDGeom::Point3D &bondVec) {
  using A = MolAccessor<Mol>;
  PRECONDITION(
      atomAndBondVec.second.size() > 0 && atomAndBondVec.second.size() < 3,
      "bad bond size");
  const auto atomIdx = A::atomIndex(mol, atomAndBondVec.first);
  const auto &atomPos = A::conformerAtomPos(mol, conf, atomIdx);

  bondVec = A::conformerAtomPos(
                mol, conf,
                A::otherAtomIndex(mol, atomAndBondVec.second[0], atomIdx)) -
            atomPos;  // in old frame of reference

  bondVec = RDGeom::Point3D(0.0, bondVec.dotProduct(yAxis),
                            bondVec.dotProduct(zAxis));  // in new frame

  // make sure the other atom is on the other side

  if (atomAndBondVec.second.size() == 2) {
    RDGeom::Point3D otherVec =
        A::conformerAtomPos(
            mol, conf,
            A::otherAtomIndex(mol, atomAndBondVec.second[1], atomIdx)) -
        atomPos;  // in old frame of reference
    otherVec = RDGeom::Point3D(0.0, otherVec.dotProduct(yAxis),
                               otherVec.dotProduct(zAxis));  // in new frame

    if (bondVec.length() < REALLY_SMALL_BOND_LEN) {
      bondVec = -otherVec;  // put it on the other side of otherVec
    } else if (bondVec.dotProduct(otherVec) > REALLY_SMALL_BOND_LEN) {
      // the product of dotproducts (y-values) should be
      // negative (or at least zero)
      BOOST_LOG(rdWarningLog)
          << "Both bonds on one end of an atropisomer are on the same side - "
             "atoms is : "
          << atomIdx << std::endl;
      return false;
    }
  }
  if (bondVec.length() < REALLY_SMALL_BOND_LEN) {
    BOOST_LOG(rdWarningLog)
        << "Could not find a bond on one end of an atropisomer that is not "
           "co-linear - atoms are : "
        << atomIdx << std::endl;
    return false;
  }

  bondVec.normalize();
  return true;
}

//! The wedge direction of one end of atropisomer bond \c bond: the direction
//! of the end's first bond, or the opposite of its second's, or NONE if
//! neither is wedged. The first member is false, with a warning, if the two
//! bonds have the same direction.
template <class Mol, class BondRef, class AtomAndBonds>
std::pair<bool, BondDir> getBondDir(const Mol &mol, BondRef bond,
                                    const AtomAndBonds &atomAndBondVec) {
  using A = MolAccessor<Mol>;
  auto bond1Dir = A::bondDir(mol, atomAndBondVec.second[0]);
  if (bond1Dir != Bond::BEGINWEDGE && bond1Dir != Bond::BEGINDASH) {
    bond1Dir = Bond::NONE;  //  we dont care if it any thing else
  }
  auto bond2Dir = atomAndBondVec.second.size() == 2
                      ? A::bondDir(mol, atomAndBondVec.second[1])
                      : Bond::NONE;
  if (bond2Dir != Bond::BEGINWEDGE && bond2Dir != Bond::BEGINDASH) {
    bond2Dir = Bond::NONE;
  }

  // if both are set to a direction, they must NOT be the same - one
  // must be a dash and the other a hash

  if (bond1Dir != Bond::NONE && bond2Dir != Bond::NONE &&
      bond1Dir == bond2Dir) {
    BOOST_LOG(rdWarningLog)
        << "The bonds on one end of an atropisomer are both UP or both DOWN - "
           "atoms are: "
        << A::beginAtomIndex(mol, bond) << " " << A::endAtomIndex(mol, bond)
        << std::endl;
    return {false, BondDir::NONE};
  }

  if (bond1Dir == Bond::BEGINWEDGE || bond2Dir == Bond::BEGINDASH) {
    return {true, BondDir::BEGINWEDGE};
  }
  if (bond1Dir == Bond::BEGINDASH || bond2Dir == Bond::BEGINWEDGE) {
    return {true, BondDir::BEGINDASH};
  }
  return {true, BondDir::NONE};
}

//! Sets the atropisomer stereo of \c bond from the wedges at its ends and, if
//! \c conf names a conformer, its coordinates.
template <class Mol, class BondRef, class ConfRef>
void detectAtropisomerChiralityOneBond(Mol &mol, BondRef bond, ConfRef conf) {
  // the approach is this:
  // we will view the system along the line from the potential atropisomer
  // bond, from atom1 to atom 2 and we do a coordinate transformation to
  // the plane of reference where that vector, from a1 to a2, is the x-AXIS.
  // For 2D, the y axis is in the 2D plane, and the zaxis is perpendicaul to
  // the 2D plane For 3D, the Y and Z axes are taken arbitrarily to form
  // a right-handed system with the X-axis.
  //  atoms 1 and 2 each have one or two bonds out from the main potential
  //  atrop bond. for each end of the main bond, we find a vector to reprent
  //  the neighbor atom with the smallest index as its projection onto the
  //  x=0 plane.
  // (In 2d, this projection is on the y-AXIS for the end that does NOT have
  // a wedge/hash bond, and  on the z axis - out of the plane - for the end
  // that does have a wedge/hash). The chirality is recorded as the
  // direction we rotate from, atom 1's projection to atom2's proejection -
  // either clockwise or counter clockwise
  using A = MolAccessor<Mol>;
  using AtomRef = decltype(A::beginAtom(mol, bond));

  // one vector for each end - each one - should end up with 1 or 2 entries
  std::pair<AtomRef, std::vector<BondRef>> atomAndBondVecs[2];
  if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(mol, bond,
                                                     atomAndBondVecs)) {
    return;  // not an atropisomer
  }

  // make sure we do not have wiggle bonds

  for (const auto &atomAndBondVec : atomAndBondVecs) {
    for (const auto endBond : atomAndBondVec.second) {
      if (A::bondDir(mol, endBond) == Bond::UNKNOWN) {
        return;  // not an atropisomer
      }
    }
  }

  // the convention is that in the absence of coords, the coordiates are choosen
  // with the lowest numbered atom of the atrop bond down, and the other atom
  // straight up.
  // On each end, the lowest numbered connecting atom is on the left
  //
  //              a      b
  //               \   /
  //                 c
  //                 |
  //                 d
  //               /   \     aaa
  //              e      f
  //
  // where  c > d
  //        a < b
  //        e < f

  if (!A::hasConformer(mol, conf)) {
    const auto bond1DirResult = getBondDir(mol, bond, atomAndBondVecs[0]);
    if (!bond1DirResult.first) {
      return;
    }
    const auto bond2DirResult = getBondDir(mol, bond, atomAndBondVecs[1]);
    if (!bond2DirResult.first) {
      return;
    }
    if (bond1DirResult.second == bond2DirResult.second) {
      BOOST_LOG(rdWarningLog)
          << "inconsistent bond wedging for an atropisomer.  Atoms are: "
          << A::beginAtomIndex(mol, bond) << " " << A::endAtomIndex(mol, bond)
          << std::endl;
      return;
    }

    if (bond1DirResult.second == Bond::BEGINWEDGE ||
        bond2DirResult.second == Bond::BEGINDASH) {
      A::setBondStereo(mol, bond, BondStereo::STEREOATROPCCW);
    } else if (bond1DirResult.second == Bond::BEGINDASH ||
               bond2DirResult.second == Bond::BEGINWEDGE) {
      A::setBondStereo(mol, bond, BondStereo::STEREOATROPCW);
    }

    return;
  }

  // create a frame of reference that has its X-axis along the atrop bond

  RDGeom::Point3D xAxis, yAxis, zAxis;
  if (!getBondFrameOfReference(mol, bond, conf, xAxis, yAxis, zAxis)) {
    // connot percieve atroisomer
    BOOST_LOG(rdWarningLog)
        << "Failed to get a frame of reference along an atropisomer bond - "
           "atoms are: "
        << A::beginAtomIndex(mol, bond) << " " << A::endAtomIndex(mol, bond)
        << std::endl;
    return;
  }
  RDGeom::Point3D bondVecs[2];  // one bond vector from each end of the
                                // potential atropisomer bond

  const bool is3D = A::conformerIs3D(mol, conf);
  for (int bondAtomIndex = 0; bondAtomIndex < 2; ++bondAtomIndex) {
    const auto &[endAtom, endBonds] = atomAndBondVecs[bondAtomIndex];
    auto &bondVec = bondVecs[bondAtomIndex];
    // if the conf is 2D, we use the wedge bonds to set the coords for the
    // projected vector onto the xAxis perpendicular plane (looking down
    // the atrop bond )

    if (!is3D) {
      const auto bondDirResult =
          getBondDir(mol, bond, atomAndBondVecs[bondAtomIndex]);
      if (!bondDirResult.first) {
        return;
      }

      if (!getAtropIsomerEndVect(mol, atomAndBondVecs[bondAtomIndex], yAxis,
                                 zAxis, conf, bondVec)) {
        return;
      }

      if (bondDirResult.second == Bond::BEGINWEDGE) {
        bondVec.y *= 0.707;
        bondVec.z = fabs(bondVec.y);
      } else if (bondDirResult.second == Bond::BEGINDASH) {
        bondVec.y *= 0.707;
        bondVec.z = -fabs(bondVec.y);
      }
    } else {  // the conf is 3D
      // find the projection of the bond(s) on this end in the frame of
      // reference's  x=0  plane
      const auto endAtomIdx = A::atomIndex(mol, endAtom);
      const auto &endAtomPos = A::conformerAtomPos(mol, conf, endAtomIdx);
      RDGeom::Point3D tempBondVec =
          A::conformerAtomPos(mol, conf,
                              A::otherAtomIndex(mol, endBonds[0], endAtomIdx)) -
          endAtomPos;
      bondVec = RDGeom::Point3D(0.0, tempBondVec.dotProduct(yAxis),
                                tempBondVec.dotProduct(zAxis));

      if (endBonds.size() == 2) {
        tempBondVec =
            A::conformerAtomPos(
                mol, conf, A::otherAtomIndex(mol, endBonds[1], endAtomIdx)) -
            endAtomPos;

        // get the projection of the 2nd bond on the x=0 plane

        RDGeom::Point3D otherBondVec = RDGeom::Point3D(
            0.0, tempBondVec.dotProduct(yAxis), tempBondVec.dotProduct(zAxis));

        // if the first atom is co-linear with the main atrop bond, use
        // the opposite of the 2nd atom

        if (bondVec.length() < REALLY_SMALL_BOND_LEN) {
          bondVec = -otherBondVec;  // note - it might still be co-linear-
                                    // this is checked below
        } else if (bondVec.dotProduct(otherBondVec) > REALLY_SMALL_BOND_LEN) {
          BOOST_LOG(rdWarningLog)
              << "Both bonds on one end of an atropisomer are on the same "
                 "side - atoms are: "
              << A::beginAtomIndex(mol, bond) << " "
              << A::endAtomIndex(mol, bond) << std::endl;
          return;
        }
      }

      if (bondVec.length() < REALLY_SMALL_BOND_LEN) {
        BOOST_LOG(rdWarningLog)
            << "Failed to find a bond on one end of an atropisomer that is NOT "
               "co-linear - atoms are: "
            << A::beginAtomIndex(mol, bond) << " " << A::endAtomIndex(mol, bond)
            << std::endl;
        return;
      }
    }
  }

  auto crossProduct = bondVecs[1].crossProduct(bondVecs[0]);

  if (crossProduct.x > REALLY_SMALL_BOND_LEN) {
    A::setBondStereo(mol, bond, BondStereo::STEREOATROPCCW);
  } else if (crossProduct.x < -REALLY_SMALL_BOND_LEN) {
    A::setBondStereo(mol, bond, BondStereo::STEREOATROPCW);
  } else {
    BOOST_LOG(rdWarningLog)
        << "The 2 defining bonds for an atropisomer are co-planar - atoms are: "
        << A::beginAtomIndex(mol, bond) << " " << A::endAtomIndex(mol, bond)
        << std::endl;
    return;
  }
}

//! The body of Atropisomers::detectAtropisomerChirality. \c conf names the
//! conformer whose coordinates place the wedges, or none; it belongs to
//! \c mol.
template <class Mol, class ConfRef>
void detectAtropisomerChirality(Mol &mol, ConfRef conf,
                                bool replaceExistingTags) {
  using A = MolAccessor<Mol>;
  using BondRef = std::remove_cvref_t<decltype(*A::bonds(mol).begin())>;

  std::set<BondRef> bondsToTry;

  if (replaceExistingTags && A::hasConformer(mol, conf) &&
      A::conformerIs3D(mol, conf)) {
    for (const auto bond : A::bonds(mol)) {
      if (isAtropisomerStereo(A::bondStereo(mol, bond))) {
        bondsToTry.insert(bond);
      }
    }
  }

  for (const auto bond : A::bonds(mol)) {
    const auto bondType = A::bondType(mol, bond);
    const auto bondDir = A::bondDir(mol, bond);
    if ((bondType == Bond::SINGLE || bondType == Bond::AROMATIC) &&
        (bondDir == BondDir::BEGINDASH || bondDir == BondDir::BEGINWEDGE)) {
      for (const auto nbrBond : A::atomBonds(mol, A::beginAtom(mol, bond))) {
        if (nbrBond == bond) {
          continue;  // a bond is NOT its own neighbor
        }
        if (!replaceExistingTags &&
            isAtropisomerStereo(A::bondStereo(mol, nbrBond))) {
          continue;
        }
        bondsToTry.insert(nbrBond);
      }
    }
  }

  if (replaceExistingTags) {
    for (const auto bond : bondsToTry) {
      if (isAtropisomerStereo(A::bondStereo(mol, bond))) {
        A::setBondStereo(mol, bond, BondStereo::STEREONONE);
      }
    }
  }

  if (bondsToTry.empty()) {
    return;
  }

  // First, do a simple check with TotalDegree to see if any bonds might be
  // candidates before doing the expensive hybridization calculation.
  bool anyBondPassesDegreeCheck = false;
  for (const auto bondToTry : bondsToTry) {
    const auto beginAtom = A::beginAtom(mol, bondToTry);
    const auto endAtom = A::endAtom(mol, bondToTry);
    if (A::atomNeedsUpdatePropertyCache(mol, beginAtom)) {
      A::updatePropertyCache(mol, beginAtom);
    }
    if (A::atomNeedsUpdatePropertyCache(mol, endAtom)) {
      A::updatePropertyCache(mol, endAtom);
    }

    if (A::bondType(mol, bondToTry) == Bond::SINGLE &&
        A::bondStereo(mol, bondToTry) != BondStereo::STEREOANY &&
        A::totalDegree(mol, beginAtom) >= 2 &&
        A::totalDegree(mol, beginAtom) <= 3 &&
        A::totalDegree(mol, endAtom) >= 2 &&
        A::totalDegree(mol, endAtom) <= 3) {
      anyBondPassesDegreeCheck = true;
      break;
    }
  }

  if (!anyBondPassesDegreeCheck) {
    return;
  }

  // defer cache update on the whole mol unless we actually have bonds to try
  // we need to do an update on the whole mol and not just incident atoms
  // because we need to calculate hybridization, which is non-local
  bool needsUpdate = A::needsUpdatePropertyCaches(mol);
  if (!needsUpdate) {
    for (const auto atom : A::atoms(mol)) {
      if (A::atomicNum(mol, atom) != 0 &&
          A::hybridization(mol, atom) == Atom::HybridizationType::UNSPECIFIED) {
        needsUpdate = true;
        break;
      }
    }
  }
  if (needsUpdate) {
    A::updatePropertyCaches(mol, false);
    A::setConjugation(mol);
    A::setHybridization(mol);
  }

  for (const auto bondToTry : bondsToTry) {
    if (A::bondType(mol, bondToTry) != Bond::SINGLE ||
        A::bondStereo(mol, bondToTry) == BondStereo::STEREOANY ||
        // before, we checked only on totalDegree = 2 or 3,
        // but this causes false positives for something like a chiral sulfoxide
        // since the S is tetrahedral (sp3) but has only 3 substituents.
        // the hybridization code relies on totalDegree,
        // but modified to include and making sure to include conjugation
        // so while this is more expensive per molecule, it is closer to intent
        A::hybridization(mol, A::beginAtom(mol, bondToTry)) != Atom::SP2 ||
        A::hybridization(mol, A::endAtom(mol, bondToTry)) != Atom::SP2) {
      continue;
    }

    detectAtropisomerChiralityOneBond(mol, bondToTry, conf);
  }
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerDetection

#endif
