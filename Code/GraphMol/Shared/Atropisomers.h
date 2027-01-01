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
//! v2's; each includes its handle specializations first. The namespace is
//! not Shared::Atropisomers, which would hide RDKit::Atropisomers from the
//! other Shared namespaces. A conformer is a ConfRef the molecule handle reads,
//! which may name none.
#ifndef RD_SHARED_ATROPISOMERS_H
#define RD_SHARED_ATROPISOMERS_H

#include <Geometry/point.h>
#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolHandles.h>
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
  const MolHandle molecule(mol);
  const auto numGroups = molecule.numStereoGroups();
  if (!numGroups) {
    return;
  }
  using AtomRef =
      std::ranges::range_value_t<decltype(molecule.stereoGroupAtoms(0))>;
  using BondRef =
      std::ranges::range_value_t<decltype(molecule.stereoGroupBonds(0))>;
  auto newGroups = molecule.newStereoGroups();
  for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
    std::vector<AtomRef> okatoms;
    std::vector<BondRef> okbonds;

    for (const auto atom : molecule.stereoGroupAtoms(groupIdx)) {
      bool foundAtrop = false;
      for (const auto bond : AtomHandle<Mol>(mol, atom).bonds()) {
        if (bond.getStereo() == BondStereo::STEREOATROPCCW ||
            bond.getStereo() == BondStereo::STEREOATROPCW) {
          foundAtrop = true;
          if (std::find(okbonds.begin(), okbonds.end(), bond.descriptor()) ==
              okbonds.end()) {
            okbonds.push_back(bond.descriptor());
          }
        }
      }

      if (!foundAtrop) {
        okatoms.push_back(atom);
      }
    }

    if (okbonds.empty()) {
      molecule.copyStereoGroup(groupIdx, newGroups);
    } else {
      MolHandle<Mol>::addStereoGroup(newGroups,
                                     molecule.stereoGroupType(groupIdx),
                                     std::move(okatoms), std::move(okbonds));
    }
  }
  molecule.setStereoGroups(std::move(newGroups));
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
  atomsAndBondVects[0].first =
      BondHandle<const Mol>(mol, bond).beginAtomDescriptor();
  atomsAndBondVects[1].first =
      BondHandle<const Mol>(mol, bond).endAtomDescriptor();

  for (int bondAtomIndex = 0; bondAtomIndex < 2; ++bondAtomIndex) {
    auto &[atom, bonds] = atomsAndBondVects[bondAtomIndex];
    auto atomBonds = AtomHandle<const Mol>(mol, atom).bondDescriptors();
    for (const auto nbrBond : atomBonds) {
      if (nbrBond == bond) {
        continue;  // a bond is NOT its own neighbor
      }
      bonds.push_back(nbrBond);
    }
    if (bonds.empty()) {
      return false;  // no neighbor bonds found
    }

    // make sure the bond with the lowest atom is first
    const auto atomIdx = AtomHandle<const Mol>(mol, atom).getIdx();
    if (bonds.size() == 2 &&
        BondHandle<const Mol>(mol, bonds[1]).getOtherAtomIdx(atomIdx) <
            BondHandle<const Mol>(mol, bonds[0]).getOtherAtomIdx(atomIdx)) {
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
bool getBondFrameOfReference(const Mol &mol, BondRef bondRef, ConfRef conf,
                             RDGeom::Point3D &xAxis, RDGeom::Point3D &yAxis,
                             RDGeom::Point3D &zAxis) {
  const MolHandle molecule(mol);
  const BondHandle<const Mol> bond(mol, bondRef);
  xAxis = molecule.conformerAtomPos(conf, bond.getEndAtomIdx()) -
          molecule.conformerAtomPos(conf, bond.getBeginAtomIdx());
  if (xAxis.length() < REALLY_SMALL_BOND_LEN) {
    return false;  // bond len is xero
  }
  xAxis.normalize();
  if (!molecule.conformerIs3D(conf)) {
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
  const MolHandle molecule(mol);
  PRECONDITION(
      atomAndBondVec.second.size() > 0 && atomAndBondVec.second.size() < 3,
      "bad bond size");
  const auto atomIdx =
      AtomHandle<const Mol>(mol, atomAndBondVec.first).getIdx();
  const auto &atomPos = molecule.conformerAtomPos(conf, atomIdx);

  bondVec = molecule.conformerAtomPos(
                conf, BondHandle<const Mol>(mol, atomAndBondVec.second[0])
                          .getOtherAtomIdx(atomIdx)) -
            atomPos;  // in old frame of reference

  bondVec = RDGeom::Point3D(0.0, bondVec.dotProduct(yAxis),
                            bondVec.dotProduct(zAxis));  // in new frame

  // make sure the other atom is on the other side

  if (atomAndBondVec.second.size() == 2) {
    RDGeom::Point3D otherVec =
        molecule.conformerAtomPos(
            conf, BondHandle<const Mol>(mol, atomAndBondVec.second[1])
                      .getOtherAtomIdx(atomIdx)) -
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
std::pair<bool, BondDir> getBondDir(const Mol &mol, BondRef bondRef,
                                    const AtomAndBonds &atomAndBondVec) {
  const BondHandle<const Mol> bond(mol, bondRef);
  auto bond1Dir =
      BondHandle<const Mol>(mol, atomAndBondVec.second[0]).getBondDir();
  if (bond1Dir != Bond::BEGINWEDGE && bond1Dir != Bond::BEGINDASH) {
    bond1Dir = Bond::NONE;  //  we dont care if it any thing else
  }
  auto bond2Dir =
      atomAndBondVec.second.size() == 2
          ? BondHandle<const Mol>(mol, atomAndBondVec.second[1]).getBondDir()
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
        << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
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
void detectAtropisomerChiralityOneBond(Mol &mol, BondRef bondRef,
                                       ConfRef conf) {
  const MolHandle molecule(mol);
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
  const BondHandle<Mol> bond(mol, bondRef);

  // one vector for each end - each one - should end up with 1 or 2 entries
  std::pair<AtomDescriptor<Mol>, std::vector<BondRef>> atomAndBondVecs[2];
  if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(mol, bond.descriptor(),
                                                     atomAndBondVecs)) {
    return;  // not an atropisomer
  }

  // make sure we do not have wiggle bonds

  for (const auto &atomAndBondVec : atomAndBondVecs) {
    for (const auto endBond : atomAndBondVec.second) {
      if (BondHandle<Mol>(mol, endBond).getBondDir() == Bond::UNKNOWN) {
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

  if (!molecule.hasConformer(conf)) {
    const auto bond1DirResult =
        getBondDir(mol, bond.descriptor(), atomAndBondVecs[0]);
    if (!bond1DirResult.first) {
      return;
    }
    const auto bond2DirResult =
        getBondDir(mol, bond.descriptor(), atomAndBondVecs[1]);
    if (!bond2DirResult.first) {
      return;
    }
    if (bond1DirResult.second == bond2DirResult.second) {
      BOOST_LOG(rdWarningLog)
          << "inconsistent bond wedging for an atropisomer.  Atoms are: "
          << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
      return;
    }

    if (bond1DirResult.second == Bond::BEGINWEDGE ||
        bond2DirResult.second == Bond::BEGINDASH) {
      bond.setStereo(BondStereo::STEREOATROPCCW);
    } else if (bond1DirResult.second == Bond::BEGINDASH ||
               bond2DirResult.second == Bond::BEGINWEDGE) {
      bond.setStereo(BondStereo::STEREOATROPCW);
    }

    return;
  }

  // create a frame of reference that has its X-axis along the atrop bond

  RDGeom::Point3D xAxis, yAxis, zAxis;
  if (!getBondFrameOfReference(mol, bond.descriptor(), conf, xAxis, yAxis,
                               zAxis)) {
    // connot percieve atroisomer
    BOOST_LOG(rdWarningLog)
        << "Failed to get a frame of reference along an atropisomer bond - "
           "atoms are: "
        << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
    return;
  }
  RDGeom::Point3D bondVecs[2];  // one bond vector from each end of the
                                // potential atropisomer bond

  const bool is3D = molecule.conformerIs3D(conf);
  for (int bondAtomIndex = 0; bondAtomIndex < 2; ++bondAtomIndex) {
    const auto &[endAtom, endBonds] = atomAndBondVecs[bondAtomIndex];
    auto &bondVec = bondVecs[bondAtomIndex];
    // if the conf is 2D, we use the wedge bonds to set the coords for the
    // projected vector onto the xAxis perpendicular plane (looking down
    // the atrop bond )

    if (!is3D) {
      const auto bondDirResult =
          getBondDir(mol, bond.descriptor(), atomAndBondVecs[bondAtomIndex]);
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
      const auto endAtomIdx = AtomHandle<Mol>(mol, endAtom).getIdx();
      const auto &endAtomPos = molecule.conformerAtomPos(conf, endAtomIdx);
      RDGeom::Point3D tempBondVec =
          molecule.conformerAtomPos(
              conf,
              BondHandle<Mol>(mol, endBonds[0]).getOtherAtomIdx(endAtomIdx)) -
          endAtomPos;
      bondVec = RDGeom::Point3D(0.0, tempBondVec.dotProduct(yAxis),
                                tempBondVec.dotProduct(zAxis));

      if (endBonds.size() == 2) {
        tempBondVec =
            molecule.conformerAtomPos(
                conf,
                BondHandle<Mol>(mol, endBonds[1]).getOtherAtomIdx(endAtomIdx)) -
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
              << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx()
              << std::endl;
          return;
        }
      }

      if (bondVec.length() < REALLY_SMALL_BOND_LEN) {
        BOOST_LOG(rdWarningLog)
            << "Failed to find a bond on one end of an atropisomer that is NOT "
               "co-linear - atoms are: "
            << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx()
            << std::endl;
        return;
      }
    }
  }

  auto crossProduct = bondVecs[1].crossProduct(bondVecs[0]);

  if (crossProduct.x > REALLY_SMALL_BOND_LEN) {
    bond.setStereo(BondStereo::STEREOATROPCCW);
  } else if (crossProduct.x < -REALLY_SMALL_BOND_LEN) {
    bond.setStereo(BondStereo::STEREOATROPCW);
  } else {
    BOOST_LOG(rdWarningLog)
        << "The 2 defining bonds for an atropisomer are co-planar - atoms are: "
        << bond.getBeginAtomIdx() << " " << bond.getEndAtomIdx() << std::endl;
    return;
  }
}

//! The body of Atropisomers::detectAtropisomerChirality. \c conf names the
//! conformer whose coordinates place the wedges, or none; it belongs to
//! \c mol.
template <class Mol, class ConfRef>
void detectAtropisomerChirality(Mol &mol, ConfRef conf,
                                bool replaceExistingTags) {
  const MolHandle molecule(mol);

  std::set<BondDescriptor<Mol>> bondsToTry;

  if (replaceExistingTags && molecule.hasConformer(conf) &&
      molecule.conformerIs3D(conf)) {
    for (const auto bond : molecule.bonds()) {
      if (isAtropisomerStereo(bond.getStereo())) {
        bondsToTry.insert(bond.descriptor());
      }
    }
  }

  for (const auto bond : molecule.bonds()) {
    const auto bondType = bond.getBondType();
    const auto bondDir = bond.getBondDir();
    if ((bondType == Bond::SINGLE || bondType == Bond::AROMATIC) &&
        (bondDir == BondDir::BEGINDASH || bondDir == BondDir::BEGINWEDGE)) {
      for (const auto nbrBond : bond.getBeginAtom().bonds()) {
        if (nbrBond == bond) {
          continue;  // a bond is NOT its own neighbor
        }
        if (!replaceExistingTags && isAtropisomerStereo(nbrBond.getStereo())) {
          continue;
        }
        bondsToTry.insert(nbrBond.descriptor());
      }
    }
  }

  if (replaceExistingTags) {
    for (const auto bondRef : bondsToTry) {
      const BondHandle<Mol> bond(mol, bondRef);
      if (isAtropisomerStereo(bond.getStereo())) {
        bond.setStereo(BondStereo::STEREONONE);
      }
    }
  }

  if (bondsToTry.empty()) {
    return;
  }

  // First, do a simple check with TotalDegree to see if any bonds might be
  // candidates before doing the expensive hybridization calculation.
  bool anyBondPassesDegreeCheck = false;
  for (const auto bondRef : bondsToTry) {
    const BondHandle<Mol> bondToTry(mol, bondRef);
    const auto beginAtom = bondToTry.getBeginAtom();
    const auto endAtom = bondToTry.getEndAtom();
    if (beginAtom.needsUpdatePropertyCache()) {
      beginAtom.updatePropertyCache(false);
    }
    if (endAtom.needsUpdatePropertyCache()) {
      endAtom.updatePropertyCache(false);
    }

    if (bondToTry.getBondType() == Bond::SINGLE &&
        bondToTry.getStereo() != BondStereo::STEREOANY &&
        beginAtom.getTotalDegree() >= 2 && beginAtom.getTotalDegree() <= 3 &&
        endAtom.getTotalDegree() >= 2 && endAtom.getTotalDegree() <= 3) {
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
  bool needsUpdate = molecule.needsUpdatePropertyCache();
  if (!needsUpdate) {
    for (const auto atom : molecule.atoms()) {
      if (atom.getAtomicNum() != 0 &&
          atom.getHybridization() == Atom::HybridizationType::UNSPECIFIED) {
        needsUpdate = true;
        break;
      }
    }
  }
  if (needsUpdate) {
    molecule.updatePropertyCache(false);
    molecule.setConjugation();
    molecule.setHybridization();
  }

  for (const auto bondRef : bondsToTry) {
    const BondHandle<Mol> bondToTry(mol, bondRef);
    if (bondToTry.getBondType() != Bond::SINGLE ||
        bondToTry.getStereo() == BondStereo::STEREOANY ||
        // before, we checked only on totalDegree = 2 or 3,
        // but this causes false positives for something like a chiral sulfoxide
        // since the S is tetrahedral (sp3) but has only 3 substituents.
        // the hybridization code relies on totalDegree,
        // but modified to include and making sure to include conjugation
        // so while this is more expensive per molecule, it is closer to intent
        bondToTry.getBeginAtom().getHybridization() != Atom::SP2 ||
        bondToTry.getEndAtom().getHybridization() != Atom::SP2) {
      continue;
    }

    detectAtropisomerChiralityOneBond(mol, bondToTry.descriptor(), conf);
  }
}
}  // namespace
}  // namespace RDKit::Shared::AtropisomerDetection

#endif
