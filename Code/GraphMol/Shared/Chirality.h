//
//  Copyright (C) 2004-2024 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Chirality.h
//! The bodies of cleanupStereoGroups, cleanupChirality, findStereoAtoms,
//! setBondStereoFromDirections, and the non-legacy stereo perception of
//! assignStereochemistry, as templates over the molecule type. Chirality.cpp
//! builds them for v1's molecules and V2/Chirality.cpp for v2's; each includes
//! its handle specializations first. The namespace is not
//! Shared::Chirality, which would hide RDKit::Chirality from the other Shared
//! namespaces.
#ifndef RD_SHARED_CHIRALITY_H
#define RD_SHARED_CHIRALITY_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/Atropisomers.h>
#include <GraphMol/Shared/FindStereo.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <ranges>
#include <utility>
#include <vector>

namespace RDKit::Shared::ChiralityCleanup {
using BondStereo = Bond::BondStereo;
using ChiralType = Atom::ChiralType;
using HybridizationType = Atom::HybridizationType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol>
void cleanupStereoGroups(Mol &mol) {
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
    bool keep = true;
    for (const auto atom : molecule.stereoGroupAtoms(groupIdx)) {
      if (AtomHandle<Mol>(mol, atom).getChiralTag() ==
          ChiralType::CHI_UNSPECIFIED) {
        keep = false;
      } else {
        okatoms.push_back(atom);
      }
    }
    for (const auto bondRef : molecule.stereoGroupBonds(groupIdx)) {
      const BondHandle<Mol> bond(mol, bondRef);
      if (bond.getStereo() != BondStereo::STEREOATROPCCW &&
          bond.getStereo() != BondStereo::STEREOATROPCW) {
        keep = false;
      } else {
        okbonds.push_back(bondRef);
      }
    }

    if (keep) {
      molecule.copyStereoGroup(groupIdx, newGroups);
    } else if (!okatoms.empty()) {
      MolHandle<Mol>::addStereoGroup(
          newGroups, molecule.stereoGroupType(groupIdx), std::move(okatoms),
          std::move(okbonds), molecule.stereoGroupReadId(groupIdx));
    }
  }
  molecule.setStereoGroups(std::move(newGroups));
}

// Removes invalid chirality markers based on atom geometry
// and tetrahedral stereo eligibility.
template <class Mol>
void cleanupChirality(Mol &mol) {
  const auto canRetainTetrahedralTag = [&mol](const auto &atom) {
    return atom.getHybridization() == HybridizationType::SP3 ||
           (atom.getHybridization() == HybridizationType::SP2 &&
            FindStereo::isAtomPotentialTetrahedralChalcogenCenter(
                mol, atom.descriptor()));
  };

  const MolHandle molecule(mol);
  bool needCleanupStereoGroups = false;
  for (const auto atom : molecule.atoms()) {
    switch (atom.getChiralTag()) {
      case ChiralType::CHI_TETRAHEDRAL_CW:
      case ChiralType::CHI_TETRAHEDRAL_CCW:
        if (!canRetainTetrahedralTag(atom)) {
          atom.setChiralTag(ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        }
        break;

      case ChiralType::CHI_TETRAHEDRAL:
        if (!canRetainTetrahedralTag(atom)) {
          atom.setChiralTag(ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        } else if (atom.chiralPermutation() > 2) {
          atom.setChiralPermutation(0);
        }
        break;

      case ChiralType::CHI_SQUAREPLANAR: {
        const auto degree = atom.getTotalDegree();
        if (degree < 2 || degree > 4) {
          atom.setChiralTag(ChiralType::CHI_UNSPECIFIED);
        } else if (atom.chiralPermutation() > 3) {
          atom.setChiralPermutation(0);
        }
        break;
      }

      case ChiralType::CHI_TRIGONALBIPYRAMIDAL: {
        const auto degree = atom.getTotalDegree();
        if (degree < 2 || degree > 5) {
          atom.setChiralTag(ChiralType::CHI_UNSPECIFIED);
        } else if (atom.chiralPermutation() > 20) {
          atom.setChiralPermutation(0);
        }
        break;
      }

      case ChiralType::CHI_OCTAHEDRAL: {
        const auto degree = atom.getTotalDegree();
        if (degree < 2 || degree > 6) {
          atom.setChiralTag(ChiralType::CHI_UNSPECIFIED);
        } else if (atom.chiralPermutation() > 30) {
          atom.setChiralPermutation(0);
        }
        break;
      }

      default:
        /* ??? Handle other types in future.  */
        break;
    }
  }
  if (needCleanupStereoGroups) {
    cleanupStereoGroups(mol);
  }
}
}  // namespace
}  // namespace RDKit::Shared::ChiralityCleanup

namespace RDKit::Shared::StereoAtoms {
namespace {
//! The neighbor of \c atom, other than \c skipAtom, with the highest
//! _CIPRank, or no atom if a neighbor has no rank or the highest is tied. A
//! neighbor after a tie takes its place, whatever its rank.
template <class Mol, class AtomRef>
auto findHighestCIPNeighbor(const Mol &mol, AtomRef atom, AtomRef skipAtom) {
  const MolHandle molecule(mol);
  unsigned bestCipRank = 0;
  auto bestCipRankedAtom = molecule.noAtom();

  for (const auto neighbor : AtomHandle<const Mol>(mol, atom).neighbors()) {
    if (neighbor.descriptor() == skipAtom) {
      continue;
    }
    unsigned cip = 0;
    if (!neighbor.getPropIfPresent(common_properties::_CIPRank, cip)) {
      // If at least one of the atoms doesn't have a CIP rank, the highest rank
      // does not make sense, so return no atom.
      return molecule.noAtom();
    } else if (cip > bestCipRank || bestCipRankedAtom == molecule.noAtom()) {
      bestCipRank = cip;
      bestCipRankedAtom = neighbor.descriptor();
    } else if (cip == bestCipRank) {
      // This also doesn't make sense if there is a tie (if that's possible).
      // We still keep the best CIP rank in case something better comes around
      // (also not sure if that's possible).
      BOOST_LOG(rdWarningLog)
          << "Warning: duplicate CIP ranks found in findHighestCIPNeighbor()"
          << std::endl;
      bestCipRankedAtom = molecule.noAtom();
    }
  }
  return bestCipRankedAtom;
}

//! The body of Chirality::findStereoAtoms: the double bond's stereo atoms,
//! or for an E or Z bond without them, each end's highest-ranked neighbor.
template <class Mol, class BondRef>
INT_VECT findStereoAtoms(const Mol &mol, BondRef bondRef) {
  const MolHandle molecule(mol);
  const BondHandle<const Mol> bond(mol, bondRef);
  const auto &stereoAtoms = bond.getStereoAtoms();
  if (!stereoAtoms.empty()) {
    return stereoAtoms;
  }
  const auto stereo = bond.getStereo();
  if (stereo == Bond::BondStereo::STEREOE ||
      stereo == Bond::BondStereo::STEREOZ) {
    const auto beginAtom = bond.getBeginAtom().descriptor();
    const auto endAtom = bond.getEndAtom().descriptor();
    const auto startStereoAtom =
        findHighestCIPNeighbor(mol, beginAtom, endAtom);
    const auto endStereoAtom = findHighestCIPNeighbor(mol, endAtom, beginAtom);

    if (startStereoAtom == molecule.noAtom() ||
        endStereoAtom == molecule.noAtom()) {
      return {};
    }

    int startStereoAtomIdx =
        static_cast<int>(AtomHandle<const Mol>(mol, startStereoAtom).getIdx());
    int endStereoAtomIdx =
        static_cast<int>(AtomHandle<const Mol>(mol, endStereoAtom).getIdx());

    return {startStereoAtomIdx, endStereoAtomIdx};
  } else {
    BOOST_LOG(rdWarningLog) << "Unable to assign stereo atoms for bond "
                            << bond.getIdx() << std::endl;
    return {};
  }
}
}  // namespace
}  // namespace RDKit::Shared::StereoAtoms

namespace RDKit::Shared::StereoPerception {
using BondDir = Bond::BondDir;
using BondStereo = Bond::BondStereo;
using Chirality::StereoDescriptor;
using Chirality::StereoInfo;
using Chirality::StereoSpecified;
using Chirality::StereoType;

namespace {
inline bool isStereoBondDir(BondDir dir) {
  return dir == BondDir::ENDDOWNRIGHT || dir == BondDir::ENDUPRIGHT;
}

inline BondDir oppositeBondDir(BondDir dir) {
  PRECONDITION(isStereoBondDir(dir), "bad bond direction");
  switch (dir) {
    case BondDir::ENDDOWNRIGHT:
      return BondDir::ENDUPRIGHT;
    case BondDir::ENDUPRIGHT:
      return BondDir::ENDDOWNRIGHT;
    default:
      return BondDir::NONE;
  }
}

//! The body of Chirality::getNeighboringDirectedBond: the first bond of
//! \c atom that is not double and has a stereo direction, or noBond().
template <class Mol, class AtomRef>
auto getNeighboringDirectedBond(const Mol &mol, AtomRef atom) ->
    typename MolHandle<const Mol>::BondDescriptor {
  const MolHandle molecule(mol);
  for (const auto bond : AtomHandle<const Mol>(mol, atom).bonds()) {
    if (bond.getBondType() != Bond::BondType::DOUBLE &&
        isStereoBondDir(bond.getBondDir())) {
      return bond.descriptor();
    }
  }
  return molecule.noBond();
}

//! The body of MolOps::setBondStereoFromDirections.
template <class Mol>
void setBondStereoFromDirections(Mol &mol) {
  const MolHandle molecule(mol);
  molecule.clearProp("_needsDetectBondStereo");
  for (const auto bond : molecule.bonds()) {
    if (bond.getBondType() != Bond::DOUBLE ||
        bond.getStereo() == BondStereo::STEREOANY) {
      continue;
    }
    const auto beginIdx = bond.getBeginAtomIdx();
    const auto endIdx = bond.getEndAtomIdx();
    const BondHandle<const Mol> directedBondAtBegin(
        mol, getNeighboringDirectedBond(mol, bond.getBeginAtom().descriptor()));
    const BondHandle<const Mol> directedBondAtEnd(
        mol, getNeighboringDirectedBond(mol, bond.getEndAtom().descriptor()));
    if (!directedBondAtBegin || !directedBondAtEnd) {
      continue;
    }
    bond.setStereoAtoms(directedBondAtBegin.getOtherAtomIdx(beginIdx),
                        directedBondAtEnd.getOtherAtomIdx(endIdx));

    auto beginSideBondDirection = directedBondAtBegin.getBondDir();
    if (directedBondAtBegin.getBeginAtomIdx() == beginIdx) {
      beginSideBondDirection = oppositeBondDir(beginSideBondDirection);
    }

    auto endSideBondDirection = directedBondAtEnd.getBondDir();
    if (directedBondAtEnd.getEndAtomIdx() == endIdx) {
      endSideBondDirection = oppositeBondDir(endSideBondDirection);
    }

    if (beginSideBondDirection == endSideBondDirection) {
      bond.setStereo(BondStereo::STEREOTRANS);
    } else {
      bond.setStereo(BondStereo::STEREOCIS);
    }
  }
}

//! Sets cis or trans on the unspecified double bond \c sinfo describes, from
//! the directions of the bonds to its controlling atoms, if each end has one.
template <class Mol>
void assignBondCisTrans(Mol &mol, const StereoInfo &sinfo) {
  const MolHandle molecule(mol);
  if (sinfo.type != StereoType::Bond_Double ||
      sinfo.specified != StereoSpecified::Unspecified ||
      sinfo.controllingAtoms.size() != 4 ||
      ((sinfo.controllingAtoms[0] == Atom::NOATOM &&
        sinfo.controllingAtoms[1] == Atom::NOATOM) ||
       (sinfo.controllingAtoms[2] == Atom::NOATOM &&
        sinfo.controllingAtoms[3] == Atom::NOATOM))) {
    return;
  }

  const auto dblBond = molecule.getBondWithIdx(sinfo.centeredOn);
  const auto dblBeginIdx = dblBond.getBeginAtomIdx();
  const auto dblEndIdx = dblBond.getEndAtomIdx();

  bool begFirstNeighbor = true;
  auto begBond =
      molecule.getBondBetweenAtoms(dblBeginIdx, sinfo.controllingAtoms[0]);
  CHECK_INVARIANT(begBond, "no initial bond found");
  auto begDir = begBond.getBondDir();
  if (!isStereoBondDir(begDir)) {
    begFirstNeighbor = false;
    if (sinfo.controllingAtoms[1] != Atom::NOATOM) {
      begBond =
          molecule.getBondBetweenAtoms(dblBeginIdx, sinfo.controllingAtoms[1]);
      CHECK_INVARIANT(begBond, "no initial bond found");
      begDir = begBond.getBondDir();
    }
  }
  // no direction found at beginning
  if (!isStereoBondDir(begDir)) {
    return;
  }
  if (begBond.getBeginAtomIdx() != dblBeginIdx) {
    begDir = oppositeBondDir(begDir);
  }

  bool endFirstNeighbor = true;
  auto endBond =
      molecule.getBondBetweenAtoms(dblEndIdx, sinfo.controllingAtoms[2]);
  CHECK_INVARIANT(endBond, "no final bond found");
  auto endDir = endBond.getBondDir();
  if (!isStereoBondDir(endDir)) {
    endFirstNeighbor = false;
    if (sinfo.controllingAtoms[3] != Atom::NOATOM) {
      endBond =
          molecule.getBondBetweenAtoms(dblEndIdx, sinfo.controllingAtoms[3]);
      CHECK_INVARIANT(endBond, "no final bond found");
      endDir = endBond.getBondDir();
    }
  }
  // no direction found at end
  if (!isStereoBondDir(endDir)) {
    return;
  }
  if (endBond.getBeginAtomIdx() != dblEndIdx) {
    endDir = oppositeBondDir(endDir);
  }

  // we've set up the bond directions here so that they correspond to having
  // both single bonds START at the double bond. This means that if the single
  // bonds point in the same direction, the bond is cis
  bool sameDir = begDir == endDir;

  // if either the direction bond at the beginning or the direction bond at the
  // end wasn't to the first neighbor on that side (but not both), then we need
  // to swap
  if (begFirstNeighbor ^ endFirstNeighbor) {
    sameDir = !sameDir;
  }

  dblBond.setStereoAtoms(sinfo.controllingAtoms[0], sinfo.controllingAtoms[2]);
  if (sameDir) {
    dblBond.setStereo(BondStereo::STEREOCIS);
  } else {
    dblBond.setStereo(BondStereo::STEREOTRANS);
  }
}

//! Sets each double bond's stereo from the perceived \c sinfo; with
//! \c cleanIt, clears the stereo of double bonds \c sinfo does not list.
template <class Mol>
void updateDoubleBondStereo(Mol &mol, const std::vector<StereoInfo> &sinfo,
                            bool cleanIt) {
  const MolHandle molecule(mol);
  boost::dynamic_bitset<> bondsTouched(molecule.getNumBonds(), 0);
  for (const auto &si : sinfo) {
    if (si.type != StereoType::Bond_Double) {
      continue;
    }
    const auto bond = molecule.getBondWithIdx(si.centeredOn);
    bondsTouched.set(si.centeredOn);
    bond.setStereo(BondStereo::STEREONONE);
    if (si.specified == StereoSpecified::Specified) {
      TEST_ASSERT(si.controllingAtoms.size() == 4);
      bond.setStereoAtoms(si.controllingAtoms[0], si.controllingAtoms[2]);
      switch (si.descriptor) {
        case StereoDescriptor::Bond_Cis:
          bond.setStereo(BondStereo::STEREOCIS);
          break;
        case StereoDescriptor::Bond_Trans:
          bond.setStereo(BondStereo::STEREOTRANS);
          break;
        default:
          BOOST_LOG(rdWarningLog)
              << "unrecognized bond stereo type" << std::endl;
      }
    } else if (si.specified == StereoSpecified::Unknown) {
      // in cases like imines without explicit Hs, we have double bonds with
      // Unknown stereo but with only one neighbor on the N. Catch those and
      // clear the stereochem
      if (si.controllingAtoms.size() == 4 &&
          si.controllingAtoms[0] != Atom::NOATOM &&
          si.controllingAtoms[2] != Atom::NOATOM) {
        bond.setStereoAtoms(si.controllingAtoms[0], si.controllingAtoms[2]);
        bond.setStereo(BondStereo::STEREOANY);
      } else {
        bond.setStereo(BondStereo::STEREONONE);
      }
      bond.setBondDir(BondDir::NONE);
    } else if (si.specified == StereoSpecified::Unspecified) {
      assignBondCisTrans(mol, si);
    }
  }
  if (cleanIt) {
    for (const auto bond : molecule.bonds()) {
      if (bondsTouched[bond.getIdx()] ||
          bond.getBondType() != Bond::BondType::DOUBLE) {
        continue;
      }
      // we didn't see it above, so it can't have stereo:
      bond.setStereo(BondStereo::STEREONONE);
      bond.setBondDir(BondDir::NONE);
      bond.clearStereoAtoms();
    }
  }
}

//! Detects atropisomers from the wedges and \c conf, which may name none.
//! With \c cleanIt, detection replaces existing tags, and then the tags on
//! bonds in rings too small to rotate are cleared if \c rings holds an SSSR.
//! MolOps::cleanupAtropisomers has already run in sanitization by then, so
//! this repeats its ring check.
template <class Mol, class ConfRef>
void detectAtropisomersPostSanitization(Mol &mol, const RingInfo &rings,
                                        ConfRef conf, bool cleanIt) {
  const MolHandle molecule(mol);
  AtropisomerDetection::detectAtropisomerChirality(mol, conf, cleanIt);
  if (!cleanIt || !rings.isSssrOrBetter()) {
    return;
  }
  bool removedAny = false;
  for (const auto bond : molecule.bonds()) {
    const auto bondIdx = bond.getIdx();
    if (AtropisomerDetection::isAtropisomerStereo(bond.getStereo()) &&
        rings.numBondRings(bondIdx) > 0 &&
        rings.minBondRingSize(bondIdx) <
            Chirality::minRingSizeForDoubleBondStereo) {
      bond.setStereo(BondStereo::STEREONONE);
      removedAny = true;
    }
  }
  if (removedAny) {
    AtropisomerCleanup::cleanupAtropisomerStereoGroups(mol);
  }
}

//! The body of the non-legacy MolOps::assignStereochemistry, returning the
//! potential stereo it found. \c rings holds the molecule's symmetrized SSSR,
//! and \c conf names the conformer that atropisomer detection reads, or none.
//! The caller updates the property cache first.
template <class Mol, class ConfRef>
std::vector<StereoInfo> stereoPerception(Mol &mol, const RingInfo &rings,
                                         ConfRef conf, bool cleanIt,
                                         bool flagPossibleStereoCenters) {
  const MolHandle molecule(mol);
  if (cleanIt) {
    for (const auto atom : molecule.atoms()) {
      atom.clearProp(common_properties::_CIPCode);
      atom.clearProp(common_properties::_ChiralityPossible);
    }
    for (const auto bond : molecule.bonds()) {
      bond.clearProp(common_properties::_CIPCode);
      if (bond.getBondDir() == BondDir::EITHERDOUBLE) {
        bond.setStereo(BondStereo::STEREOANY);
        bond.clearStereoAtoms();
        bond.setBondDir(BondDir::NONE);
      }
    }
  }
  // we need cis/trans markers on the double bonds... set those now:
  setBondStereoFromDirections(mol);

  // do the actual perception
  auto sinfo = FindStereo::findPotentialStereo(mol, rings, cleanIt,
                                               flagPossibleStereoCenters);

  if (flagPossibleStereoCenters) {
    for (const auto &si : sinfo) {
      if (si.type == StereoType::Atom_Tetrahedral ||
          si.type == StereoType::Atom_SquarePlanar ||
          si.type == StereoType::Atom_TrigonalBipyramidal ||
          si.type == StereoType::Atom_Octahedral) {
        molecule.getAtomWithIdx(si.centeredOn)
            .setProp(common_properties::_ChiralityPossible, 1, false);
      }
    }
  }
  // populate double bond stereo info:
  updateDoubleBondStereo(mol, sinfo, cleanIt);
  detectAtropisomersPostSanitization(mol, rings, conf, cleanIt);
  if (cleanIt) {
    AtropisomerCleanup::cleanupAtropisomerStereoGroups(mol);
    ChiralityCleanup::cleanupStereoGroups(mol);
  }
  return sinfo;
}
}  // namespace
}  // namespace RDKit::Shared::StereoPerception

#endif
