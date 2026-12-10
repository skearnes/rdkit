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
//! its MolAccessor specialization first. The namespace is not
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
#include <GraphMol/Shared/MolAccessor.h>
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
    bool keep = true;
    for (const auto atom : A::stereoGroupAtoms(mol, groupIdx)) {
      if (A::chiralTag(mol, atom) == ChiralType::CHI_UNSPECIFIED) {
        keep = false;
      } else {
        okatoms.push_back(atom);
      }
    }
    for (const auto bond : A::stereoGroupBonds(mol, groupIdx)) {
      if (A::bondStereo(mol, bond) != BondStereo::STEREOATROPCCW &&
          A::bondStereo(mol, bond) != BondStereo::STEREOATROPCW) {
        keep = false;
      } else {
        okbonds.push_back(bond);
      }
    }

    if (keep) {
      A::copyStereoGroup(mol, groupIdx, newGroups);
    } else if (!okatoms.empty()) {
      A::addStereoGroup(newGroups, A::stereoGroupType(mol, groupIdx),
                        std::move(okatoms), std::move(okbonds),
                        A::stereoGroupReadId(mol, groupIdx));
    }
  }
  A::setStereoGroups(mol, std::move(newGroups));
}

// removes chirality markers from sp and sp2 hybridized centers:
template <class Mol>
void cleanupChirality(Mol &mol) {
  using A = MolAccessor<Mol>;
  bool needCleanupStereoGroups = false;
  for (const auto atom : A::atoms(mol)) {
    switch (A::chiralTag(mol, atom)) {
      case ChiralType::CHI_TETRAHEDRAL_CW:
      case ChiralType::CHI_TETRAHEDRAL_CCW:
        if (A::hybridization(mol, atom) != HybridizationType::SP3) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        }
        break;

      case ChiralType::CHI_TETRAHEDRAL:
        if (A::hybridization(mol, atom) != HybridizationType::SP3) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        } else if (A::chiralPermutation(mol, atom) > 2) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;

      case ChiralType::CHI_SQUAREPLANAR: {
        const auto degree = A::totalDegree(mol, atom);
        if (degree < 2 || degree > 4) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
        } else if (A::chiralPermutation(mol, atom) > 3) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;
      }

      case ChiralType::CHI_TRIGONALBIPYRAMIDAL: {
        const auto degree = A::totalDegree(mol, atom);
        if (degree < 2 || degree > 5) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
        } else if (A::chiralPermutation(mol, atom) > 20) {
          A::setChiralPermutation(mol, atom, 0);
        }
        break;
      }

      case ChiralType::CHI_OCTAHEDRAL: {
        const auto degree = A::totalDegree(mol, atom);
        if (degree < 2 || degree > 6) {
          A::setChiralTag(mol, atom, ChiralType::CHI_UNSPECIFIED);
        } else if (A::chiralPermutation(mol, atom) > 30) {
          A::setChiralPermutation(mol, atom, 0);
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
  using A = MolAccessor<Mol>;
  unsigned bestCipRank = 0;
  auto bestCipRankedAtom = A::noAtom(mol);

  for (const auto neighbor : A::atomNeighbors(mol, atom)) {
    if (neighbor == skipAtom) {
      continue;
    }
    unsigned cip = 0;
    if (!A::atomPropIfPresent(mol, neighbor, common_properties::_CIPRank,
                              cip)) {
      // If at least one of the atoms doesn't have a CIP rank, the highest rank
      // does not make sense, so return no atom.
      return A::noAtom(mol);
    } else if (cip > bestCipRank || bestCipRankedAtom == A::noAtom(mol)) {
      bestCipRank = cip;
      bestCipRankedAtom = neighbor;
    } else if (cip == bestCipRank) {
      // This also doesn't make sense if there is a tie (if that's possible).
      // We still keep the best CIP rank in case something better comes around
      // (also not sure if that's possible).
      BOOST_LOG(rdWarningLog)
          << "Warning: duplicate CIP ranks found in findHighestCIPNeighbor()"
          << std::endl;
      bestCipRankedAtom = A::noAtom(mol);
    }
  }
  return bestCipRankedAtom;
}

//! The body of Chirality::findStereoAtoms: the double bond's stereo atoms,
//! or for an E or Z bond without them, each end's highest-ranked neighbor.
template <class Mol, class BondRef>
INT_VECT findStereoAtoms(const Mol &mol, BondRef bond) {
  using A = MolAccessor<Mol>;
  const auto &stereoAtoms = A::stereoAtoms(mol, bond);
  if (!stereoAtoms.empty()) {
    return stereoAtoms;
  }
  const auto stereo = A::bondStereo(mol, bond);
  if (stereo == Bond::BondStereo::STEREOE ||
      stereo == Bond::BondStereo::STEREOZ) {
    const auto beginAtom = A::beginAtom(mol, bond);
    const auto endAtom = A::endAtom(mol, bond);
    const auto startStereoAtom =
        findHighestCIPNeighbor(mol, beginAtom, endAtom);
    const auto endStereoAtom = findHighestCIPNeighbor(mol, endAtom, beginAtom);

    if (startStereoAtom == A::noAtom(mol) || endStereoAtom == A::noAtom(mol)) {
      return {};
    }

    int startStereoAtomIdx =
        static_cast<int>(A::atomIndex(mol, startStereoAtom));
    int endStereoAtomIdx = static_cast<int>(A::atomIndex(mol, endStereoAtom));

    return {startStereoAtomIdx, endStereoAtomIdx};
  } else {
    BOOST_LOG(rdWarningLog) << "Unable to assign stereo atoms for bond "
                            << A::bondIndex(mol, bond) << std::endl;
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
//! \c atom that is not double and has a stereo direction, or A::noBond.
template <class Mol, class AtomRef>
auto getNeighboringDirectedBond(const Mol &mol, AtomRef atom)
    -> decltype(MolAccessor<Mol>::noBond(mol)) {
  using A = MolAccessor<Mol>;
  for (const auto bond : A::atomBonds(mol, atom)) {
    if (A::bondType(mol, bond) != Bond::BondType::DOUBLE &&
        isStereoBondDir(A::bondDir(mol, bond))) {
      return bond;
    }
  }
  return A::noBond(mol);
}

//! The body of MolOps::setBondStereoFromDirections.
template <class Mol>
void setBondStereoFromDirections(Mol &mol) {
  using A = MolAccessor<Mol>;
  A::clearMolProp(mol, "_needsDetectBondStereo");
  for (const auto bond : A::bonds(mol)) {
    if (A::bondType(mol, bond) != Bond::DOUBLE ||
        A::bondStereo(mol, bond) == BondStereo::STEREOANY) {
      continue;
    }
    const auto beginIdx = A::beginAtomIndex(mol, bond);
    const auto endIdx = A::endAtomIndex(mol, bond);
    const auto directedBondAtBegin =
        getNeighboringDirectedBond(mol, A::beginAtom(mol, bond));
    const auto directedBondAtEnd =
        getNeighboringDirectedBond(mol, A::endAtom(mol, bond));
    if (!A::hasBond(directedBondAtBegin) || !A::hasBond(directedBondAtEnd)) {
      continue;
    }
    A::setStereoAtoms(mol, bond,
                      A::otherAtomIndex(mol, directedBondAtBegin, beginIdx),
                      A::otherAtomIndex(mol, directedBondAtEnd, endIdx));

    auto beginSideBondDirection = A::bondDir(mol, directedBondAtBegin);
    if (A::beginAtomIndex(mol, directedBondAtBegin) == beginIdx) {
      beginSideBondDirection = oppositeBondDir(beginSideBondDirection);
    }

    auto endSideBondDirection = A::bondDir(mol, directedBondAtEnd);
    if (A::endAtomIndex(mol, directedBondAtEnd) == endIdx) {
      endSideBondDirection = oppositeBondDir(endSideBondDirection);
    }

    if (beginSideBondDirection == endSideBondDirection) {
      A::setBondStereo(mol, bond, BondStereo::STEREOTRANS);
    } else {
      A::setBondStereo(mol, bond, BondStereo::STEREOCIS);
    }
  }
}

//! Sets cis or trans on the unspecified double bond \c sinfo describes, from
//! the directions of the bonds to its controlling atoms, if each end has one.
template <class Mol>
void assignBondCisTrans(Mol &mol, const StereoInfo &sinfo) {
  using A = MolAccessor<Mol>;
  if (sinfo.type != StereoType::Bond_Double ||
      sinfo.specified != StereoSpecified::Unspecified ||
      sinfo.controllingAtoms.size() != 4 ||
      ((sinfo.controllingAtoms[0] == Atom::NOATOM &&
        sinfo.controllingAtoms[1] == Atom::NOATOM) ||
       (sinfo.controllingAtoms[2] == Atom::NOATOM &&
        sinfo.controllingAtoms[3] == Atom::NOATOM))) {
    return;
  }

  const auto dblBond = A::bondWithIndex(mol, sinfo.centeredOn);
  const auto dblBeginIdx = A::beginAtomIndex(mol, dblBond);
  const auto dblEndIdx = A::endAtomIndex(mol, dblBond);

  bool begFirstNeighbor = true;
  auto begBond = A::bondBetween(mol, dblBeginIdx, sinfo.controllingAtoms[0]);
  CHECK_INVARIANT(A::hasBond(begBond), "no initial bond found");
  auto begDir = A::bondDir(mol, begBond);
  if (!isStereoBondDir(begDir)) {
    begFirstNeighbor = false;
    if (sinfo.controllingAtoms[1] != Atom::NOATOM) {
      begBond = A::bondBetween(mol, dblBeginIdx, sinfo.controllingAtoms[1]);
      CHECK_INVARIANT(A::hasBond(begBond), "no initial bond found");
      begDir = A::bondDir(mol, begBond);
    }
  }
  // no direction found at beginning
  if (!isStereoBondDir(begDir)) {
    return;
  }
  if (A::beginAtomIndex(mol, begBond) != dblBeginIdx) {
    begDir = oppositeBondDir(begDir);
  }

  bool endFirstNeighbor = true;
  auto endBond = A::bondBetween(mol, dblEndIdx, sinfo.controllingAtoms[2]);
  CHECK_INVARIANT(A::hasBond(endBond), "no final bond found");
  auto endDir = A::bondDir(mol, endBond);
  if (!isStereoBondDir(endDir)) {
    endFirstNeighbor = false;
    if (sinfo.controllingAtoms[3] != Atom::NOATOM) {
      endBond = A::bondBetween(mol, dblEndIdx, sinfo.controllingAtoms[3]);
      CHECK_INVARIANT(A::hasBond(endBond), "no final bond found");
      endDir = A::bondDir(mol, endBond);
    }
  }
  // no direction found at end
  if (!isStereoBondDir(endDir)) {
    return;
  }
  if (A::beginAtomIndex(mol, endBond) != dblEndIdx) {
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

  A::setStereoAtoms(mol, dblBond, sinfo.controllingAtoms[0],
                    sinfo.controllingAtoms[2]);
  if (sameDir) {
    A::setBondStereo(mol, dblBond, BondStereo::STEREOCIS);
  } else {
    A::setBondStereo(mol, dblBond, BondStereo::STEREOTRANS);
  }
}

//! Sets each double bond's stereo from the perceived \c sinfo; with
//! \c cleanIt, clears the stereo of double bonds \c sinfo does not list.
template <class Mol>
void updateDoubleBondStereo(Mol &mol, const std::vector<StereoInfo> &sinfo,
                            bool cleanIt) {
  using A = MolAccessor<Mol>;
  boost::dynamic_bitset<> bondsTouched(A::numBonds(mol), 0);
  for (const auto &si : sinfo) {
    if (si.type != StereoType::Bond_Double) {
      continue;
    }
    const auto bond = A::bondWithIndex(mol, si.centeredOn);
    bondsTouched.set(si.centeredOn);
    A::setBondStereo(mol, bond, BondStereo::STEREONONE);
    if (si.specified == StereoSpecified::Specified) {
      TEST_ASSERT(si.controllingAtoms.size() == 4);
      A::setStereoAtoms(mol, bond, si.controllingAtoms[0],
                        si.controllingAtoms[2]);
      switch (si.descriptor) {
        case StereoDescriptor::Bond_Cis:
          A::setBondStereo(mol, bond, BondStereo::STEREOCIS);
          break;
        case StereoDescriptor::Bond_Trans:
          A::setBondStereo(mol, bond, BondStereo::STEREOTRANS);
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
        A::setStereoAtoms(mol, bond, si.controllingAtoms[0],
                          si.controllingAtoms[2]);
        A::setBondStereo(mol, bond, BondStereo::STEREOANY);
      } else {
        A::setBondStereo(mol, bond, BondStereo::STEREONONE);
      }
      A::setBondDir(mol, bond, BondDir::NONE);
    } else if (si.specified == StereoSpecified::Unspecified) {
      assignBondCisTrans(mol, si);
    }
  }
  if (cleanIt) {
    for (const auto bond : A::bonds(mol)) {
      if (bondsTouched[A::bondIndex(mol, bond)] ||
          A::bondType(mol, bond) != Bond::BondType::DOUBLE) {
        continue;
      }
      // we didn't see it above, so it can't have stereo:
      A::setBondStereo(mol, bond, BondStereo::STEREONONE);
      A::setBondDir(mol, bond, BondDir::NONE);
      A::clearStereoAtoms(mol, bond);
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
  using A = MolAccessor<Mol>;
  AtropisomerDetection::detectAtropisomerChirality(mol, conf, cleanIt);
  if (!cleanIt || !rings.isSssrOrBetter()) {
    return;
  }
  bool removedAny = false;
  for (const auto bond : A::bonds(mol)) {
    const auto bondIdx = A::bondIndex(mol, bond);
    if (AtropisomerDetection::isAtropisomerStereo(A::bondStereo(mol, bond)) &&
        rings.numBondRings(bondIdx) > 0 &&
        rings.minBondRingSize(bondIdx) <
            Chirality::minRingSizeForDoubleBondStereo) {
      A::setBondStereo(mol, bond, BondStereo::STEREONONE);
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
  using A = MolAccessor<Mol>;
  if (cleanIt) {
    for (const auto atom : A::atoms(mol)) {
      A::clearAtomProp(mol, atom, common_properties::_CIPCode);
      A::clearAtomProp(mol, atom, common_properties::_ChiralityPossible);
    }
    for (const auto bond : A::bonds(mol)) {
      A::clearBondProp(mol, bond, common_properties::_CIPCode);
      if (A::bondDir(mol, bond) == BondDir::EITHERDOUBLE) {
        A::setBondStereo(mol, bond, BondStereo::STEREOANY);
        A::clearStereoAtoms(mol, bond);
        A::setBondDir(mol, bond, BondDir::NONE);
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
        A::setAtomProp(mol, A::atomWithIndex(mol, si.centeredOn),
                       common_properties::_ChiralityPossible, 1, false);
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
