//
//  Copyright (C) 2020 Greg Landrum and T5 Informatics GmbH
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/FindStereo.h
//! The bodies of Chirality::findPotentialStereo, its stereo predicates, and
//! the ring stereo special cases, as templates over the molecule type.
//! FindStereo.cpp and Chirality.cpp build them for v1's molecules and
//! V2/Chirality.cpp for v2's; each includes its MolAccessor specialization
//! first. Ring membership comes from the RingInfo the caller passes, which for
//! findPotentialStereo and findChiralAtomSpecialCases must hold the
//! symmetrized SSSR. findPotentialStereo also takes a const molecule, which it
//! leaves as it is: it then neither cleans nor sets properties.
#ifndef RD_SHARED_FINDSTEREO_H
#define RD_SHARED_FINDSTEREO_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/ConjugHybrid.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/Shared/NewCanon.h>
#include <GraphMol/new_canon.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <list>
#include <numeric>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit::Shared::FindStereo {
using Chirality::StereoDescriptor;
using Chirality::StereoInfo;
using Chirality::StereoSpecified;
using Chirality::StereoType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
//! Whether \c bond counts toward the chirality of \c atom, one of its ends.
template <class Mol, class BondRef, class AtomRef>
bool bondAffectsAtomChirality(const Mol &mol, BondRef bond, AtomRef atom) {
  using A = MolAccessor<Mol>;
  // FIX consider how to handle organometallics
  const auto bondType = A::bondType(mol, bond);
  return !(bondType == Bond::BondType::UNSPECIFIED ||
           bondType == Bond::BondType::ZERO ||
           (bondType == Bond::BondType::DATIVE &&
            A::beginAtomIndex(mol, bond) == A::atomIndex(mol, atom)));
}

//! The number of \c atom's bonds that count toward its chirality.
template <class Mol, class AtomRef>
unsigned int getAtomNonzeroDegree(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  unsigned int res = 0;
  for (const auto bond : A::atomBonds(mol, atom)) {
    if (bondAffectsAtomChirality(mol, bond, atom)) {
      ++res;
    }
  }
  return res;
}

//! Whether a neighbor of \c atom is hydrogen without an isotope.
template <class Mol, class AtomRef>
bool hasProtiumNeighbor(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  for (const auto nbr : A::atomNeighbors(mol, atom)) {
    if (A::atomicNum(mol, nbr) == 1 && A::isotope(mol, nbr) == 0) {
      return true;
    }
  }
  return false;
}

template <class Mol, class AtomRef>
bool isAtomPotentialNontetrahedralCenter(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  const auto nzdegree = getAtomNonzeroDegree(mol, atom);
  const auto tnzdegree = nzdegree + A::totalNumHs(mol, atom);
  const auto anum = A::atomicNum(mol, atom);
  if (tnzdegree > 6 || tnzdegree < 2 || (anum < 12 && anum != 4)) {
    return false;
  }
  const auto chiralType = A::chiralTag(mol, atom);
  if (chiralType >= Atom::ChiralType::CHI_SQUAREPLANAR &&
      chiralType <= Atom::ChiralType::CHI_OCTAHEDRAL) {
    return true;
  }
  // with at least four neighbors but nothing specified we can start to imagine
  // that it might be enhanced stereo
  return chiralType == Atom::ChiralType::CHI_UNSPECIFIED && tnzdegree >= 4;
}

template <class Mol, class AtomRef>
bool isAtomPotentialTetrahedralCenter(const Mol &mol, const RingInfo &rings,
                                      AtomRef atom) {
  using A = MolAccessor<Mol>;
  const auto nzDegree = getAtomNonzeroDegree(mol, atom);
  const auto numHs = A::totalNumHs(mol, atom);
  const auto atomicNum = A::atomicNum(mol, atom);
  if (nzDegree + numHs > 4) {
    return false;
  } else if (nzDegree == 4) {
    // chirality is always possible with 4 nbrs
    return true;
  } else if (nzDegree <= 1) {
    // chirality is never possible with 0 or 1 nbr
    return false;
  } else if (nzDegree < 3 && (atomicNum != 15 && atomicNum != 33)) {
    // less than three neighbors is never stereogenic
    // unless it is a phosphine/arsine with implicit H
    return false;
  } else if (atomicNum == 15 || atomicNum == 33) {
    // from logical flow: degree is 2 or 3 (implicit H)
    // Since InChI Software v. 1.02-standard (2009), phosphines and arsines
    // are always treated as stereogenic even with H atom neighbors.
    // Accept automatically.
    return true;
  } else if (nzDegree != 3) {
    return false;
  }
  // three-coordinate with a single H we'll accept automatically, unless an
  // explicit H makes it more than one
  if (numHs == 1) {
    return !hasProtiumNeighbor(mol, atom);
  }
  // otherwise only a few special cases are legal centers.
  // sulfur or selenium with either a positive charge or a double bond:
  if (atomicNum == 16 || atomicNum == 34) {
    const auto valence = A::explicitValence(mol, atom);
    return valence == 4 || (valence == 3 && A::formalCharge(mol, atom) == 1);
  }
  if (atomicNum == 7) {
    // three-coordinate N additional requirements:
    //   in a ring of size 3  (from InChI)
    // OR
    //   is a bridgehead atom (RDKit extension)
    // Also: cannot be SP2 hybridized or have a conjugated bond
    //   (this was Github #7434)
    return A::hybridization(mol, atom) == Atom::HybridizationType::SP3 &&
           !ConjugHybrid::atomHasConjugatedBond(mol, atom) &&
           (rings.isAtomInRingOfSize(A::atomIndex(mol, atom), 3) ||
            A::isAtomBridgehead(mol, rings, atom));
  }
  return false;
}

template <class Mol, class AtomRef>
bool isAtomPotentialStereoAtom(const Mol &mol, const RingInfo &rings,
                               AtomRef atom, bool allowNontetrahedralStereo) {
  return isAtomPotentialTetrahedralCenter(mol, rings, atom) ||
         (allowNontetrahedralStereo &&
          isAtomPotentialNontetrahedralCenter(mol, atom));
}

//! The body of Chirality::detail::getStereoInfo for a bond.
template <class Mol, class BondRef>
StereoInfo getBondStereoInfo(const Mol &mol, BondRef bond) {
  using A = MolAccessor<Mol>;
  StereoInfo sinfo{.type = StereoType::Unspecified, .controllingAtoms = {}};
  const auto bondIdx = A::bondIndex(mol, bond);
  const auto beginAtom = A::beginAtom(mol, bond);
  const auto endAtom = A::endAtom(mol, bond);
  const auto beginDegree = A::degree(mol, beginAtom);
  const auto endDegree = A::degree(mol, endAtom);
  const auto stereo = A::bondStereo(mol, bond);
  if (A::bondType(mol, bond) == Bond::BondType::DOUBLE) {
    if (beginDegree < 1 || endDegree < 1 || beginDegree > 3 || endDegree > 3) {
      throw ValueErrorException("invalid atom degree in getStereoInfo(bond)");
    }

    sinfo.controllingAtoms.reserve(4);

    bool seenSquiggleBond = false;
    auto explore_bond_end = [&mol, bondIdx, &sinfo,
                             &seenSquiggleBond](auto atom) {
      const auto atomIdx = A::atomIndex(mol, atom);
      bool otherDoubleBond = false;
      for (const auto nbr : A::atomBonds(mol, atom)) {
        if (A::bondIndex(mol, nbr) == bondIdx) {
          continue;
        }
        if (A::bondType(mol, nbr) == Bond::BondType::DOUBLE) {
          otherDoubleBond = true;
        }
        if (A::bondDir(mol, nbr) == Bond::BondDir::UNKNOWN) {
          seenSquiggleBond = true;
        }
        sinfo.controllingAtoms.push_back(A::otherAtomIndex(mol, nbr, atomIdx));
      }
      const auto degree = A::degree(mol, atom);
      if (otherDoubleBond && degree == 2 && A::totalValence(mol, atom) == 4) {
        // This doesn't look like a stereo double bond
        return false;
      }

      for (unsigned i = degree; i < 3; ++i) {
        sinfo.controllingAtoms.push_back(Atom::NOATOM);
      }
      return true;
    };

    if (!explore_bond_end(beginAtom) || !explore_bond_end(endAtom)) {
      // This is not really a stereo double bond -- it might be
      // an allene / cumulene like, but we don't support these yet
      sinfo.type = StereoType::Unspecified;
      sinfo.controllingAtoms.clear();
      return sinfo;
    }

    sinfo.type = StereoType::Bond_Double;
    sinfo.centeredOn = bondIdx;

    if (!seenSquiggleBond) {
      // check to see if either the begin or end atoms has the _UnknownStereo
      // property set. This happens if there was a squiggle bond to an H
      int explicitUnknownStereo = 0;
      if ((A::atomPropIfPresent(mol, beginAtom,
                                common_properties::_UnknownStereo,
                                explicitUnknownStereo) &&
           explicitUnknownStereo) ||
          (A::atomPropIfPresent(mol, endAtom, common_properties::_UnknownStereo,
                                explicitUnknownStereo) &&
           explicitUnknownStereo)) {
        seenSquiggleBond = true;
      }
    }

    if (stereo == Bond::BondStereo::STEREOANY ||
        A::bondDir(mol, bond) == Bond::BondDir::EITHERDOUBLE ||
        seenSquiggleBond) {
      sinfo.specified = StereoSpecified::Unknown;
    } else if (stereo != Bond::BondStereo::STEREONONE) {
      auto cisTrans = stereo;
      if (cisTrans == Bond::BondStereo::STEREOE ||
          cisTrans == Bond::BondStereo::STEREOZ) {
        cisTrans = Chirality::translateEZLabelToCisTrans(cisTrans);
      }
      sinfo.specified = StereoSpecified::Specified;
      const auto &satoms = A::stereoAtoms(mol, bond);
      if (satoms.size() != 2) {
        throw ValueErrorException("only can support 2 stereo neighbors");
      }
      bool firstAtBegin;
      if (satoms[0] == static_cast<int>(sinfo.controllingAtoms[0])) {
        firstAtBegin = true;
      } else if (satoms[0] == static_cast<int>(sinfo.controllingAtoms[1])) {
        firstAtBegin = false;
      } else {
        throw ValueErrorException("controlling atom mismatch at begin");
      }
      bool firstAtEnd;
      if (satoms[1] == static_cast<int>(sinfo.controllingAtoms[2])) {
        firstAtEnd = true;
      } else if (satoms[1] == static_cast<int>(sinfo.controllingAtoms[3])) {
        firstAtEnd = false;
      } else {
        throw ValueErrorException("controlling atom mismatch at end");
      }
      if (firstAtBegin ^ firstAtEnd) {
        cisTrans = (cisTrans == Bond::BondStereo::STEREOCIS
                        ? Bond::BondStereo::STEREOTRANS
                        : Bond::BondStereo::STEREOCIS);
      }
      switch (cisTrans) {
        case Bond::BondStereo::STEREOCIS:
          sinfo.descriptor = StereoDescriptor::Bond_Cis;
          break;
        case Bond::BondStereo::STEREOTRANS:
          sinfo.descriptor = StereoDescriptor::Bond_Trans;
          break;
        default:
          UNDER_CONSTRUCTION("unrecognized bond stereo type");
      }
    } else {
      sinfo.specified = StereoSpecified::Unspecified;
    }
  } else if (A::bondType(mol, bond) == Bond::BondType::SINGLE &&
             (stereo == Bond::BondStereo::STEREOATROPCCW ||
              stereo == Bond::BondStereo::STEREOATROPCW)) {
    if (beginDegree < 2 || endDegree < 2 || beginDegree > 3 || endDegree > 3) {
      throw ValueErrorException("invalid atom degree in getStereoInfo(bond)");
    }

    sinfo.type = StereoType::Bond_Atropisomer;
    sinfo.centeredOn = bondIdx;
    sinfo.controllingAtoms.reserve(4);

    for (const auto end : {beginAtom, endAtom}) {
      const auto endIdx = A::atomIndex(mol, end);
      for (const auto nbr : A::atomBonds(mol, end)) {
        if (A::bondIndex(mol, nbr) != bondIdx) {
          sinfo.controllingAtoms.push_back(A::otherAtomIndex(mol, nbr, endIdx));
        }
      }
      if (A::degree(mol, end) == 2) {
        sinfo.controllingAtoms.push_back(Atom::NOATOM);
      }
    }

    sinfo.specified = StereoSpecified::Specified;
    switch (stereo) {
      case Bond::BondStereo::STEREOATROPCW:
        sinfo.descriptor = StereoDescriptor::Bond_AtropCW;
        break;
      case Bond::BondStereo::STEREOATROPCCW:
        sinfo.descriptor = StereoDescriptor::Bond_AtropCCW;
        break;
      default:
        UNDER_CONSTRUCTION("unrecognized bond stereo type");
    }
  }

  return sinfo;
}

//! The body of Chirality::detail::getStereoInfo for an atom.
template <class Mol, class AtomRef>
StereoInfo getAtomStereoInfo(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  StereoInfo sinfo;

  const auto atomIdx = A::atomIndex(mol, atom);
  sinfo.type = StereoType::Atom_Tetrahedral;
  sinfo.centeredOn = atomIdx;
  sinfo.controllingAtoms.reserve(A::degree(mol, atom));

  int explicitUnknownStereo = 0;
  for (const auto bnd : A::atomBonds(mol, atom)) {
    // a wiggly bond only marks the atom at its narrow (begin) end as unknown
    if (A::beginAtomIndex(mol, bnd) == atomIdx) {
      if (A::bondDir(mol, bnd) == Bond::BondDir::UNKNOWN) {
        explicitUnknownStereo = 1;
      } else if (!explicitUnknownStereo) {
        A::bondPropIfPresent(mol, bnd, common_properties::_UnknownStereo,
                             explicitUnknownStereo);
      }
    }
    sinfo.controllingAtoms.push_back(A::otherAtomIndex(mol, bnd, atomIdx));
  }
  std::vector<unsigned> origNbrOrder = sinfo.controllingAtoms;
  std::sort(sinfo.controllingAtoms.begin(), sinfo.controllingAtoms.end());

  if (explicitUnknownStereo) {
    sinfo.specified = StereoSpecified::Unknown;
    return sinfo;
  }
  auto stereo = A::chiralTag(mol, atom);
  if (stereo == Atom::ChiralType::CHI_TETRAHEDRAL_CCW ||
      stereo == Atom::ChiralType::CHI_TETRAHEDRAL_CW) {
    sinfo.specified = StereoSpecified::Specified;
    unsigned nSwaps =
        countSwapsToInterconvert(origNbrOrder, sinfo.controllingAtoms);
    if (nSwaps % 2) {
      stereo = (stereo == Atom::ChiralType::CHI_TETRAHEDRAL_CCW
                    ? Atom::ChiralType::CHI_TETRAHEDRAL_CW
                    : Atom::ChiralType::CHI_TETRAHEDRAL_CCW);
    }
    switch (stereo) {
      case Atom::ChiralType::CHI_TETRAHEDRAL_CCW:
        sinfo.descriptor = StereoDescriptor::Tet_CCW;
        break;
      case Atom::ChiralType::CHI_TETRAHEDRAL_CW:
        sinfo.descriptor = StereoDescriptor::Tet_CW;
        break;
      default:
        UNDER_CONSTRUCTION("unrecognized chiral flag");
    }
  } else if (Chirality::getAllowNontetrahedralChirality() &&
             isAtomPotentialNontetrahedralCenter(mol, atom)) {
    if (stereo == Atom::ChiralType::CHI_UNSPECIFIED) {
      switch (A::totalDegree(mol, atom)) {
        case 4:
          // don't assume non-tetrahedral chirality
          stereo = Atom::ChiralType::CHI_TETRAHEDRAL;
          break;
        case 5:
          stereo = Atom::ChiralType::CHI_TRIGONALBIPYRAMIDAL;
          break;
        case 6:
          stereo = Atom::ChiralType::CHI_OCTAHEDRAL;
          break;
        default:
          break;
      }
    }
    sinfo.descriptor = StereoDescriptor::None;
    switch (stereo) {
      case Atom::ChiralType::CHI_TETRAHEDRAL:
        sinfo.type = StereoType::Atom_Tetrahedral;
        break;
      case Atom::ChiralType::CHI_SQUAREPLANAR:
        sinfo.type = StereoType::Atom_SquarePlanar;
        break;
      case Atom::ChiralType::CHI_TRIGONALBIPYRAMIDAL:
        sinfo.type = StereoType::Atom_TrigonalBipyramidal;
        break;
      case Atom::ChiralType::CHI_OCTAHEDRAL:
        sinfo.type = StereoType::Atom_Octahedral;
        break;
      default:
        break;
    }
    unsigned int permutation;
    if (A::atomPropIfPresent(mol, atom, common_properties::_chiralPermutation,
                             permutation)) {
      sinfo.permutation = permutation;
      // a permutation of zero is an explicit statement that the chirality is
      // unknown
      sinfo.specified =
          permutation ? StereoSpecified::Specified : StereoSpecified::Unknown;
    }
  }
  return sinfo;
}

template <class Mol, class BondRef>
bool isBondPotentialStereoBond(const Mol &mol, const RingInfo &rings,
                               BondRef bond) {
  using A = MolAccessor<Mol>;
  if (A::bondType(mol, bond) != Bond::BondType::DOUBLE) {
    return false;
  }

  // at the moment the condition for being a potential stereo bond is that
  // each of the beginning and end neighbors must have at least 2 explicit
  // neighbors but no more than 3 total neighbors.
  // if it's a ring bond, the smallest ring it's in must have at least 8
  // members
  //  (this is common with InChI)
  const auto beginAtom = A::beginAtom(mol, bond);
  const auto begDegree = A::totalDegree(mol, beginAtom);
  const auto endAtom = A::endAtom(mol, bond);
  const auto endDegree = A::totalDegree(mol, endAtom);
  if (begDegree <= 1 || begDegree >= 4 || endDegree <= 1 || endDegree >= 4 ||
      A::totalNumHsWithNeighbors(mol, beginAtom) >= 2 ||
      A::totalNumHsWithNeighbors(mol, endAtom) >= 2) {
    return false;
  }
  const auto bondIdx = static_cast<int>(A::bondIndex(mol, bond));
  for (const auto &bring : rings.bondRings()) {
    if (bring.size() < Chirality::minRingSizeForDoubleBondStereo &&
        std::find(bring.begin(), bring.end(), bondIdx) != bring.end()) {
      return false;
    }
  }
  return true;
}

template <class Mol, class BondRef>
std::string getBondSymbol(const Mol &mol, BondRef bond) {
  using A = MolAccessor<Mol>;
  // FIX: this is not complete
  if (A::bondIsAromatic(mol, bond)) {
    return ":";
  }
  switch (A::bondType(mol, bond)) {
    case Bond::BondType::SINGLE:
      return "-";
    case Bond::BondType::DOUBLE:
      return "=";
    case Bond::BondType::TRIPLE:
      return "#";
    case Bond::BondType::AROMATIC:
      return ":";
    default:
      return "?";
  }
}

enum class AtomCompareState : std::uint32_t {
  None,
  Unknown,
  Possible,
  CCW,
  CW,
  Stereo,
};

template <class Mol, class AtomRef>
Canon::AtomCompareCode makeAtomCompareCode(const Mol &mol, AtomRef atom,
                                           std::uint32_t symbolRank) {
  using A = MolAccessor<Mol>;
  const int atomMapNumber =
      A::atomicNum(mol, atom) == 0 ? A::atomMapNum(mol, atom) : 0;
  // Pack isotope, symbol rank, and biased formal charge in comparison order.
  const auto charge =
      static_cast<std::uint8_t>(A::formalCharge(mol, atom) + 128);
  return {atomMapNumber, A::degree(mol, atom),
          (std::uint64_t{A::isotope(mol, atom)} << 40) |
              (std::uint64_t{symbolRank} << 8) | charge,
          0};
}

inline void setAtomCompareState(Canon::AtomCompareCode &code,
                                AtomCompareState state,
                                std::uint32_t discriminator = 0) {
  code.secondary = (static_cast<std::uint64_t>(state) << 32) | discriminator;
}

template <class Mol, class BondRef>
bool areStereobondControllingAtomsDupes(
    const Mol &mol, const RingInfo &rings, BondRef bond,
    unsigned controllingAtom1, unsigned controllingAtom2,
    const std::vector<unsigned> &atomRanks,
    const boost::dynamic_bitset<> &possibleAtoms,
    const boost::dynamic_bitset<> &knownAtoms,
    const boost::dynamic_bitset<> &possibleBonds,
    const boost::dynamic_bitset<> &knownBonds) {
  using A = MolAccessor<Mol>;
  PRECONDITION(
      controllingAtom1 != Atom::NOATOM && controllingAtom2 != Atom::NOATOM,
      "Missing a controlling atom");

  if (atomRanks[controllingAtom1] != atomRanks[controllingAtom2]) {
    return false;
  }

  // Now that we know we have 2 neighbors with the same rank, check whether
  // there is a common even sized ring between the controlling atoms in which
  // the atom opposite of the bond may be chiral, which would break the tie
  const auto atom1Members = rings.atomMembers(controllingAtom1);
  const auto atom2Members = rings.atomMembers(controllingAtom2);

  auto it1 = atom1Members.begin();
  auto it2 = atom2Members.begin();
  while (it1 != atom1Members.end() && it2 != atom2Members.end()) {
    if (*it1 < *it2) {
      ++it1;
      continue;
    } else if (*it1 > *it2) {
      ++it2;
      continue;
    }

    const auto ring = rings.atomRings().at(*it1);
    ++it1;
    ++it2;

    if (ring.size() % 2) {
      // The common ring is odd-sized, so we can't have a tie-breaking atom
      // directly across the ring, so skip this ring.
      continue;
    }

    for (auto bondEnd :
         {A::beginAtomIndex(mol, bond), A::endAtomIndex(mol, bond)}) {
      auto bondEndPosItr = std::find(ring.begin(), ring.end(), bondEnd);
      if (bondEndPosItr == ring.end()) {
        continue;
      }
      auto bondEndPos = bondEndPosItr - ring.begin();
      auto oppositePos = (bondEndPos + ring.size() / 2) % ring.size();

      auto oppositeIdx = ring[oppositePos];
      if (possibleAtoms[oppositeIdx] || knownAtoms[oppositeIdx]) {
        return false;
      }

      // atropisomer test: find the bond from the opposite atom that in not in
      // the ring (if there are three bonds total)
      const auto oppositeAtom = A::atomWithIndex(mol, oppositeIdx);
      if (A::degree(mol, oppositeAtom) != 3) {
        continue;
      }
      for (const auto nbr : A::atomBonds(mol, oppositeAtom)) {
        const int outOtherAtom = A::otherAtomIndex(mol, nbr, oppositeIdx);
        if (std::find(ring.begin(), ring.end(), outOtherAtom) == ring.end()) {
          const auto nbrIdx = A::bondIndex(mol, nbr);
          if (possibleBonds[nbrIdx] || knownBonds[nbrIdx]) {
            return false;
          }
        }
      }
    }
  }
  return true;
}

template <class Mol>
void initAtomInfo(Mol &mol, const RingInfo &rings, bool flagPossible,
                  bool cleanIt, boost::dynamic_bitset<> &knownAtoms,
                  std::vector<Canon::AtomCompareCode> &atomCompareCodes,
                  boost::dynamic_bitset<> &possibleAtoms) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  std::vector<std::string> uniqueSymbols;
  std::vector<std::uint32_t> symbolIds(A::numAtoms(mol));
  for (const auto atom : A::atoms(mol)) {
    auto symbol = A::symbol(mol, atom);
    auto iter = std::ranges::find(uniqueSymbols, symbol);
    if (iter == uniqueSymbols.end()) {
      symbolIds[A::atomIndex(mol, atom)] =
          static_cast<std::uint32_t>(uniqueSymbols.size());
      uniqueSymbols.push_back(std::move(symbol));
    } else {
      symbolIds[A::atomIndex(mol, atom)] =
          static_cast<std::uint32_t>(iter - uniqueSymbols.begin());
    }
  }
  std::vector<std::uint32_t> symbolOrder(uniqueSymbols.size());
  std::iota(symbolOrder.begin(), symbolOrder.end(), 0);
  std::ranges::sort(symbolOrder, {},
                    [&uniqueSymbols](auto symbolId) -> const std::string & {
                      return uniqueSymbols[symbolId];
                    });
  std::vector<std::uint32_t> symbolRanks(uniqueSymbols.size());
  for (std::uint32_t rank = 0; rank < symbolOrder.size(); ++rank) {
    symbolRanks[symbolOrder[rank]] = rank;
  }

  const bool allowNontetrahedralStereo =
      Chirality::getAllowNontetrahedralChirality();
  for (const auto atom : A::atoms(mol)) {
    const auto aidx = A::atomIndex(mol, atom);
    atomCompareCodes[aidx] =
        makeAtomCompareCode(mol, atom, symbolRanks[symbolIds[aidx]]);
    if (isAtomPotentialStereoAtom(mol, rings, atom,
                                  allowNontetrahedralStereo)) {
      const auto sinfo = getAtomStereoInfo(mol, atom);
      switch (sinfo.specified) {
        case StereoSpecified::Unknown:
          knownAtoms.set(aidx);
          setAtomCompareState(atomCompareCodes[aidx], AtomCompareState::Unknown,
                              aidx);
          break;
        case StereoSpecified::Specified:
          knownAtoms.set(aidx);
          if (sinfo.descriptor == StereoDescriptor::Tet_CCW) {
            setAtomCompareState(atomCompareCodes[aidx], AtomCompareState::CCW);
          } else if (sinfo.descriptor == StereoDescriptor::Tet_CW) {
            setAtomCompareState(atomCompareCodes[aidx], AtomCompareState::CW);
          } else {
            setAtomCompareState(atomCompareCodes[aidx],
                                AtomCompareState::Stereo);
          }
          break;
        case StereoSpecified::Unspecified:
          if (flagPossible) {
            possibleAtoms.set(aidx);
            if (!cleanIt) {
              setAtomCompareState(atomCompareCodes[aidx],
                                  AtomCompareState::Possible, aidx);
            }
          }
          break;
        default:
          throw ValueErrorException("bad StereoInfo.specified type");
      }
    } else if (cleanIt) {
      if constexpr (!std::is_const_v<Mol>) {
        A::setChiralTag(mol, atom, Atom::ChiralType::CHI_UNSPECIFIED);
      }
    }
  }
}

template <class Mol>
void initBondInfo(Mol &mol, const RingInfo &rings, bool flagPossible,
                  bool cleanIt, boost::dynamic_bitset<> &knownBonds,
                  std::vector<std::string> &bondSymbols,
                  boost::dynamic_bitset<> &possibleBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  for (const auto bond : A::bonds(mol)) {
    const auto bidx = A::bondIndex(mol, bond);
    bondSymbols[bidx] = getBondSymbol(mol, bond);
    if (isBondPotentialStereoBond(mol, rings, bond)) {
      const auto sinfo = getBondStereoInfo(mol, bond);
      switch (sinfo.specified) {
        case StereoSpecified::Unknown:
          knownBonds.set(bidx);
          bondSymbols[bidx] += "_" + std::to_string(bidx);
          break;
        case StereoSpecified::Specified:
          knownBonds.set(bidx);
          if (sinfo.descriptor == StereoDescriptor::Bond_Cis) {
            bondSymbols[bidx] += "_cis";
          } else if (sinfo.descriptor == StereoDescriptor::Bond_Trans) {
            bondSymbols[bidx] += "_trans";
          } else {
            bondSymbols[bidx] += "_STEREO";
          }
          break;
        case StereoSpecified::Unspecified:
          if (flagPossible) {
            possibleBonds.set(bidx);
            if (!cleanIt) {
              bondSymbols[bidx] += "_" + std::to_string(bidx);
            }
          }
          break;
        default:
          throw ValueErrorException("bad StereoInfo.specified type");
      }
      continue;
    }
    const auto currentStereo = A::bondStereo(mol, bond);
    if (currentStereo == Bond::BondStereo::STEREOATROPCW) {
      knownBonds.set(bidx);
      bondSymbols[bidx] += "_atropcw";
    } else if (currentStereo == Bond::BondStereo::STEREOATROPCCW) {
      knownBonds.set(bidx);
      bondSymbols[bidx] += "_atropccw";
    } else if (cleanIt) {
      if constexpr (!std::is_const_v<Mol>) {
        A::setBondStereo(mol, bond, Bond::BondStereo::STEREONONE);
      }
    }
  }
}

template <class Mol>
void flagRingStereo(Mol &mol, const RingInfo &rings,
                    std::vector<unsigned int> &possibleRingStereoAtoms,
                    std::vector<unsigned int> &possibleRingStereoBonds,
                    const boost::dynamic_bitset<> &knownAtoms,
                    const boost::dynamic_bitset<> *possibleAtoms,
                    const boost::dynamic_bitset<> &knownBonds,
                    const boost::dynamic_bitset<> *possibleBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  // flag possible ring stereo cases. The relevant cases here are:
  //    1) even-sized rings with possible (or specified) atoms opposite each
  //       other, like CC1CC(C)C1 or CC1CCC(C)CC1
  //    2) atoms sharing a bond which fuses two or more rings, like the
  //       central bond in C1CCC2CCCCC2C1

  boost::dynamic_bitset<> possibleAtomsInRing(A::numAtoms(mol));
  for (unsigned int ridx = 0; ridx < rings.atomRings().size(); ++ridx) {
    const auto aring = rings.atomRings()[ridx];
    const auto bring = rings.bondRings()[ridx];
    unsigned int nHere = 0;
    auto sz = aring.size();
    bool ringIsOddSized = sz % 2;
    auto halfSize = sz / 2 + ringIsOddSized;

    possibleAtomsInRing.reset();
    for (unsigned int ai = 0; ai < sz; ++ai) {
      auto aidx = aring[ai];
      if (!knownAtoms[aidx] && (!possibleAtoms || !possibleAtoms->test(aidx))) {
        continue;
      }

      for (unsigned int ringDivisor : {2, 3}) {
        bool ringIsMultipleOfDivisor = ((sz % ringDivisor) == 0);
        auto incrementSize = sz / ringDivisor;

        if (ringIsMultipleOfDivisor) {
          // find the two indices of the atoms 1/3 the way around the ring

          unsigned int otherFoundByBondCount = 0;
          unsigned int otherFoundByAtomCount = 0;
          for (unsigned int indexIncrement = incrementSize; indexIncrement < sz;
               indexIncrement += incrementSize) {
            auto otherIdx = aring[(ai + indexIncrement) % sz];
            for (const auto bond :
                 A::atomBonds(mol, A::atomWithIndex(mol, otherIdx))) {
              const auto bidx = A::bondIndex(mol, bond);
              if ((knownBonds[bidx] ||
                   (possibleBonds && possibleBonds->test(bidx))) &&
                  std::find(bring.begin(), bring.end(), bidx) == bring.end()) {
                otherFoundByBondCount++;
                break;
              }
            }
            if (otherFoundByBondCount == 0) {
              if (knownAtoms[otherIdx] ||
                  (possibleAtoms && possibleAtoms->test(otherIdx))) {
                otherFoundByAtomCount++;
              }
            }
          }

          if (otherFoundByBondCount == ringDivisor - 1 ||
              otherFoundByAtomCount == ringDivisor - 1) {
            nHere += 1 + otherFoundByBondCount;
            for (unsigned int indexIncrement = 0; indexIncrement < sz;
                 indexIncrement += incrementSize) {
              possibleAtomsInRing.set(aring[(ai + indexIncrement) % sz]);
            }
            if constexpr (!std::is_const_v<Mol>) {
              if (ringDivisor == 2) {
                A::setAtomProp(mol, A::atomWithIndex(mol, aidx),
                               common_properties::_ringStereoOtherAtom,
                               aring[(ai + incrementSize) % sz], false);
              }
            }

            continue;
          }
        }
      }

      // if the atom is in more than one ring, explore the common edge to
      // see if we can find another potentially chiral atom
      if (rings.numAtomRings(aidx) > 1) {
        auto previousOtherIdx = aidx;
        for (size_t step = 1; step <= halfSize; ++step) {
          auto otherIdx = aring[(ai + step) % sz];
          const auto bnd = A::bondBetween(mol, previousOtherIdx, otherIdx);
          if (rings.numBondRings(A::bondIndex(mol, bnd)) < 2) {
            // We reached the end of the common edge.
            break;
          }
          if (knownAtoms[otherIdx] ||
              (possibleAtoms && possibleAtoms->test(otherIdx))) {
            // We found another chiral atom, no need to keep
            // searching.
            nHere += 2;
            possibleAtomsInRing.set(aidx);
            possibleAtomsInRing.set(otherIdx);
            if constexpr (!std::is_const_v<Mol>) {
              A::setAtomProp(mol, A::atomWithIndex(mol, aidx),
                             common_properties::_ringStereoOtherAtom, otherIdx,
                             false);
              A::setAtomProp(mol, A::atomWithIndex(mol, otherIdx),
                             common_properties::_ringStereoOtherAtom, aidx,
                             false);
            }
            break;
          }
          previousOtherIdx = otherIdx;
        }
      }
    }
    // if the ring contains at least two atoms with possible stereo,
    // then each of those possibleAtoms should be included for ring stereo
    if (nHere > 1) {
      for (auto aidx : aring) {
        if (possibleAtomsInRing[aidx]) {
          ++possibleRingStereoAtoms[aidx];
        }
      }
      for (auto bidx : bring) {
        ++possibleRingStereoBonds[bidx];
      }
    }
  }
}

template <class Mol>
bool updateAtoms(Mol &mol, const RingInfo &rings,
                 const std::vector<unsigned int> &aranks,
                 std::vector<Canon::AtomCompareCode> &atomCompareCodes,
                 boost::dynamic_bitset<> &possibleAtoms,
                 boost::dynamic_bitset<> &knownAtoms,
                 boost::dynamic_bitset<> &fixedAtoms,
                 std::vector<unsigned int> &possibleRingStereoAtoms,
                 std::vector<unsigned int> &possibleRingStereoBonds,
                 std::vector<StereoInfo> &sinfos) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  bool needAnotherRound = false;
  for (const auto atom : A::atoms(mol)) {
    const auto aidx = A::atomIndex(mol, atom);
    if (!knownAtoms[aidx] && !possibleAtoms[aidx]) {
      continue;
    }
    auto sinfo = getAtomStereoInfo(mol, atom);
    if (fixedAtoms[aidx]) {
      sinfos.push_back(std::move(sinfo));
      continue;
    }
    std::vector<unsigned int> nbrs;
    nbrs.reserve(sinfo.controllingAtoms.size());
    bool haveADupe = false;
    if (sinfo.type == StereoType::Atom_Tetrahedral) {
      for (auto nbrIdx : sinfo.controllingAtoms) {
        auto rnk = aranks[nbrIdx];
        if (std::find(nbrs.begin(), nbrs.end(), rnk) != nbrs.end()) {
          // ok, we just hit a duplicate rank. If the atom we're
          // concerned about is a candidate for ring stereo and the bond
          // to the atom with the duplicate rank is a ring bond
          if (possibleRingStereoAtoms[aidx]) {
            const auto bnd = A::bondBetween(mol, aidx, nbrIdx);
            if (!A::hasBond(bnd) ||
                !possibleRingStereoBonds[A::bondIndex(mol, bnd)]) {
              haveADupe = true;
              break;
            }
          } else {
            haveADupe = true;
            break;
          }
        } else {
          nbrs.push_back(rnk);
        }
      }
    }
    if (!haveADupe) {
      auto acs = atomCompareCodes[aidx];
      if (!possibleAtoms[aidx]) {
        auto sortednbrs = nbrs;
        std::sort(sortednbrs.begin(), sortednbrs.end());
        // FIX: only works for tetrahedral at the moment
        if (sinfo.type == StereoType::Atom_Tetrahedral) {
          auto nSwaps = countSwapsToInterconvert(nbrs, sortednbrs);
          if (nSwaps % 2 && (sinfo.descriptor == StereoDescriptor::Tet_CCW ||
                             sinfo.descriptor == StereoDescriptor::Tet_CW)) {
            sinfo.descriptor = sinfo.descriptor == StereoDescriptor::Tet_CCW
                                   ? StereoDescriptor::Tet_CW
                                   : StereoDescriptor::Tet_CCW;
          }
          if (sinfo.descriptor == StereoDescriptor::Tet_CW) {
            setAtomCompareState(acs, AtomCompareState::CW);
          } else if (sinfo.descriptor == StereoDescriptor::Tet_CCW) {
            setAtomCompareState(acs, AtomCompareState::CCW);
          }
        }
        fixedAtoms.set(aidx);
      }
      if (atomCompareCodes[aidx] != acs) {
        atomCompareCodes[aidx] = acs;
        needAnotherRound = true;
      }
      sinfos.push_back(std::move(sinfo));
      continue;
    }
    // Only do another round if we change anything here
    needAnotherRound |= possibleAtoms[aidx];
    possibleAtoms[aidx] = 0;
    setAtomCompareState(atomCompareCodes[aidx], AtomCompareState::None);

    // if this was creating possible ring stereo, update that info now
    if (!possibleRingStereoAtoms[aidx]) {
      continue;
    }
    possibleRingStereoAtoms[aidx] = 0;
    needAnotherRound = true;
    // we're no longer in any ring with possible ring stereo. Go
    // update all the other atoms/bonds in rings that we're in:
    for (unsigned int ridx = 0; ridx < rings.atomRings().size(); ++ridx) {
      const auto aring = rings.atomRings()[ridx];
      unsigned int nHere = 0;
      for (auto raidx : aring) {
        // Ring stereo changed, so un-fix atoms in this ring so we can
        // recheck them in the next iteration, for the case that they
        // are no longer after the current atom was declared
        // non-chiral
        fixedAtoms[raidx] = false;
        nHere += (possibleRingStereoAtoms[raidx] > 0);
      }
      if (nHere <= 1) {
        // if the ring can't transmit stereo anymore, update the
        // counts
        if (nHere == 1) {
          // update the last potential ring stereo atom in the ring,
          // since it can't have ring stereo alone.
          for (auto raidx : aring) {
            if (possibleRingStereoAtoms[raidx]) {
              --possibleRingStereoAtoms[raidx];
              break;
            }
          }
        }
        const auto bring = rings.bondRings()[ridx];
        for (auto rbidx : bring) {
          if (possibleRingStereoBonds[rbidx]) {
            --possibleRingStereoBonds[rbidx];
          }
        }
      }
    }
  }
  return needAnotherRound;
}

template <class Mol>
bool updateBonds(Mol &mol, const RingInfo &rings,
                 const std::vector<unsigned int> &aranks,
                 std::vector<std::string> &bondSymbols,
                 const boost::dynamic_bitset<> &possibleAtoms,
                 boost::dynamic_bitset<> &possibleBonds,
                 const boost::dynamic_bitset<> &knownAtoms,
                 const boost::dynamic_bitset<> &knownBonds,
                 boost::dynamic_bitset<> &fixedBonds,
                 std::vector<StereoInfo> &sinfos) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  bool needAnotherRound = false;
  for (const auto bond : A::bonds(mol)) {
    const auto bidx = A::bondIndex(mol, bond);
    if (!knownBonds[bidx] && !possibleBonds[bidx]) {
      continue;
    }
    auto sinfo = getBondStereoInfo(mol, bond);
    if (sinfo.type == StereoType::Unspecified) {
      continue;  // not a double bond nor an atropisomer bond
    }

    ASSERT_INVARIANT(sinfo.controllingAtoms.size() == 4,
                     "bad controlling atoms size");

    if ((sinfo.controllingAtoms[0] == Atom::NOATOM &&
         sinfo.controllingAtoms[1] == Atom::NOATOM) ||
        (sinfo.controllingAtoms[2] == Atom::NOATOM &&
         sinfo.controllingAtoms[3] == Atom::NOATOM)) {
      // we have a bond with no neighbors on one side, which means it must
      // have a single implicit H on that side. Since the H is implicit,
      // there is no way to know whether it is cis or trans.
      ASSERT_INVARIANT(sinfo.specified != StereoSpecified::Specified,
                       "stereo bond without neighbors can only be unspecified");
      fixedBonds.set(bidx);
    }

    if (fixedBonds[bidx]) {
      sinfos.push_back(std::move(sinfo));
      continue;
    }
    bool haveADupe = false;
    bool needsSwap = false;
    for (const auto first : {0u, 2u}) {
      auto &controllingAtom1 = sinfo.controllingAtoms[first];
      auto &controllingAtom2 = sinfo.controllingAtoms[first + 1];
      if (controllingAtom1 == Atom::NOATOM ||
          controllingAtom2 == Atom::NOATOM) {
        continue;
      }
      if (areStereobondControllingAtomsDupes(
              mol, rings, bond, controllingAtom1, controllingAtom2, aranks,
              possibleAtoms, knownAtoms, possibleBonds, knownBonds)) {
        haveADupe = true;
      } else if (aranks[controllingAtom1] < aranks[controllingAtom2]) {
        std::swap(controllingAtom1, controllingAtom2);
        needsSwap = !needsSwap;
      }
    }
    if (!haveADupe) {
      if (needsSwap && (sinfo.descriptor == StereoDescriptor::Bond_Cis ||
                        sinfo.descriptor == StereoDescriptor::Bond_Trans)) {
        sinfo.descriptor = sinfo.descriptor == StereoDescriptor::Bond_Cis
                               ? StereoDescriptor::Bond_Trans
                               : StereoDescriptor::Bond_Cis;
      }
      auto gbs = bondSymbols[bidx];
      if (sinfo.specified == StereoSpecified::Specified) {
        switch (sinfo.descriptor) {
          case StereoDescriptor::Bond_Cis:
            gbs += "_cis";
            break;
          case StereoDescriptor::Bond_Trans:
            gbs += "_trans";
            break;
          default:
            break;
        }
      } else if (sinfo.specified == StereoSpecified::Unknown) {
        gbs += "_unk";
      }
      if (bondSymbols[bidx] != gbs) {
        bondSymbols[bidx] = gbs;
        needAnotherRound = true;
      }
      if (!possibleBonds[bidx]) {
        fixedBonds.set(bidx);
      }
      sinfos.push_back(std::move(sinfo));
    } else if (possibleBonds[bidx]) {
      possibleBonds[bidx] = 0;
      bondSymbols[bidx] = getBondSymbol(mol, bond);
      needAnotherRound = true;
    }
  }
  return needAnotherRound;
}

template <class Mol>
void cleanMolStereo(Mol &mol, const boost::dynamic_bitset<> &fixedAtoms,
                    const boost::dynamic_bitset<> &knownAtoms,
                    const boost::dynamic_bitset<> &fixedBonds,
                    const boost::dynamic_bitset<> &knownBonds) {
  using A = MolAccessor<Mol>;
  for (const auto atom : A::atoms(mol)) {
    const auto i = A::atomIndex(mol, atom);
    if (fixedAtoms[i] || !knownAtoms[i]) {
      continue;
    }
    switch (A::chiralTag(mol, atom)) {
      case Atom::ChiralType::CHI_TETRAHEDRAL_CCW:
      case Atom::ChiralType::CHI_TETRAHEDRAL_CW:
        A::setChiralTag(mol, atom, Atom::ChiralType::CHI_UNSPECIFIED);
        for (const auto nbrBond : A::atomBonds(mol, atom)) {
          const auto bondDir = A::bondDir(mol, nbrBond);
          if (bondDir == Bond::BondDir::BEGINDASH ||
              bondDir == Bond::BondDir::BEGINWEDGE) {
            A::setBondDir(mol, nbrBond, Bond::BondDir::NONE);
          }
        }
        break;
      case Atom::ChiralType::CHI_TETRAHEDRAL:
      case Atom::ChiralType::CHI_SQUAREPLANAR:
      case Atom::ChiralType::CHI_TRIGONALBIPYRAMIDAL:
      case Atom::ChiralType::CHI_OCTAHEDRAL:
        A::setAtomProp(mol, atom, common_properties::_chiralPermutation, 0,
                       false);
        break;
      default:
        break;
    }
  }

  bool removedStereo = false;
  for (const auto bond : A::bonds(mol)) {
    const auto i = A::bondIndex(mol, bond);
    if (!fixedBonds[i] && knownBonds[i]) {
      A::setBondStereo(mol, bond, Bond::BondStereo::STEREONONE);
      A::setBondDir(mol, bond, Bond::BondDir::NONE);
      A::clearStereoAtoms(mol, bond);
      removedStereo = true;
    }
  }
  if (!removedStereo) {
    return;
  }

  // remove any slash bond dirs that do not have a stereo neighbor
  for (const auto bond : A::bonds(mol)) {
    const auto bondDir = A::bondDir(mol, bond);
    if (bondDir != Bond::BondDir::ENDDOWNRIGHT &&
        bondDir != Bond::BondDir::ENDUPRIGHT) {
      continue;
    }
    bool dirOk = false;
    for (const auto bondEnd :
         {A::beginAtom(mol, bond), A::endAtom(mol, bond)}) {
      for (const auto nbrBond : A::atomBonds(mol, bondEnd)) {
        if (nbrBond != bond &&
            A::bondStereo(mol, nbrBond) != Bond::BondStereo::STEREONONE) {
          dirOk = true;
          break;
        }
      }
      if (!dirOk) {
        A::setBondDir(mol, bond, Bond::BondDir::NONE);
      }
    }
  }
}

//! Whether \c atom could carry ring stereochemistry, given the ranks of its
//! neighbors, caching the answer in the atom's _ringStereochemCand. The
//! candidates are ring atoms with
//!   1) two non-ring neighbors that have different ranks (the ring neighbors
//!      will have the same rank)
//!   2) one non-ring neighbor and two ring neighbors (the ring neighbors will
//!      have the same rank)
//!   3) four ring neighbors with three different ranks
//!   4) three ring neighbors with two different ranks
//!     example for this last one: C[C@H]1CC2CCCC3CCCC(C1)[C@@H]23
template <class Mol, class AtomRef>
bool atomIsCandidateForRingStereochem(
    Mol &mol, const RingInfo &rings, AtomRef atom,
    const std::vector<unsigned int> &atomRanks) {
  using A = MolAccessor<Mol>;
  bool res = false;
  if (A::atomPropIfPresent(mol, atom, common_properties::_ringStereochemCand,
                           res)) {
    return res;
  }
  const auto atomIdx = A::atomIndex(mol, atom);
  if (rings.isInitialized() && rings.numAtomRings(atomIdx)) {
    // three-coordinate N additional requirements:
    //   in a ring of size 3  (from InChI)
    // OR
    //   a bridgehead (RDKit extension)
    if (A::atomicNum(mol, atom) == 7 && A::totalDegree(mol, atom) == 3 &&
        !rings.isAtomInRingOfSize(atomIdx, 3) &&
        !A::isAtomBridgehead(mol, rings, atom)) {
      return false;
    }
    std::vector<unsigned int> nonRingNbrs;
    unsigned int numRingNbrs = 0;
    std::set<unsigned int> ringNbrRanks;
    for (const auto bond : A::atomBonds(mol, atom)) {
      const auto nbrIdx = A::otherAtomIndex(mol, bond, atomIdx);
      if (!rings.numBondRings(A::bondIndex(mol, bond))) {
        nonRingNbrs.push_back(nbrIdx);
      } else {
        ++numRingNbrs;
        ringNbrRanks.insert(atomRanks[nbrIdx]);
      }
    }
    switch (nonRingNbrs.size()) {
      case 2:
        // the ranks of the non ring neighbors must be different AND
        // the ranks of the ring neighbors must be the same (see issue #8956)
        res = atomRanks[nonRingNbrs[0]] != atomRanks[nonRingNbrs[1]] &&
              numRingNbrs != ringNbrRanks.size();
        break;
      case 1:
        res = numRingNbrs > ringNbrRanks.size();
        break;
      case 0:
        res = (numRingNbrs == 4 && ringNbrRanks.size() == 3) ||
              (numRingNbrs == 3 && ringNbrRanks.size() == 2);
        break;
      default:
        res = false;
    }
  }
  A::setAtomProp(mol, atom, common_properties::_ringStereochemCand, res, true);
  return res;
}

//! Finds the candidates for ring stereochemistry, setting their bits in
//! \c possibleSpecialCases, and records each one's partners, signed by
//! whether their chiral tags match, in its _ringStereoAtoms.
template <class Mol>
void findChiralAtomSpecialCases(Mol &mol, const RingInfo &rings,
                                boost::dynamic_bitset<> &possibleSpecialCases,
                                const std::vector<unsigned int> &atomRanks,
                                bool allowPartialGroups) {
  using A = MolAccessor<Mol>;
  PRECONDITION(possibleSpecialCases.size() >= A::numAtoms(mol),
               "bit vector too small");
  possibleSpecialCases.reset();
  boost::dynamic_bitset<> atomsSeen(A::numAtoms(mol));
  boost::dynamic_bitset<> atomsUsed(A::numAtoms(mol));
  boost::dynamic_bitset<> bondsSeen(A::numBonds(mol));
  const auto signedIndex = [](int sign, unsigned int idx) {
    return sign * static_cast<int>(idx + 1);
  };
  const auto unsignedIndex = [](int entry) {
    return entry < 0 ? -entry - 1 : entry - 1;
  };

  for (const auto atom : A::atoms(mol)) {
    const auto atomIdx = A::atomIndex(mol, atom);
    if (atomsSeen[atomIdx]) {
      continue;
    }
    const auto chiralTag = A::chiralTag(mol, atom);
    if (chiralTag == Atom::CHI_UNSPECIFIED ||
        A::hasAtomProp(mol, atom, common_properties::_CIPCode) ||
        !rings.numAtomRings(atomIdx) ||
        !atomIsCandidateForRingStereochem(mol, rings, atom, atomRanks)) {
      continue;
    }
    // do a BFS from this ring atom along ring bonds and find other
    // stereochemistry candidates.
    std::list<unsigned int> nextAtoms;
    // start with finding viable neighbors
    for (const auto bond : A::atomBonds(mol, atom)) {
      const auto bidx = A::bondIndex(mol, bond);
      if (!bondsSeen[bidx]) {
        bondsSeen.set(bidx);
        if (rings.numBondRings(bidx)) {
          const auto oatomIdx = A::otherAtomIndex(mol, bond, atomIdx);
          if (!atomsSeen[oatomIdx]) {
            nextAtoms.push_back(oatomIdx);
            atomsUsed.set(oatomIdx);
          }
        }
      }
    }
    INT_VECT ringStereoAtoms(0);
    std::vector<unsigned int> taggedAtoms{atomIdx};
    bool completeGroup = true;
    if (!nextAtoms.empty()) {
      A::atomPropIfPresent(mol, atom, common_properties::_ringStereoAtoms,
                           ringStereoAtoms);
    }

    while (!nextAtoms.empty()) {
      const auto ratomIdx = nextAtoms.front();
      nextAtoms.pop_front();
      const auto ratom = A::atomWithIndex(mol, ratomIdx);
      atomsSeen.set(ratomIdx);
      const auto ratomTag = A::chiralTag(mol, ratom);
      if (ratomTag != Atom::CHI_UNSPECIFIED) {
        taggedAtoms.push_back(ratomIdx);
      }
      if (ratomTag != Atom::CHI_UNSPECIFIED &&
          !A::hasAtomProp(mol, ratom, common_properties::_CIPCode) &&
          atomIsCandidateForRingStereochem(mol, rings, ratom, atomRanks)) {
        const int same = (ratomTag == chiralTag) ? 1 : -1;
        ringStereoAtoms.push_back(signedIndex(same, ratomIdx));
        INT_VECT oringatoms(0);
        A::atomPropIfPresent(mol, ratom, common_properties::_ringStereoAtoms,
                             oringatoms);
        oringatoms.push_back(signedIndex(same, atomIdx));
        A::setAtomProp(mol, ratom, common_properties::_ringStereoAtoms,
                       oringatoms, true);
        possibleSpecialCases.set(ratomIdx);
        possibleSpecialCases.set(atomIdx);
      } else if (ratomTag != Atom::CHI_UNSPECIFIED) {
        completeGroup = false;
      }
      // now push this atom's neighbors
      for (const auto bond : A::atomBonds(mol, ratom)) {
        const auto bidx = A::bondIndex(mol, bond);
        if (!bondsSeen[bidx]) {
          bondsSeen.set(bidx);
          if (rings.numBondRings(bidx)) {
            const auto oatomIdx = A::otherAtomIndex(mol, bond, ratomIdx);
            if (!atomsSeen[oatomIdx] && !atomsUsed[oatomIdx]) {
              nextAtoms.push_back(oatomIdx);
              atomsUsed.set(oatomIdx);
            }
          }
        }
      }
    }  // end of BFS
    if (!allowPartialGroups && !completeGroup) {
      // Inverting only part of a coupled ring system can change its
      // stereoisomer. Discard provisional partner lists as well as any
      // previously cached lists.
      for (const auto taggedIdx : taggedAtoms) {
        A::clearAtomProp(mol, A::atomWithIndex(mol, taggedIdx),
                         common_properties::_ringStereoAtoms);
        possibleSpecialCases.reset(taggedIdx);
      }
    } else if (!ringStereoAtoms.empty()) {
      A::setAtomProp(mol, atom, common_properties::_ringStereoAtoms,
                     ringStereoAtoms, true);
      // because we're only going to hit each ring atom once, the first atom we
      // encounter in a ring is going to end up with all the other atoms set as
      // stereoAtoms, but each of them will only have the first atom present. We
      // need to fix that. because the traverse from the first atom only
      // followed ring bonds, these things are all by definition in one ring
      // system. (Q: is this true if there's a spiro center in there?)
      for (auto rae = ringStereoAtoms.begin(); rae != ringStereoAtoms.end();
           ++rae) {
        const int ringAtomEntry = *rae;
        const int ringAtomIdx = unsignedIndex(ringAtomEntry);
        const auto ringAtom = A::atomWithIndex(mol, ringAtomIdx);
        INT_VECT lringatoms(0);
        A::atomPropIfPresent(mol, ringAtom, common_properties::_ringStereoAtoms,
                             lringatoms);
        CHECK_INVARIANT(lringatoms.size() > 0, "no other ring atoms found.");
        for (auto orae = rae + 1; orae != ringStereoAtoms.end(); ++orae) {
          const int oringAtomEntry = *orae;
          const int oringAtomIdx = unsignedIndex(oringAtomEntry);
          const auto oringAtom = A::atomWithIndex(mol, oringAtomIdx);
          const int theseDifferent = (ringAtomEntry < 0) ^ (oringAtomEntry < 0);
          lringatoms.push_back(theseDifferent ? -(oringAtomIdx + 1)
                                              : (oringAtomIdx + 1));
          INT_VECT olringatoms(0);
          A::atomPropIfPresent(
              mol, oringAtom, common_properties::_ringStereoAtoms, olringatoms);
          CHECK_INVARIANT(olringatoms.size() > 0, "no other ring atoms found.");
          olringatoms.push_back(theseDifferent ? -(ringAtomIdx + 1)
                                               : (ringAtomIdx + 1));
          A::setAtomProp(mol, oringAtom, common_properties::_ringStereoAtoms,
                         olringatoms, false);
        }
        A::setAtomProp(mol, ringAtom, common_properties::_ringStereoAtoms,
                       lringatoms, false);
      }
    } else {
      possibleSpecialCases.reset(atomIdx);
    }
    atomsSeen.set(atomIdx);
  }
}

//! The body of Chirality::findPotentialStereo. The caller updates the
//! property cache first.
template <class Mol>
std::vector<StereoInfo> findPotentialStereo(Mol &mol, const RingInfo &rings,
                                            bool cleanIt, bool flagPossible) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  if constexpr (std::is_const_v<Mol>) {
    PRECONDITION(!cleanIt, "cleaning stereo needs a non-const molecule");
  }
  // This potentially does two passes of "canonicalization" to identify
  // stereo atoms/bonds:
  //   - if cleanIt is true we start with a pass which ignores possible
  //   stereo atoms/bonds and which removes the stereo spec from any
  //   atom/bond which doesn't have unique neighbors
  //   - if flagPossible is true we do a pass where each unspecified
  //   possible stereocenter is treated as if it were different from all
  //   others. This allows us to identify every possible stereo atom/bond
  const auto numAtoms = A::numAtoms(mol);
  const auto numBonds = A::numBonds(mol);

  boost::dynamic_bitset<> knownAtoms(numAtoms);
  std::vector<Canon::AtomCompareCode> atomCompareCodes(numAtoms);
  boost::dynamic_bitset<> possibleAtoms(numAtoms);
  initAtomInfo(mol, rings, flagPossible, cleanIt, knownAtoms, atomCompareCodes,
               possibleAtoms);

  std::vector<std::string> bondSymbols(numBonds);
  boost::dynamic_bitset<> knownBonds(numBonds);
  boost::dynamic_bitset<> possibleBonds(numBonds);
  initBondInfo(mol, rings, flagPossible, cleanIt, knownBonds, bondSymbols,
               possibleBonds);

  // copy the original sets of possible atoms/bonds. We need them in the
  // second pass
  auto origPossibleAtoms = possibleAtoms;
  auto origPossibleBonds = possibleBonds;

  // tracks the number of rings with possible ring stereo that the atom is
  // in (only set for potential stereoatoms)
  std::vector<unsigned int> possibleRingStereoAtoms(numAtoms);
  // tracks the number of rings with possible ring stereo that the bond is
  // in (set for all bonds)
  std::vector<unsigned int> possibleRingStereoBonds(numBonds);

  // identify atoms which can be involved in ring stereo
  flagRingStereo(mol, rings, possibleRingStereoAtoms, possibleRingStereoBonds,
                 knownAtoms, cleanIt ? nullptr : &possibleAtoms, knownBonds,
                 cleanIt ? nullptr : &possibleBonds);

  // our return value
  std::vector<StereoInfo> res;
  if (!numAtoms) {
    return res;
  }

  // these are used to track which atoms/bonds have been altered
  boost::dynamic_bitset<> fixedAtoms(numAtoms);
  boost::dynamic_bitset<> fixedBonds(numBonds);

  // the canonical ranking uses all atoms and bonds
  boost::dynamic_bitset<> atomsInPlay(numAtoms);
  atomsInPlay.set();
  boost::dynamic_bitset<> bondsInPlay(numBonds);
  bondsInPlay.set();

  std::vector<Canon::canon_atom> canonAtoms(numAtoms);
  std::vector<int> canonNeighborIds(2 * numBonds);
  NewCanon::initFragmentCanonAtoms(mol, canonAtoms, false, nullptr,
                                   &bondSymbols, atomsInPlay, bondsInPlay,
                                   canonNeighborIds, true);
  NewCanon::AtomCompareFunctor<std::remove_const_t<Mol>> ftor(
      &canonAtoms.front(), mol, &atomsInPlay, &bondsInPlay,
      atomCompareCodes.data());
  std::vector<int> atomOrder(numAtoms);
  std::vector<unsigned int> aranks(numAtoms);
  const auto updateRanks = [&]() {
    const bool breakTies = false;
    const bool useSpecial = true;
    const bool includeChirality = false;
    const bool includeRingStereo = false;
    NewCanon::rankWithFunctor(ftor, rings, breakTies, atomOrder, useSpecial,
                              includeChirality, includeRingStereo, &atomsInPlay,
                              &bondsInPlay);
    for (unsigned int i = 0; i < numAtoms; ++i) {
      aranks[atomOrder[i]] = canonAtoms[atomOrder[i]].index;
    }
  };
  // Each round applies the canonical atom ranking with basic connectivity
  // invariants; the necessary condition for chirality is that an atom's
  // neighbors have unique ranks. The topology is constant across rounds, so
  // the canonical atoms are initialized once while the symbols change. A
  // round that finds new atoms or bonds with definite stereo calls for
  // another.
  const auto rankUntilStable = [&]() {
    bool needAnotherRound = true;
    while (needAnotherRound) {
      res.clear();
      updateRanks();
      needAnotherRound = updateAtoms(
          mol, rings, aranks, atomCompareCodes, possibleAtoms, knownAtoms,
          fixedAtoms, possibleRingStereoAtoms, possibleRingStereoBonds, res);
      needAnotherRound |=
          updateBonds(mol, rings, aranks, bondSymbols, possibleAtoms,
                      possibleBonds, knownAtoms, knownBonds, fixedBonds, res);
    }
  };
  rankUntilStable();

  if constexpr (!std::is_const_v<Mol>) {
    if (cleanIt) {
      // remove stereo specs from atoms/bonds which should not have them
      cleanMolStereo(mol, fixedAtoms, knownAtoms, fixedBonds, knownBonds);
    }
  }
  if (flagPossible && (possibleAtoms != origPossibleAtoms ||
                       possibleBonds != origPossibleBonds)) {
    // if we're doing "flagPossible" mode and have done some cleanup, then
    // we need to do another iteration

    possibleAtoms = origPossibleAtoms;
    // flag every center/bond where we removed stereo as possible:
    for (auto i = 0u; i < numAtoms; ++i) {
      if (!fixedAtoms[i] && knownAtoms[i]) {
        possibleAtoms[i] = 1;
        knownAtoms[i] = 0;
      }
      if (possibleAtoms[i]) {
        setAtomCompareState(atomCompareCodes[i], AtomCompareState::Possible, i);
      }
    }
    possibleBonds = origPossibleBonds;
    for (auto i = 0u; i < numBonds; ++i) {
      if (!fixedBonds[i] && knownBonds[i]) {
        possibleBonds[i] = 1;
        knownBonds[i] = 0;
      }
      if (possibleBonds[i]) {
        bondSymbols[i] += "_" + std::to_string(i);
      }
    }

    flagRingStereo(mol, rings, possibleRingStereoAtoms, possibleRingStereoBonds,
                   knownAtoms, &possibleAtoms, knownBonds, &possibleBonds);

    rankUntilStable();
  }

  // These only set properties, the ring stereo special cases and the ranks,
  // which the result does not depend on, so a const molecule skips them.
  if constexpr (!std::is_const_v<Mol>) {
    boost::dynamic_bitset<> possibleSpecialCases(numAtoms);
    findChiralAtomSpecialCases(mol, rings, possibleSpecialCases, aranks,
                               false /* allowPartialGroups */);

    for (const auto atom : A::atoms(mol)) {
      A::setAtomProp(mol, atom, common_properties::_ChiralAtomRank,
                     aranks[A::atomIndex(mol, atom)], true);
    }
  }

  return res;
}
}  // namespace
}  // namespace RDKit::Shared::FindStereo

#endif
