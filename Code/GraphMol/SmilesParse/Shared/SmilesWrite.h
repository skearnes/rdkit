//
//  Copyright (C) 2002-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file SmilesParse/Shared/SmilesWrite.h
//! The bodies of SmilesWrite::GetAtomSmiles, SmilesWrite::GetBondSmiles,
//! SmilesWrite::detail::MolToSmiles, and MolFragmentToSmiles, as templates
//! over the molecule type. SmilesWrite.cpp builds them for v1's molecules; it
//! includes its MolAccessor specialization first. The namespace is not
//! Shared::SmilesWrite, which would hide RDKit::SmilesWrite from the other
//! Shared namespaces.
//!
//! The writers work on copies of the molecule, which they edit: kekulizing,
//! assigning stereochemistry, and the traversal's own edits. They return the
//! atom and bond output orders, which v1's functions store on the molecule.
#ifndef RD_SHARED_SMILESWRITE_H
#define RD_SHARED_SMILESWRITE_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Canon.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/Canon.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/SmilesParse/SmilesParseOps.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace RDKit::Shared::SmilesWriting {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol, class AtomRef>
std::string getAtomChiralityInfo(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  auto allowNontet = Chirality::getAllowNontetrahedralChirality();
  const auto chiralTag = A::chiralTag(mol, atom);
  std::string atString;
  switch (chiralTag) {
    case Atom::CHI_TETRAHEDRAL_CW:
      atString = "@@";
      break;
    case Atom::CHI_TETRAHEDRAL_CCW:
      atString = "@";
      break;
    default:
      break;
  }
  if (atString.empty() && allowNontet) {
    switch (chiralTag) {
      case Atom::CHI_SQUAREPLANAR:
        atString = "@SP";
        break;
      case Atom::CHI_TRIGONALBIPYRAMIDAL:
        atString = "@TB";
        break;
      case Atom::CHI_OCTAHEDRAL:
        atString = "@OH";
        break;
      default:
        break;
    }
    if (!atString.empty()) {
      // we added info about non-tetrahedral stereo, so check whether or not
      // we need to also add permutation info
      int permutation = 0;
      if (chiralTag > Atom::ChiralType::CHI_OTHER &&
          A::signedChiralPermutationIfPresent(mol, atom, permutation) &&
          !SmilesParseOps::checkChiralPermutation(chiralTag, permutation)) {
        throw ValueErrorException("bad chirality spec");
      } else if (permutation) {
        atString += std::to_string(permutation);
      }
    }
  }
  return atString;
}

// -----
// figure out if we need to put a bracket around the atom,
// the conditions for this are:
//   - not in the organic subset
//   - formal charge specified
//   - chirality present and writing isomeric smiles
//   - non-default isotope and writing isomeric smiles
//   - atom-map information present
//   - the atom has a nonstandard valence
//   - bonded to a metal
template <class Mol, class AtomRef>
bool atomNeedsBracket(const Mol &mol, AtomRef atom, const std::string &atString,
                      const SmilesWriteParams &params) {
  using A = MolAccessor<Mol>;
  auto num = A::atomicNum(mol, atom);
  if (!SmilesWrite::inOrganicSubset(num)) {
    return true;
  }

  if (A::formalCharge(mol, atom)) {
    return true;
  }
  if (params.doIsomericSmiles && (A::isotope(mol, atom) || !atString.empty())) {
    return true;
  }
  if (A::hasAtomProp(mol, atom, common_properties::molAtomMapNumber)) {
    return true;
  }

  const INT_VECT &defaultVs = PeriodicTable::getTable()->getValenceList(num);
  int totalValence = A::totalValence(mol, atom);
  bool nonStandard = false;
  if (A::numRadicalElectrons(mol, atom)) {
    nonStandard = true;
  } else if ((num == 7 || num == 15) && A::atomIsAromatic(mol, atom) &&
             A::numExplicitHs(mol, atom)) {
    // another type of "nonstandard" valence is an aromatic N or P with
    // explicit Hs indicated:
    nonStandard = true;
  } else {
    nonStandard =
        (totalValence != defaultVs.front() && A::totalNumHs(mol, atom));
  }
  if (nonStandard) {
    return true;
  }

  // check for bonds to a metal
  if (A::atomHasOwningMol(mol, atom)) {
    for (const auto bond : A::atomBonds(mol, atom)) {
      if (A::isMetal(mol, A::otherAtom(mol, bond, atom))) {
        return true;
      }
    }
  }

  return false;
}

//! The body of SmilesWrite::GetAtomSmiles. For v1, \c mol is the atom's
//! owning molecule, or any molecule for an atom without one.
template <class Mol, class AtomRef>
std::string getAtomSmiles(const Mol &mol, AtomRef atom,
                          const SmilesWriteParams &params) {
  using A = MolAccessor<Mol>;
  std::string res;
  int fc = A::formalCharge(mol, atom);
  int num = A::atomicNum(mol, atom);
  int isotope = A::isotope(mol, atom);

  std::string symb;
  bool hasCustomSymbol =
      A::atomPropIfPresent(mol, atom, common_properties::smilesSymbol, symb);
  if (!hasCustomSymbol) {
    symb = PeriodicTable::getTable()->getElementSymbol(num);
  }

  // check for atomic stereochemistry
  std::string atString;
  if (params.doIsomericSmiles) {
    if (A::chiralTag(mol, atom) != Atom::CHI_UNSPECIFIED &&
        !A::hasAtomProp(mol, atom, common_properties::_brokenChirality)) {
      atString = getAtomChiralityInfo(mol, atom);
    }
  }
  bool needsBracket = true;
  if (!hasCustomSymbol && !params.allHsExplicit) {
    needsBracket = atomNeedsBracket(mol, atom, atString, params);
  }
  if (needsBracket) {
    res += "[";
  }

  if (isotope && params.doIsomericSmiles) {
    res += std::to_string(isotope);
  }
  // this was originally only done for the organic subset,
  // applying it to other atom-types is a fix for Issue 3152751:
  // Only accept for atom->getAtomicNum() in [5, 6, 7, 8, 14, 15, 16, 33, 34,
  // 52]
  if (!params.doKekule && A::atomIsAromatic(mol, atom) && symb[0] >= 'A' &&
      symb[0] <= 'Z') {
    switch (num) {
      case 5:
      case 6:
      case 7:
      case 8:
      case 14:
      case 15:
      case 16:
      case 33:
      case 34:
      case 52:
        symb[0] -= ('A' - 'a');
    }
  }
  res += symb;

  res += atString;

  if (needsBracket) {
    unsigned int totNumHs = A::totalNumHs(mol, atom);
    if (totNumHs > 0) {
      res += "H";
      if (totNumHs > 1) {
        res += std::to_string(totNumHs);
      }
    }
    if (fc > 0) {
      res += "+";
      if (fc > 1) {
        res += std::to_string(fc);
      }
    } else if (fc < 0) {
      if (fc < -1) {
        res += std::to_string(fc);
      } else {
        res += "-";
      }
    }

    int mapNum;
    if (A::atomPropIfPresent(mol, atom, common_properties::molAtomMapNumber,
                             mapNum)) {
      res += ":";
      res += std::to_string(mapNum);
    }
    res += "]";
  }

  // If the atom has this property, the contained string will
  // be inserted directly in the SMILES:
  std::string label;
  if (A::atomPropIfPresent(
          mol, atom, common_properties::_supplementalSmilesLabel, label)) {
    res += label;
  }

  return res;
}

//! The body of SmilesWrite::GetBondSmiles, except that it leaves the bond's
//! _TraversalRingClosureBond property, which the callers clear. For v1,
//! \c mol is the bond's owning molecule, or any molecule for a bond without
//! one.
template <class Mol, class BondRef>
std::string getBondSmiles(const Mol &mol, BondRef bond,
                          const SmilesWriteParams &params, int atomToLeftIdx) {
  using A = MolAccessor<Mol>;
  if (atomToLeftIdx < 0) {
    atomToLeftIdx = A::beginAtomIndex(mol, bond);
  }
  const auto bondType = A::bondType(mol, bond);

  std::string res = "";
  bool aromatic = false;
  if (!params.doKekule &&
      (bondType == Bond::SINGLE || bondType == Bond::DOUBLE ||
       bondType == Bond::AROMATIC)) {
    if (A::bondHasOwningMol(mol, bond)) {
      auto a1 = A::atomWithIndex(mol, atomToLeftIdx);
      auto a2 =
          A::atomWithIndex(mol, A::otherAtomIndex(mol, bond, atomToLeftIdx));
      if ((A::atomIsAromatic(mol, a1) && A::atomIsAromatic(mol, a2)) &&
          (A::atomicNum(mol, a1) || A::atomicNum(mol, a2))) {
        aromatic = true;
      }
    } else {
      aromatic = false;
    }
  }

  Bond::BondDir dir = A::bondDir(mol, bond);

  switch (bondType) {
    case Bond::SINGLE:
      if (dir != Bond::NONE && dir != Bond::UNKNOWN) {
        switch (dir) {
          case Bond::ENDDOWNRIGHT:
            if (params.allBondsExplicit || params.doIsomericSmiles) {
              res = "\\";
            }
            break;
          case Bond::ENDUPRIGHT:
            if (params.allBondsExplicit || params.doIsomericSmiles) {
              res = "/";
            }
            break;
          default:
            if (params.allBondsExplicit) {
              res = "-";
            }
            break;
        }
      } else {
        // if the bond is marked as aromatic and the two atoms
        //  are aromatic, we need no marker (this arises in kekulized
        //  molecules).
        // FIX: we should be able to dump kekulized smiles
        //   currently this is possible by removing all
        //   isAromatic flags, but there should maybe be another way
        if (params.allBondsExplicit) {
          res = "-";
        } else if (aromatic && !A::bondIsAromatic(mol, bond)) {
          res = "-";
        }
      }
      break;
    case Bond::DOUBLE:
      // see note above
      if (!aromatic || !A::bondIsAromatic(mol, bond) ||
          params.allBondsExplicit) {
        res = "=";
      }
      break;
    case Bond::TRIPLE:
      res = "#";
      break;
    case Bond::QUADRUPLE:
      res = "$";
      break;
    case Bond::AROMATIC:
      if (dir != Bond::NONE && dir != Bond::UNKNOWN) {
        switch (dir) {
          case Bond::ENDDOWNRIGHT:
            if (params.allBondsExplicit || params.doIsomericSmiles) {
              res = "\\";
            }
            break;
          case Bond::ENDUPRIGHT:
            if (params.allBondsExplicit || params.doIsomericSmiles) {
              res = "/";
            }
            break;
          default:
            if (params.allBondsExplicit || !aromatic) {
              res = ":";
            }
            break;
        }
      } else if (params.allBondsExplicit || !aromatic) {
        res = ":";
      }
      break;
    case Bond::DATIVE:
      if (atomToLeftIdx >= 0 && A::beginAtomIndex(mol, bond) ==
                                    static_cast<unsigned int>(atomToLeftIdx)) {
        res = "->";
      } else {
        res = "<-";
      }
      break;
    default:
      res = "~";
  }
  return res;
}

template <class Mol>
std::string fragmentSmilesConstruct(
    Mol &mol, int atomIdx, std::vector<Canon::AtomColors> &colors,
    const UINT_VECT &ranks, const SmilesWriteParams &params,
    std::vector<unsigned int> &atomOrdering,
    std::vector<unsigned int> &bondOrdering,
    const boost::dynamic_bitset<> *atomsInPlay = nullptr,
    const boost::dynamic_bitset<> *bondsInPlay = nullptr,
    const std::vector<std::string> *atomSymbols = nullptr,
    const std::vector<std::string> *bondSymbols = nullptr) {
  using A = MolAccessor<Mol>;
  using Stack = typename A::MolStack;
  using Ops = CanonTraversal::MolStackOps<typename Stack::value_type>;
  PRECONDITION(!atomsInPlay || atomsInPlay->size() >= A::numAtoms(mol),
               "bad atomsInPlay");
  PRECONDITION(!bondsInPlay || bondsInPlay->size() >= A::numBonds(mol),
               "bad bondsInPlay");
  PRECONDITION(!atomSymbols || atomSymbols->size() >= A::numAtoms(mol),
               "bad atomSymbols");
  PRECONDITION(!bondSymbols || bondSymbols->size() >= A::numBonds(mol),
               "bad bondSymbols");
  if (params.doKekule) {
    if (atomsInPlay && bondsInPlay) {
      A::kekulizeFragmentForWriting(mol, *atomsInPlay, *bondsInPlay);
    } else {
      A::kekulizeForWriting(mol);
    }
  }

  Stack molStack;
  // try to prevent excessive reallocation
  molStack.reserve(A::numAtoms(mol) + A::numBonds(mol));

  std::map<int, int> ringClosureMap;
  int ringIdx, closureVal;
  if (!params.canonical) {
    A::setStereochemDone(mol);
  }
  std::vector<unsigned int> ringClosuresToErase;

  if (params.canonical && params.doIsomericSmiles) {
    A::canonicalizeEnhancedStereo(mol, &ranks);
  }
  CanonTraversal::canonicalizeFragment(
      mol, atomIdx, colors, ranks, molStack, atomsInPlay, bondsInPlay,
      bondSymbols, params.doIsomericSmiles, params.doRandom, true);
  std::string res;
  for (auto &mSE : molStack) {
    switch (mSE.type) {
      case Canon::MOL_STACK_ATOM: {
        for (auto rclosure : ringClosuresToErase) {
          ringClosureMap.erase(rclosure);
        }
        ringClosuresToErase.clear();
        const auto atom = Ops::atomOf(mSE);
        const auto stackAtomIdx = A::atomIndex(mol, atom);
        if (!atomSymbols) {
          res += getAtomSmiles(mol, atom, params);
        } else {
          res += (*atomSymbols)[stackAtomIdx];
        }
        atomOrdering.push_back(stackAtomIdx);
        break;
      }
      case Canon::MOL_STACK_BOND: {
        const auto bond = Ops::bondOf(mSE);
        const auto bondIdx = A::bondIndex(mol, bond);
        if (!bondSymbols) {
          A::clearBondProp(mol, bond,
                           common_properties::_TraversalRingClosureBond);
          res += getBondSmiles(mol, bond, params, mSE.number);
        } else {
          res += (*bondSymbols)[bondIdx];
        }
        bondOrdering.push_back(bondIdx);
        break;
      }
      case Canon::MOL_STACK_RING:
        ringIdx = mSE.number;
        if (ringClosureMap.count(ringIdx)) {
          // the index is already in the map ->
          //   we're closing a ring, so grab
          //   the index and then delete the value:
          closureVal = ringClosureMap[ringIdx];
          ringClosuresToErase.push_back(ringIdx);
        } else {
          // we're opening a new ring, find the index for it:
          closureVal = 1;
          bool done = false;
          // EFF: there's got to be a more efficient way to do this
          while (!done) {
            std::map<int, int>::iterator mapIt;
            for (mapIt = ringClosureMap.begin(); mapIt != ringClosureMap.end();
                 ++mapIt) {
              if (mapIt->second == closureVal) {
                break;
              }
            }
            if (mapIt == ringClosureMap.end()) {
              done = true;
            } else {
              closureVal += 1;
            }
          }
          ringClosureMap[ringIdx] = closureVal;
        }
        if (closureVal < 10) {
          res += static_cast<char>(closureVal + '0');
        } else if (closureVal < 100) {
          res += '%';
          res += std::to_string(closureVal);
        } else {  // use extension to OpenSMILES
          res += "%(";
          res += std::to_string(closureVal);
          res += ')';
        }
        break;
      case Canon::MOL_STACK_BRANCH_OPEN:
        res += '(';
        break;
      case Canon::MOL_STACK_BRANCH_CLOSE:
        res += ')';
        break;
      default:
        break;
    }
  }
  return res;
}

//! The body of SmilesWrite::detail::MolToSmiles. It fills \c atomOrder and
//! \c bondOrder with the output orders, and the caller stores them.
template <class Mol>
std::string molToSmiles(const Mol &mol, const SmilesWriteParams &params,
                        bool doingCXSmiles, bool includeStereoGroups,
                        std::vector<unsigned int> &atomOrder,
                        std::vector<unsigned int> &bondOrder) {
  using A = MolAccessor<Mol>;
  atomOrder.clear();
  bondOrder.clear();
  if (!A::numAtoms(mol)) {
    return "";
  }
  PRECONDITION(
      params.rootedAtAtom < 0 ||
          static_cast<unsigned int>(params.rootedAtAtom) < A::numAtoms(mol),
      "rootedAtAtom must be less than the number of atoms");

  int rootedAtAtom;
  std::vector<int> fragsRootedAtAtom;
  std::vector<std::vector<int>> fragsMolAtomMapping;
  auto mols = A::fragmentCopies(mol, fragsMolAtomMapping);
  // we got the mapping between fragments and atoms; repeat that for bonds
  std::vector<std::vector<int>> fragsMolBondMapping;
  boost::dynamic_bitset<> atsPresent(A::numAtoms(mol));
  std::vector<int> bondsInFrag;
  bondsInFrag.reserve(A::numBonds(mol));
  for (const auto &atsInFrag : fragsMolAtomMapping) {
    atsPresent.reset();
    bondsInFrag.clear();
    for (auto aidx : atsInFrag) {
      atsPresent.set(aidx);
    }

    rootedAtAtom = -1;
    if (params.rootedAtAtom >= 0 && atsPresent[params.rootedAtAtom]) {
      rootedAtAtom = params.rootedAtAtom - atsPresent.find_first();
    }
    fragsRootedAtAtom.push_back(rootedAtAtom);

    for (const auto bnd : A::bonds(mol)) {
      if (atsPresent[A::beginAtomIndex(mol, bnd)] &&
          atsPresent[A::endAtomIndex(mol, bnd)]) {
        bondsInFrag.push_back(A::bondIndex(mol, bnd));
      }
    }
    fragsMolBondMapping.push_back(bondsInFrag);
  }

  std::vector<std::string> vfragsmi(mols.size());

  std::vector<std::vector<RDKit::UINT>> allAtomOrdering;
  std::vector<std::vector<RDKit::UINT>> allBondOrdering;
  for (unsigned fragIdx = 0; fragIdx < mols.size(); fragIdx++) {
    auto &tmol = *mols[fragIdx];

    // update property cache
    std::vector<int> atomMapNums(A::numAtoms(tmol), 0);
    for (auto atom : A::atoms(tmol)) {
      if (params.canonical && params.ignoreAtomMapNumbers) {
        atomMapNums[A::atomIndex(tmol, atom)] = A::atomMapNum(tmol, atom);
        A::setAtomMapNum(tmol, atom, 0);
      }
      A::updatePropertyCache(tmol, atom);
    }

    // clean up the chirality on any atom that is marked as chiral,
    // but that should not be:
    if (params.doIsomericSmiles) {
      A::setMolProp(tmol, common_properties::_doIsoSmiles, 1, false);

      if (!A::isStereochemDone(tmol)) {
        A::assignStereochemistry(tmol, params.cleanStereo);
      }
    }
    if (!doingCXSmiles || !includeStereoGroups) {
      // remove any stereo groups that may be present. Otherwise they will be
      // used in the canonicalization
      A::setStereoGroups(tmol, A::newStereoGroups(tmol));
    }
    if (!doingCXSmiles) {
      // remove any wiggle bonds, unspecified double bond stereochemistry, or
      // dative bonds (if we aren't doing dative bonds in the standard SMILES)
      for (auto bond : A::bonds(tmol)) {
        if (A::bondDir(tmol, bond) == Bond::BondDir::UNKNOWN ||
            A::bondDir(tmol, bond) == Bond::BondDir::EITHERDOUBLE) {
          A::setBondDir(tmol, bond, Bond::BondDir::NONE);
        }
        if (A::bondStereo(tmol, bond) == Bond::BondStereo::STEREOANY) {
          A::setBondStereo(tmol, bond, Bond::BondStereo::STEREONONE);
        }
      }
      // if other CXSMILES features are added to the canonicalization code
      // in the future, they should be removed here.
    }

    if (doingCXSmiles || !params.includeDativeBonds) {
      // do not output dative bonds in the SMILES if we are doing CXSmiles (we
      // output coordinate bonds there) or if the flag is set to ignore them
      for (auto bond : A::bonds(tmol)) {
        if (A::bondType(tmol, bond) == Bond::DATIVE) {
          // we are intentionally only handling DATIVE here. The other weird
          // RDKit dative alternatives really shouldn't ever show up.
          A::setBondType(tmol, bond, Bond::SINGLE);
          // update the explicit valence of the begin atom since the implicit
          // valence will no longer be properly perceived
          // TODO(skearnes/rdkit#91): with doKekule, each fragment's copy is
          // kekulized after this, and the donor loses hydrogens or fails to
          // kekulize.
          A::calcExplicitValence(tmol, A::beginAtom(tmol, bond));
        }
      }
    }

    // if we are doing CXSMILES, Hydrogen bonds are shown as single bonds
    // in the smiles part, and are indicated with the H: block of the CX
    // extensions

    if (doingCXSmiles) {
      for (auto bond : A::bonds(tmol)) {
        if (A::bondType(tmol, bond) == Bond::HYDROGEN) {
          A::setBondType(tmol, bond, Bond::SINGLE);
        }
      }
    }

    rootedAtAtom = fragsRootedAtAtom[fragIdx];

    if (params.doRandom && rootedAtAtom == -1) {
      // need to find a random atom id between 0 and mol.getNumAtoms()
      // exclusively
      rootedAtAtom = getRandomGenerator()() % A::numAtoms(tmol);
    }

    unsigned int nAtoms = A::numAtoms(tmol);
    std::vector<unsigned int> ranks(nAtoms);
    std::vector<unsigned int> atomOrdering;
    std::vector<unsigned int> bondOrdering;

    if (params.canonical) {
      const bool breakTies = true;
      const bool includeChiralPresence = false;
      const bool includeIsotopes = params.doIsomericSmiles;
      const bool includeChirality = params.doIsomericSmiles;
      const bool includeStereoGroups = params.doIsomericSmiles;
      const bool useNonStereoRanks = false;
      const bool includeAtomMaps = true;

      A::rankMolAtoms(tmol, ranks, breakTies, includeChirality, includeIsotopes,
                      includeAtomMaps, includeChiralPresence,
                      includeStereoGroups, useNonStereoRanks);
      if (params.canonical && params.ignoreAtomMapNumbers) {
        for (auto atom : A::atoms(tmol)) {
          A::setAtomMapNum(tmol, atom, atomMapNums[A::atomIndex(tmol, atom)]);
        }
      }
    } else {
      std::iota(ranks.begin(), ranks.end(), 0);
    }

    std::vector<Canon::AtomColors> colors(nAtoms, Canon::WHITE_NODE);
    int nextAtomIdx = -1;

    // find the next atom for a traverse
    if (rootedAtAtom >= 0) {
      nextAtomIdx = rootedAtAtom;
      rootedAtAtom = -1;
    } else {
      unsigned int nextRank = nAtoms + 1;
      for (unsigned int i = 0; i < nAtoms; i++) {
        if (colors[i] == Canon::WHITE_NODE && ranks[i] < nextRank) {
          nextRank = ranks[i];
          nextAtomIdx = i;
        }
      }
    }
    CHECK_INVARIANT(nextAtomIdx >= 0, "no start atom found");
    // TODO(skearnes/rdkit#94): rootedAtAtom's index in its fragment is
    // right only when the fragment's atoms are numbered consecutively.
    // Named idx so that v1's error text matches the check in
    // ROMol::getAtomWithIdx that this one precedes.
    const auto idx = static_cast<unsigned int>(nextAtomIdx);
    URANGE_CHECK(idx, nAtoms);
    vfragsmi[fragIdx] = fragmentSmilesConstruct(
        tmol, nextAtomIdx, colors, ranks, params, atomOrdering, bondOrdering);

    for (unsigned int &vit : atomOrdering) {
      vit = fragsMolAtomMapping[fragIdx][vit];  // Lookup the Id in the
                                                // original molecule
    }
    allAtomOrdering.push_back(std::move(atomOrdering));
    for (unsigned int &vit : bondOrdering) {
      vit = fragsMolBondMapping[fragIdx][vit];  // Lookup the Id in the
                                                // original molecule
    }
    allBondOrdering.push_back(std::move(bondOrdering));
  }

  std::string result;
  atomOrder.reserve(A::numAtoms(mol));
  bondOrder.reserve(A::numBonds(mol));
  if (params.canonical) {
    // Sort the vfragsmi, but also sort the atom and bond order vectors into
    // the same order
    typedef std::tuple<std::string, std::vector<unsigned int>,
                       std::vector<unsigned int>>
        tplType;
    const auto numFrags = vfragsmi.size();
    std::vector<tplType> tmp(numFrags);
    for (size_t ti = 0; ti < numFrags; ++ti) {
      tmp[ti] = std::make_tuple(std::move(vfragsmi[ti]),
                                std::move(allAtomOrdering[ti]),
                                std::move(allBondOrdering[ti]));
    }
    vfragsmi.clear();
    allAtomOrdering.clear();
    allBondOrdering.clear();

    std::sort(tmp.begin(), tmp.end());

    for (unsigned int ti = 0; ti < numFrags; ++ti) {
      result += std::get<0>(tmp[ti]);
      if (ti + 1 < numFrags) {
        result += ".";
      }
      atomOrder.insert(atomOrder.end(), std::get<1>(tmp[ti]).begin(),
                       std::get<1>(tmp[ti]).end());
      bondOrder.insert(bondOrder.end(), std::get<2>(tmp[ti]).begin(),
                       std::get<2>(tmp[ti]).end());
    }
  } else {  // Not canonical
    for (auto &i : allAtomOrdering) {
      atomOrder.insert(atomOrder.end(), i.begin(), i.end());
    }
    for (auto &i : allBondOrdering) {
      bondOrder.insert(bondOrder.end(), i.begin(), i.end());
    }
    for (unsigned i = 0; i < vfragsmi.size(); ++i) {
      result += vfragsmi[i];
      if (i < vfragsmi.size() - 1) {
        result += ".";
      }
    }
  }
  return result;
}

//! The body of MolFragmentToSmiles. It fills \c atomOrder and \c bondOrder
//! with the output orders, and the caller stores them.
template <class Mol>
std::string molFragmentToSmiles(const Mol &mol, const SmilesWriteParams &params,
                                const std::vector<int> &atomsToUse,
                                const std::vector<int> *bondsToUse,
                                const std::vector<std::string> *atomSymbols,
                                const std::vector<std::string> *bondSymbols,
                                std::vector<unsigned int> &atomOrder,
                                std::vector<unsigned int> &bondOrder) {
  using A = MolAccessor<Mol>;
  atomOrder.clear();
  bondOrder.clear();
  PRECONDITION(atomsToUse.size(), "no atoms provided");
  PRECONDITION(
      params.rootedAtAtom < 0 ||
          static_cast<unsigned int>(params.rootedAtAtom) < A::numAtoms(mol),
      "rootedAtomAtom must be less than the number of atoms");
  PRECONDITION(params.rootedAtAtom < 0 ||
                   std::find(atomsToUse.begin(), atomsToUse.end(),
                             params.rootedAtAtom) != atomsToUse.end(),
               "rootedAtAtom not found in atomsToUse");
  PRECONDITION(!atomSymbols || atomSymbols->size() >= A::numAtoms(mol),
               "bad atomSymbols vector");
  PRECONDITION(!bondSymbols || bondSymbols->size() >= A::numBonds(mol),
               "bad bondSymbols vector");
  if (!A::numAtoms(mol)) {
    return "";
  }
  int rootedAtAtom = params.rootedAtAtom;

  auto tmol = A::quickCopy(mol);
  if (params.doIsomericSmiles) {
    A::setMolProp(tmol, common_properties::_doIsoSmiles, 1, false);
  }
  std::string res;

  // TODO(skearnes/rdkit#95): v1's MolFragmentToSmiles passes the indices
  // unchecked.
  boost::dynamic_bitset<> atomsInPlay(A::numAtoms(mol), 0);
  for (auto aidx : atomsToUse) {
    atomsInPlay.set(aidx);
  }
  // figure out which bonds are actually in play:
  boost::dynamic_bitset<> bondsInPlay(A::numBonds(mol), 0);
  if (bondsToUse) {
    for (auto bidx : *bondsToUse) {
      bondsInPlay.set(bidx);
    }
  } else {
    PRECONDITION(
        params.rootedAtAtom < 0 || A::numFragments(mol) == 1,
        "rootedAtAtom can only be used with molecules that have a single "
        "fragment");

    for (auto aidx : atomsToUse) {
      for (const auto bond : A::atomBonds(mol, A::atomWithIndex(mol, aidx))) {
        if (atomsInPlay[A::otherAtomIndex(mol, bond, aidx)]) {
          bondsInPlay.set(A::bondIndex(mol, bond));
        }
      }
    }
  }

  // copy over the rings that only involve atoms/bonds in this fragment:
  const auto *rings = A::ringInfo(mol);
  if (rings->isInitialized()) {
    auto *tmolRings = A::ringInfo(tmol);
    tmolRings->reset();
    tmolRings->initialize();
    std::vector<unsigned int> retainedRings;
    retainedRings.reserve(rings->numRings());
    for (unsigned int ridx = 0; ridx < rings->numRings(); ++ridx) {
      const auto &aring = rings->atomRings()[ridx];
      bool keepIt = true;
      for (auto aidx : aring) {
        if (!atomsInPlay[aidx]) {
          keepIt = false;
          break;
        }
      }
      if (keepIt) {
        const auto &bring = rings->bondRings()[ridx];
        for (auto bidx : bring) {
          if (!bondsInPlay[bidx]) {
            keepIt = false;
            break;
          }
        }
        if (keepIt) {
          retainedRings.push_back(ridx);
        }
      }
    }
    tmolRings->addRings(*rings, retainedRings);
  }
  if (A::needsUpdatePropertyCaches(tmol)) {
    for (auto atom : A::atoms(tmol)) {
      A::updatePropertyCache(tmol, atom);
    }
  }

  UINT_VECT ranks(A::numAtoms(tmol));

  // check stereochemistry:
  if (params.doIsomericSmiles) {
    if (!A::isStereochemDone(mol)) {
      A::assignStereochemistry(tmol, true);
    } else {
      A::setStereochemDone(tmol);
      // we need the CIP codes:
      for (auto aidx : atomsToUse) {
        std::string cipCode;
        if (A::atomPropIfPresent(mol, A::atomWithIndex(mol, aidx),
                                 common_properties::_CIPCode, cipCode)) {
          A::setAtomProp(tmol, A::atomWithIndex(tmol, aidx),
                         common_properties::_CIPCode, cipCode, false);
        }
      }
    }
    // check for double bonds where the atoms defining stereo are not included
    for (auto bnd : A::bonds(tmol)) {
      if (bondsInPlay[A::bondIndex(tmol, bnd)] &&
          A::bondType(tmol, bnd) == Bond::DOUBLE &&
          A::bondStereo(tmol, bnd) != Bond::BondStereo::STEREONONE) {
        const auto &stereoAtoms = A::stereoAtoms(tmol, bnd);
        if (stereoAtoms.size() != 2) {
          continue;
        }
        // check at both ends of the bond to see if the stereo atom is in play.
        // If not and there's another neighbor atom there that *is* in play,
        // then keep the stereochemistry and swap the stereo atoms. If not,
        // remove the stereochemistry.
        const int stereoAtomsAndBondAtoms[2][2] = {
            {stereoAtoms[0], static_cast<int>(A::beginAtomIndex(tmol, bnd))},
            {stereoAtoms[1], static_cast<int>(A::endAtomIndex(tmol, bnd))}};
        for (const auto &[stereoAtomIdx, bondAtomIdx] :
             stereoAtomsAndBondAtoms) {
          if (!atomsInPlay[stereoAtomIdx]) {
            const auto bondAtom = A::atomWithIndex(tmol, bondAtomIdx);
            if (A::degree(tmol, bondAtom) > 2) {
              bool updated = false;
              for (const auto nbrBond : A::atomBonds(tmol, bondAtom)) {
                const auto nbrIdx =
                    A::otherAtomIndex(tmol, nbrBond, bondAtomIdx);
                if (nbrIdx != static_cast<unsigned int>(stereoAtomIdx) &&
                    atomsInPlay[nbrIdx]) {
                  // TODO(skearnes/rdkit#96): nbrIdx can be the double bond's
                  // other atom. The stereo atoms are read again so that the
                  // second end sees what the first end set.
                  const auto &current = A::stereoAtoms(tmol, bnd);
                  if (stereoAtomIdx == current[0]) {
                    A::setStereoAtoms(tmol, bnd, nbrIdx, current[1]);
                  } else {
                    A::setStereoAtoms(tmol, bnd, current[0], nbrIdx);
                  }
                  updated = true;
                  const auto stereo = A::bondStereo(tmol, bnd);
                  if (stereo == Bond::BondStereo::STEREOZ ||
                      stereo == Bond::BondStereo::STEREOCIS) {
                    A::setBondStereo(tmol, bnd, Bond::BondStereo::STEREOTRANS);
                  } else if (stereo == Bond::BondStereo::STEREOE ||
                             stereo == Bond::BondStereo::STEREOTRANS) {
                    A::setBondStereo(tmol, bnd, Bond::BondStereo::STEREOCIS);
                  }
                  break;
                }
              }
              if (!updated) {
                A::setBondStereo(tmol, bnd, Bond::BondStereo::STEREONONE);
                break;
              }
            } else {
              A::setBondStereo(tmol, bnd, Bond::BondStereo::STEREONONE);
              break;
            }
          }
        }
      }
    }
  }
  if (params.canonical) {
    bool breakTies = true;
    bool includeChiralPresence = false;
    bool includeRingStereo = true;
    A::rankFragmentAtoms(tmol, ranks, atomsInPlay, bondsInPlay, atomSymbols,
                         bondSymbols, breakTies, params.doIsomericSmiles,
                         params.doIsomericSmiles, !params.ignoreAtomMapNumbers,
                         includeChiralPresence, includeRingStereo);
  } else {
    for (unsigned int i = 0; i < A::numAtoms(tmol); ++i) {
      ranks[i] = i;
    }
  }

  std::vector<Canon::AtomColors> colors(A::numAtoms(tmol), Canon::BLACK_NODE);
  for (auto aidx : atomsToUse) {
    colors[aidx] = Canon::WHITE_NODE;
  }
  std::vector<Canon::AtomColors>::iterator colorIt;
  colorIt = colors.begin();
  // loop to deal with the possibility that there might be disconnected
  // fragments
  while (colorIt != colors.end()) {
    int nextAtomIdx = -1;

    // find the next atom for a traverse
    if (rootedAtAtom >= 0) {
      nextAtomIdx = rootedAtAtom;
      rootedAtAtom = -1;
    } else {
      unsigned int nextRank = A::numAtoms(tmol) + 1;
      for (auto i : atomsToUse) {
        if (colors[i] == Canon::WHITE_NODE && ranks[i] < nextRank) {
          nextRank = ranks[i];
          nextAtomIdx = i;
        }
      }
    }
    CHECK_INVARIANT(nextAtomIdx >= 0, "no start atom found");
    auto subSmi = fragmentSmilesConstruct(
        tmol, nextAtomIdx, colors, ranks, params, atomOrder, bondOrder,
        &atomsInPlay, &bondsInPlay, atomSymbols, bondSymbols);

    res += subSmi;
    colorIt = std::find(colors.begin(), colors.end(), Canon::WHITE_NODE);
    if (colorIt != colors.end()) {
      res += ".";
    }
  }

  return res;
}
}  // namespace
}  // namespace RDKit::Shared::SmilesWriting

#endif
