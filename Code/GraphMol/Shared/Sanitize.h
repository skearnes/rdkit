//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Sanitize.h
//! The bodies of cleanUp, cleanUpOrganometallics, adjustHs, assignRadicals,
//! sanitizeMol, cleanupAtropisomers, and Hybridizations' constructor, as
//! templates over the molecule type. MolOps.cpp builds them for RWMol and
//! V2/MolOps.cpp for v2's molecule; each includes its MolAccessor
//! specialization first and specializes rankAtoms and LostHydrogens.
#ifndef RD_SHARED_SANITIZE_H
#define RD_SHARED_SANITIZE_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <set>
#include <utility>
#include <vector>

namespace RDKit::Shared::Sanitize {
using BondType = Bond::BondType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol>
void nitrogensCleanup(Mol &mol) {
  using A = MolAccessor<Mol>;
  // conversions here:
  // - neutral 5 coordinate Ns with double bonds to Os to the
  //   zwitterionic form.  e.g.:
  //   CN(=O)=O -> C[N+](=O)[O-]
  //   and:
  //   C1=CC=CN(=O)=C1 -> C1=CC=C[N+]([O-])=C1
  // - neutral 5 coordinate Ns with triple bonds to Ns to the
  //   zwitterionic form.  e.g.:
  //   C-N=N#N -> C-N=[N+]=[N-]

  boost::dynamic_bitset<> nitrogensToConsider(A::numAtoms(mol));
  for (auto atom : A::atoms(mol)) {
    if (A::atomicNum(mol, atom) != 7) {
      continue;
    }
    // we only want to do neutrals so that things like this don't get
    // munged:
    //  O=[n+]1occcc1
    // this was sf.net issue 1811276
    if (A::formalCharge(mol, atom)) {
      continue;
    }

    // NOTE that we are calling calcExplicitValence() here, we do
    // this because we cannot be sure that it has already been
    // called on the atom (cleanUp() gets called pretty early in
    // the sanitization process):
    if (A::calcExplicitValence(mol, atom) != 5) {
      continue;
    }
    nitrogensToConsider.set(A::atomIndex(mol, atom));
    // we need to play this little aromaticity game because the
    // explicit valence code modifies its results for aromatic
    // atoms.
    auto aromHolder = A::atomIsAromatic(mol, atom);
    A::setAtomIsAromatic(mol, atom, false);
    unsigned int aid = A::atomIndex(mol, atom);
    bool updateNeeded = false;
    for (const auto nbr : A::atomNeighbors(mol, atom)) {
      if ((A::atomicNum(mol, nbr) == 8) && (A::formalCharge(mol, nbr) == 0) &&
          (A::bondType(mol, A::bondBetween(mol, aid, A::atomIndex(mol, nbr))) ==
           BondType::DOUBLE)) {
        // here's the double bonded oxygen
        auto b = A::bondBetween(mol, aid, A::atomIndex(mol, nbr));
        A::setBondType(mol, b, BondType::SINGLE);
        A::setFormalCharge(mol, atom, 1);
        A::setFormalCharge(mol, nbr, -1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence if we changed anything
    A::setAtomIsAromatic(mol, atom, aromHolder);
    if (updateNeeded) {
      A::calcExplicitValence(mol, atom);
    }
  }

  // now repeat for the weird N#N case:
  for (auto aid = nitrogensToConsider.find_first();
       aid != boost::dynamic_bitset<>::npos;
       aid = nitrogensToConsider.find_next(aid)) {
    auto atom = A::atomWithIndex(mol, aid);
    auto aromHolder = A::atomIsAromatic(mol, atom);
    A::setAtomIsAromatic(mol, atom, false);
    bool updateNeeded = false;
    for (const auto nbr : A::atomNeighbors(mol, atom)) {
      if ((A::atomicNum(mol, nbr) == 7) && (A::formalCharge(mol, nbr) == 0) &&
          (A::bondType(mol, A::bondBetween(mol, aid, A::atomIndex(mol, nbr))) ==
           BondType::TRIPLE)) {
        // here's the triple bonded nitrogen
        auto b = A::bondBetween(mol, aid, A::atomIndex(mol, nbr));
        A::setBondType(mol, b, BondType::DOUBLE);
        A::setFormalCharge(mol, atom, 1);
        A::setFormalCharge(mol, nbr, -1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence here
    A::setAtomIsAromatic(mol, atom, aromHolder);
    if (updateNeeded) {
      A::calcExplicitValence(mol, atom);
    }
  }
}

template <class Mol, class AtomRef>
void phosphorusCleanup(Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  // conversions here:
  // - neutral 5 coordinate Ps with one double bonds to an Os
  //   and one to a C or N to the zwitterionic form.  e.g.:
  //   C=P(=O)X -> C=[P+]([O-])X

  // we only want to do neutrals
  if (A::formalCharge(mol, atom)) {
    return;
  }

  // NOTE that we are calling calcExplicitValence() here, we do
  // this because we cannot be sure that it has already been
  // called on the atom (cleanUp() gets called pretty early in
  // the sanitization process):
  if (A::calcExplicitValence(mol, atom) == 5 && A::degree(mol, atom) == 3) {
    unsigned int aid = A::atomIndex(mol, atom);
    auto dbl_to_O = A::noBond(mol);
    AtomRef O_atom{};
    bool hasDoubleToCorN = false;
    for (const auto nbr : A::atomNeighbors(mol, atom)) {
      if ((A::atomicNum(mol, nbr) == 8) && (A::formalCharge(mol, nbr) == 0) &&
          (A::bondType(mol, A::bondBetween(mol, aid, A::atomIndex(mol, nbr))) ==
           BondType::DOUBLE)) {
        // here's the double bonded oxygen
        dbl_to_O = A::bondBetween(mol, aid, A::atomIndex(mol, nbr));
        O_atom = nbr;
      } else if ((A::atomicNum(mol, nbr) == 6 || A::atomicNum(mol, nbr) == 7) &&
                 (A::degree(mol, nbr) >= 2) &&
                 (A::bondType(mol, A::bondBetween(mol, aid,
                                                  A::atomIndex(mol, nbr))) ==
                  BondType::DOUBLE)) {
        hasDoubleToCorN = true;
      }
    }  // end of loop over the first neigh
    if (hasDoubleToCorN && A::hasBond(dbl_to_O)) {
      A::setFormalCharge(mol, O_atom, -1);
      A::setBondType(mol, dbl_to_O, BondType::SINGLE);
      A::setFormalCharge(mol, atom, 1);
    }
  }
  // force a recalculation of the explicit valence here
  A::calcExplicitValence(mol, atom);
}

template <class Mol, class AtomRef>
void halogenCleanup(Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  // Conversions done:
  //    X(=O)(=O)(=O)O -> [X+3]([O-])([O-])([O-])O
  //    X(=O)(=O)O -> [X+2]([O-])([O-])O
  //    X(=O)O -> [X+]([O-])O
  int ev = A::calcExplicitValence(mol, atom);
  if (A::formalCharge(mol, atom) == 0 && (ev == 7 || ev == 5 || ev == 3)) {
    bool neighborsAllO = true;
    for (const auto nbr : A::atomNeighbors(mol, atom)) {
      if (A::atomicNum(mol, nbr) != 8) {
        neighborsAllO = false;
        break;
      }
    }
    if (neighborsAllO) {
      int charge = 0;
      for (auto bond : A::atomBonds(mol, atom)) {
        if (A::bondType(mol, bond) == BondType::DOUBLE) {
          A::setBondType(mol, bond, BondType::SINGLE);
          auto oxygen = A::otherAtom(mol, bond, atom);
          charge++;
          A::setFormalCharge(mol, oxygen, -1);
          A::calcExplicitValence(mol, oxygen);
        }
      }
      A::setFormalCharge(mol, atom, charge);
      A::calcExplicitValence(mol, atom);
    }
  }
}

template <class Mol, class AtomRef>
bool isHypervalentNonMetal(Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  if (A::isMetal(mol, atom)) {
    return false;
  }
  A::updatePropertyCache(mol, atom);
  int ev = A::explicitValence(mol, atom);
  // Check the explicit valence of the non-metal against the allowed
  // valences of the atom, adjusted by its formal charge.  This means that
  // N+ is treated the same as C, O+ the same as N.  This allows for,
  // for example, c1cccc[n+]1-[Fe] to be acceptable and not turned into
  // c1cccc[n+]1->[Fe].  After all, c1cccc[n+]1-C is ok.  Although this is
  // a poor example because c1ccccn1->[Fe] appears to be the normal
  // way that pyridine complexes with transition metals.  Heme b in
  // CHEBI:26355 is an example of when this is required.
  int effAtomicNum = A::atomicNum(mol, atom) - A::formalCharge(mol, atom);
  if (effAtomicNum <= 0) {
    return false;
  }
  // atom is a non-metal. If its explicit valence is greater than the
  // maximum allowed valence then it is hypervalent.
  //  We have a special case in here for aromatic atoms where the explicit
  //  valence matches the max allowed and the degree is 4. This is there for
  //  cases like cyclopentadienyl - metal systems. We need this special case
  //  because the explicit valence on the C atoms there ends up being 4
  const auto &otherValens =
      PeriodicTable::getTable()->getValenceList(effAtomicNum);
  auto maxV = otherValens.back();
  if (maxV > 0 && (ev > maxV || (ev == maxV && A::atomIsAromatic(mol, atom) &&
                                 A::totalDegree(mol, atom) == 4))) {
    return true;
  }

  return false;
}

template <class Mol, class AtomRef>
int numDativeBonds(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  int numDatives = 0;
  for (auto bond : A::atomBonds(mol, atom)) {
    if (A::bondType(mol, bond) == BondType::DATIVE ||
        A::bondType(mol, bond) == BondType::DATIVEONE ||
        A::bondType(mol, bond) == BondType::DATIVEL ||
        A::bondType(mol, bond) == BondType::DATIVER) {
      ++numDatives;
    }
  }
  return numDatives;
}

// Returns true if the atom shouldn't do dative bonds.
template <class Mol, class AtomRef>
bool noDative(const Mol &mol, AtomRef a) {
  using A = MolAccessor<Mol>;
  static const std::set<int> noD{1, 2, 9, 10};
  return (noD.find(A::atomicNum(mol, a)) != noD.end());
}

template <class Mol, class AtomRef>
void metalBondCleanup(Mol &mol, AtomRef atom,
                      const std::vector<unsigned int> &ranks) {
  using A = MolAccessor<Mol>;
  // The IUPAC recommendation for ligand->metal coordination bonds is that
  // they be single.  This upsets the RDKit valence model, as seen in
  // CHEBI:26355, heme b.  If the valence of a non-metal atom is above the
  // maximum in the RDKit model, and there are single bonds from it to metal
  // change those bonds to atom->metal dative.
  // If the atom is bonded to more than 1 metal atom, choose the one
  // with the fewer dative bonds incident on it, with the canonical
  // rank of the atoms as a tie-breaker.
  if (isHypervalentNonMetal(mol, atom) && !noDative(mol, atom)) {
    std::vector<AtomRef> metals;
    // see if there are any metals bonded to it by a single bond
    for (auto bond : A::atomBonds(mol, atom)) {
      if (A::bondType(mol, bond) == BondType::SINGLE &&
          A::isMetal(mol, A::otherAtom(mol, bond, atom))) {
        metals.push_back(A::otherAtom(mol, bond, atom));
      }
    }
    if (!metals.empty()) {
      std::sort(metals.begin(), metals.end(),
                [&](const AtomRef a1, const AtomRef a2) -> bool {
                  int nda1 = numDativeBonds(mol, a1);
                  int nda2 = numDativeBonds(mol, a2);
                  if (nda1 == nda2) {
                    return ranks[A::atomIndex(mol, a1)] >
                           ranks[A::atomIndex(mol, a2)];
                  } else {
                    return nda1 < nda2;
                  }
                });
      auto bond = A::bondBetween(mol, A::atomIndex(mol, atom),
                              A::atomIndex(mol, metals.front()));
      if (A::hasBond(bond)) {
        A::setBondType(mol, bond, BondType::DATIVE);
        A::setBeginAtom(mol, bond, atom);
        A::setEndAtom(mol, bond, metals.front());
      }
    }
  }
}

template <class Mol>
void cleanUp(Mol &mol) {
  using A = MolAccessor<Mol>;
  nitrogensCleanup(mol);
  for (auto atom : A::atoms(mol)) {
    switch (A::atomicNum(mol, atom)) {
      case 15:
        phosphorusCleanup(mol, atom);
        break;
      case 17:
      case 35:
      case 53:
        halogenCleanup(mol, atom);
        break;
    }
  }
}

//! Ranks the atoms canonically. MolOps.cpp and V2/MolOps.cpp specialize it.
template <class Mol>
void rankAtoms(const Mol &mol, std::vector<unsigned int> &ranks);

template <class Mol>
void cleanUpOrganometallics(Mol &mol) {
  using A = MolAccessor<Mol>;
  // At present all this does is look for single bonds between
  // non-metals and metals where the non-metal exceeds one of
  // its normal valence states, and replaces that bond with
  // a dative one from the non-metal to the metal.
  bool needsFixing = false;
  for (const auto atom : A::atoms(mol)) {
    if (isHypervalentNonMetal(mol, atom) && !noDative(mol, atom)) {
      // see if there are any metals bonded to it by a single bond
      for (auto bond : A::atomBonds(mol, atom)) {
        if (A::bondType(mol, bond) == BondType::SINGLE &&
            A::isMetal(mol, A::otherAtom(mol, bond, atom))) {
          needsFixing = true;
          break;
        }
      }
    }
    if (needsFixing) {
      break;
    }
  }
  if (!needsFixing) {
    return;
  }

  A::updatePropertyCaches(mol, false);
  // First see if anything needs doing
  std::vector<unsigned int> ranks(A::numAtoms(mol));
  rankAtoms(mol, ranks);
  std::vector<std::pair<int, int>> atom_ranks;
  for (size_t i = 0; i < ranks.size(); ++i) {
    atom_ranks.push_back(std::make_pair(i, ranks[i]));
  }
  std::sort(atom_ranks.begin(), atom_ranks.end(),
            [](const std::pair<int, int> &p1, std::pair<int, int> &p2) -> bool {
              return p1.second < p2.second;
            });
  for (auto ar : atom_ranks) {
    auto atom = A::atomWithIndex(mol, ar.first);
    metalBondCleanup(mol, atom, ranks);
  }
}

//! What adjustHs reads and writes on an atom's hydrogen count, for each
//! molecule type. v1 adds the hydrogens an atom lost to its explicit-hydrogen
//! count; v2 fixes the atom's count at its old value. MolOps.cpp and
//! V2/MolOps.cpp specialize it, with static members implicitHs(mol, atom)
//! and keepLostHs(mol, atom, origHs, newHs).
template <class Mol>
struct LostHydrogens;

template <class Mol>
void adjustHs(Mol &mol, const boost::dynamic_bitset<> *atomsToAdjust) {
  using A = MolAccessor<Mol>;
  //
  //  Go through and adjust the number of implicit and explicit Hs
  //  on each atom in the molecule.
  //
  //  Atoms that do not *need* explicit Hs
  //
  //  Assumptions: this is called after the molecule has been
  //  sanitized, aromaticity has been perceived, and the implicit
  //  valence of everything has been calculated.
  //
  for (auto atom : A::atoms(mol)) {
    if (atomsToAdjust && !(*atomsToAdjust)[A::atomIndex(mol, atom)]) {
      continue;
    }
    int origImplicitV = LostHydrogens<Mol>::implicitHs(mol, atom);
    A::calcExplicitValence(mol, atom);

    int newImplicitV = A::calcImplicitValence(mol, atom);
    //
    //  Case 1: The disappearing Hydrogen
    //    Smiles:  O=C1NC=CC2=C1C=CC=C2
    //
    //    after perception is done, the N atom has two aromatic
    //    bonds to it and a single implicit H.  When the Smiles is
    //    written, we get: n1ccc2ccccc2c1=O.  Here the nitrogen has
    //    no implicit Hs (because there are two aromatic bonds to
    //    it, giving it a valence of 3).  Also: this SMILES is bogus
    //    (un-kekulizable).  The correct SMILES would be:
    //    [nH]1ccc2ccccc2c1=O.  So we need to loop through the atoms
    //    and find those that have lost implicit H; we'll keep
    //    those, as keepLostHs does for each molecule type.
    //
    //    <phew> that takes way longer to comment than it does to
    //    write:
    if (newImplicitV < origImplicitV) {
      LostHydrogens<Mol>::keepLostHs(mol, atom, origImplicitV, newImplicitV);
      A::calcExplicitValence(mol, atom);
    }
  }
}

template <class Mol>
void includeAromaticAtoms(const Mol &mol,
                          boost::dynamic_bitset<> &atomsToAdjust) {
  using A = MolAccessor<Mol>;
  for (const auto atom : A::atoms(mol)) {
    if (A::atomIsAromatic(mol, atom)) {
      atomsToAdjust[A::atomIndex(mol, atom)] = 1;
    }
  }
  for (const auto bond : A::bonds(mol)) {
    if (A::bondIsAromatic(mol, bond)) {
      atomsToAdjust[A::beginAtomIndex(mol, bond)] = 1;
      atomsToAdjust[A::endAtomIndex(mol, bond)] = 1;
    }
  }
}

template <class Mol>
void assignRadicals(Mol &mol) {
  using A = MolAccessor<Mol>;
  for (auto atom : A::atoms(mol)) {
    // we only automatically assign radicals to atoms whose
    // hydrogen count is fixed (v1's noImplicit):
    if (!A::hydrogenCountFixed(mol, atom) || !A::atomicNum(mol, atom)) {
      continue;
    }
    const auto &valens =
        PeriodicTable::getTable()->getValenceList(A::atomicNum(mol, atom));
    int chg = A::formalCharge(mol, atom);
    int nOuter =
        PeriodicTable::getTable()->getNouterElecs(A::atomicNum(mol, atom));
    if (valens.size() != 1 || valens[0] != -1) {
      double accum = 0.0;
      for (auto bond : A::atomBonds(mol, atom)) {
        accum += A::valenceContrib(mol, bond, atom);
      }
      accum += A::numExplicitHs(mol, atom);
      int totalValence = static_cast<int>(accum + 0.1);
      int baseCount = 8;
      if (A::atomicNum(mol, atom) == 1 || A::atomicNum(mol, atom) == 2) {
        baseCount = 2;
      }

      // applies to later (more electronegative) elements:
      int numRadicals = baseCount - nOuter - totalValence + chg;
      if (numRadicals < 0) {
        numRadicals = 0;
        // can the atom be "hypervalent"?  (was github #447)
        const INT_VECT &valens =
            PeriodicTable::getTable()->getValenceList(A::atomicNum(mol, atom));
        if (valens.size() > 1) {
          for (auto val : valens) {
            if (val - totalValence + chg >= 0) {
              numRadicals = val - totalValence + chg;
              break;
            }
          }
        }
      }
      // applies to earlier elements:
      int numRadicals2 = nOuter - totalValence - chg;
      if (numRadicals2 >= 0) {
        numRadicals = std::min(numRadicals, numRadicals2);
      }
      A::setNumRadicalElectrons(mol, atom, numRadicals);
    } else {
      // #7122: if there's a bond to the metal center, then don't assign
      // radicals:
      if (A::degree(mol, atom) > 0) {
        A::setNumRadicalElectrons(mol, atom, 0);
      } else {
        auto nValence = nOuter - chg;
        //  if this is an atom where we have no preferred valence info at all,
        //  e.g. for transition metals, then we shouldn't be guessing. This was
        //  #3330
        if (nValence < 0) {
          // this was github #5462
          nValence = 0;
          BOOST_LOG(rdWarningLog)
              << "Unusual charge on atom " << A::atomIndex(mol, atom)
              << " number of radical electrons set to zero" << std::endl;
        }
        A::setNumRadicalElectrons(mol, atom, nValence % 2);
      }
    }
  }
}

// The body of MolOps::Hybridizations' constructor: the molecule's own
// hybridizations when its first atom has one, and otherwise those that
// sanitizing a copy for conjugation and hybridization gives.
template <class Mol, class T>
void hybridizationsOf(const Mol &mol, std::vector<T> &res) {
  using A = MolAccessor<Mol>;
  res.clear();
  // see if the mol already has computed hybridizations:

  if (A::numAtoms(mol) == 0) {
    return;
  }

  if (A::hybridization(mol, A::atomWithIndex(mol, 0)) !=
      Atom::HybridizationType::UNSPECIFIED) {
    for (const auto atom : A::atoms(mol)) {
      res.push_back(static_cast<T>(A::hybridization(mol, atom)));
    }
    return;
  }

  // compute them in a copy of the mol, so as not to change the mol passed in

  auto molCopy = A::editableCopy(mol);
  using C = MolAccessor<decltype(molCopy)>;
  unsigned int operationThatFailed;
  unsigned int santitizeOps =
      MolOps::SANITIZE_SETCONJUGATION | MolOps::SANITIZE_SETHYBRIDIZATION;
  C::sanitizeMol(molCopy, operationThatFailed, santitizeOps);
  for (const auto atom : C::atoms(molCopy)) {
    res.push_back(static_cast<T>(C::hybridization(molCopy, atom)));
  }
}

// Clears the atropisomer stereo of a bond whose atoms are not both sp2, or
// that is in a ring too small for it, and returns whether it did.
template <class Mol, class BondRef, class Hybs>
bool checkBond(Mol &mol, BondRef bond, Hybs &hybs) {
  using A = MolAccessor<Mol>;
  // make sure that ring info is available
  // (defensive, current calls have it available)
  if (!A::ringInfo(mol)->isSssrOrBetter()) {
    A::findSSSR(mol);
  }
  const auto *ri = A::ringInfo(mol);
  const auto bondIdx = A::bondIndex(mol, bond);
  if (static_cast<Atom::HybridizationType>(
          hybs[A::beginAtomIndex(mol, bond)]) !=
          Atom::HybridizationType::SP2 ||
      static_cast<Atom::HybridizationType>(
          hybs[A::endAtomIndex(mol, bond)]) !=
          Atom::HybridizationType::SP2 ||
      // do not clear bonds that are part of a macrocycle: those bonds may
      // be linking actual atropisomeric portions of the molecule.
      (ri->numBondRings(bondIdx) > 0 &&
       ri->minBondRingSize(bondIdx) <
           Chirality::minRingSizeForDoubleBondStereo)) {
    A::setBondStereo(mol, bond, Bond::BondStereo::STEREONONE);
    return true;
  }
  return false;
}

// The body of MolOps::cleanupAtropisomers.
template <class Mol, class Hybs>
void cleanupAtropisomersWithHybridizations(Mol &mol, Hybs &hybs) {
  using A = MolAccessor<Mol>;
  bool needCleanupAtropisomerStereoGroups = false;
  for (const auto bond : A::bonds(mol)) {
    switch (A::bondStereo(mol, bond)) {
      case Bond::BondStereo::STEREOATROPCW:
      case Bond::BondStereo::STEREOATROPCCW:
        if (checkBond(mol, bond, hybs)) {
          needCleanupAtropisomerStereoGroups = true;
        }
        break;
      default:
        break;
    }
  }

  if (needCleanupAtropisomerStereoGroups) {
    A::cleanupAtropisomerStereoGroups(mol);
  }
}

// Kekulize as part of sanitization. We normally use canonical=false here
// because it's faster and sufficient for the vast majority of molecules.
// The atom-index-order traversal it uses, however, is not guaranteed to
// find a Kekule structure within the default back-tracking budget even
// when one exists: for large, densely-fused aromatic ring systems, whether
// that budget is enough can depend on the (arbitrary) order atoms were
// numbered in, which in turn can depend on incidental details like which
// atom a SMILES was rooted at (GitHub #8403). If the fast attempt fails,
// fall back to the slower, order-independent canonical traversal before
// concluding that the molecule really can't be kekulized.
template <class Mol>
void kekulizeForSanitize(Mol &mol) {
  using A = MolAccessor<Mol>;
  if (!A::KekulizeIfPossible(mol, true, false)) {
    A::Kekulize(mol, true, true);
  }
}

template <class Mol>
void sanitizeMol(Mol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  using A = MolAccessor<Mol>;
  // clear out any cached properties
  A::clearComputedProps(mol, true);

  operationThatFailed = MolOps::SANITIZE_CLEANUP;
  if (sanitizeOps & operationThatFailed) {
    // clean up things like nitro groups
    cleanUp(mol);
  }

  // fix things like non-metal to metal bonds that should be dative.
  operationThatFailed = MolOps::SANITIZE_CLEANUP_ORGANOMETALLICS;
  if (sanitizeOps & operationThatFailed) {
    cleanUpOrganometallics(mol);
  }

  // update computed properties on atoms and bonds:
  operationThatFailed = MolOps::SANITIZE_PROPERTIES;
  if (sanitizeOps & operationThatFailed) {
    A::updatePropertyCaches(mol, true);
  } else {
    A::updatePropertyCaches(mol, false);
  }

  const bool trackAromaticAtomsForAdjustHs =
      (sanitizeOps & MolOps::SANITIZE_ADJUSTHS) &&
      (sanitizeOps &
       (MolOps::SANITIZE_KEKULIZE | MolOps::SANITIZE_SETAROMATICITY));
  boost::dynamic_bitset<> atomsToAdjustHs(
      trackAromaticAtomsForAdjustHs ? A::numAtoms(mol) : 0);
  if (trackAromaticAtomsForAdjustHs) {
    includeAromaticAtoms(mol, atomsToAdjustHs);
  }

  // kekulizations
  operationThatFailed = MolOps::SANITIZE_KEKULIZE;
  if (sanitizeOps & operationThatFailed) {
    kekulizeForSanitize(mol);
  }

  operationThatFailed = MolOps::SANITIZE_SYMMRINGS;
  if (sanitizeOps & operationThatFailed) {
    VECT_INT_VECT arings;
    bool recalcSSSR = false;
    A::symmetrizeSSSR(mol, arings, MolOps::SymmetrizeSSSRAlgorithm::DEFAULT,
                   recalcSSSR);
  }

  // look for radicals:
  // We do this now because we need to know
  // that the N in [N]1C=CC=C1 has a radical
  // before we move into setAromaticity().
  // It's important that this happen post-Kekulization
  // because there's no way of telling what to do
  // with the same molecule if it's in the form
  // [n]1cccc1
  operationThatFailed = MolOps::SANITIZE_FINDRADICALS;
  if (sanitizeOps & operationThatFailed) {
    assignRadicals(mol);
  }

  // then do aromaticity perception
  operationThatFailed = MolOps::SANITIZE_SETAROMATICITY;
  if (sanitizeOps & operationThatFailed) {
    A::setAromaticity(mol);
    if (trackAromaticAtomsForAdjustHs) {
      includeAromaticAtoms(mol, atomsToAdjustHs);
    }
  }

  // set conjugation
  operationThatFailed = MolOps::SANITIZE_SETCONJUGATION;
  if (sanitizeOps & operationThatFailed) {
    A::setConjugation(mol);
  }

  // set hybridization
  operationThatFailed = MolOps::SANITIZE_SETHYBRIDIZATION;
  if (sanitizeOps & operationThatFailed) {
    A::setHybridization(mol);
  }

  operationThatFailed = MolOps::SANITIZE_CLEANUPATROPISOMERS;
  if (sanitizeOps & operationThatFailed) {
    A::cleanupAtropisomers(mol);
  }

  // remove bogus chirality specs:
  operationThatFailed = MolOps::SANITIZE_CLEANUPCHIRALITY;
  if (sanitizeOps & operationThatFailed) {
    A::cleanupChirality(mol);
  }

  // adjust Hydrogen counts:
  operationThatFailed = MolOps::SANITIZE_ADJUSTHS;
  if (sanitizeOps & operationThatFailed) {
    if (trackAromaticAtomsForAdjustHs) {
      adjustHs(mol, &atomsToAdjustHs);
    } else {
      adjustHs(mol, nullptr);
    }
  }

  // now that everything has been cleaned up, go through and check/update the
  // computed valences on atoms and bonds one more time
  operationThatFailed = MolOps::SANITIZE_PROPERTIES;
  if (sanitizeOps & operationThatFailed) {
    A::updatePropertyCaches(mol, true);
  }
  operationThatFailed = 0;
}
}  // namespace
}  // namespace RDKit::Shared::Sanitize

#endif
