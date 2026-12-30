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
//! V2/MolOps.cpp for v2's molecule; each includes its handle
//! specializations first and specializes LostHydrogens.
#ifndef RD_SHARED_SANITIZE_H
#define RD_SHARED_SANITIZE_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolHandles.h>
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
  const MolHandle molecule(mol);
  // conversions here:
  // - neutral 5 coordinate Ns with double bonds to Os to the
  //   zwitterionic form.  e.g.:
  //   CN(=O)=O -> C[N+](=O)[O-]
  //   and:
  //   C1=CC=CN(=O)=C1 -> C1=CC=C[N+]([O-])=C1
  // - neutral 5 coordinate Ns with triple bonds to Ns to the
  //   zwitterionic form.  e.g.:
  //   C-N=N#N -> C-N=[N+]=[N-]

  boost::dynamic_bitset<> nitrogensToConsider(molecule.getNumAtoms());
  for (auto atom : molecule.atoms()) {
    if (atom.getAtomicNum() != 7) {
      continue;
    }
    // we only want to do neutrals so that things like this don't get
    // munged:
    //  O=[n+]1occcc1
    // this was sf.net issue 1811276
    if (atom.getFormalCharge()) {
      continue;
    }

    // NOTE that we are calling calcExplicitValence() here, we do
    // this because we cannot be sure that it has already been
    // called on the atom (cleanUp() gets called pretty early in
    // the sanitization process):
    if (atom.calcExplicitValence() != 5) {
      continue;
    }
    nitrogensToConsider.set(atom.getIdx());
    // we need to play this little aromaticity game because the
    // explicit valence code modifies its results for aromatic
    // atoms.
    auto aromHolder = atom.getIsAromatic();
    atom.setIsAromatic(false);
    unsigned int aid = atom.getIdx();
    bool updateNeeded = false;
    for (const auto nbr : atom.neighbors()) {
      if ((nbr.getAtomicNum() == 8) && (nbr.getFormalCharge() == 0) &&
          (molecule.getBondBetweenAtoms(aid, nbr.getIdx()).getBondType() ==
           BondType::DOUBLE)) {
        // here's the double bonded oxygen
        auto b = molecule.getBondBetweenAtoms(aid, nbr.getIdx());
        b.setBondType(BondType::SINGLE);
        atom.setFormalCharge(1);
        nbr.setFormalCharge(-1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence if we changed anything
    atom.setIsAromatic(aromHolder);
    if (updateNeeded) {
      atom.calcExplicitValence();
    }
  }

  // now repeat for the weird N#N case:
  for (auto aid = nitrogensToConsider.find_first();
       aid != boost::dynamic_bitset<>::npos;
       aid = nitrogensToConsider.find_next(aid)) {
    auto atom = molecule.getAtomWithIdx(aid);
    auto aromHolder = atom.getIsAromatic();
    atom.setIsAromatic(false);
    bool updateNeeded = false;
    for (const auto nbr : atom.neighbors()) {
      if ((nbr.getAtomicNum() == 7) && (nbr.getFormalCharge() == 0) &&
          (molecule.getBondBetweenAtoms(aid, nbr.getIdx()).getBondType() ==
           BondType::TRIPLE)) {
        // here's the triple bonded nitrogen
        auto b = molecule.getBondBetweenAtoms(aid, nbr.getIdx());
        b.setBondType(BondType::DOUBLE);
        atom.setFormalCharge(1);
        nbr.setFormalCharge(-1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence here
    atom.setIsAromatic(aromHolder);
    if (updateNeeded) {
      atom.calcExplicitValence();
    }
  }
}

template <class Mol, class AtomRef>
void phosphorusCleanup(Mol &mol, AtomRef atomRef) {
  const MolHandle molecule(mol);
  const AtomHandle<Mol> atom(mol, atomRef);
  // conversions here:
  // - neutral 5 coordinate Ps with one double bonds to an Os
  //   and one to a C or N to the zwitterionic form.  e.g.:
  //   C=P(=O)X -> C=[P+]([O-])X

  // we only want to do neutrals
  if (atom.getFormalCharge()) {
    return;
  }

  // NOTE that we are calling calcExplicitValence() here, we do
  // this because we cannot be sure that it has already been
  // called on the atom (cleanUp() gets called pretty early in
  // the sanitization process):
  if (atom.calcExplicitValence() == 5 && atom.getDegree() == 3) {
    unsigned int aid = atom.getIdx();
    auto dbl_to_O = molecule.noBond();
    AtomRef O_atom{};
    bool hasDoubleToCorN = false;
    for (const auto nbr : atom.neighbors()) {
      if ((nbr.getAtomicNum() == 8) && (nbr.getFormalCharge() == 0) &&
          (molecule.getBondBetweenAtoms(aid, nbr.getIdx()).getBondType() ==
           BondType::DOUBLE)) {
        // here's the double bonded oxygen
        dbl_to_O = molecule.getBondBetweenAtoms(aid, nbr.getIdx()).descriptor();
        O_atom = nbr.descriptor();
      } else if ((nbr.getAtomicNum() == 6 || nbr.getAtomicNum() == 7) &&
                 (nbr.getDegree() >= 2) &&
                 (molecule.getBondBetweenAtoms(aid, nbr.getIdx())
                      .getBondType() == BondType::DOUBLE)) {
        hasDoubleToCorN = true;
      }
    }  // end of loop over the first neigh
    if (hasDoubleToCorN && dbl_to_O != molecule.noBond()) {
      AtomHandle<Mol>(mol, O_atom).setFormalCharge(-1);
      BondHandle<Mol>(mol, dbl_to_O).setBondType(BondType::SINGLE);
      atom.setFormalCharge(1);
    }
  }
  // force a recalculation of the explicit valence here
  atom.calcExplicitValence();
}

template <class Mol, class AtomRef>
void halogenCleanup(Mol &mol, AtomRef atomRef) {
  const AtomHandle<Mol> atom(mol, atomRef);
  // Conversions done:
  //    X(=O)(=O)(=O)O -> [X+3]([O-])([O-])([O-])O
  //    X(=O)(=O)O -> [X+2]([O-])([O-])O
  //    X(=O)O -> [X+]([O-])O
  int ev = atom.calcExplicitValence();
  if (atom.getFormalCharge() == 0 && (ev == 7 || ev == 5 || ev == 3)) {
    bool neighborsAllO = true;
    for (const auto nbr : atom.neighbors()) {
      if (nbr.getAtomicNum() != 8) {
        neighborsAllO = false;
        break;
      }
    }
    if (neighborsAllO) {
      int charge = 0;
      for (auto bond : atom.bonds()) {
        if (bond.getBondType() == BondType::DOUBLE) {
          bond.setBondType(BondType::SINGLE);
          auto oxygen = bond.getOtherAtom(atom);
          charge++;
          oxygen.setFormalCharge(-1);
          oxygen.calcExplicitValence();
        }
      }
      atom.setFormalCharge(charge);
      atom.calcExplicitValence();
    }
  }
}

template <class Mol, class AtomRef>
bool isHypervalentNonMetal(Mol &mol, AtomRef atomRef) {
  const AtomHandle<Mol> atom(mol, atomRef);
  if (atom.isMetal()) {
    return false;
  }
  atom.updatePropertyCache();
  int ev = atom.getValence(Atom::ValenceType::EXPLICIT);
  // Check the explicit valence of the non-metal against the allowed
  // valences of the atom, adjusted by its formal charge.  This means that
  // N+ is treated the same as C, O+ the same as N.  This allows for,
  // for example, c1cccc[n+]1-[Fe] to be acceptable and not turned into
  // c1cccc[n+]1->[Fe].  After all, c1cccc[n+]1-C is ok.  Although this is
  // a poor example because c1ccccn1->[Fe] appears to be the normal
  // way that pyridine complexes with transition metals.  Heme b in
  // CHEBI:26355 is an example of when this is required.
  int effAtomicNum = atom.getAtomicNum() - atom.getFormalCharge();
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
  if (maxV > 0 && (ev > maxV || (ev == maxV && atom.getIsAromatic() &&
                                 atom.getTotalDegree() == 4))) {
    return true;
  }

  return false;
}

template <class Mol, class AtomRef>
int numDativeBonds(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> atom(mol, atomRef);
  int numDatives = 0;
  for (auto bond : atom.bonds()) {
    if (bond.getBondType() == BondType::DATIVE ||
        bond.getBondType() == BondType::DATIVEONE ||
        bond.getBondType() == BondType::DATIVEL ||
        bond.getBondType() == BondType::DATIVER) {
      ++numDatives;
    }
  }
  return numDatives;
}

// Returns true if the atom shouldn't do dative bonds.
template <class Mol, class AtomRef>
bool noDative(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> a(mol, atomRef);
  static const std::set<int> noD{1, 2, 9, 10};
  return (noD.find(a.getAtomicNum()) != noD.end());
}

template <class Mol, class AtomRef>
void metalBondCleanup(Mol &mol, AtomRef atomRef,
                      const std::vector<unsigned int> &ranks) {
  const MolHandle molecule(mol);
  const AtomHandle<Mol> atom(mol, atomRef);
  // The IUPAC recommendation for ligand->metal coordination bonds is that
  // they be single.  This upsets the RDKit valence model, as seen in
  // CHEBI:26355, heme b.  If the valence of a non-metal atom is above the
  // maximum in the RDKit model, and there are single bonds from it to metal
  // change those bonds to atom->metal dative.
  // If the atom is bonded to more than 1 metal atom, choose the one
  // with the fewer dative bonds incident on it, with the canonical
  // rank of the atoms as a tie-breaker.
  if (isHypervalentNonMetal(mol, atom.descriptor()) &&
      !noDative(mol, atom.descriptor())) {
    std::vector<AtomRef> metals;
    // see if there are any metals bonded to it by a single bond
    for (auto bond : atom.bonds()) {
      if (bond.getBondType() == BondType::SINGLE &&
          bond.getOtherAtom(atom).isMetal()) {
        metals.push_back(bond.getOtherAtom(atom).descriptor());
      }
    }
    if (!metals.empty()) {
      std::sort(metals.begin(), metals.end(),
                [&](const AtomRef a1, const AtomRef a2) -> bool {
                  int nda1 = numDativeBonds(mol, a1);
                  int nda2 = numDativeBonds(mol, a2);
                  if (nda1 == nda2) {
                    return ranks[AtomHandle<Mol>(mol, a1).getIdx()] >
                           ranks[AtomHandle<Mol>(mol, a2).getIdx()];
                  } else {
                    return nda1 < nda2;
                  }
                });
      auto bond = molecule.getBondBetweenAtoms(
          atom.getIdx(), AtomHandle<Mol>(mol, metals.front()).getIdx());
      if (bond) {
        bond.setBondType(BondType::DATIVE);
        bond.setBeginAtom(atom);
        bond.setEndAtom(AtomHandle<Mol>(mol, metals.front()));
      }
    }
  }
}

template <class Mol>
void cleanUp(Mol &mol) {
  const MolHandle molecule(mol);
  nitrogensCleanup(mol);
  for (auto atom : molecule.atoms()) {
    switch (atom.getAtomicNum()) {
      case 15:
        phosphorusCleanup(mol, atom.descriptor());
        break;
      case 17:
      case 35:
      case 53:
        halogenCleanup(mol, atom.descriptor());
        break;
    }
  }
}

template <class Mol>
void cleanUpOrganometallics(Mol &mol) {
  const MolHandle molecule(mol);
  // At present all this does is look for single bonds between
  // non-metals and metals where the non-metal exceeds one of
  // its normal valence states, and replaces that bond with
  // a dative one from the non-metal to the metal.
  bool needsFixing = false;
  for (const auto atom : molecule.atoms()) {
    if (isHypervalentNonMetal(mol, atom.descriptor()) &&
        !noDative(mol, atom.descriptor())) {
      // see if there are any metals bonded to it by a single bond
      for (auto bond : atom.bonds()) {
        if (bond.getBondType() == BondType::SINGLE &&
            bond.getOtherAtom(atom).isMetal()) {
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

  molecule.updatePropertyCache(false);
  // First see if anything needs doing
  std::vector<unsigned int> ranks(molecule.getNumAtoms());
  molecule.rankMolAtoms(ranks);
  std::vector<std::pair<int, int>> atom_ranks;
  for (size_t i = 0; i < ranks.size(); ++i) {
    atom_ranks.push_back(std::make_pair(i, ranks[i]));
  }
  std::sort(atom_ranks.begin(), atom_ranks.end(),
            [](const std::pair<int, int> &p1, std::pair<int, int> &p2) -> bool {
              return p1.second < p2.second;
            });
  for (auto ar : atom_ranks) {
    auto atom = molecule.getAtomWithIdx(ar.first);
    metalBondCleanup(mol, atom.descriptor(), ranks);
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
  const MolHandle molecule(mol);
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
  for (auto atom : molecule.atoms()) {
    if (atomsToAdjust && !(*atomsToAdjust)[atom.getIdx()]) {
      continue;
    }
    int origImplicitV = LostHydrogens<Mol>::implicitHs(mol, atom.descriptor());
    atom.calcExplicitValence();

    int newImplicitV = atom.calcImplicitValence();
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
      LostHydrogens<Mol>::keepLostHs(mol, atom.descriptor(), origImplicitV,
                                     newImplicitV);
      atom.calcExplicitValence();
    }
  }
}

// With atomsToAdjust initially clear, returns true if Kekulization may be
// needed. Unsanitized inputs can have aromatic bond order without the
// aromatic flag. Those bonds still need Kekulization, but only the flags
// determine which atoms need H adjustment.
template <class Mol>
bool includeAromaticAtoms(const Mol &mol,
                          boost::dynamic_bitset<> &atomsToAdjust) {
  const MolHandle molecule(mol);
  bool hasAromaticType = false;
  for (const auto atom : molecule.atoms()) {
    if (atom.getIsAromatic()) {
      atomsToAdjust[atom.getIdx()] = 1;
    }
  }
  for (const auto bond : molecule.bonds()) {
    if (bond.getIsAromatic()) {
      atomsToAdjust[bond.getBeginAtomIdx()] = 1;
      atomsToAdjust[bond.getEndAtomIdx()] = 1;
    } else if (bond.getBondType() == BondType::AROMATIC) {
      hasAromaticType = true;
    }
  }
  return hasAromaticType || atomsToAdjust.any();
}

template <class Mol>
void assignRadicals(Mol &mol) {
  const MolHandle molecule(mol);
  for (auto atom : molecule.atoms()) {
    // we only automatically assign radicals to atoms whose
    // hydrogen count is fixed (v1's noImplicit):
    if (!atom.getNoImplicit() || !atom.getAtomicNum()) {
      continue;
    }
    const auto &valens =
        PeriodicTable::getTable()->getValenceList(atom.getAtomicNum());
    int chg = atom.getFormalCharge();
    int nOuter = PeriodicTable::getTable()->getNouterElecs(atom.getAtomicNum());
    if (valens.size() != 1 || valens[0] != -1) {
      double accum = 0.0;
      for (auto bond : atom.bonds()) {
        accum += bond.getValenceContrib(atom);
      }
      accum += atom.getNumExplicitHs();
      int totalValence = static_cast<int>(accum + 0.1);
      int baseCount = 8;
      if (atom.getAtomicNum() == 1 || atom.getAtomicNum() == 2) {
        baseCount = 2;
      }

      // applies to later (more electronegative) elements:
      int numRadicals = baseCount - nOuter - totalValence + chg;
      if (numRadicals < 0) {
        numRadicals = 0;
        // can the atom be "hypervalent"?  (was github #447)
        const INT_VECT &valens =
            PeriodicTable::getTable()->getValenceList(atom.getAtomicNum());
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
      atom.setNumRadicalElectrons(numRadicals);
    } else {
      // #7122: if there's a bond to the metal center, then don't assign
      // radicals:
      if (atom.getDegree() > 0) {
        atom.setNumRadicalElectrons(0);
      } else {
        auto nValence = nOuter - chg;
        //  if this is an atom where we have no preferred valence info at all,
        //  e.g. for transition metals, then we shouldn't be guessing. This was
        //  #3330
        if (nValence < 0) {
          // this was github #5462
          nValence = 0;
          BOOST_LOG(rdWarningLog)
              << "Unusual charge on atom " << atom.getIdx()
              << " number of radical electrons set to zero" << std::endl;
        }
        atom.setNumRadicalElectrons(nValence % 2);
      }
    }
  }
}

// The body of MolOps::Hybridizations' constructor: the molecule's own
// hybridizations when its first atom has one, and otherwise those that
// sanitizing a copy for conjugation and hybridization gives.
template <class Mol, class T>
void hybridizationsOf(const Mol &mol, std::vector<T> &res) {
  const MolHandle molecule(mol);
  res.clear();
  // see if the mol already has computed hybridizations:

  if (molecule.getNumAtoms() == 0) {
    return;
  }

  if (molecule.getAtomWithIdx(0).getHybridization() !=
      Atom::HybridizationType::UNSPECIFIED) {
    for (const auto atom : molecule.atoms()) {
      res.push_back(static_cast<T>(atom.getHybridization()));
    }
    return;
  }

  // compute them in a copy of the mol, so as not to change the mol passed in

  auto molCopy = molecule.editableCopy();
  unsigned int operationThatFailed;
  unsigned int santitizeOps =
      MolOps::SANITIZE_SETCONJUGATION | MolOps::SANITIZE_SETHYBRIDIZATION;
  const MolHandle copy(molCopy);
  copy.sanitizeMol(operationThatFailed, santitizeOps);
  for (const auto atom : copy.atoms()) {
    res.push_back(static_cast<T>(atom.getHybridization()));
  }
}

// Clears the atropisomer stereo of a bond whose atoms are not both sp2, or
// that is in a ring too small for it, and returns whether it did.
template <class Mol, class BondRef, class Hybs>
bool checkBond(Mol &mol, BondRef bondRef, Hybs &hybs) {
  const MolHandle molecule(mol);
  const BondHandle<Mol> bond(mol, bondRef);
  // make sure that ring info is available
  // (defensive, current calls have it available)
  if (!molecule.getRingInfo()->isSssrOrBetter()) {
    molecule.findSSSR();
  }
  const auto *ri = molecule.getRingInfo();
  const auto bondIdx = bond.getIdx();
  if (static_cast<Atom::HybridizationType>(hybs[bond.getBeginAtomIdx()]) !=
          Atom::HybridizationType::SP2 ||
      static_cast<Atom::HybridizationType>(hybs[bond.getEndAtomIdx()]) !=
          Atom::HybridizationType::SP2 ||
      // do not clear bonds that are part of a macrocycle: those bonds may
      // be linking actual atropisomeric portions of the molecule.
      (ri->numBondRings(bondIdx) > 0 &&
       ri->minBondRingSize(bondIdx) <
           Chirality::minRingSizeForDoubleBondStereo)) {
    bond.setStereo(Bond::BondStereo::STEREONONE);
    return true;
  }
  return false;
}

// The body of MolOps::cleanupAtropisomers.
template <class Mol, class Hybs>
void cleanupAtropisomersWithHybridizations(Mol &mol, Hybs &hybs) {
  const MolHandle molecule(mol);
  bool needCleanupAtropisomerStereoGroups = false;
  for (const auto bond : molecule.bonds()) {
    switch (bond.getStereo()) {
      case Bond::BondStereo::STEREOATROPCW:
      case Bond::BondStereo::STEREOATROPCCW:
        if (checkBond(mol, bond.descriptor(), hybs)) {
          needCleanupAtropisomerStereoGroups = true;
        }
        break;
      default:
        break;
    }
  }

  if (needCleanupAtropisomerStereoGroups) {
    molecule.cleanupAtropisomerStereoGroups();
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
  const MolHandle molecule(mol);
  if (!molecule.KekulizeIfPossible(true, false)) {
    molecule.Kekulize(true, true);
  }
}

template <class Mol>
void sanitizeMol(Mol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  const MolHandle molecule(mol);
  // clear out any cached properties
  molecule.clearComputedProps(true);

  operationThatFailed = MolOps::SANITIZE_CLEANUP;
  if (sanitizeOps & operationThatFailed) {
    // clean up things like nitro groups
    cleanUp(mol);
  }

  // fix things like non-metal to metal bonds that should be dative.
  operationThatFailed = MolOps::SANITIZE_CLEANUP_ORGANOMETALLICS;
  if (sanitizeOps & operationThatFailed) {
    // Screen for metals before running the more expensive
    // organometallic cleanup.
    const int maxElement = PeriodicTable::getTable()->getMaxAtomicNumber();
    for (const auto atom : molecule.atoms()) {
      if (atom.isMetal() ||
          static_cast<int>(atom.getAtomicNum()) - atom.getFormalCharge() >
              maxElement) {
        cleanUpOrganometallics(mol);
        break;
      }
    }
  }

  // update computed properties on atoms and bonds:
  operationThatFailed = MolOps::SANITIZE_PROPERTIES;
  if (sanitizeOps & operationThatFailed) {
    molecule.updatePropertyCache(true);
  } else {
    molecule.updatePropertyCache(false);
  }

  const bool trackAromaticAtomsForAdjustHs =
      (sanitizeOps & MolOps::SANITIZE_ADJUSTHS) &&
      (sanitizeOps &
       (MolOps::SANITIZE_KEKULIZE | MolOps::SANITIZE_SETAROMATICITY));
  boost::dynamic_bitset<> atomsToAdjustHs(
      trackAromaticAtomsForAdjustHs ? molecule.getNumAtoms() : 0);
  const bool needsKekulization = !trackAromaticAtomsForAdjustHs ||
                                 includeAromaticAtoms(mol, atomsToAdjustHs);

  // kekulizations
  operationThatFailed = MolOps::SANITIZE_KEKULIZE;
  if ((sanitizeOps & operationThatFailed) && needsKekulization) {
    kekulizeForSanitize(mol);
  }

  operationThatFailed = MolOps::SANITIZE_SYMMRINGS;
  if (sanitizeOps & operationThatFailed) {
    VECT_INT_VECT arings;
    bool recalcSSSR = false;
    molecule.symmetrizeSSSR(arings, MolOps::SymmetrizeSSSRAlgorithm::DEFAULT,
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
    molecule.setAromaticity();
    if (trackAromaticAtomsForAdjustHs) {
      includeAromaticAtoms(mol, atomsToAdjustHs);
    }
  }

  // set conjugation
  operationThatFailed = MolOps::SANITIZE_SETCONJUGATION;
  if (sanitizeOps & operationThatFailed) {
    molecule.setConjugation();
  }

  // set hybridization
  operationThatFailed = MolOps::SANITIZE_SETHYBRIDIZATION;
  if (sanitizeOps & operationThatFailed) {
    molecule.setHybridization();
  }

  operationThatFailed = MolOps::SANITIZE_CLEANUPATROPISOMERS;
  if (sanitizeOps & operationThatFailed) {
    molecule.cleanupAtropisomers();
  }

  // remove bogus chirality specs:
  operationThatFailed = MolOps::SANITIZE_CLEANUPCHIRALITY;
  if (sanitizeOps & operationThatFailed) {
    molecule.cleanupChirality();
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
    molecule.updatePropertyCache(true);
  }
  operationThatFailed = 0;
}
}  // namespace
}  // namespace RDKit::Shared::Sanitize

#endif
