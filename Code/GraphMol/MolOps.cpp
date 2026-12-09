//
//  Copyright (C) 2001-2023 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Atom.h>
#include <GraphMol/AtomIterators.h>
#include <GraphMol/BondIterators.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/RDKitQueries.h>

#include <vector>
#include <algorithm>

#include <RDGeneral/BoostStartInclude.h>

#include <boost/graph/connected_components.hpp>
#include <boost/version.hpp>
#if BOOST_VERSION >= 104000
#include <boost/property_map/property_map.hpp>
#else
#include <boost/property_map.hpp>
#endif

#include <RDGeneral/BoostEndInclude.h>

#include <boost/config.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/tokenizer.hpp>
#include <Geometry/point.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/new_canon.h>
#include <GraphMol/FileParsers/MolSGroupParsing.h>
#include "Subset.h"
#include <GraphMol/V2/MolAccessFunctions.h>
#include <GraphMol/V2/RDMolConversion.h>

const int ci_LOCAL_INF = static_cast<int>(1e8);

namespace RDKit {
namespace {
using namespace MolAccess;
using v2::BondEnums::BondType;

template <class Mol>
void nitrogensCleanup(Mol &mol) {
  // conversions here:
  // - neutral 5 coordinate Ns with double bonds to Os to the
  //   zwitterionic form.  e.g.:
  //   CN(=O)=O -> C[N+](=O)[O-]
  //   and:
  //   C1=CC=CN(=O)=C1 -> C1=CC=C[N+]([O-])=C1
  // - neutral 5 coordinate Ns with triple bonds to Ns to the
  //   zwitterionic form.  e.g.:
  //   C-N=N#N -> C-N=[N+]=[N-]

  boost::dynamic_bitset<> nitrogensToConsider(mol.getNumAtoms());
  for (auto atom : atoms(mol)) {
    if (atomicNum(mol, atom) != 7) {
      continue;
    }
    // we only want to do neutrals so that things like this don't get
    // munged:
    //  O=[n+]1occcc1
    // this was sf.net issue 1811276
    if (formalCharge(mol, atom)) {
      continue;
    }

    // NOTE that we are calling calcExplicitValence() here, we do
    // this because we cannot be sure that it has already been
    // called on the atom (cleanUp() gets called pretty early in
    // the sanitization process):
    if (calcExplicitValence(mol, atom) != 5) {
      continue;
    }
    nitrogensToConsider.set(atomIndex(mol, atom));
    // we need to play this little aromaticity game because the
    // explicit valence code modifies its results for aromatic
    // atoms.
    auto aromHolder = atomIsAromatic(mol, atom);
    setAtomIsAromatic(mol, atom, false);
    unsigned int aid = atomIndex(mol, atom);
    bool updateNeeded = false;
    for (const auto nbr : atomNeighbors(mol, atom)) {
      if ((atomicNum(mol, nbr) == 8) && (formalCharge(mol, nbr) == 0) &&
          (bondType(mol, bondBetween(mol, aid, atomIndex(mol, nbr))) ==
           BondType::DOUBLE)) {
        // here's the double bonded oxygen
        auto b = bondBetween(mol, aid, atomIndex(mol, nbr));
        setBondType(mol, b, BondType::SINGLE);
        setFormalCharge(mol, atom, 1);
        setFormalCharge(mol, nbr, -1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence if we changed anything
    setAtomIsAromatic(mol, atom, aromHolder);
    if (updateNeeded) {
      calcExplicitValence(mol, atom);
    }
  }

  // now repeat for the weird N#N case:
  for (auto aid = nitrogensToConsider.find_first();
       aid != boost::dynamic_bitset<>::npos;
       aid = nitrogensToConsider.find_next(aid)) {
    auto atom = atomWithIndex(mol, aid);
    auto aromHolder = atomIsAromatic(mol, atom);
    setAtomIsAromatic(mol, atom, false);
    bool updateNeeded = false;
    for (const auto nbr : atomNeighbors(mol, atom)) {
      if ((atomicNum(mol, nbr) == 7) && (formalCharge(mol, nbr) == 0) &&
          (bondType(mol, bondBetween(mol, aid, atomIndex(mol, nbr))) ==
           BondType::TRIPLE)) {
        // here's the triple bonded nitrogen
        auto b = bondBetween(mol, aid, atomIndex(mol, nbr));
        setBondType(mol, b, BondType::DOUBLE);
        setFormalCharge(mol, atom, 1);
        setFormalCharge(mol, nbr, -1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence here
    setAtomIsAromatic(mol, atom, aromHolder);
    if (updateNeeded) {
      calcExplicitValence(mol, atom);
    }
  }
}

template <class Mol, class AtomRef>
void phosphorusCleanup(Mol &mol, AtomRef atom) {
  // conversions here:
  // - neutral 5 coordinate Ps with one double bonds to an Os
  //   and one to a C or N to the zwitterionic form.  e.g.:
  //   C=P(=O)X -> C=[P+]([O-])X

  // we only want to do neutrals
  if (formalCharge(mol, atom)) {
    return;
  }

  // NOTE that we are calling calcExplicitValence() here, we do
  // this because we cannot be sure that it has already been
  // called on the atom (cleanUp() gets called pretty early in
  // the sanitization process):
  if (calcExplicitValence(mol, atom) == 5 && degree(mol, atom) == 3) {
    unsigned int aid = atomIndex(mol, atom);
    auto dbl_to_O = noBond(mol);
    AtomRef O_atom{};
    bool hasDoubleToCorN = false;
    for (const auto nbr : atomNeighbors(mol, atom)) {
      if ((atomicNum(mol, nbr) == 8) && (formalCharge(mol, nbr) == 0) &&
          (bondType(mol, bondBetween(mol, aid, atomIndex(mol, nbr))) ==
           BondType::DOUBLE)) {
        // here's the double bonded oxygen
        dbl_to_O = bondBetween(mol, aid, atomIndex(mol, nbr));
        O_atom = nbr;
      } else if ((atomicNum(mol, nbr) == 6 || atomicNum(mol, nbr) == 7) &&
                 (degree(mol, nbr) >= 2) &&
                 (bondType(mol, bondBetween(mol, aid, atomIndex(mol, nbr))) ==
                  BondType::DOUBLE)) {
        hasDoubleToCorN = true;
      }
    }  // end of loop over the first neigh
    if (hasDoubleToCorN && hasBond(dbl_to_O)) {
      setFormalCharge(mol, O_atom, -1);
      setBondType(mol, dbl_to_O, BondType::SINGLE);
      setFormalCharge(mol, atom, 1);
    }
  }
  // force a recalculation of the explicit valence here
  calcExplicitValence(mol, atom);
}

template <class Mol, class AtomRef>
void halogenCleanup(Mol &mol, AtomRef atom) {
  // Conversions done:
  //    X(=O)(=O)(=O)O -> [X+3]([O-])([O-])([O-])O
  //    X(=O)(=O)O -> [X+2]([O-])([O-])O
  //    X(=O)O -> [X+]([O-])O
  int ev = calcExplicitValence(mol, atom);
  if (formalCharge(mol, atom) == 0 && (ev == 7 || ev == 5 || ev == 3)) {
    bool neighborsAllO = true;
    for (const auto nbr : atomNeighbors(mol, atom)) {
      if (atomicNum(mol, nbr) != 8) {
        neighborsAllO = false;
        break;
      }
    }
    if (neighborsAllO) {
      int charge = 0;
      for (auto bond : atomBonds(mol, atom)) {
        if (bondType(mol, bond) == BondType::DOUBLE) {
          setBondType(mol, bond, BondType::SINGLE);
          auto oxygen = otherAtom(mol, bond, atom);
          charge++;
          setFormalCharge(mol, oxygen, -1);
          calcExplicitValence(mol, oxygen);
        }
      }
      setFormalCharge(mol, atom, charge);
      calcExplicitValence(mol, atom);
    }
  }
}

template <class Mol, class AtomRef>
bool isHypervalentNonMetal(Mol &mol, AtomRef atom) {
  if (isMetal(mol, atom)) {
    return false;
  }
  updatePropertyCache(mol, atom);
  int ev = explicitValence(mol, atom);
  // Check the explicit valence of the non-metal against the allowed
  // valences of the atom, adjusted by its formal charge.  This means that
  // N+ is treated the same as C, O+ the same as N.  This allows for,
  // for example, c1cccc[n+]1-[Fe] to be acceptable and not turned into
  // c1cccc[n+]1->[Fe].  After all, c1cccc[n+]1-C is ok.  Although this is
  // a poor example because c1ccccn1->[Fe] appears to be the normal
  // way that pyridine complexes with transition metals.  Heme b in
  // CHEBI:26355 is an example of when this is required.
  int effAtomicNum = atomicNum(mol, atom) - formalCharge(mol, atom);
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
  if (maxV > 0 && (ev > maxV || (ev == maxV && atomIsAromatic(mol, atom) &&
                                 totalDegree(mol, atom) == 4))) {
    return true;
  }

  return false;
}

template <class Mol, class AtomRef>
int numDativeBonds(const Mol &mol, AtomRef atom) {
  int numDatives = 0;
  for (auto bond : atomBonds(mol, atom)) {
    if (bondType(mol, bond) == BondType::DATIVE ||
        bondType(mol, bond) == BondType::DATIVEONE ||
        bondType(mol, bond) == BondType::DATIVEL ||
        bondType(mol, bond) == BondType::DATIVER) {
      ++numDatives;
    }
  }
  return numDatives;
}

// Returns true if the atom shouldn't do dative bonds.
template <class Mol, class AtomRef>
bool noDative(const Mol &mol, AtomRef a) {
  static const std::set<int> noD{1, 2, 9, 10};
  return (noD.find(atomicNum(mol, a)) != noD.end());
}

template <class Mol, class AtomRef>
void metalBondCleanup(Mol &mol, AtomRef atom,
                      const std::vector<unsigned int> &ranks) {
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
    for (auto bond : atomBonds(mol, atom)) {
      if (bondType(mol, bond) == BondType::SINGLE &&
          isMetal(mol, otherAtom(mol, bond, atom))) {
        metals.push_back(otherAtom(mol, bond, atom));
      }
    }
    if (!metals.empty()) {
      std::sort(metals.begin(), metals.end(),
                [&](const AtomRef a1, const AtomRef a2) -> bool {
                  int nda1 = numDativeBonds(mol, a1);
                  int nda2 = numDativeBonds(mol, a2);
                  if (nda1 == nda2) {
                    return ranks[atomIndex(mol, a1)] >
                           ranks[atomIndex(mol, a2)];
                  } else {
                    return nda1 < nda2;
                  }
                });
      auto bond = bondBetween(mol, atomIndex(mol, atom),
                              atomIndex(mol, metals.front()));
      if (hasBond(bond)) {
        setBondType(mol, bond, BondType::DATIVE);
        setBeginAtom(mol, bond, atom);
        setEndAtom(mol, bond, metals.front());
      }
    }
  }
}

template <class Mol>
void cleanUp(Mol &mol) {
  nitrogensCleanup(mol);
  for (auto atom : atoms(mol)) {
    switch (atomicNum(mol, atom)) {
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

//! Ranks the atoms canonically. Canonical ranking is not ported to RDMol, so
//! an RDMol's atoms are ranked on a v1 copy of it.
void rankAtoms(const ROMol &mol, std::vector<unsigned int> &ranks) {
  Canon::rankMolAtoms(mol, ranks);
}
void rankAtoms(const v2::RDMol &mol, std::vector<unsigned int> &ranks) {
  Canon::rankMolAtoms(toRWMol(mol), ranks);
}

template <class Mol>
void cleanUpOrganometallics(Mol &mol) {
  // At present all this does is look for single bonds between
  // non-metals and metals where the non-metal exceeds one of
  // its normal valence states, and replaces that bond with
  // a dative one from the non-metal to the metal.
  bool needsFixing = false;
  for (const auto atom : atoms(mol)) {
    if (isHypervalentNonMetal(mol, atom) && !noDative(mol, atom)) {
      // see if there are any metals bonded to it by a single bond
      for (auto bond : atomBonds(mol, atom)) {
        if (bondType(mol, bond) == BondType::SINGLE &&
            isMetal(mol, otherAtom(mol, bond, atom))) {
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

  mol.updatePropertyCache(false);
  // First see if anything needs doing
  std::vector<unsigned int> ranks(mol.getNumAtoms());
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
    auto atom = atomWithIndex(mol, ar.first);
    metalBondCleanup(mol, atom, ranks);
  }
}

// What adjustHs reads and writes on an atom's hydrogen count, for each
// molecule type. v1 adds the hydrogens an atom lost to its explicit-hydrogen
// count; RDMol fixes the atom's count at its old value.
unsigned int implicitHs(const ROMol &, const Atom *atom) {
  return atom->getValence(Atom::ValenceType::IMPLICIT);
}
unsigned int implicitHs(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getNumImplicitHs();
}
void keepLostHs(ROMol &, Atom *atom, unsigned int origHs, unsigned int newHs) {
  atom->setNumExplicitHs(atom->getNumExplicitHs() + (origHs - newHs));
}
void keepLostHs(v2::RDMol &mol, atomindex_t atomIdx, unsigned int origHs,
                unsigned int) {
  mol.getAtom(atomIdx).setNumImplicitHs(origHs);
}

template <class Mol>
void adjustHs(Mol &mol, const boost::dynamic_bitset<> *atomsToAdjust) {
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
  for (auto atom : atoms(mol)) {
    if (atomsToAdjust && !(*atomsToAdjust)[atomIndex(mol, atom)]) {
      continue;
    }
    int origImplicitV = implicitHs(mol, atom);
    calcExplicitValence(mol, atom);

    int newImplicitV = calcImplicitValence(mol, atom);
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
      keepLostHs(mol, atom, origImplicitV, newImplicitV);
      calcExplicitValence(mol, atom);
    }
  }
}

template <class Mol>
void includeAromaticAtoms(const Mol &mol,
                          boost::dynamic_bitset<> &atomsToAdjust) {
  for (const auto atom : atoms(mol)) {
    if (atomIsAromatic(mol, atom)) {
      atomsToAdjust[atomIndex(mol, atom)] = 1;
    }
  }
  for (const auto bond : bonds(mol)) {
    if (bondIsAromatic(mol, bond)) {
      atomsToAdjust[beginAtomIndex(mol, bond)] = 1;
      atomsToAdjust[endAtomIndex(mol, bond)] = 1;
    }
  }
}

template <class Mol>
void assignRadicals(Mol &mol) {
  for (auto atom : atoms(mol)) {
    // we only automatically assign radicals to atoms whose
    // hydrogen count is fixed (v1's noImplicit):
    if (!hydrogenCountFixed(mol, atom) || !atomicNum(mol, atom)) {
      continue;
    }
    const auto &valens =
        PeriodicTable::getTable()->getValenceList(atomicNum(mol, atom));
    int chg = formalCharge(mol, atom);
    int nOuter =
        PeriodicTable::getTable()->getNouterElecs(atomicNum(mol, atom));
    if (valens.size() != 1 || valens[0] != -1) {
      double accum = 0.0;
      for (auto bond : atomBonds(mol, atom)) {
        accum += valenceContrib(mol, bond, atom);
      }
      accum += numExplicitHs(mol, atom);
      int totalValence = static_cast<int>(accum + 0.1);
      int baseCount = 8;
      if (atomicNum(mol, atom) == 1 || atomicNum(mol, atom) == 2) {
        baseCount = 2;
      }

      // applies to later (more electronegative) elements:
      int numRadicals = baseCount - nOuter - totalValence + chg;
      if (numRadicals < 0) {
        numRadicals = 0;
        // can the atom be "hypervalent"?  (was github #447)
        const INT_VECT &valens =
            PeriodicTable::getTable()->getValenceList(atomicNum(mol, atom));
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
      setNumRadicalElectrons(mol, atom, numRadicals);
    } else {
      // #7122: if there's a bond to the metal center, then don't assign
      // radicals:
      if (degree(mol, atom) > 0) {
        setNumRadicalElectrons(mol, atom, 0);
      } else {
        auto nValence = nOuter - chg;
        //  if this is an atom where we have no preferred valence info at all,
        //  e.g. for transition metals, then we shouldn't be guessing. This was
        //  #3330
        if (nValence < 0) {
          // this was github #5462
          nValence = 0;
          BOOST_LOG(rdWarningLog)
              << "Unusual charge on atom " << atomIndex(mol, atom)
              << " number of radical electrons set to zero" << std::endl;
        }
        setNumRadicalElectrons(mol, atom, nValence % 2);
      }
    }
  }
}

// The body of MolOps::Hybridizations' constructor: the molecule's own
// hybridizations when its first atom has one, and otherwise those that
// sanitizing a copy for conjugation and hybridization gives.
template <class Mol, class T>
void hybridizationsOf(const Mol &mol, std::vector<T> &res) {
  using MolOps::sanitizeMol;
  using v2::MolOps::sanitizeMol;
  res.clear();
  // see if the mol already has computed hybridizations:

  if (mol.getNumAtoms() == 0) {
    return;
  }

  if (hybridization(mol, atomWithIndex(mol, 0)) !=
      AtomEnums::HybridizationType::UNSPECIFIED) {
    for (const auto atom : atoms(mol)) {
      res.push_back(static_cast<T>(hybridization(mol, atom)));
    }
    return;
  }

  // compute them in a copy of the mol, so as not to change the mol passed in

  auto molCopy = editableCopy(mol);
  unsigned int operationThatFailed;
  unsigned int santitizeOps =
      MolOps::SANITIZE_SETCONJUGATION | MolOps::SANITIZE_SETHYBRIDIZATION;
  sanitizeMol(molCopy, operationThatFailed, santitizeOps);
  for (const auto atom : atoms(molCopy)) {
    res.push_back(static_cast<T>(hybridization(molCopy, atom)));
  }
}

// Clears the atropisomer stereo of a bond whose atoms are not both sp2, or
// that is in a ring too small for it, and returns whether it did.
template <class Mol, class BondRef, class Hybs>
bool checkBond(Mol &mol, BondRef bond, Hybs &hybs) {
  using MolOps::findSSSR;
  using v2::MolOps::findSSSR;
  // make sure that ring info is available
  // (defensive, current calls have it available)
  if (!ringInfo(mol)->isSssrOrBetter()) {
    findSSSR(mol);
  }
  const auto *ri = ringInfo(mol);
  const auto bondIdx = bondIndex(mol, bond);
  if (static_cast<AtomEnums::HybridizationType>(
          hybs[beginAtomIndex(mol, bond)]) !=
          AtomEnums::HybridizationType::SP2 ||
      static_cast<AtomEnums::HybridizationType>(
          hybs[endAtomIndex(mol, bond)]) !=
          AtomEnums::HybridizationType::SP2 ||
      // do not clear bonds that are part of a macrocycle: those bonds may
      // be linking actual atropisomeric portions of the molecule.
      (ri->numBondRings(bondIdx) > 0 &&
       ri->minBondRingSize(bondIdx) <
           Chirality::minRingSizeForDoubleBondStereo)) {
    setBondStereo(mol, bond, BondEnums::BondStereo::STEREONONE);
    return true;
  }
  return false;
}

// The body of MolOps::cleanupAtropisomers.
template <class Mol, class Hybs>
void cleanupAtropisomersWithHybridizations(Mol &mol, Hybs &hybs) {
  using Atropisomers::cleanupAtropisomerStereoGroups;
  using v2::Atropisomers::cleanupAtropisomerStereoGroups;
  bool needCleanupAtropisomerStereoGroups = false;
  for (const auto bond : bonds(mol)) {
    switch (bondStereo(mol, bond)) {
      case BondEnums::BondStereo::STEREOATROPCW:
      case BondEnums::BondStereo::STEREOATROPCCW:
        if (checkBond(mol, bond, hybs)) {
          needCleanupAtropisomerStereoGroups = true;
        }
        break;
      default:
        break;
    }
  }

  if (needCleanupAtropisomerStereoGroups) {
    cleanupAtropisomerStereoGroups(mol);
  }
}
}  // namespace

namespace MolOps {
void cleanUp(RWMol &mol) { RDKit::cleanUp(mol); }

void cleanUpOrganometallics(RWMol &mol) { RDKit::cleanUpOrganometallics(mol); }

void adjustHs(RWMol &mol) { RDKit::adjustHs(mol, nullptr); }

void assignRadicals(RWMol &mol) { RDKit::assignRadicals(mol); }

MolOps::Hybridizations::Hybridizations(const ROMol &mol) {
  RDKit::hybridizationsOf(mol, d_hybridizations);
}

void cleanupAtropisomers(RWMol &mol) {
  auto hybs = MolOps::Hybridizations(mol);

  MolOps::cleanupAtropisomers(mol, hybs);
}

void cleanupAtropisomers(RWMol &mol, MolOps::Hybridizations &hybs) {
  RDKit::cleanupAtropisomersWithHybridizations(mol, hybs);
}
}  // namespace MolOps

namespace {
// The steps of sanitizeMol that other files define, for each molecule type.
using MolOps::cleanupAtropisomers;
using MolOps::cleanupChirality;
using MolOps::Kekulize;
using MolOps::KekulizeIfPossible;
using MolOps::setAromaticity;
using MolOps::setConjugation;
using MolOps::setHybridization;
using MolOps::symmetrizeSSSR;
using v2::MolOps::cleanupAtropisomers;
using v2::MolOps::cleanupChirality;
using v2::MolOps::Kekulize;
using v2::MolOps::KekulizeIfPossible;
using v2::MolOps::setAromaticity;
using v2::MolOps::setConjugation;
using v2::MolOps::setHybridization;
using v2::MolOps::symmetrizeSSSR;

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
  if (!KekulizeIfPossible(mol, true, false)) {
    Kekulize(mol, true, true);
  }
}

template <class Mol>
void sanitizeMol(Mol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  // clear out any cached properties
  mol.clearComputedProps();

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
    mol.updatePropertyCache(true);
  } else {
    mol.updatePropertyCache(false);
  }

  const bool trackAromaticAtomsForAdjustHs =
      (sanitizeOps & MolOps::SANITIZE_ADJUSTHS) &&
      (sanitizeOps &
       (MolOps::SANITIZE_KEKULIZE | MolOps::SANITIZE_SETAROMATICITY));
  boost::dynamic_bitset<> atomsToAdjustHs(
      trackAromaticAtomsForAdjustHs ? mol.getNumAtoms() : 0);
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
    symmetrizeSSSR(mol, arings, MolOps::SymmetrizeSSSRAlgorithm::DEFAULT,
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
    setAromaticity(mol);
    if (trackAromaticAtomsForAdjustHs) {
      includeAromaticAtoms(mol, atomsToAdjustHs);
    }
  }

  // set conjugation
  operationThatFailed = MolOps::SANITIZE_SETCONJUGATION;
  if (sanitizeOps & operationThatFailed) {
    setConjugation(mol);
  }

  // set hybridization
  operationThatFailed = MolOps::SANITIZE_SETHYBRIDIZATION;
  if (sanitizeOps & operationThatFailed) {
    setHybridization(mol);
  }

  operationThatFailed = MolOps::SANITIZE_CLEANUPATROPISOMERS;
  if (sanitizeOps & operationThatFailed) {
    cleanupAtropisomers(mol);
  }

  // remove bogus chirality specs:
  operationThatFailed = MolOps::SANITIZE_CLEANUPCHIRALITY;
  if (sanitizeOps & operationThatFailed) {
    cleanupChirality(mol);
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
    mol.updatePropertyCache(true);
  }
  operationThatFailed = 0;
}
}  // namespace

namespace MolOps {
void sanitizeMol(RWMol &mol) {
  unsigned int failedOp = 0;
  sanitizeMol(mol, failedOp, SANITIZE_ALL);
}
void sanitizeMol(RWMol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  RDKit::sanitizeMol(mol, operationThatFailed, sanitizeOps);
}

std::vector<std::unique_ptr<MolSanitizeException>> detectChemistryProblems(
    const ROMol &imol, unsigned int sanitizeOps) {
  RWMol mol(imol);
  std::vector<std::unique_ptr<MolSanitizeException>> res;

  // clear out any cached properties
  mol.clearComputedProps();

  int operation;
  operation = SANITIZE_CLEANUP;
  if (sanitizeOps & operation) {
    // clean up things like nitro groups
    cleanUp(mol);
  }

  // update computed properties on atoms and bonds:
  operation = SANITIZE_PROPERTIES;
  if (sanitizeOps & operation) {
    for (auto &atom : mol.atoms()) {
      try {
        bool strict = true;
        atom->updatePropertyCache(strict);
      } catch (const MolSanitizeException &e) {
        res.emplace_back(e.copy());
      }
    }
  } else {
    mol.updatePropertyCache(false);
  }

  // kekulizations
  operation = SANITIZE_KEKULIZE;
  if (sanitizeOps & operation) {
    try {
      kekulizeForSanitize(mol);
    } catch (const MolSanitizeException &e) {
      res.emplace_back(e.copy());
    }
  }
  return res;
}

namespace {
std::vector<std::unique_ptr<ROMol>> getTheFrags(
    const ROMol &mol, bool sanitizeFrags, INT_VECT *frags,
    VECT_INT_VECT *fragsMolAtomMapping, bool copyConformers) {
  std::unique_ptr<INT_VECT> mappingStorage;
  if (!frags) {
    mappingStorage.reset(new INT_VECT);
    frags = mappingStorage.get();
  }
  int nFrags = getMolFrags(mol, *frags);
  std::vector<std::unique_ptr<RWMol>> res;

  if (nFrags == 1) {
    res.emplace_back(new RWMol(mol));
    if (fragsMolAtomMapping) {
      INT_VECT comp;
      for (unsigned int idx = 0; idx < mol.getNumAtoms(); ++idx) {
        comp.push_back(idx);
      }
      (*fragsMolAtomMapping).push_back(comp);
    }
  } else {
    res.reserve(nFrags);
    for (int i = 0; i < nFrags; ++i) {
      boost::dynamic_bitset<> atomsInFrag(mol.getNumAtoms());
      INT_VECT comp;
      for (unsigned int idx = 0; idx < mol.getNumAtoms(); ++idx) {
        if ((*frags)[idx] == i) {
          comp.push_back(idx);
          atomsInFrag.set(idx);
        }
      }
      auto fragmentHasChallengingFeatures =
          [&](const INT_VECT &comp,
              const boost::dynamic_bitset<> &atomsInFrag) -> bool {
        for (auto idx : comp) {
          // check for atoms with stereochem:
          const auto atom = mol.getAtomWithIdx(idx);
          if (atom->getChiralTag() != Atom::ChiralType::CHI_UNSPECIFIED &&
              atom->getChiralTag() != Atom::ChiralType::CHI_OTHER) {
            return true;
          }
          for (auto bnd : mol.atomBonds(atom)) {
            if (atomsInFrag[bnd->getOtherAtomIdx(idx)]) {
              if (bnd->getStereo() != Bond::BondStereo::STEREONONE &&
                  bnd->getStereo() != Bond::BondStereo::STEREOANY) {
                return true;
              }
            }
          }
        }
        for (auto sgroup : getSubstanceGroups(mol)) {
          for (auto aid : sgroup.getAtoms()) {
            if (atomsInFrag[aid]) {
              return true;
            }
          }
          for (auto aid : sgroup.getParentAtoms()) {
            if (atomsInFrag[aid]) {
              return true;
            }
          }
        }
        for (auto stereoGroup : mol.getStereoGroups()) {
          // doesn't seem like this should be necessary, but in case
          // we ever need stereogroups where the atoms aren't marked
          // with stereo...
          for (auto atom : stereoGroup.getAtoms()) {
            if (atomsInFrag[atom->getIdx()]) {
              return true;
            }
          }
          // same check for stereo groups involving bonds:
          for (auto bond : stereoGroup.getBonds()) {
            if (atomsInFrag[bond->getBeginAtomIdx()] &&
                atomsInFrag[bond->getEndAtomIdx()]) {
              return true;
            }
          }
        }
        return false;
      };
      if (comp.size() == 1 ||
          (nFrags > 3 && !fragmentHasChallengingFeatures(comp, atomsInFrag))) {
        // special case for a small, simple fragments when a bunch of fragments
        // are present. The check on the number of fragments is purely
        // empirical. This is mainly intended to catch situations like proteins
        // where you have a bunch of single-atom fragments (waters); the
        // standard approach below ends up being horribly inefficient there
        SubsetOptions opts{.sanitize = sanitizeFrags,
                           .clearComputedProps = true,
                           .copyCoordinates = copyConformers,
                           .method = SubsetMethod::BONDS_BETWEEN_ATOMS};
        std::vector<unsigned int> atoms{comp.begin(), comp.end()};
        SubsetInfo info;
        auto submol = copyMolSubset(mol, atoms, info, opts);
        res.push_back(std::move(submol));
      } else {
        res.emplace_back(new RWMol(mol));
        auto &frag = res.back();

        frag->beginBatchEdit();
        for (unsigned int idx = 0; idx < mol.getNumAtoms(); ++idx) {
          if (!atomsInFrag[idx]) {
            frag->removeAtom(idx);
          }
        }
        frag->commitBatchEdit();
      }
      if (fragsMolAtomMapping) {
        (*fragsMolAtomMapping).push_back(comp);
      }
    }
  }
  if (!copyConformers) {
    for (auto &frag : res) {
      frag->clearConformers();
    }
  }

  if (sanitizeFrags) {
    for (auto &frag : res) {
      sanitizeMol(*frag);
    }
  }

  std::vector<std::unique_ptr<ROMol>> finalRes;
  for (auto &r : res) {
    finalRes.emplace_back(r.get());
    r.release();
  }
  return finalRes;
}

}  // namespace
std::vector<ROMOL_SPTR> getMolFrags(const ROMol &mol, bool sanitizeFrags,
                                    INT_VECT *frags,
                                    VECT_INT_VECT *fragsMolAtomMapping,
                                    bool copyConformers) {
  auto upFrags = getTheFrags(mol, sanitizeFrags, frags, fragsMolAtomMapping,
                             copyConformers);
  std::vector<boost::shared_ptr<ROMol>> finalRes;
  for (auto &r : upFrags) {
    finalRes.emplace_back(r.get());
    r.release();
  }
  return finalRes;
}

unsigned int getMolFrags(const ROMol &mol, INT_VECT &mapping) {
  unsigned int natms = mol.getNumAtoms();
  mapping.resize(natms);
  return natms ? boost::connected_components(mol.getTopology(), &mapping[0])
               : 0;
};

unsigned int getMolFrags(const ROMol &mol, VECT_INT_VECT &frags) {
  frags.clear();
  INT_VECT mapping;
  getMolFrags(mol, mapping);

  INT_INT_VECT_MAP comMap;
  for (unsigned int i = 0; i < mol.getNumAtoms(); i++) {
    int mi = mapping[i];
    if (comMap.find(mi) == comMap.end()) {
      INT_VECT comp;
      comMap[mi] = comp;
    }
    comMap[mi].push_back(i);
  }

  for (auto &mci : comMap) {
    frags.push_back(std::move(mci.second));
  }
  return rdcast<unsigned int>(frags.size());
}

unsigned int getMolFrags(const ROMol &mol,
                         std::vector<std::unique_ptr<ROMol>> &molFrags,
                         bool sanitizeFrags, std::vector<int> *frags,
                         std::vector<std::vector<int>> *fragsMolAtomMapping,
                         bool copyConformers) {
  molFrags = getTheFrags(mol, sanitizeFrags, frags, fragsMolAtomMapping,
                         copyConformers);
  return rdcast<unsigned int>(molFrags.size());
}

namespace {
template <typename T>
std::map<T, std::unique_ptr<ROMol>> getTheFragsWithQuery(
    const ROMol &mol, T (*query)(const ROMol &, const Atom *),
    bool sanitizeFrags, const std::vector<T> *whiteList, bool negateList) {
  std::vector<T> assignments(mol.getNumAtoms());
  std::vector<int> ids(mol.getNumAtoms(), -1);
  std::map<T, std::unique_ptr<ROMol>> res;
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    T where = query(mol, mol.getAtomWithIdx(i));
    if (whiteList) {
      bool found = std::find(whiteList->begin(), whiteList->end(), where) !=
                   whiteList->end();
      if (!found && !negateList) {
        continue;
      } else if (found && negateList) {
        continue;
      }
    }
    assignments[i] = where;
    if (res.find(where) == res.end()) {
      res[where] = std::unique_ptr<ROMol>(new ROMol());
    }
    auto *frag = static_cast<RWMol *>(res[where].get());
    ids[i] = frag->addAtom(mol.getAtomWithIdx(i)->copy(), false, true);
    // loop over neighbors and add bonds in the fragment to all atoms
    // that are already in the same fragment
    ROMol::ADJ_ITER nbrIdx, endNbrs;
    boost::tie(nbrIdx, endNbrs) = mol.getAtomNeighbors(mol.getAtomWithIdx(i));
    while (nbrIdx != endNbrs) {
      if (*nbrIdx < i && assignments[*nbrIdx] == where) {
        Bond *nBond = mol.getBondBetweenAtoms(i, *nbrIdx)->copy();
        nBond->setOwningMol(static_cast<ROMol *>(frag));
        nBond->setBeginAtomIdx(ids[nBond->getBeginAtomIdx()]);
        nBond->setEndAtomIdx(ids[nBond->getEndAtomIdx()]);
        frag->addBond(nBond, true);
      }
      ++nbrIdx;
    }
  }
  // update conformers
  for (auto cit = mol.beginConformers(); cit != mol.endConformers(); ++cit) {
    for (auto iter = res.begin(); iter != res.end(); ++iter) {
      auto &newM = iter->second;
      auto *conf = new Conformer(newM->getNumAtoms());
      conf->setId((*cit)->getId());
      conf->set3D((*cit)->is3D());
      newM->addConformer(conf);
    }
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      if (ids[i] < 0) {
        continue;
      }
      res[assignments[i]]
          ->getConformer((*cit)->getId())
          .setAtomPos(ids[i], (*cit)->getAtomPos(i));
    }
  }
  if (sanitizeFrags) {
    for (auto iter = res.begin(); iter != res.end(); ++iter) {
      sanitizeMol(*static_cast<RWMol *>(iter->second.get()));
    }
  }
  return res;
}
}  // namespace

template <typename T>
std::map<T, boost::shared_ptr<ROMol>> getMolFragsWithQuery(
    const ROMol &mol, T (*query)(const ROMol &, const Atom *),
    bool sanitizeFrags, const std::vector<T> *whiteList, bool negateList) {
  PRECONDITION(query, "no query");

  auto rawRes =
      getTheFragsWithQuery(mol, query, sanitizeFrags, whiteList, negateList);
  std::map<T, boost::shared_ptr<ROMol>> res;
  for (auto &it : rawRes) {
    res.insert(std::make_pair(it.first, it.second.get()));
    it.second.release();
  }
  return res;
}
template RDKIT_GRAPHMOL_EXPORT std::map<std::string, boost::shared_ptr<ROMol>>
getMolFragsWithQuery(const ROMol &mol,
                     std::string (*query)(const ROMol &, const Atom *),
                     bool sanitizeFrags, const std::vector<std::string> *,
                     bool);
template RDKIT_GRAPHMOL_EXPORT std::map<int, boost::shared_ptr<ROMol>>
getMolFragsWithQuery(const ROMol &mol,
                     int (*query)(const ROMol &, const Atom *),
                     bool sanitizeFrags, const std::vector<int> *, bool);
template RDKIT_GRAPHMOL_EXPORT std::map<unsigned int, boost::shared_ptr<ROMol>>
getMolFragsWithQuery(const ROMol &mol,
                     unsigned int (*query)(const ROMol &, const Atom *),
                     bool sanitizeFrags, const std::vector<unsigned int> *,
                     bool);

template <typename T>
unsigned int getMolFragsWithQuery(const ROMol &mol,
                                  T (*query)(const ROMol &, const Atom *),
                                  std::map<T, std::unique_ptr<ROMol>> &molFrags,
                                  bool sanitizeFrags,
                                  const std::vector<T> *whiteList,
                                  bool negateList) {
  PRECONDITION(query, "no query");

  molFrags =
      getTheFragsWithQuery(mol, query, sanitizeFrags, whiteList, negateList);
  return rdcast<unsigned int>(molFrags.size());
}
template RDKIT_GRAPHMOL_EXPORT unsigned int getMolFragsWithQuery(
    const ROMol &mol, std::string (*query)(const ROMol &, const Atom *),
    std::map<std::string, std::unique_ptr<ROMol>> &molFrags, bool sanitizeFrags,
    const std::vector<std::string> *, bool);
template RDKIT_GRAPHMOL_EXPORT unsigned int getMolFragsWithQuery(
    const ROMol &mol, int (*query)(const ROMol &, const Atom *),
    std::map<int, std::unique_ptr<ROMol>> &molFrags, bool sanitizeFrags,
    const std::vector<int> *, bool);
template RDKIT_GRAPHMOL_EXPORT unsigned int getMolFragsWithQuery(
    const ROMol &mol, unsigned int (*query)(const ROMol &, const Atom *),
    std::map<unsigned int, std::unique_ptr<ROMol>> &molFrags,
    bool sanitizeFrags, const std::vector<unsigned int> *, bool);

int getFormalCharge(const ROMol &mol) {
  auto res = std::accumulate(mol.atoms().begin(), mol.atoms().end(), 0,
                             [](int accum, const auto atom) {
                               return accum + atom->getFormalCharge();
                             });
  return res;
};

unsigned getNumAtomsWithDistinctProperty(const ROMol &mol,
                                         const std::string_view &prop) {
  unsigned numPropAtoms = 0;
  for (const auto atom : mol.atoms()) {
    if (atom->hasProp(prop)) {
      ++numPropAtoms;
    }
  }
  return numPropAtoms;
}

ROMol *hapticBondsToDative(const ROMol &mol) {
  auto *res = new RWMol(mol);
  hapticBondsToDative(*res);
  return static_cast<ROMol *>(res);
}

void hapticBondsToDative(RWMol &mol) {
  std::vector<unsigned int> dummiesToGo;
  std::vector<std::pair<unsigned int, unsigned int>> bondsToAdd;
  mol.beginBatchEdit();
  for (const auto &bond : mol.bonds()) {
    if (bond->getBondType() == Bond::BondType::DATIVE) {
      auto oats = details::hapticBondEndpoints(bond);
      if (oats.empty()) {
        continue;
      }
      Atom *dummy = nullptr;
      Atom *metal = nullptr;
      if (bond->getBeginAtom()->getAtomicNum() == 0) {
        dummy = bond->getBeginAtom();
        metal = bond->getEndAtom();
      } else if (bond->getEndAtom()->getAtomicNum() == 0) {
        metal = bond->getBeginAtom();
        dummy = bond->getEndAtom();
      }
      if (dummy == nullptr) {
        continue;
      }
      for (auto oat : oats) {
        auto atom = mol.getAtomWithIdx(oat);
        if (atom) {
          mol.addBond(atom, metal, Bond::DATIVE);
        }
      }
      mol.removeAtom(dummy);
    }
  }
  mol.commitBatchEdit();
}

ROMol *dativeBondsToHaptic(const ROMol &mol) {
  auto *res = new RWMol(mol);
  dativeBondsToHaptic(*res);
  return static_cast<ROMol *>(res);
}

namespace {
// return sets of contiguous atoms of more than 1 atom that are in
// allAts.
std::vector<std::vector<unsigned int>> contiguousAtoms(
    const ROMol &mol, const std::vector<unsigned int> &allAts) {
  std::vector<std::vector<unsigned int>> contigAts;
  std::vector<char> doneAts(mol.getNumAtoms(), 0);
  std::vector<char> inAllAts(mol.getNumAtoms(), 0);
  for (auto a : allAts) {
    inAllAts[a] = 1;
  }
  for (size_t i = 0; i < allAts.size(); ++i) {
    if (doneAts[allAts[i]]) {
      continue;
    }
    contigAts.push_back(std::vector<unsigned int>());
    std::list<const Atom *> toDo{mol.getAtomWithIdx(allAts[i])};
    while (!toDo.empty()) {
      auto nextAt = toDo.front();
      toDo.pop_front();
      if (!doneAts[nextAt->getIdx()]) {
        doneAts[nextAt->getIdx()] = 1;
        contigAts.back().push_back(nextAt->getIdx());
      }
      for (const auto &nbri :
           boost::make_iterator_range(mol.getAtomNeighbors(nextAt))) {
        if (inAllAts[nbri] && !doneAts[nbri]) {
          toDo.push_back(mol.getAtomWithIdx(nbri));
        }
      }
    }
    if (contigAts.back().size() < 2) {
      contigAts.pop_back();
    }
  }
  return contigAts;
}

// add to the molecule a dummy atom centred on the
// atoms passed in, with a dative bond from it to the metal atom.
void addHapticBond(RWMol &mol, unsigned int metalIdx,
                   const std::vector<unsigned int> &hapticAtoms) {
  // So there is a * in the V3000 file as the symbol for the atom.
  auto dummyAt = new QueryAtom(0);
  dummyAt->setQuery(makeAtomNullQuery());

  bool updateLabel = true;
  bool takeOwnwership = true;
  unsigned int dummyIdx = mol.addAtom(dummyAt, updateLabel, takeOwnwership);
  for (auto i = 0u; i < mol.getNumConformers(); ++i) {
    auto &conf = mol.getConformer(i);
    RDGeom::Point3D dummyPos;
    for (auto ha : hapticAtoms) {
      auto haPos = conf.getAtomPos(ha);
      dummyPos += haPos;
    }
    dummyPos /= hapticAtoms.size();
    conf.setAtomPos(dummyIdx, dummyPos);
  }
  unsigned int numbonds = mol.addBond(dummyIdx, metalIdx, Bond::DATIVE);
  auto bond = mol.getBondWithIdx(numbonds - 1);

  // Get the atom numbers for the end points.  First number is the
  // count, the rest count from 1.
  std::ostringstream oss;
  oss << "(" << hapticAtoms.size() << " ";
  for (auto ha : hapticAtoms) {
    oss << ha + 1 << " ";
  }
  std::string endpts{oss.str()};
  if (endpts.back() == ' ') {
    endpts = endpts.substr(0, endpts.length() - 1);
  }
  endpts += ")";
  bond->setProp(common_properties::_MolFileBondEndPts, endpts);
  bond->setProp<std::string>(common_properties::_MolFileBondAttach, "ALL");
}
}  // namespace

void dativeBondsToHaptic(RWMol &mol) {
  // First collect all the atoms that have a dative bond to them.
  // Assume that the ones of interest will have a metal as their
  // end atoms.
  std::map<unsigned int, std::vector<unsigned int>> dativeAtoms;
  for (const auto &b : mol.bonds()) {
    if (b->getBondType() == Bond::DATIVE) {
      auto ins = dativeAtoms.find(b->getEndAtomIdx());
      if (ins == dativeAtoms.end()) {
        dativeAtoms.insert(
            std::make_pair(b->getEndAtomIdx(),
                           std::vector<unsigned int>{b->getBeginAtomIdx()}));
      } else {
        ins->second.push_back(b->getBeginAtomIdx());
      }
    }
  }

  mol.beginBatchEdit();
  for (auto &dativeSet : dativeAtoms) {
    // Find the sets of contiguous atoms in the dativeAtoms lists.  Each one
    // will be the EndPts of a haptic bond going to the metal atom that is
    // dativeSet.first.
    auto contigAtoms = contiguousAtoms(mol, dativeSet.second);
    for (const auto &ca : contigAtoms) {
      addHapticBond(mol, dativeSet.first, ca);
      for (auto cat : ca) {
        mol.removeBond(dativeSet.first, cat);
      }
    }
  }
  mol.commitBatchEdit();
}

namespace details {
std::vector<int> hapticBondEndpoints(const Bond *bond) {
  // This would ideally use ParseV3000Array but I'm buggered if I can get
  // the linker to find it.  The issue, I think, is that it's in the
  // FileParsers library which is built after GraphMol so not available
  // to link in.  It can't be built first because it needs GraphMol.
  //      std::vector<unsigned int> oats =
  //          RDKit::SGroupParsing::ParseV3000Array<unsigned int>(endpts);
  // Returns the atom indices i.e. subtracts 1 from the numbers in the prop.
  std::vector<int> oats;
  std::string endpts;
  if (bond->getPropIfPresent(common_properties::_MolFileBondEndPts, endpts)) {
    if ('(' == endpts.front() && ')' == endpts.back()) {
      endpts = endpts.substr(1, endpts.length() - 2);
      boost::char_separator<char> sep(" ");
      boost::tokenizer<boost::char_separator<char>> tokens(endpts, sep);
      auto beg = tokens.begin();
      ++beg;
      std::transform(beg, tokens.end(), std::back_inserter(oats),
                     [](const std::string &a) { return std::stod(a) - 1; });
    }
  }
  return oats;
}
}  // end of namespace details

namespace details {
unsigned int addExplicitAttachmentPoint(RWMol &mol, unsigned int atomIdx,
                                        unsigned int val, bool addAsQuery,
                                        bool addCoords) {
  Atom *newAtom = nullptr;
  if (addAsQuery) {
    newAtom = new QueryAtom(0);
    newAtom->setQuery(RDKit::makeAtomNullQuery());
  } else {
    newAtom = new Atom(0);
  }
  newAtom->setProp(common_properties::_fromAttachPoint, val);
  bool updateLabel = false;
  bool takeOwnership = true;
  auto idx = mol.addAtom(newAtom, updateLabel, takeOwnership);
  mol.addBond(atomIdx, idx, Bond::SINGLE);
  mol.getAtomWithIdx(idx)->updatePropertyCache(false);
  if (addCoords) {
    setTerminalAtomCoords(mol, idx, atomIdx);
  }
  return idx;
}

}  // namespace details

unsigned int getAttachmentPointLabelNumber(const Atom *atom) {
  PRECONDITION(atom, "bad atom");
  if (atom->getAtomicNum() != 0 || atom->getDegree() != 1) {
    return 0;
  }
  std::string label;
  if (!atom->getPropIfPresent(common_properties::atomLabel, label) ||
      label.size() <= attachmentPointLabelPrefix.size() ||
      label.compare(0, attachmentPointLabelPrefix.size(),
                    attachmentPointLabelPrefix) != 0) {
    return 0;
  }
  // lexical_cast accepts a leading sign, so check the suffix ourselves
  const auto suffix = label.substr(attachmentPointLabelPrefix.size());
  if (suffix.find_first_not_of("0123456789") != std::string::npos) {
    return 0;
  }
  unsigned int result = 0;
  try {
    result = boost::lexical_cast<unsigned int>(suffix);
  } catch (const boost::bad_lexical_cast &) {
    return 0;
  }
  return result;
}

bool isMarkedAttachmentPoint(const Atom *atom) {
  PRECONDITION(atom, "bad atom");
  return atom->getAtomicNum() == 0 && atom->getDegree() == 1 &&
         (atom->hasProp(common_properties::_fromAttachPoint) ||
          getAttachmentPointLabelNumber(atom));
}

namespace details {

bool isAttachmentPoint(const Atom *atom, bool markedOnly) {
  PRECONDITION(atom, "bad atom");
  PRECONDITION(atom->hasOwningMol(), "atom not associated with a molecule");
  if (atom->getAtomicNum() != 0 || atom->getDegree() != 1) {
    return false;
  }
  if (markedOnly && !isMarkedAttachmentPoint(atom)) {
    return false;
  }
  // we know that the atom is degree 1
  const auto bond = *atom->getOwningMol().atomBonds(atom).begin();
  if ((bond->getBondType() != Bond::BondType::SINGLE &&
       bond->getBondType() != Bond::BondType::UNSPECIFIED) ||
      bond->getBondDir() != Bond::BondDir::NONE) {
    return false;
  }

  if (atom->hasQuery()) {
    // a * from SMARTS
    if (!atom->getQuery()->getNegation() &&
        atom->getQuery()->getDescription() == "AtomNull") {
      return true;
    }
    // a * from CXSMILES
    if (atom->getQuery()->getNegation() &&
        atom->getQuery()->getDescription() == "AtomAtomicNum" &&
        static_cast<ATOM_EQUALS_QUERY *>(atom->getQuery())->getVal() == 1) {
      return true;
    }
    return false;
  }

  return true;
}

}  // namespace details

void expandAttachmentPoints(RWMol &mol, bool addAsQueries, bool addCoords) {
  for (auto atom : mol.atoms()) {
    int value = 0;
    if (atom->getPropIfPresent(common_properties::molAttachPoint, value)) {
      std::vector<int> tgtVals;
      if (value == 1 || value == -1) {
        tgtVals.push_back(1);
      }
      if (value == 2 || value == -1) {
        tgtVals.push_back(2);
      }
      if (tgtVals.empty()) {
        BOOST_LOG(rdWarningLog)
            << "Invalid value for molAttachPoint: " << value << " on atom "
            << atom->getIdx() << ". Not expanding this attachment point."
            << std::endl;
        continue;
      }
      for (auto tval : tgtVals) {
        atom->clearProp(common_properties::molAttachPoint);
        details::addExplicitAttachmentPoint(mol, atom->getIdx(), tval,
                                            addAsQueries, addCoords);
      }
    }
  }
}

void collapseAttachmentPoints(RWMol &mol, bool markedOnly) {
  bool removedAny = false;
  std::vector<int> attachLabels(mol.getNumAtoms(), 0);

  for (auto atom : mol.atoms()) {
    if (details::isAttachmentPoint(atom, markedOnly)) {
      int value = 0;
      const bool hasNativeMarker =
          atom->getPropIfPresent(common_properties::_fromAttachPoint, value);
      if (markedOnly && (value < 0 || value > 2)) {
        BOOST_LOG(rdWarningLog)
            << "Invalid value for _fromAttachPoint: " << value << " on atom "
            << atom->getIdx() << ". Not collapsing this atom" << std::endl;
        continue;
      }
      if (markedOnly && !hasNativeMarker) {
        // _AP<n> labels identify explicit attachment points, but n is not an
        // MDL ATTCHPT position. Treat a label-only atom as position 1.
        value = 1;
      }
      if (!markedOnly && !value) {
        value = 1;
      }
      auto bond = *mol.atomBonds(atom).begin();
      if ((bond->getBondType() != Bond::BondType::SINGLE &&
           bond->getBondType() != Bond::BondType::UNSPECIFIED) ||
          bond->getBondDir() != Bond::BondDir::NONE) {
        continue;
      }
      auto oAtomIdx = bond->getOtherAtom(atom)->getIdx();
      if (attachLabels[oAtomIdx]) {
        if (attachLabels[oAtomIdx] != -1) {
          value = -1;
        } else {
          BOOST_LOG(rdWarningLog)
              << "More than two attachment points on atom " << oAtomIdx
              << ". Attachment point " << atom->getIdx()
              << " will not be collapsed." << std::endl;
          continue;
        }
      }
      if (!removedAny) {
        mol.beginBatchEdit();
        removedAny = true;
      }
      attachLabels[oAtomIdx] = value;
      mol.removeAtom(atom);
    }
  }
  // set the attachment point labels
  for (auto atom : mol.atoms()) {
    if (attachLabels[atom->getIdx()]) {
      atom->setProp(common_properties::molAttachPoint,
                    attachLabels[atom->getIdx()]);
    }
  }
  if (removedAny) {
    mol.commitBatchEdit();
  }
}
}  // end of namespace MolOps

namespace v2 {
namespace MolOps {
namespace details {
unsigned int explicitValenceWithFixedHs(const RDMol &mol,
                                        unsigned int atomIdx) {
  const AtomData &atom = mol.getAtom(atomIdx);
  return mol.getAtomValence(atomIdx, AtomEnums::NeighborType::EXPLICIT) +
         (atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0);
}
}  // namespace details

void cleanUp(RDMol &mol) { RDKit::cleanUp(mol); }

void cleanUpOrganometallics(RDMol &mol) { RDKit::cleanUpOrganometallics(mol); }

void adjustHs(RDMol &mol) { RDKit::adjustHs(mol, nullptr); }

void assignRadicals(RDMol &mol) { RDKit::assignRadicals(mol); }

void cleanupAtropisomers(RDMol &mol) {
  std::vector<AtomEnums::HybridizationType> hybs;
  RDKit::hybridizationsOf(mol, hybs);
  RDKit::cleanupAtropisomersWithHybridizations(mol, hybs);
}

void sanitizeMol(RDMol &mol) {
  unsigned int failedOp = 0;
  sanitizeMol(mol, failedOp, SanitizeFlags::SANITIZE_ALL);
}

void sanitizeMol(RDMol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  RDKit::sanitizeMol(mol, operationThatFailed, sanitizeOps);
}
}  // namespace MolOps
}  // namespace v2
}  // end of namespace RDKit
