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
#include <GraphMol/RDMol.h>

#include <vector>
#include <algorithm>

#include <RDGeneral/BoostStartInclude.h>

#include <boost/graph/connected_components.hpp>
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#include <boost/graph/johnson_all_pairs_shortest.hpp>
#include <boost/version.hpp>
#if BOOST_VERSION >= 104000
#include <boost/property_map/property_map.hpp>
#else
#include <boost/property_map.hpp>
#endif

#include <RDGeneral/BoostEndInclude.h>

#include <boost/config.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/tokenizer.hpp>
#include <Geometry/point.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/new_canon.h>
#include <GraphMol/FileParsers/MolSGroupParsing.h>
#include "Subset.h"

const int ci_LOCAL_INF = static_cast<int>(1e8);

namespace RDKit {
namespace MolOps {
namespace {
void nitrogensCleanup(RDMol &mol) {
  // conversions here:
  // - neutral 5 coordinate Ns with double bonds to Os to the
  //   zwitterionic form.  e.g.:
  //   CN(=O)=O -> C[N+](=O)[O-]
  //   and:
  //   C1=CC=CN(=O)=C1 -> C1=CC=C[N+]([O-])=C1
  // - neutral 5 coordinate Ns with triple bonds to Ns to the
  //   zwitterionic form.  e.g.:
  //   C-N=N#N -> C-N=[N+]=[N-]

  auto &atomVec = mol.getAtomDataVector();
  boost::dynamic_bitset<> nitrogensToConsider(atomVec.size());
  for (uint32_t aid = 0, numAtoms = uint32_t(atomVec.size()); aid < numAtoms;
       ++aid) {
    AtomData &atom = atomVec[aid];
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
    if (mol.calcAtomExplicitValence(aid, false) != 5) {
      continue;
    }
    nitrogensToConsider.set(aid);
    // we need to play this little aromaticity game because the
    // explicit valence code modifies its results for aromatic
    // atoms.
    auto aromHolder = atom.getIsAromatic();
    atom.setIsAromatic(false);
    bool updateNeeded = false;
    auto &bondVec = mol.getBondDataVector();
    auto [nbrBegin, nbrEnd] = mol.getAtomNeighbors(aid);
    for (auto nbrIt = nbrBegin; nbrIt != nbrEnd; ++nbrIt) {
      uint32_t nbrIdx = *nbrIt;
      AtomData &nbr = atomVec[nbrIdx];
      if (nbr.getAtomicNum() == 8 && nbr.getFormalCharge() == 0) {
        uint32_t bondIdx = mol.getBondIndexBetweenAtoms(aid, nbrIdx);
        BondData &bond = bondVec[bondIdx];
        if (bond.getBondType() == BondEnums::BondType::DOUBLE) {
          // here's the double bonded oxygen
          bond.setBondType(BondEnums::BondType::SINGLE);
          atom.setFormalCharge(1);
          nbr.setFormalCharge(-1);
          updateNeeded = true;
          break;
        }
      }
    }
    // force a recalculation of the explicit valence if we changed anything
    atom.setIsAromatic(aromHolder);
    if (updateNeeded) {
      mol.calcAtomExplicitValence(aid, false);
    }
  }

  // now repeat for the weird N#N case:
  auto &bondVec = mol.getBondDataVector();
  for (auto aid = nitrogensToConsider.find_first();
       aid != boost::dynamic_bitset<>::npos;
       aid = nitrogensToConsider.find_next(aid)) {
    AtomData &atom = atomVec[aid];
    auto aromHolder = atom.getIsAromatic();
    atom.setIsAromatic(false);
    bool updateNeeded = false;
    auto [nbrBegin, nbrEnd] = mol.getAtomNeighbors(uint32_t(aid));
    for (auto nbrIt = nbrBegin; nbrIt != nbrEnd; ++nbrIt) {
      uint32_t nbrIdx = *nbrIt;
      AtomData &nbr = atomVec[nbrIdx];
      if (nbr.getAtomicNum() == 7 && nbr.getFormalCharge() == 0) {
        uint32_t bondIdx =
            mol.getBondIndexBetweenAtoms(uint32_t(aid), nbrIdx);
        BondData &bond = bondVec[bondIdx];
        if (bond.getBondType() == BondEnums::BondType::TRIPLE) {
          // here's the triple bonded nitrogen
          bond.setBondType(BondEnums::BondType::DOUBLE);
          atom.setFormalCharge(1);
          nbr.setFormalCharge(-1);
          updateNeeded = true;
          break;
        }
      }
    }
    // force a recalculation of the explicit valence here
    atom.setIsAromatic(aromHolder);
    if (updateNeeded) {
      mol.calcAtomExplicitValence(uint32_t(aid), false);
    }
  }
}

void phosphorusCleanup(RDMol &mol, atomindex_t aid) {
  // conversions here:
  // - neutral 5 coordinate Ps with one double bonds to an Os
  //   and one to a C or N to the zwitterionic form.  e.g.:
  //   C=P(=O)X -> C=[P+]([O-])X
  auto &atomVec = mol.getAtomDataVector();
  auto &bondVec = mol.getBondDataVector();
  AtomData &atom = atomVec[aid];

  // we only want to do neutrals
  if (atom.getFormalCharge()) {
    return;
  }

  // NOTE that we are calling calcExplicitValence() here, we do
  // this because we cannot be sure that it has already been
  // called on the atom (cleanUp() gets called pretty early in
  // the sanitization process):
  if (mol.calcAtomExplicitValence(aid, false) == 5 &&
      mol.getAtomDegree(aid) == 3) {
    uint32_t dblToO = std::numeric_limits<uint32_t>::max();
    atomindex_t oAtomIdx = atomindex_t(-1);
    bool hasDoubleToCorN = false;
    auto [nbrBegin, nbrEnd] = mol.getAtomNeighbors(aid);
    for (auto nbrIt = nbrBegin; nbrIt != nbrEnd; ++nbrIt) {
      uint32_t nbrIdx = *nbrIt;
      const AtomData &nbr = atomVec[nbrIdx];
      uint32_t bondIdx = mol.getBondIndexBetweenAtoms(aid, nbrIdx);
      const BondData &bond = bondVec[bondIdx];
      if (nbr.getAtomicNum() == 8 && nbr.getFormalCharge() == 0 &&
          bond.getBondType() == BondEnums::BondType::DOUBLE) {
        // here's the double bonded oxygen
        dblToO = bondIdx;
        oAtomIdx = atomindex_t(nbrIdx);
      } else if ((nbr.getAtomicNum() == 6 || nbr.getAtomicNum() == 7) &&
                 mol.getAtomDegree(nbrIdx) >= 2 &&
                 bond.getBondType() == BondEnums::BondType::DOUBLE) {
        hasDoubleToCorN = true;
      }
    }
    if (hasDoubleToCorN && dblToO != std::numeric_limits<uint32_t>::max()) {
      TEST_ASSERT(oAtomIdx != atomindex_t(-1));
      atomVec[oAtomIdx].setFormalCharge(-1);
      bondVec[dblToO].setBondType(BondEnums::BondType::SINGLE);
      atom.setFormalCharge(1);
    }
  }
  // force a recalculation of the explicit valence here
  mol.calcAtomExplicitValence(aid, false);
}

void halogenCleanup(RDMol &mol, atomindex_t aid) {
  // Conversions done:
  //    X(=O)(=O)(=O)O -> [X+3]([O-])([O-])([O-])O
  //    X(=O)(=O)O -> [X+2]([O-])([O-])O
  //    X(=O)O -> [X+]([O-])O
  auto &atomVec = mol.getAtomDataVector();
  auto &bondVec = mol.getBondDataVector();
  AtomData &atom = atomVec[aid];
  int ev = mol.calcAtomExplicitValence(aid, false);
  if (atom.getFormalCharge() == 0 && (ev == 7 || ev == 5 || ev == 3)) {
    bool neighborsAllO = true;
    auto [nbrBegin, nbrEnd] = mol.getAtomNeighbors(aid);
    for (auto nbrIt = nbrBegin; nbrIt != nbrEnd; ++nbrIt) {
      if (atomVec[*nbrIt].getAtomicNum() != 8) {
        neighborsAllO = false;
        break;
      }
    }
    if (neighborsAllO) {
      int formalCharge = 0;
      auto [bondBegin, bondEnd] = mol.getAtomBonds(aid);
      for (auto bondIt = bondBegin; bondIt != bondEnd; ++bondIt) {
        BondData &bond = bondVec[*bondIt];
        if (bond.getBondType() == BondEnums::BondType::DOUBLE) {
          bond.setBondType(BondEnums::BondType::SINGLE);
          atomindex_t otherIdx = bond.getOtherAtomIdx(aid);
          formalCharge++;
          atomVec[otherIdx].setFormalCharge(-1);
          mol.calcAtomExplicitValence(otherIdx, false);
        }
      }
      atom.setFormalCharge(formalCharge);
      mol.calcAtomExplicitValence(aid, false);
    }
  }
}

bool isHypervalentNonMetal(RDMolAtom &rdatom) {
  if (QueryOps::isMetal(rdatom)) {
    return false;
  }
  auto &rdmol = rdatom.mol();
  auto &atom = rdatom.data();
  rdmol.updateAtomPropertyCache(rdatom.index(), false);
  int ev = atom.getValence(AtomData::ValenceType::EXPLICIT);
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
  if (maxV > 0 &&
      (ev > maxV || (ev == maxV && atom.getIsAromatic() &&
                     rdmol.getAtomTotalDegree(rdatom.index()) == 4))) {
    return true;
  }

  return false;
}

int numDativeBonds(const RDMolAtom &atom) {
  int numDatives = 0;
  auto &mol = atom.mol();
  for (auto bond : mol.atomBonds(atom.index())) {
    if (bond.data().getBondType() == BondEnums::BondType::DATIVE ||
        bond.data().getBondType() == BondEnums::BondType::DATIVEONE ||
        bond.data().getBondType() == BondEnums::BondType::DATIVEL ||
        bond.data().getBondType() == BondEnums::BondType::DATIVER) {
      ++numDatives;
    }
  }
  return numDatives;
}

// Returns true if the atom shouldn't do dative bonds.
bool noDative(const AtomData &a) {
  static const std::set<int> noD{1, 2, 9, 10};
  return (noD.find(a.getAtomicNum()) != noD.end());
};

void metalBondCleanup(RDMol &mol, atomindex_t atomIdx,
                      const std::vector<unsigned int> &ranks) {
  // The IUPAC recommendation for ligand->metal coordination bonds is that
  // they be single.  This upsets the RDKit valence model, as seen in
  // CHEBI:26355, heme b.  If the valence of a non-metal atom is above the
  // maximum in the RDKit model, and there are single bonds from it to metal
  // change those bonds to atom->metal dative.
  // If the atom is bonded to more than 1 metal atom, choose the one
  // with the fewer dative bonds incident on it, with the canonical
  // rank of the atoms as a tie-breaker.
  RDMolAtom atom(&mol, atomIdx);
  if (isHypervalentNonMetal(atom) && !noDative(atom.data())) {
    std::vector<RDMolAtom> metals;
    // see if there are any metals bonded to it by a single bond
    for (auto bond : mol.atomBonds(atom.index())) {
      if (bond.data().getBondType() == BondEnums::BondType::SINGLE) {
        auto otherAtom =
            RDMolAtom(&mol, bond.data().getOtherAtomIdx(atom.index()));
        if (QueryOps::isMetal(otherAtom)) {
          metals.push_back(otherAtom);
        }
      }
    }
    if (!metals.empty()) {
      std::sort(metals.begin(), metals.end(),
                [&](const RDMolAtom &a1, const RDMolAtom &a2) -> bool {
                  int nda1 = numDativeBonds(a1);
                  int nda2 = numDativeBonds(a2);
                  if (nda1 == nda2) {
                    return ranks[a1.index()] > ranks[a2.index()];
                  } else {
                    return nda1 < nda2;
                  }
                });
      auto bondIdx =
          mol.getBondIndexBetweenAtoms(atom.index(), metals.front().index());
      if (bondIdx != std::numeric_limits<std::uint32_t>::max()) {
        auto &bond = mol.getBondDataVector()[bondIdx];
        bond.setBondType(BondEnums::BondType::DATIVE);
        bond.setBeginAtomIdx(atom.index());
        bond.setEndAtomIdx(metals.front().index());
      }
    }
  }
}
}  // namespace

void cleanUp(RDMol &mol) {
  nitrogensCleanup(mol);
  auto &atomVec = mol.getAtomDataVector();
  for (uint32_t aid = 0, numAtoms = uint32_t(atomVec.size()); aid < numAtoms;
       ++aid) {
    switch (atomVec[aid].getAtomicNum()) {
      case 15:
        phosphorusCleanup(mol, aid);
        break;
      case 17:
      case 35:
      case 53:
        halogenCleanup(mol, aid);
        break;
    }
  }
}

void cleanUp(RWMol &mol) { cleanUp(mol.asRDMol()); }

void cleanUpOrganometallics(RDMol &mol) {
  // At present all this does is look for single bonds between
  // non-metals and metals where the non-metal exceeds one of
  // its normal valence states, and replaces that bond with
  // a dative one from the non-metal to the metal.
  //
  // The outer iteration is pure flat-array work; we only bridge to the
  // compat ROMol when needsFixing is true, because the canonical
  // ranking module (Canon::rankMolAtoms) is still ROMol-shaped (deferred
  // port; see EDGE_CASES.md). For inputs without metals (the canonical
  // bench set), this function never allocates compat data.
  bool needsFixing = false;
  for (auto atom : mol.atoms()) {
    if (isHypervalentNonMetal(atom) && !noDative(atom.data())) {
      // see if there are any metals bonded to it by a single bond
      for (auto bond : mol.atomBonds(atom.index())) {
        if (bond.data().getBondType() == BondEnums::BondType::SINGLE &&
            QueryOps::isMetal(
                RDMolAtom(&mol, bond.data().getOtherAtomIdx(atom.index())))) {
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
  std::vector<unsigned int> ranks(mol.getNumAtoms());
  // Canon::rankMolAtoms takes ROMol; the canonical ranking module is the
  // deferred Canon port. Bridge only on the actually-organometallic path.
  RDKit::Canon::rankMolAtoms(mol.asROMol(), ranks);
  std::vector<std::pair<int, int>> atom_ranks;
  for (size_t i = 0; i < ranks.size(); ++i) {
    atom_ranks.push_back(std::make_pair(i, ranks[i]));
  }
  std::sort(atom_ranks.begin(), atom_ranks.end(),
            [](const std::pair<int, int> &p1, std::pair<int, int> &p2) -> bool {
              return p1.second < p2.second;
            });
  for (auto ar : atom_ranks) {
    metalBondCleanup(mol, ar.first, ranks);
  }
}

void cleanUpOrganometallics(RWMol &mol) {
  cleanUpOrganometallics(mol.asRDMol());
}

void adjustHs(RDMol &mol) {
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
  auto &atomVec = mol.getAtomDataVector();
  for (uint32_t atomIdx = 0, numAtoms = uint32_t(atomVec.size());
       atomIdx < numAtoms; ++atomIdx) {
    AtomData &atom = atomVec[atomIdx];
    int origImplicitV = atom.getValence(AtomData::ValenceType::IMPLICIT);
    mol.calcAtomExplicitValence(atomIdx, false);
    int origExplicitV = atom.getNumExplicitHs();

    int newImplicitV = mol.calcAtomImplicitValence(atomIdx, false);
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
    //    and find those that have lost implicit H; we'll add those
    //    back as explicit Hs.
    //
    //    <phew> that takes way longer to comment than it does to
    //    write:
    if (newImplicitV < origImplicitV) {
      atom.setNumExplicitHs(origExplicitV + (origImplicitV - newImplicitV));
      mol.calcAtomExplicitValence(atomIdx, false);
    }
  }
}

void adjustHs(RWMol &mol) { adjustHs(mol.asRDMol()); }

void assignRadicals(RDMol &mol) {
  auto &atomVec = mol.getAtomDataVector();
  for (uint32_t atomIdx = 0, numAtoms = uint32_t(atomVec.size());
       atomIdx < numAtoms; ++atomIdx) {
    AtomData &atom = atomVec[atomIdx];
    // we only automatically assign radicals to atoms that
    // don't have implicit Hs:
    if (!atom.getNoImplicit() || !atom.getAtomicNum()) {
      continue;
    }
    const auto &valens =
        PeriodicTable::getTable()->getValenceList(atom.getAtomicNum());
    int chg = atom.getFormalCharge();
    int nOuter =
        PeriodicTable::getTable()->getNouterElecs(atom.getAtomicNum());
    if (valens.size() != 1 || valens[0] != -1) {
      double accum = 0.0;
      const auto &bondVec = mol.getBondDataVector();
      auto [beg, end] = mol.getAtomBonds(atomIdx);
      for (; beg != end; ++beg) {
        accum += bondVec[*beg].getValenceContrib(atomIdx);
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
        const INT_VECT &valensInner =
            PeriodicTable::getTable()->getValenceList(atom.getAtomicNum());
        if (valensInner.size() > 1) {
          for (auto val : valensInner) {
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
      if (mol.getAtomDegree(atomIdx) > 0) {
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
              << "Unusual charge on atom " << atomIdx
              << " number of radical electrons set to zero" << std::endl;
        }
        atom.setNumRadicalElectrons(nValence % 2);
      }
    }
  }
}

void assignRadicals(RWMol &mol) { assignRadicals(mol.asRDMol()); }
