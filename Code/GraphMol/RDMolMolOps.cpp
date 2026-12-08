//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDMolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/new_canon.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <set>
#include <span>
#include <utility>
#include <vector>

namespace RDKit {
namespace v2 {
namespace {
using AtomEnums::NeighborType;
using BondEnums::BondType;

constexpr uint32_t noBond = std::numeric_limits<uint32_t>::max();

std::span<const uint32_t> atomNeighbors(const RDMol &mol, uint32_t atomIdx) {
  auto [begin, end] = mol.getAtomNeighbors(atomIdx);
  return {begin, end};
}

std::span<const uint32_t> atomBonds(const RDMol &mol, uint32_t atomIdx) {
  auto [begin, end] = mol.getAtomBonds(atomIdx);
  return {begin, end};
}

//! Counts the atom's neighbors in the graph, as v1's Atom::getDegree does.
unsigned int graphDegree(const RDMol &mol, uint32_t atomIdx) {
  return mol.getAtomDegree(atomIdx, NeighborType::EXPLICIT);
}

//! Recalculates the atom's explicit valence and returns it with any fixed
//! hydrogen count, as v1's Atom::calcExplicitValence does.
unsigned int calcExplicitValenceWithFixedHs(RDMol &mol, uint32_t atomIdx) {
  mol.calcAtomExplicitValence(atomIdx, false);
  return MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
}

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

  boost::dynamic_bitset<> nitrogensToConsider(mol.getNumAtoms());
  for (uint32_t aid = 0; aid < mol.getNumAtoms(); ++aid) {
    AtomData &atom = mol.getAtom(aid);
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
    if (calcExplicitValenceWithFixedHs(mol, aid) != 5) {
      continue;
    }
    nitrogensToConsider.set(aid);
    // we need to play this little aromaticity game because the
    // explicit valence code modifies its results for aromatic
    // atoms.
    auto aromHolder = atom.getIsAromatic();
    atom.setIsAromatic(false);
    bool updateNeeded = false;
    for (const auto nbrIdx : atomNeighbors(mol, aid)) {
      AtomData &nbr = mol.getAtom(nbrIdx);
      BondData &bond = mol.getBond(mol.getBondIndexBetweenAtoms(aid, nbrIdx));
      if (nbr.getAtomicNum() == 8 && nbr.getFormalCharge() == 0 &&
          bond.getBondType() == BondType::DOUBLE) {
        // here's the double bonded oxygen
        bond.setBondType(BondType::SINGLE);
        atom.setFormalCharge(1);
        nbr.setFormalCharge(-1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence if we changed anything
    atom.setIsAromatic(aromHolder);
    if (updateNeeded) {
      mol.calcAtomExplicitValence(aid, false);
    }
  }

  // now repeat for the weird N#N case:
  for (auto aid = nitrogensToConsider.find_first();
       aid != boost::dynamic_bitset<>::npos;
       aid = nitrogensToConsider.find_next(aid)) {
    const auto atomIdx = uint32_t(aid);
    AtomData &atom = mol.getAtom(atomIdx);
    auto aromHolder = atom.getIsAromatic();
    atom.setIsAromatic(false);
    bool updateNeeded = false;
    for (const auto nbrIdx : atomNeighbors(mol, atomIdx)) {
      AtomData &nbr = mol.getAtom(nbrIdx);
      BondData &bond =
          mol.getBond(mol.getBondIndexBetweenAtoms(atomIdx, nbrIdx));
      if (nbr.getAtomicNum() == 7 && nbr.getFormalCharge() == 0 &&
          bond.getBondType() == BondType::TRIPLE) {
        // here's the triple bonded nitrogen
        bond.setBondType(BondType::DOUBLE);
        atom.setFormalCharge(1);
        nbr.setFormalCharge(-1);
        updateNeeded = true;
        break;
      }
    }
    // force a recalculation of the explicit valence here
    atom.setIsAromatic(aromHolder);
    if (updateNeeded) {
      mol.calcAtomExplicitValence(atomIdx, false);
    }
  }
}

void phosphorusCleanup(RDMol &mol, uint32_t aid) {
  // conversions here:
  // - neutral 5 coordinate Ps with one double bonds to an Os
  //   and one to a C or N to the zwitterionic form.  e.g.:
  //   C=P(=O)X -> C=[P+]([O-])X
  AtomData &atom = mol.getAtom(aid);

  // we only want to do neutrals
  if (atom.getFormalCharge()) {
    return;
  }

  // NOTE that we are calling calcExplicitValence() here, we do
  // this because we cannot be sure that it has already been
  // called on the atom (cleanUp() gets called pretty early in
  // the sanitization process):
  if (calcExplicitValenceWithFixedHs(mol, aid) == 5 &&
      graphDegree(mol, aid) == 3) {
    uint32_t dblToO = noBond;
    uint32_t oAtomIdx = 0;
    bool hasDoubleToCorN = false;
    for (const auto nbrIdx : atomNeighbors(mol, aid)) {
      const AtomData &nbr = mol.getAtom(nbrIdx);
      const uint32_t bondIdx = mol.getBondIndexBetweenAtoms(aid, nbrIdx);
      const BondData &bond = mol.getBond(bondIdx);
      if (nbr.getAtomicNum() == 8 && nbr.getFormalCharge() == 0 &&
          bond.getBondType() == BondType::DOUBLE) {
        // here's the double bonded oxygen
        dblToO = bondIdx;
        oAtomIdx = nbrIdx;
      } else if ((nbr.getAtomicNum() == 6 || nbr.getAtomicNum() == 7) &&
                 graphDegree(mol, nbrIdx) >= 2 &&
                 bond.getBondType() == BondType::DOUBLE) {
        hasDoubleToCorN = true;
      }
    }
    if (hasDoubleToCorN && dblToO != noBond) {
      mol.getAtom(oAtomIdx).setFormalCharge(-1);
      mol.getBond(dblToO).setBondType(BondType::SINGLE);
      atom.setFormalCharge(1);
    }
  }
  // force a recalculation of the explicit valence here
  mol.calcAtomExplicitValence(aid, false);
}

void halogenCleanup(RDMol &mol, uint32_t aid) {
  // Conversions done:
  //    X(=O)(=O)(=O)O -> [X+3]([O-])([O-])([O-])O
  //    X(=O)(=O)O -> [X+2]([O-])([O-])O
  //    X(=O)O -> [X+]([O-])O
  AtomData &atom = mol.getAtom(aid);
  const auto ev = calcExplicitValenceWithFixedHs(mol, aid);
  if (atom.getFormalCharge() == 0 && (ev == 7 || ev == 5 || ev == 3)) {
    const auto neighbors = atomNeighbors(mol, aid);
    const bool neighborsAllO =
        std::ranges::all_of(neighbors, [&mol](uint32_t nbrIdx) {
          return mol.getAtom(nbrIdx).getAtomicNum() == 8;
        });
    if (neighborsAllO) {
      int formalCharge = 0;
      for (const auto bondIdx : atomBonds(mol, aid)) {
        BondData &bond = mol.getBond(bondIdx);
        if (bond.getBondType() == BondType::DOUBLE) {
          bond.setBondType(BondType::SINGLE);
          const auto otherIdx = bond.getOtherAtomIdx(aid);
          formalCharge++;
          mol.getAtom(otherIdx).setFormalCharge(-1);
          mol.calcAtomExplicitValence(otherIdx, false);
        }
      }
      atom.setFormalCharge(formalCharge);
      mol.calcAtomExplicitValence(aid, false);
    }
  }
}

bool isHypervalentNonMetal(RDMol &mol, uint32_t atomIdx) {
  const AtomData &atom = mol.getAtom(atomIdx);
  if (QueryOps::isMetal(atom)) {
    return false;
  }
  mol.updateAtomPropertyCache(atomIdx, false);
  const int ev = MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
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
  return maxV > 0 && (ev > maxV || (ev == maxV && atom.getIsAromatic() &&
                                    mol.getAtomDegree(atomIdx) == 4));
}

int numDativeBonds(const RDMol &mol, uint32_t atomIdx) {
  return int(std::ranges::count_if(
      atomBonds(mol, atomIdx), [&mol](uint32_t bondIdx) {
        const auto bondType = mol.getBond(bondIdx).getBondType();
        return bondType == BondType::DATIVE ||
               bondType == BondType::DATIVEONE ||
               bondType == BondType::DATIVEL || bondType == BondType::DATIVER;
      }));
}

// Returns true if the atom shouldn't do dative bonds.
bool noDative(const AtomData &a) {
  static const std::set<int> noD{1, 2, 9, 10};
  return (noD.find(a.getAtomicNum()) != noD.end());
}

//! Returns the metals bonded to the atom by single bonds.
std::vector<uint32_t> singleBondedMetals(const RDMol &mol, uint32_t atomIdx) {
  std::vector<uint32_t> metals;
  for (const auto bondIdx : atomBonds(mol, atomIdx)) {
    const BondData &bond = mol.getBond(bondIdx);
    const auto otherIdx = bond.getOtherAtomIdx(atomIdx);
    if (bond.getBondType() == BondType::SINGLE &&
        QueryOps::isMetal(mol.getAtom(otherIdx))) {
      metals.push_back(otherIdx);
    }
  }
  return metals;
}

void metalBondCleanup(RDMol &mol, uint32_t atomIdx,
                      const std::vector<unsigned int> &ranks) {
  // The IUPAC recommendation for ligand->metal coordination bonds is that
  // they be single.  This upsets the RDKit valence model, as seen in
  // CHEBI:26355, heme b.  If the valence of a non-metal atom is above the
  // maximum in the RDKit model, and there are single bonds from it to metal
  // change those bonds to atom->metal dative.
  // If the atom is bonded to more than 1 metal atom, choose the one
  // with the fewer dative bonds incident on it, with the canonical
  // rank of the atoms as a tie-breaker.
  if (!isHypervalentNonMetal(mol, atomIdx) || noDative(mol.getAtom(atomIdx))) {
    return;
  }
  auto metals = singleBondedMetals(mol, atomIdx);
  if (metals.empty()) {
    return;
  }
  std::ranges::sort(metals, [&](uint32_t a1, uint32_t a2) -> bool {
    int nda1 = numDativeBonds(mol, a1);
    int nda2 = numDativeBonds(mol, a2);
    if (nda1 == nda2) {
      return ranks[a1] > ranks[a2];
    } else {
      return nda1 < nda2;
    }
  });
  BondData &bond =
      mol.getBond(mol.getBondIndexBetweenAtoms(atomIdx, metals.front()));
  bond.setBondType(BondType::DATIVE);
  bond.setBeginAtomIdx(atomIdx);
  bond.setEndAtomIdx(metals.front());
}
}  // namespace

namespace MolOps {
namespace details {
unsigned int explicitValenceWithFixedHs(const RDMol &mol,
                                        unsigned int atomIdx) {
  const AtomData &atom = mol.getAtom(atomIdx);
  return mol.getAtomValence(atomIdx, NeighborType::EXPLICIT) +
         (atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0);
}
}  // namespace details

void cleanUp(RDMol &mol) {
  nitrogensCleanup(mol);
  for (uint32_t aid = 0; aid < mol.getNumAtoms(); ++aid) {
    switch (mol.getAtom(aid).getAtomicNum()) {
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

void cleanUpOrganometallics(RDMol &mol) {
  // At present all this does is look for single bonds between
  // non-metals and metals where the non-metal exceeds one of
  // its normal valence states, and replaces that bond with
  // a dative one from the non-metal to the metal.
  bool needsFixing = false;
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    if (isHypervalentNonMetal(mol, atomIdx) &&
        !noDative(mol.getAtom(atomIdx)) &&
        !singleBondedMetals(mol, atomIdx).empty()) {
      needsFixing = true;
      break;
    }
  }
  if (!needsFixing) {
    return;
  }

  mol.updatePropertyCache(false);
  // Canonical ranking is not ported, so v1 ranks a copy of the molecule.
  std::vector<unsigned int> ranks(mol.getNumAtoms());
  RDKit::Canon::rankMolAtoms(toRWMol(mol), ranks);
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

namespace {
//! Runs adjustHs on the atoms in \c atomsToAdjust, or on every atom when it
//! is null.
void adjustHs(RDMol &mol, const boost::dynamic_bitset<> *atomsToAdjust) {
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
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    if (atomsToAdjust && !(*atomsToAdjust)[atomIdx]) {
      continue;
    }
    AtomData &atom = mol.getAtom(atomIdx);
    const auto origImplicitHs = atom.getNumImplicitHs();
    mol.calcAtomExplicitValence(atomIdx, false);
    const auto newImplicitHs = mol.calcAtomImplicitValence(atomIdx, false);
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
    //    and find those that have lost implicit H; we fix their
    //    counts at the old values.
    if (newImplicitHs < origImplicitHs) {
      atom.setNumImplicitHs(origImplicitHs);
      mol.calcAtomExplicitValence(atomIdx, false);
    }
  }
}

//! Adds the aromatic atoms, and the atoms of aromatic bonds, to
//! \c atomsToAdjust.
void includeAromaticAtoms(const RDMol &mol,
                          boost::dynamic_bitset<> &atomsToAdjust) {
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    if (mol.getAtom(atomIdx).getIsAromatic()) {
      atomsToAdjust[atomIdx] = 1;
    }
  }
  for (uint32_t bondIdx = 0; bondIdx < mol.getNumBonds(); ++bondIdx) {
    const BondData &bond = mol.getBond(bondIdx);
    if (bond.getIsAromatic()) {
      atomsToAdjust[bond.getBeginAtomIdx()] = 1;
      atomsToAdjust[bond.getEndAtomIdx()] = 1;
    }
  }
}
}  // namespace

void adjustHs(RDMol &mol) { adjustHs(mol, nullptr); }

void assignRadicals(RDMol &mol) {
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    AtomData &atom = mol.getAtom(atomIdx);
    // we only automatically assign radicals to atoms with a fixed
    // hydrogen count, which v1 marks noImplicit:
    if (!atom.getImplicitHsFixed() || !atom.getAtomicNum()) {
      continue;
    }
    const auto &valens =
        PeriodicTable::getTable()->getValenceList(atom.getAtomicNum());
    int chg = atom.getFormalCharge();
    int nOuter =
        PeriodicTable::getTable()->getNouterElecs(atom.getAtomicNum());
    if (valens.size() != 1 || valens[0] != -1) {
      double accum = 0.0;
      for (const auto bondIdx : atomBonds(mol, atomIdx)) {
        accum += mol.getBond(bondIdx).getValenceContrib(atomIdx);
      }
      accum += atom.getNumImplicitHs();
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
      if (graphDegree(mol, atomIdx) > 0) {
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

namespace {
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
void kekulizeForSanitize(RDMol &mol) {
  if (!KekulizeIfPossible(mol, true, false)) {
    Kekulize(mol, true, true);
  }
}
}  // namespace

void sanitizeMol(RDMol &mol) {
  unsigned int failedOp = 0;
  sanitizeMol(mol, failedOp, SanitizeFlags::SANITIZE_ALL);
}

void sanitizeMol(RDMol &mol, unsigned int &operationThatFailed,
                 unsigned int sanitizeOps) {
  // clear out any cached properties
  mol.clearComputedProps();

  operationThatFailed = SanitizeFlags::SANITIZE_CLEANUP;
  if (sanitizeOps & operationThatFailed) {
    // clean up things like nitro groups
    cleanUp(mol);
  }

  // fix things like non-metal to metal bonds that should be dative.
  operationThatFailed = SanitizeFlags::SANITIZE_CLEANUP_ORGANOMETALLICS;
  if (sanitizeOps & operationThatFailed) {
    cleanUpOrganometallics(mol);
  }

  // update computed properties on atoms and bonds:
  operationThatFailed = SanitizeFlags::SANITIZE_PROPERTIES;
  if (sanitizeOps & operationThatFailed) {
    mol.updatePropertyCache(true);
  } else {
    mol.updatePropertyCache(false);
  }

  const bool trackAromaticAtomsForAdjustHs =
      (sanitizeOps & SanitizeFlags::SANITIZE_ADJUSTHS) &&
      (sanitizeOps & (SanitizeFlags::SANITIZE_KEKULIZE |
                      SanitizeFlags::SANITIZE_SETAROMATICITY));
  boost::dynamic_bitset<> atomsToAdjustHs(
      trackAromaticAtomsForAdjustHs ? mol.getNumAtoms() : 0);
  if (trackAromaticAtomsForAdjustHs) {
    includeAromaticAtoms(mol, atomsToAdjustHs);
  }

  // kekulizations
  operationThatFailed = SanitizeFlags::SANITIZE_KEKULIZE;
  if (sanitizeOps & operationThatFailed) {
    kekulizeForSanitize(mol);
  }

  operationThatFailed = SanitizeFlags::SANITIZE_SYMMRINGS;
  if (sanitizeOps & operationThatFailed) {
    bool recalcSSSR = false;
    symmetrizeSSSR(mol, SymmetrizeSSSRAlgorithm::DEFAULT, recalcSSSR);
  }

  // look for radicals:
  // We do this now because we need to know
  // that the N in [N]1C=CC=C1 has a radical
  // before we move into setAromaticity().
  // It's important that this happen post-Kekulization
  // because there's no way of telling what to do
  // with the same molecule if it's in the form
  // [n]1cccc1
  operationThatFailed = SanitizeFlags::SANITIZE_FINDRADICALS;
  if (sanitizeOps & operationThatFailed) {
    assignRadicals(mol);
  }

  // then do aromaticity perception
  operationThatFailed = SanitizeFlags::SANITIZE_SETAROMATICITY;
  if (sanitizeOps & operationThatFailed) {
    setAromaticity(mol);
    if (trackAromaticAtomsForAdjustHs) {
      includeAromaticAtoms(mol, atomsToAdjustHs);
    }
  }

  // set conjugation
  operationThatFailed = SanitizeFlags::SANITIZE_SETCONJUGATION;
  if (sanitizeOps & operationThatFailed) {
    setConjugation(mol);
  }

  // set hybridization
  operationThatFailed = SanitizeFlags::SANITIZE_SETHYBRIDIZATION;
  if (sanitizeOps & operationThatFailed) {
    setHybridization(mol);
  }

  operationThatFailed = SanitizeFlags::SANITIZE_CLEANUPATROPISOMERS;
  if (sanitizeOps & operationThatFailed) {
    cleanupAtropisomers(mol);
  }

  // remove bogus chirality specs:
  operationThatFailed = SanitizeFlags::SANITIZE_CLEANUPCHIRALITY;
  if (sanitizeOps & operationThatFailed) {
    cleanupChirality(mol);
  }

  // adjust Hydrogen counts:
  operationThatFailed = SanitizeFlags::SANITIZE_ADJUSTHS;
  if (sanitizeOps & operationThatFailed) {
    if (trackAromaticAtomsForAdjustHs) {
      adjustHs(mol, &atomsToAdjustHs);
    } else {
      adjustHs(mol);
    }
  }

  // now that everything has been cleaned up, go through and check/update the
  // computed valences on atoms and bonds one more time
  operationThatFailed = SanitizeFlags::SANITIZE_PROPERTIES;
  if (sanitizeOps & operationThatFailed) {
    mol.updatePropertyCache(true);
  }
  operationThatFailed = 0;
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
