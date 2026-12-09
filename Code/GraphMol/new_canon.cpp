//
//  Copyright (C) 2014 Greg Landrum
//  Adapted from pseudo-code from Roger Sayle
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include "new_canon.h"
#include <GraphMol/MolAccess.h>
#include <GraphMol/Shared/NewCanon.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/Atropisomers.h>
#include <algorithm>
#include <cstring>
#include <cassert>
#include <vector>
// #define VERBOSE_CANON 1

namespace RDKit {
namespace Canon {

namespace {
void flipIfNeeded(Bond::BondStereo &st1,
                  const canon_atom *const *controllingAtoms) {
  if (st1 != Bond::STEREOCIS && st1 != Bond::STEREOTRANS) {
    return;
  }
  CHECK_INVARIANT(controllingAtoms[0], "missing controlling atom");
  CHECK_INVARIANT(controllingAtoms[2], "missing controlling atom");
  if ((controllingAtoms[1] &&
       controllingAtoms[1]->index == controllingAtoms[0]->index) ||
      (controllingAtoms[3] &&
       controllingAtoms[3]->index == controllingAtoms[2]->index)) {
    // The current partition can't choose a reference on this end yet.
    st1 = Bond::STEREONONE;
    return;
  }
  bool flip = false;
  if (controllingAtoms[1] &&
      controllingAtoms[1]->index > controllingAtoms[0]->index) {
    flip = !flip;
  }
  if (controllingAtoms[3] &&
      controllingAtoms[3]->index > controllingAtoms[2]->index) {
    flip = !flip;
  }
  if (flip) {
    if (st1 == Bond::BondStereo::STEREOCIS) {
      st1 = Bond::BondStereo::STEREOTRANS;
    } else if (st1 == Bond::BondStereo::STEREOTRANS) {
      st1 = Bond::BondStereo::STEREOCIS;
    }
  }
}
}  // namespace

int bondholder::compareStereo(const bondholder &o) const {
  auto st1 = stype;
  auto st2 = o.stype;
  if (st1 == Bond::BondStereo::STEREONONE) {
    if (st2 == Bond::BondStereo::STEREONONE) {
      return 0;
    } else {
      return -1;
    }
  }
  if (st2 == Bond::BondStereo::STEREONONE) {
    return 1;
  }
  if (st1 == Bond::BondStereo::STEREOANY) {
    if (st2 == Bond::BondStereo::STEREOANY) {
      return 0;
    } else {
      return -1;
    }
  }
  if (st2 == Bond::BondStereo::STEREOANY) {
    return 1;
  }
  // we have some kind of specified stereo on both bonds, work is required

  // if both have absolute stereo labels we can compare them directly
  if ((st1 == Bond::BondStereo::STEREOE || st1 == Bond::BondStereo::STEREOZ) &&
      (st2 == Bond::BondStereo::STEREOE || st2 == Bond::BondStereo::STEREOZ)) {
    if (st1 < st2) {
      return -1;
    } else if (st1 > st2) {
      return 1;
    }
    return 0;
  }

  // check to see if we need to flip the controlling atoms due to atom ranks
  flipIfNeeded(st1, controllingAtoms);
  flipIfNeeded(st2, o.controllingAtoms);
  if (st1 < st2) {
    return -1;
  } else if (st1 > st2) {
    return 1;
  }
  return 0;
}

void CreateSinglePartition(unsigned int nAtoms, std::vector<int> &order,
                           std::vector<int> &count, canon_atom *atoms) {
  PRECONDITION(!order.empty(), "order should not be empty");
  PRECONDITION(!count.empty(), "count should not be empty");
  PRECONDITION(atoms, "bad pointer");

  for (unsigned int i = 0; i < nAtoms; i++) {
    atoms[i].index = 0;
    order[i] = i;
    count[i] = 0;
  }
  count[0] = nAtoms;
}

void ActivatePartitions(unsigned int nAtoms, std::vector<int> &order,
                        std::vector<int> &count, int &activeset,
                        std::vector<int> &next, std::vector<int> &changed) {
  PRECONDITION(!order.empty(), "order should not be empty");
  PRECONDITION(!count.empty(), "count should not be empty");
  PRECONDITION(!next.empty(), "next should not be empty");
  PRECONDITION(!changed.empty(), "changed should not be empty");
  unsigned int i, j;
  activeset = -1;
  for (i = 0; i < nAtoms; i++) {
    next[i] = -2;
  }

  i = 0;
  do {
    j = order[i];
    if (count[j] > 1) {
      next[j] = activeset;
      activeset = j;
      i += count[j];
    } else {
      i++;
    }
  } while (i < nAtoms);

  for (i = 0; i < nAtoms; i++) {
    j = order[i];
    int flag = 1;
    // #define SKIP_NODE_CHANGED_OPTIMIZATION 0
    // #ifndef SKIP_NODE_CHANGED_OPTIMIZATION
    //         if(count[j]){
    //           std::cout << "j " << j << std::endl;
    //           flag=(next[j]!=-2);
    //         }
    // #endif
    changed[j] = flag;
  }
}

namespace detail {
template <typename T>
void rankWithFunctor(T &ftor, bool breakTies, std::vector<int> &order,
                     bool useSpecial, bool useChirality, bool includeRingStereo,
                     const boost::dynamic_bitset<> *atomsInPlay,
                     const boost::dynamic_bitset<> *bondsInPlay) {
  Shared::NewCanon::rankWithFunctor(
      ftor, *ftor.dp_mol->getRingInfo(), breakTies, order, useSpecial,
      useChirality, includeRingStereo, atomsInPlay, bondsInPlay);
}
template void rankWithFunctor<AtomCompareFunctor>(
    AtomCompareFunctor &, bool, std::vector<int> &, bool, bool, bool,
    const boost::dynamic_bitset<> *, const boost::dynamic_bitset<> *);
}  // namespace detail

namespace {
void getChiralBonds(const ROMol &mol, const Atom *at,
                    BondholderVector &nbrs) {
  PRECONDITION(at, "bad pointer");
  ROMol::OEDGE_ITER beg, end;
  boost::tie(beg, end) = mol.getAtomBonds(at);
  while (beg != end) {
    const Bond *bond = (mol)[*beg];
    ++beg;
    unsigned int nbrIdx = bond->getOtherAtomIdx(at->getIdx());
    const Atom *nbr = mol.getAtomWithIdx(nbrIdx);
    unsigned int degreeNbr = nbr->getDegree();
    unsigned int nReps = 1;
    unsigned int stereo = 0;
    // FIX: Since the user can set the stereoatoms, the use of STEREOCIS and
    // STEREOTRANS here isn't actually canonical. In order for that to work we
    // would need to be able to canonicalize the CIS/TRANS assignment, which
    // is not currently being done
    switch (bond->getStereo()) {
      case Bond::STEREOZ:
      case Bond::STEREOCIS:
        stereo = 1;
        break;
      case Bond::STEREOE:
      case Bond::STEREOTRANS:
        stereo = 2;
        break;
      default:
        stereo = 0;
    }
    if (bond->getBondType() == Bond::DOUBLE && nbr->getAtomicNum() == 15 &&
        (degreeNbr == 4 || degreeNbr == 3)) {
      // a special case for chiral phosphorous compounds
      // (this was leading to incorrect assignment of
      // R/S labels ):
      nReps = 1;
      // general justification of this is:
      // Paragraph 2.2. in the 1966 article is "Valence-Bond Conventions:
      // Multiple-Bond Unsaturation and Aromaticity". It contains several
      // conventions of which convention (b) is the one applying here:
      // "(b) Contributions by d orbitals to bonds of quadriligant atoms are
      // neglected."
      // FIX: this applies to more than just P
    } else {
      nReps =
          static_cast<unsigned int>(floor(2. * bond->getBondTypeAsDouble()));
    }
    unsigned int symclass =
        nbr->getAtomicNum() * ATNUM_CLASS_OFFSET + nbrIdx + 1;
    bondholder bh(
        bondholder(Bond::SINGLE, stereo, nbrIdx, symclass, bond->getIdx()));
    auto iPos = std::lower_bound(nbrs.begin(), nbrs.end(), bh);
    nbrs.insert(iPos, nReps, bh);
  }
  std::reverse(nbrs.begin(), nbrs.end());

  if (!at->needsUpdatePropertyCache()) {
    for (unsigned int ii = 0; ii < at->getTotalNumHs(); ++ii) {
      nbrs.emplace_back(Bond::SINGLE, Bond::STEREONONE, ATNUM_CLASS_OFFSET,
                        ATNUM_CLASS_OFFSET, 0);
      nbrs.emplace_back(Bond::SINGLE, Bond::STEREONONE, ATNUM_CLASS_OFFSET,
                        ATNUM_CLASS_OFFSET, 0);
    }
  }
}

}  // end anonymous namespace

void initCanonAtoms(const ROMol &mol, std::vector<Canon::canon_atom> &atoms,
                    std::span<int> neighborIds, bool includeChirality,
                    bool includeStereoGroups) {
  Shared::NewCanon::initCanonAtoms(mol, atoms, neighborIds, includeChirality,
                                   includeStereoGroups);
}
namespace detail {

void initFragmentCanonAtoms(const ROMol &mol,
                            std::vector<Canon::canon_atom> &atoms,
                            bool includeChirality,
                            const std::vector<std::string> *atomSymbols,
                            const std::vector<std::string> *bondSymbols,
                            const boost::dynamic_bitset<> &atomsInPlay,
                            const boost::dynamic_bitset<> &bondsInPlay,
                            std::span<int> neighborIds, bool needsInit) {
  Shared::NewCanon::initFragmentCanonAtoms(
      mol, atoms, includeChirality, atomSymbols, bondSymbols, atomsInPlay,
      bondsInPlay, neighborIds, needsInit);
}

void initChiralCanonAtoms(const ROMol &mol,
                          std::vector<Canon::canon_atom> &atoms,
                          std::span<int> neighborIds) {
  PRECONDITION(neighborIds.size() >= 2 * mol.getNumBonds(),
               "neighbor ID storage is too small");
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    Shared::NewCanon::basicInitCanonAtom(mol, atoms[i], i, neighborIds);
    neighborIds = neighborIds.subspan(atoms[i].degree);
    getChiralBonds(mol, atoms[i].atom, atoms[i].bonds);
  }
}

}  // namespace detail
template <typename Bondholders>
void updateAtomNeighborIndexImpl(canon_atom *atoms, Bondholders &nbrs) {
  PRECONDITION(atoms, "bad pointer");
  for (auto &nbr : nbrs) {
    unsigned nbrIdx = nbr.nbrIdx;
    unsigned newSymClass = atoms[nbrIdx].index;
    nbr.nbrSymClass = newSymClass;
  }
  // Neighbor lists are normally very short and already close to sorted after
  // partition refinement. Insertion sort avoids std::sort's setup overhead and
  // minimizes movement in that common case.
  for (size_t i = 1; i < nbrs.size(); ++i) {
    if (!bondholder::greater(nbrs[i], nbrs[i - 1])) {
      continue;
    }
    auto value = std::move(nbrs[i]);
    size_t j = i;
    do {
      nbrs[j] = std::move(nbrs[j - 1]);
      --j;
    } while (j && bondholder::greater(value, nbrs[j - 1]));
    nbrs[j] = std::move(value);
  }
}

void updateAtomNeighborIndex(canon_atom *atoms,
                             std::vector<bondholder> &nbrs) {
  updateAtomNeighborIndexImpl(atoms, nbrs);
}

void updateAtomNeighborIndex(canon_atom *atoms, BondholderVector &nbrs) {
  updateAtomNeighborIndexImpl(atoms, nbrs);
}

void updateAtomNeighborNumSwaps(
    canon_atom *atoms, std::vector<bondholder> &nbrs, unsigned int atomIdx,
    std::vector<std::pair<unsigned int, unsigned int>> &result) {
  const auto &mol = atoms[atomIdx].atom->getOwningMol();
  Shared::NewCanon::updateAtomNeighborNumSwaps(mol, *mol.getRingInfo(), atoms,
                                               nbrs, atomIdx, result);
}

void updateAtomNeighborNumSwaps(
    canon_atom *atoms, BondholderVector &nbrs, unsigned int atomIdx,
    std::vector<std::pair<unsigned int, unsigned int>> &result) {
  const auto &mol = atoms[atomIdx].atom->getOwningMol();
  Shared::NewCanon::updateAtomNeighborNumSwaps(mol, *mol.getRingInfo(), atoms,
                                               nbrs, atomIdx, result);
}

int SpecialChiralityAtomCompareFunctor::operator()(int i, int j) const {
  PRECONDITION(dp_atoms, "no atoms");
  PRECONDITION(dp_mol, "no molecule");
  return Shared::NewCanon::compareSpecialChirality(
      *this, *dp_mol->getRingInfo(), i, j);
}

int SpecialSymmetryAtomCompareFunctor::operator()(int i, int j) const {
  return Shared::NewCanon::compareSpecialSymmetry(*this, i, j);
}

int AtomCompareFunctor::operator()(int i, int j) const {
  return Shared::NewCanon::compareAtoms(*this, i, j);
}

void rankMolAtoms(const ROMol &mol, std::vector<unsigned int> &res,
                  bool breakTies, bool includeChirality, bool includeIsotopes,
                  bool includeAtomMaps, bool includeChiralPresence,
                  bool includeStereoGroups, bool useNonStereoRanks,
                  bool includeRingStereo) {
  if (!mol.getNumAtoms()) {
    return;
  }

  bool clearRings = false;
  if (!mol.getRingInfo()->isFindFastOrBetter()) {
    MolOps::fastFindRings(mol);
    clearRings = true;
  }
  Shared::NewCanon::rankMolAtoms(
      mol, *mol.getRingInfo(), res, breakTies, includeChirality,
      includeIsotopes, includeAtomMaps, includeChiralPresence,
      includeStereoGroups, useNonStereoRanks, includeRingStereo);

  if (clearRings) {
    mol.getRingInfo()->reset();
  }
}  // end of rankMolAtoms()

void rankFragmentAtoms(const ROMol &mol, std::vector<unsigned int> &res,
                       const boost::dynamic_bitset<> &atomsInPlay,
                       const boost::dynamic_bitset<> &bondsInPlay,
                       const std::vector<std::string> *atomSymbols,
                       const std::vector<std::string> *bondSymbols,
                       bool breakTies, bool includeChirality,
                       bool includeIsotopes, bool includeAtomMaps,
                       bool includeChiralPresence, bool includeRingStereo) {
  Shared::NewCanon::checkFragmentArguments(mol, atomsInPlay, bondsInPlay,
                                           atomSymbols, bondSymbols);
  if (!mol.getNumAtoms()) {
    return;
  }

  bool clearRings = false;
  if (!mol.getRingInfo()->isFindFastOrBetter()) {
    MolOps::fastFindRings(mol);
    clearRings = true;
  }
  Shared::NewCanon::rankFragmentAtoms(
      mol, *mol.getRingInfo(), res, atomsInPlay, bondsInPlay, atomSymbols,
      bondSymbols, breakTies, includeChirality, includeIsotopes,
      includeAtomMaps, includeChiralPresence, includeRingStereo);

  if (clearRings) {
    mol.getRingInfo()->reset();
  }
}  // end of rankFragmentAtoms()

void chiralRankMolAtoms(const ROMol &mol, std::vector<unsigned int> &res) {
  if (!mol.getNumAtoms()) {
    return;
  }

  bool clearRings = false;
  if (!mol.getRingInfo()->isFindFastOrBetter()) {
    MolOps::fastFindRings(mol);
    clearRings = true;
  }
  res.resize(mol.getNumAtoms());

  std::vector<Canon::canon_atom> atoms(mol.getNumAtoms());
  std::vector<int> neighborIds(2 * mol.getNumBonds());
  detail::initChiralCanonAtoms(mol, atoms, neighborIds);
  ChiralAtomCompareFunctor ftor(&atoms.front(), mol);

  std::vector<int> order(mol.getNumAtoms());
  detail::rankWithFunctor(ftor, false, order);

  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    res[order[i]] = atoms[order[i]].index;
  }

  if (clearRings) {
    mol.getRingInfo()->reset();
  }
}
}  // namespace Canon
}  // namespace RDKit
