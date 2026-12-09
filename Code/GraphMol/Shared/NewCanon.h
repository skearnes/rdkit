//
//  Copyright (C) 2014-2026 Greg Landrum and other RDKit contributors
//  Adapted from pseudo-code from Roger Sayle
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/NewCanon.h
//! The parts of canonical atom ranking that read the molecule, as templates
//! over the molecule type: setting up the canon atoms, comparing atoms, and
//! the bodies of rankMolAtoms and rankFragmentAtoms. new_canon.cpp builds them
//! for v1's molecules; it includes its MolAccessor specialization first. The
//! parts that read no molecule, such as partition refinement, are in
//! new_canon.h and new_canon.cpp.
//!
//! canon_atom::atom holds the atom of a molecule type whose atom descriptors
//! are pointers. For a type whose descriptors are indices it stays null, and
//! the descriptor is the atom's index, its position in the canon-atom array.
//! Ring counts come from the RingInfo the caller passes.
#ifndef RD_SHARED_NEWCANON_H
#define RD_SHARED_NEWCANON_H

#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/Atropisomers.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/new_canon.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/utils.h>

#include <algorithm>
#include <deque>
#include <iostream>
#include <list>
#include <set>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit::Shared::NewCanon {
using Canon::bondholder;
using Canon::BondholderVector;
using Canon::canon_atom;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
//! Whether the molecule type's atom descriptors are pointers, which
//! canon_atom::atom holds.
template <class Mol>
constexpr bool hasAtomPointers =
    std::is_pointer_v<decltype(MolAccessor<Mol>::atomWithIndex(
        std::declval<const Mol &>(), 0u))>;

//! The descriptor of atom \c idx, whose canon atom is \c atom.
template <class Mol>
auto atomOf([[maybe_unused]] const Mol &mol, const canon_atom &atom,
            unsigned int idx) {
  if constexpr (hasAtomPointers<Mol>) {
    return atom.atom;
  } else {
    return MolAccessor<Mol>::atomWithIndex(mol, idx);
  }
}

//! The molecule type of a compare functor.
template <class Functor>
using MolOf = std::remove_cvref_t<decltype(*std::declval<Functor>().dp_mol)>;

inline unsigned int atomRingNbrCode(const canon_atom *atoms, unsigned int i) {
  if (!atoms[i].hasRingNbr) {
    return 0;
  }

  const std::span<const int> nbrs = atoms[i].nbrIds;
  unsigned int code = 0;
  for (unsigned j = 0; j < atoms[i].degree; ++j) {
    if (atoms[nbrs[j]].isRingStereoAtom) {
      code += atoms[nbrs[j]].index * 10000 + 1;  // j;
    }
  }
  return code;
}

template <class Functor>
unsigned int getChiralRank(const Functor &ftor, unsigned int i) {
  using A = MolAccessor<MolOf<Functor>>;
  const auto &mol = *ftor.dp_mol;
  const canon_atom *dp_atoms = ftor.dp_atoms;
  const auto atom = atomOf(mol, dp_atoms[i], i);
  unsigned int res = 0;
  std::vector<unsigned int> perm;
  perm.reserve(A::degree(mol, atom));
  for (const auto nbr : A::atomNeighbors(mol, atom)) {
    auto rnk = dp_atoms[A::atomIndex(mol, nbr)].index;
    // make sure we don't have duplicate ranks
    if (std::find(perm.begin(), perm.end(), rnk) != perm.end()) {
      break;
    } else {
      perm.push_back(rnk);
    }
  }
  if (perm.size() == A::degree(mol, atom)) {
    auto ctag = A::chiralTag(mol, atom);
    if (ctag == Atom::ChiralType::CHI_TETRAHEDRAL_CW ||
        ctag == Atom::ChiralType::CHI_TETRAHEDRAL_CCW) {
      auto sortedPerm = perm;
      std::sort(sortedPerm.begin(), sortedPerm.end());
      auto nswaps = countSwapsToInterconvert(perm, sortedPerm);
      res = ctag == Atom::ChiralType::CHI_TETRAHEDRAL_CW ? 2 : 1;
      if (nswaps % 2) {
        res = res == 2 ? 1 : 2;
      }
    }
  }
  return res;
}

//! AtomCompareFunctor's comparison of two atoms' own invariants.
template <class Functor>
int compareAtomInvariants(const Functor &ftor, int i, int j) {
  using A = MolAccessor<MolOf<Functor>>;
  const auto &mol = *ftor.dp_mol;
  const canon_atom *dp_atoms = ftor.dp_atoms;
  const auto atomi = atomOf(mol, dp_atoms[i], i);
  const auto atomj = atomOf(mol, dp_atoms[j], j);
  unsigned int ivi, ivj;

  // always start with the current class:
  ivi = dp_atoms[i].index;
  ivj = dp_atoms[j].index;
  if (ivi < ivj) {
    return -1;
  } else if (ivi > ivj) {
    return 1;
  }

  if (ftor.df_useNonStereoRanks) {
    // use the non-stereo ranks if they were assigned
    int rankingNumber_i = 0;
    int rankingNumber_j = 0;
    A::atomPropIfPresent(mol, atomi, common_properties::_CanonicalRankingNumber,
                         rankingNumber_i);
    A::atomPropIfPresent(mol, atomj, common_properties::_CanonicalRankingNumber,
                         rankingNumber_j);
    if (rankingNumber_i < rankingNumber_j) {
      return -1;
    } else if (rankingNumber_i > rankingNumber_j) {
      return 1;
    }
  }

  if (ftor.df_useAtomMaps || ftor.df_useAtomMapsOnDummies) {
    // use the atom-mapping numbers if they were assigned
    int molAtomMapNumber_i = 0;
    int molAtomMapNumber_j = 0;
    if (ftor.df_useAtomMaps ||
        (ftor.df_useAtomMapsOnDummies && A::atomicNum(mol, atomi) == 0)) {
      molAtomMapNumber_i = A::atomMapNum(mol, atomi);
    }
    if (ftor.df_useAtomMaps ||
        (ftor.df_useAtomMapsOnDummies && A::atomicNum(mol, atomj) == 0)) {
      molAtomMapNumber_j = A::atomMapNum(mol, atomj);
    }
    if (molAtomMapNumber_i < molAtomMapNumber_j) {
      return -1;
    } else if (molAtomMapNumber_i > molAtomMapNumber_j) {
      return 1;
    }
  }
  // start by comparing degree
  ivi = dp_atoms[i].degree;
  ivj = dp_atoms[j].degree;
  if (ivi < ivj) {
    return -1;
  } else if (ivi > ivj) {
    return 1;
  }
  if (dp_atoms[i].p_symbol && dp_atoms[j].p_symbol) {
    return dp_atoms[i].p_symbol->compare(*dp_atoms[j].p_symbol);
  }

  // move onto atomic number
  ivi = A::atomicNum(mol, atomi);
  ivj = A::atomicNum(mol, atomj);
  if (ivi < ivj) {
    return -1;
  } else if (ivi > ivj) {
    return 1;
  }
  // isotopes if we're using them
  if (ftor.df_useIsotopes) {
    ivi = A::isotope(mol, atomi);
    ivj = A::isotope(mol, atomj);
    if (ivi < ivj) {
      return -1;
    } else if (ivi > ivj) {
      return 1;
    }
  }

  // nHs
  ivi = dp_atoms[i].totalNumHs;
  ivj = dp_atoms[j].totalNumHs;
  if (ivi < ivj) {
    return -1;
  } else if (ivi > ivj) {
    return 1;
  }
  // charge
  ivi = A::formalCharge(mol, atomi);
  ivj = A::formalCharge(mol, atomj);
  if (ivi < ivj) {
    return -1;
  } else if (ivi > ivj) {
    return 1;
  }
  // presence of specified chirality if it's being used
  if (ftor.df_useChiralPresence) {
    ivi = A::chiralTag(mol, atomi) != Atom::ChiralType::CHI_UNSPECIFIED;
    ivj = A::chiralTag(mol, atomj) != Atom::ChiralType::CHI_UNSPECIFIED;
    if (ivi < ivj) {
      return -1;
    } else if (ivi > ivj) {
      return 1;
    }
  }
  // chirality if we're using it
  if (ftor.df_useChirality) {
    // look at enhanced stereo -  whichStereoGroup == 0 means no stereo
    ivi = dp_atoms[i].whichStereoGroup;  // can't use the index itself, but if
                                         // it's set then we're in an SG
    ivj = dp_atoms[j].whichStereoGroup;
    if (ivi || ivj) {
      if (ivi && !ivj) {
        return 1;
      } else if (ivj && !ivi) {
        return -1;
      } else if (ivi && ivj) {
        auto iType = dp_atoms[i].typeOfStereoGroup;
        auto jType = dp_atoms[j].typeOfStereoGroup;
        if (iType < jType) {
          return -1;
        } else if (iType > jType) {
          return 1;
        }
        if (ivi != ivj) {
          // now check the current classes of the other members of the SG
          std::set<unsigned int> sgi;
          for (const auto sgat : A::stereoGroupAtoms(mol, ivi - 1)) {
            sgi.insert(dp_atoms[A::atomIndex(mol, sgat)].index);
          }
          std::set<unsigned int> sgj;
          for (const auto sgat : A::stereoGroupAtoms(mol, ivj - 1)) {
            sgj.insert(dp_atoms[A::atomIndex(mol, sgat)].index);
          }
          if (sgi < sgj) {
            return -1;
          } else if (sgi > sgj) {
            return 1;
          }
        } else {  // same stereo group
          if (iType == StereoGroupType::STEREO_ABSOLUTE) {
            ivi = getChiralRank(ftor, i);
            ivj = getChiralRank(ftor, j);
            if (ivi < ivj) {
              return -1;
            } else if (ivi > ivj) {
              return 1;
            }
          }
        }
      }
    } else {
      // if there's no stereogroup, then use whatever atom stereochem is
      // specfied:
      ivi = 0;
      ivj = 0;
      // can't actually use values here, because they are arbitrary
      ivi = A::chiralTag(mol, atomi) != 0;
      ivj = A::chiralTag(mol, atomj) != 0;
      if (ivi < ivj) {
        return -1;
      } else if (ivi > ivj) {
        return 1;
      }
      // stereo set
      if (ivi && ivj) {
        if (ivi) {
          ivi = getChiralRank(ftor, i);
        }
        if (ivj) {
          ivj = getChiralRank(ftor, j);
        }
        if (ivi < ivj) {
          return -1;
        } else if (ivi > ivj) {
          return 1;
        }
      }
    }
  }

  if (ftor.df_useChiralityRings) {
    // ring stereochemistry
    ivi = atomRingNbrCode(dp_atoms, i);
    ivj = atomRingNbrCode(dp_atoms, j);
    if (ivi < ivj) {
      return -1;
    } else if (ivi > ivj) {
      return 1;
    }  // bond stereo is taken care of in the neighborhood comparison
  }
  return 0;
}

//! The body of AtomCompareFunctor::operator().
template <class Functor>
int compareAtoms(const Functor &ftor, int i, int j) {
  const auto *dp_atomsInPlay = ftor.dp_atomsInPlay;
  canon_atom *dp_atoms = ftor.dp_atoms;
  if (dp_atomsInPlay && !((*dp_atomsInPlay)[i] || (*dp_atomsInPlay)[j])) {
    return 0;
  }
  int v = 0;
  if (ftor.dp_compareCodes) {
    if (dp_atoms[i].index != dp_atoms[j].index) {
      v = dp_atoms[i].index < dp_atoms[j].index ? -1 : 1;
    } else {
      const auto ordering = ftor.dp_compareCodes[i] <=> ftor.dp_compareCodes[j];
      if (ordering != 0) {
        v = ordering < 0 ? -1 : 1;
      }
    }
  } else {
    v = compareAtomInvariants(ftor, i, j);
  }
  if (v) {
    return v;
  }

  if (ftor.df_useNbrs) {
    if (!dp_atomsInPlay || (*dp_atomsInPlay)[i]) {
      Canon::updateAtomNeighborIndex(dp_atoms, dp_atoms[i].bonds);
    }
    if (!dp_atomsInPlay || (*dp_atomsInPlay)[j]) {
      Canon::updateAtomNeighborIndex(dp_atoms, dp_atoms[j].bonds);
    }

    for (unsigned int ii = 0;
         ii < dp_atoms[i].bonds.size() && ii < dp_atoms[j].bonds.size(); ++ii) {
      int cmp =
          bondholder::compare(dp_atoms[i].bonds[ii], dp_atoms[j].bonds[ii]);
      if (cmp) {
        return cmp;
      }
    }

    if (dp_atoms[i].bonds.size() < dp_atoms[j].bonds.size()) {
      return -1;
    } else if (dp_atoms[i].bonds.size() > dp_atoms[j].bonds.size()) {
      return 1;
    }
  }
  return 0;
}

// This routine calculates the number of swaps that would be required to
// determine what the smiles chirality value would be for a given chiral atom
// given that the atom is visited first from the atom of interest.
// This is used to determine which of two atoms has priority based on the
// neighbor's chirality
//
// If the chiral neighbor has two equivlent (at least so far) neighbors that are
// not the atom of interest, it cannot be used to determine the priority of the
// atom of interest.  For this reason, we keep track of the number of neighbors
// that have the same priority so far.  If any two are the same, we do NOT use
// that neighbor to determine the priority of the atom of interest.
template <class Mol, class Bondholders>
void updateAtomNeighborNumSwaps(
    const Mol &mol, const RingInfo &rings, canon_atom *atoms, Bondholders &nbrs,
    unsigned int atomIdx,
    std::vector<std::pair<unsigned int, unsigned int>> &result) {
  using A = MolAccessor<Mol>;
  bool isRingAtom = rings.numAtomRings(atomIdx) != 0;
  for (auto &nbr : nbrs) {
    unsigned nbrIdx = nbr.nbrIdx;
    const auto nbrAtom = atomOf(mol, atoms[nbrIdx], nbrIdx);

    std::list<unsigned int> neighborsSeen;
    bool tooManySimilarNbrs = false;
    if (isRingAtom && A::chiralTag(mol, nbrAtom) != 0) {
      std::vector<int> ref, probe;
      for (unsigned i = 0; i < atoms[nbrIdx].degree; ++i) {
        auto nbrNbrId =
            atoms[nbrIdx].nbrIds[i];  // id of the neighbor's neighbor
        ref.push_back(nbrNbrId);
        if ((int)atomIdx != nbrNbrId) {
          if ((std::find(neighborsSeen.begin(), neighborsSeen.end(),
                         atoms[nbrNbrId].index) != neighborsSeen.end())) {
            tooManySimilarNbrs = true;
          } else {
            neighborsSeen.push_back(atoms[nbrNbrId].index);
          }
        }
      }

      std::span<const bondholder> orderedBonds = atoms[nbrIdx].bonds;
      BondholderVector rankedBonds;
      if (!tooManySimilarNbrs) {
        // Use the same ranks for parity as for tie detection, without changing
        // the chiral neighbor's cached order.
        rankedBonds = atoms[nbrIdx].bonds;
        Canon::updateAtomNeighborIndex(atoms, rankedBonds);
        orderedBonds = rankedBonds;
      }
      probe.push_back(atomIdx);
      for (const auto &bond : orderedBonds) {
        if (bond.nbrIdx != atomIdx) {
          probe.push_back(bond.nbrIdx);
        }
      }

      if (tooManySimilarNbrs) {
        result.emplace_back(nbr.nbrSymClass, 0);
      } else {
        int nSwaps = static_cast<int>(countSwapsToInterconvert(ref, probe));
        if (A::chiralTag(mol, nbrAtom) == Atom::CHI_TETRAHEDRAL_CW) {
          if (nSwaps % 2) {
            result.emplace_back(nbr.nbrSymClass, 2);
          } else {
            result.emplace_back(nbr.nbrSymClass, 1);
          }
        } else if (A::chiralTag(mol, nbrAtom) == Atom::CHI_TETRAHEDRAL_CCW) {
          if (nSwaps % 2) {
            result.emplace_back(nbr.nbrSymClass, 1);
          } else {
            result.emplace_back(nbr.nbrSymClass, 2);
          }
        }
      }
    } else {
      result.emplace_back(nbr.nbrSymClass, 0);
    }
  }
  sort(result.begin(), result.end());
}

//! The body of SpecialChiralityAtomCompareFunctor::operator(). \c rings are
//! the molecule's rings.
template <class Functor>
int compareSpecialChirality(const Functor &ftor, const RingInfo &rings, int i,
                            int j) {
  const auto *dp_atomsInPlay = ftor.dp_atomsInPlay;
  canon_atom *dp_atoms = ftor.dp_atoms;
  PRECONDITION(dp_atoms, "no atoms");
  PRECONDITION(ftor.dp_mol, "no molecule");
  PRECONDITION(i != j, "bad call");
  if (dp_atomsInPlay && !((*dp_atomsInPlay)[i] || (*dp_atomsInPlay)[j])) {
    return 0;
  }

  if (!dp_atomsInPlay || (*dp_atomsInPlay)[i]) {
    Canon::updateAtomNeighborIndex(dp_atoms, dp_atoms[i].bonds);
  }
  if (!dp_atomsInPlay || (*dp_atomsInPlay)[j]) {
    Canon::updateAtomNeighborIndex(dp_atoms, dp_atoms[j].bonds);
  }
  for (unsigned int ii = 0;
       ii < dp_atoms[i].bonds.size() && ii < dp_atoms[j].bonds.size(); ++ii) {
    int cmp = bondholder::compare(dp_atoms[i].bonds[ii], dp_atoms[j].bonds[ii]);
    if (cmp) {
      return cmp;
    }
  }

  std::vector<std::pair<unsigned int, unsigned int>> swapsi;
  std::vector<std::pair<unsigned int, unsigned int>> swapsj;
  if (!dp_atomsInPlay || (*dp_atomsInPlay)[i]) {
    updateAtomNeighborNumSwaps(*ftor.dp_mol, rings, dp_atoms, dp_atoms[i].bonds,
                               i, swapsi);
  }
  if (!dp_atomsInPlay || (*dp_atomsInPlay)[j]) {
    updateAtomNeighborNumSwaps(*ftor.dp_mol, rings, dp_atoms, dp_atoms[j].bonds,
                               j, swapsj);
  }

  for (unsigned int ii = 0; ii < swapsi.size() && ii < swapsj.size(); ++ii) {
    int cmp = swapsi[ii].second - swapsj[ii].second;

    if (cmp) {
      return cmp;
    }
  }

  return 0;
}

//! The body of SpecialSymmetryAtomCompareFunctor::operator().
template <class Functor>
int compareSpecialSymmetry(const Functor &ftor, int i, int j) {
  const auto *dp_atomsInPlay = ftor.dp_atomsInPlay;
  canon_atom *dp_atoms = ftor.dp_atoms;
  PRECONDITION(dp_atoms, "no atoms");
  PRECONDITION(ftor.dp_mol, "no molecule");
  PRECONDITION(i != j, "bad call");
  if (dp_atomsInPlay && !((*dp_atomsInPlay)[i] || (*dp_atomsInPlay)[j])) {
    return 0;
  }

  if (dp_atoms[i].neighborNum < dp_atoms[j].neighborNum) {
    return -1;
  } else if (dp_atoms[i].neighborNum > dp_atoms[j].neighborNum) {
    return 1;
  }

  if (dp_atoms[i].revistedNeighbors < dp_atoms[j].revistedNeighbors) {
    return -1;
  } else if (dp_atoms[i].revistedNeighbors > dp_atoms[j].revistedNeighbors) {
    return 1;
  }

  if (!dp_atomsInPlay || (*dp_atomsInPlay)[i]) {
    Canon::updateAtomNeighborIndex(dp_atoms, dp_atoms[i].bonds);
  }
  if (!dp_atomsInPlay || (*dp_atomsInPlay)[j]) {
    Canon::updateAtomNeighborIndex(dp_atoms, dp_atoms[j].bonds);
  }
  for (unsigned int ii = 0;
       ii < dp_atoms[i].bonds.size() && ii < dp_atoms[j].bonds.size(); ++ii) {
    int cmp = bondholder::compare(dp_atoms[i].bonds[ii], dp_atoms[j].bonds[ii]);
    if (cmp) {
      return cmp;
    }
  }

  if (dp_atoms[i].bonds.size() < dp_atoms[j].bonds.size()) {
    return -1;
  } else if (dp_atoms[i].bonds.size() > dp_atoms[j].bonds.size()) {
    return 1;
  }
  return 0;
}

//! Canon::AtomCompareFunctor over the molecule type.
template <class Mol>
class AtomCompareFunctor {
 public:
  canon_atom *dp_atoms{nullptr};
  const Mol *dp_mol{nullptr};
  const Canon::AtomCompareCode *dp_compareCodes{
      nullptr};  // optional complete atom comparison keys
  const boost::dynamic_bitset<> *dp_atomsInPlay{nullptr},
      *dp_bondsInPlay{nullptr};
  bool df_useNbrs{false};
  bool df_useIsotopes{true};
  bool df_useChirality{true};
  bool df_useChiralityRings{true};
  bool df_useAtomMaps{true};
  bool df_useNonStereoRanks{false};
  bool df_useChiralPresence{true};
  bool df_useAtomMapsOnDummies{true};

  AtomCompareFunctor(canon_atom *atoms, const Mol &m,
                     const boost::dynamic_bitset<> *atomsInPlay = nullptr,
                     const boost::dynamic_bitset<> *bondsInPlay = nullptr,
                     const Canon::AtomCompareCode *compareCodes = nullptr)
      : dp_atoms(atoms),
        dp_mol(&m),
        dp_compareCodes(compareCodes),
        dp_atomsInPlay(atomsInPlay),
        dp_bondsInPlay(bondsInPlay) {}
  int operator()(int i, int j) const { return compareAtoms(*this, i, j); }
};

//! Canon::SpecialChiralityAtomCompareFunctor over the molecule type, reading
//! ring membership from \c rings.
template <class Mol>
class SpecialChiralityAtomCompareFunctor {
 public:
  canon_atom *dp_atoms{nullptr};
  const Mol *dp_mol{nullptr};
  const RingInfo *dp_rings{nullptr};
  const boost::dynamic_bitset<> *dp_atomsInPlay{nullptr},
      *dp_bondsInPlay{nullptr};

  SpecialChiralityAtomCompareFunctor(
      canon_atom *atoms, const Mol &m, const RingInfo &rings,
      const boost::dynamic_bitset<> *atomsInPlay = nullptr,
      const boost::dynamic_bitset<> *bondsInPlay = nullptr)
      : dp_atoms(atoms),
        dp_mol(&m),
        dp_rings(&rings),
        dp_atomsInPlay(atomsInPlay),
        dp_bondsInPlay(bondsInPlay) {}
  int operator()(int i, int j) const {
    return compareSpecialChirality(*this, *dp_rings, i, j);
  }
};

//! Canon::SpecialSymmetryAtomCompareFunctor over the molecule type.
template <class Mol>
class SpecialSymmetryAtomCompareFunctor {
 public:
  canon_atom *dp_atoms{nullptr};
  const Mol *dp_mol{nullptr};
  const boost::dynamic_bitset<> *dp_atomsInPlay{nullptr},
      *dp_bondsInPlay{nullptr};

  SpecialSymmetryAtomCompareFunctor(
      canon_atom *atoms, const Mol &m,
      const boost::dynamic_bitset<> *atomsInPlay = nullptr,
      const boost::dynamic_bitset<> *bondsInPlay = nullptr)
      : dp_atoms(atoms),
        dp_mol(&m),
        dp_atomsInPlay(atomsInPlay),
        dp_bondsInPlay(bondsInPlay) {}
  int operator()(int i, int j) const {
    return compareSpecialSymmetry(*this, i, j);
  }
};

inline void compareRingAtomsConcerningNumNeighbors(canon_atom *atoms,
                                                   unsigned int nAtoms,
                                                   const RingInfo &rings) {
  PRECONDITION(atoms, "bad pointer");

  std::vector<char> visited(nAtoms);
  std::vector<char> lastLevelNbrs(nAtoms);
  std::vector<char> currentLevelNbrs(nAtoms);
  std::vector<int> revisitedNeighbors(nAtoms);

  // Sparse index tracking vectors to avoid O(n) scans
  std::vector<int> visitedIndices;
  std::vector<int> lastLevelIndices;
  std::vector<int> modifiedRevisited;

  for (unsigned idx = 0; idx < nAtoms; ++idx) {
    if (!rings.isInitialized() || rings.numAtomRings(idx) < 1) {
      continue;
    }
    std::deque<int> neighbors;
    neighbors.push_back(idx);
    unsigned currentRNIdx = 0;
    atoms[idx].neighborNum.reserve(1000);
    atoms[idx].revistedNeighbors.assign(1000, 0);

    // Sparse reset from previous atom's BFS
    for (int i : visitedIndices) {
      visited[i] = 0;
    }
    visitedIndices.clear();
    for (int i : lastLevelIndices) {
      lastLevelNbrs[i] = 0;
    }
    // currentLevelNbrs and revisitedNeighbors are reset within the BFS loop
    lastLevelIndices.clear();

    std::vector<int> nextLevelNbrs;
    while (!neighbors.empty()) {
      unsigned int numLevelNbrs = 0;
      nextLevelNbrs.resize(0);
      while (!neighbors.empty()) {
        int nidx = neighbors.front();
        neighbors.pop_front();
        const canon_atom &atom = atoms[nidx];
        if (!rings.isInitialized() || rings.numAtomRings(nidx) < 1) {
          continue;
        }
        lastLevelNbrs[nidx] = 1;
        lastLevelIndices.push_back(nidx);
        visited[nidx] = 1;
        visitedIndices.push_back(nidx);
        for (unsigned int j = 0; j < atom.degree; j++) {
          int iidx = atom.nbrIds[j];
          if (!visited[iidx]) {
            currentLevelNbrs[iidx] = 1;
            numLevelNbrs++;
            visited[iidx] = 1;
            visitedIndices.push_back(iidx);
            nextLevelNbrs.push_back(iidx);
          }
        }
      }
      // Use sparse iteration over nextLevelNbrs instead of O(n) scan
      for (int i : nextLevelNbrs) {
        const canon_atom &natom = atoms[i];
        for (unsigned int k = 0; k < natom.degree; k++) {
          int jidx = natom.nbrIds[k];
          if (currentLevelNbrs[jidx] || lastLevelNbrs[jidx]) {
            if (revisitedNeighbors[jidx] == 0) {
              modifiedRevisited.push_back(jidx);
            }
            revisitedNeighbors[jidx] += 1;
          }
        }
      }
      // Sparse reset of lastLevelNbrs
      for (int i : lastLevelIndices) {
        lastLevelNbrs[i] = 0;
      }
      lastLevelIndices.clear();
      // Copy current to last using sparse indices
      for (int i : nextLevelNbrs) {
        lastLevelNbrs[i] = 1;
        lastLevelIndices.push_back(i);
      }
      // Sparse reset of currentLevelNbrs
      for (int i : nextLevelNbrs) {
        currentLevelNbrs[i] = 0;
      }
      std::vector<int> tmp;
      tmp.reserve(30);
      // Use sparse iteration over modifiedRevisited instead of O(n) scan
      for (int i : modifiedRevisited) {
        tmp.push_back(revisitedNeighbors[i]);
      }
      std::sort(tmp.begin(), tmp.end());
      tmp.push_back(-1);
      for (int i : tmp) {
        if (currentRNIdx >= atoms[idx].revistedNeighbors.size()) {
          atoms[idx].revistedNeighbors.resize(
              atoms[idx].revistedNeighbors.size() + 1000);
        }
        atoms[idx].revistedNeighbors[currentRNIdx] = i;
        currentRNIdx++;
      }
      // Sparse reset of revisitedNeighbors
      for (int i : modifiedRevisited) {
        revisitedNeighbors[i] = 0;
      }
      modifiedRevisited.clear();

      atoms[idx].neighborNum.push_back(numLevelNbrs);
      atoms[idx].neighborNum.push_back(-1);

      neighbors.insert(neighbors.end(), nextLevelNbrs.begin(),
                       nextLevelNbrs.end());
    }
    atoms[idx].revistedNeighbors.resize(currentRNIdx);
  }
}

//! The body of Canon::detail::rankWithFunctor. \c rings are the molecule's
//! rings.
template <class Functor>
void rankWithFunctor(Functor &ftor, const RingInfo &rings, bool breakTies,
                     std::vector<int> &order, bool useSpecial,
                     bool useChirality, bool includeRingStereo,
                     const boost::dynamic_bitset<> *atomsInPlay,
                     const boost::dynamic_bitset<> *bondsInPlay) {
  using Mol = MolOf<Functor>;
  PRECONDITION(!order.empty(), "order should not be empty");
  const Mol &mol = *ftor.dp_mol;
  canon_atom *atoms = ftor.dp_atoms;
  const unsigned int nAts = MolAccessor<Mol>::numAtoms(mol);

  std::vector<int> count(nAts);
  std::vector<int> next(nAts);
  std::vector<int> changed(nAts, 1);
  std::vector<char> touched(nAts, 0);
  std::vector<int> hanoiTemp(nAts);
  int activeset;
  Canon::CreateSinglePartition(nAts, order, count, atoms);
// ActivatePartitions(nAts,order,count,activeset,next,changed);
// RefinePartitions(mol,atoms,ftor,false,order,count,activeset,next,changed,touched);
#ifdef VERBOSE_CANON
  std::cerr << "1--------" << std::endl;
  for (unsigned int i = 0; i < nAts; ++i) {
    std::cerr << order[i] + 1 << " " << " index: " << atoms[order[i]].index
              << " count: " << count[order[i]] << std::endl;
  }
#endif
  ftor.df_useNbrs = true;
  Canon::ActivatePartitions(nAts, order, count, activeset, next, changed);
#ifdef VERBOSE_CANON
  std::cerr << "1a--------" << std::endl;
  for (unsigned int i = 0; i < nAts; ++i) {
    std::cerr << order[i] + 1 << " " << " index: " << atoms[order[i]].index
              << " count: " << count[order[i]] << std::endl;
  }
#endif
  Canon::RefinePartitions(nAts, atoms, ftor, true, order, count, activeset,
                          next, changed, touched, &hanoiTemp);
#ifdef VERBOSE_CANON
  std::cerr << "2--------" << std::endl;
  for (unsigned int i = 0; i < nAts; ++i) {
    std::cerr << order[i] + 1 << " " << " index: " << atoms[order[i]].index
              << " count: " << count[order[i]] << std::endl;
  }
#endif
  bool ties = false;
  for (unsigned i = 0; i < nAts; ++i) {
    if (!count[i]) {
      ties = true;
    }
  }
  if (useChirality && ties && includeRingStereo) {
    SpecialChiralityAtomCompareFunctor<Mol> scftor(atoms, mol, rings,
                                                   atomsInPlay, bondsInPlay);
    Canon::ActivatePartitions(nAts, order, count, activeset, next, changed);
    Canon::RefinePartitions(nAts, atoms, scftor, true, order, count, activeset,
                            next, changed, touched, &hanoiTemp);
#ifdef VERBOSE_CANON
    std::cerr << "2a--------" << std::endl;
    for (unsigned int i = 0; i < nAts; ++i) {
      std::cerr << order[i] + 1 << " " << " index: " << atoms[order[i]].index
                << " count: " << count[order[i]] << std::endl;
    }
#endif
  }
  ties = false;
  unsigned symRingAtoms = 0;
  unsigned ringAtoms = 0;
  bool branchingRingAtom = false;
  const bool haveRings = rings.isInitialized();
  for (unsigned i = 0; i < nAts; ++i) {
    const auto numRings = haveRings ? rings.numAtomRings(i) : 0;
    if (numRings) {
      // A partition can contain atoms with different ring memberships.
      const auto partitionSize = count[order[atoms[i].index]];
      if (partitionSize > 2) {
        ++symRingAtoms;
      }
      ++ringAtoms;
      if (numRings > 1 && partitionSize > 1) {
        branchingRingAtom = true;
      }
    }
    if (!count[i]) {
      ties = true;
    }
  }
  //      std::cout << " " << ringAtoms << " "  << symRingAtoms << std::endl;
  if (useSpecial && ties && ringAtoms > 0 &&
      static_cast<float>(symRingAtoms) / ringAtoms > 0.5 && branchingRingAtom) {
    SpecialSymmetryAtomCompareFunctor<Mol> sftor(atoms, mol, atomsInPlay,
                                                 bondsInPlay);
    compareRingAtomsConcerningNumNeighbors(atoms, nAts, rings);
    Canon::ActivatePartitions(nAts, order, count, activeset, next, changed);
    Canon::RefinePartitions(nAts, atoms, sftor, true, order, count, activeset,
                            next, changed, touched, &hanoiTemp);
#ifdef VERBOSE_CANON
    std::cerr << "2b--------" << std::endl;
    for (unsigned int i = 0; i < nAts; ++i) {
      std::cerr << order[i] + 1 << " " << " index: " << atoms[order[i]].index
                << " count: " << count[order[i]] << std::endl;
    }
#endif
  }
  if (breakTies) {
    Canon::BreakTies(nAts, atoms, ftor, true, order, count, activeset, next,
                     changed, touched, &hanoiTemp);
#ifdef VERBOSE_CANON
    std::cerr << "3--------" << std::endl;
    for (unsigned int i = 0; i < nAts; ++i) {
      std::cerr << order[i] + 1 << " " << " index: " << atoms[order[i]].index
                << " count: " << count[order[i]] << std::endl;
    }
#endif
  }
}

template <class Mol, class AtomRef>
bool hasRingNbr(const Mol &mol, AtomRef at) {
  using A = MolAccessor<Mol>;
  for (const auto nbr : A::atomNeighbors(mol, at)) {
    if ((A::chiralTag(mol, nbr) == Atom::CHI_TETRAHEDRAL_CW ||
         A::chiralTag(mol, nbr) == Atom::CHI_TETRAHEDRAL_CCW) &&
        A::hasAtomProp(mol, nbr, common_properties::_ringStereoAtoms)) {
      return true;
    }
  }
  return false;
}

template <class Mol, class AtomRef>
void getNbrs(const Mol &mol, AtomRef at, const std::span<int> ids) {
  using A = MolAccessor<Mol>;
  PRECONDITION(ids.size() >= A::degree(mol, at),
               "neighbor ID storage is too small");
  unsigned int idx = 0;
  for (const auto nbr : A::atomNeighbors(mol, at)) {
    ids[idx++] = static_cast<int>(A::atomIndex(mol, nbr));
  }
}

template <class Mol, class BondRef>
bondholder makeBondHolder(
    const Mol &mol, BondRef bond, unsigned int otherIdx, bool includeChirality,
    const std::vector<canon_atom> &atoms,
    const boost::dynamic_bitset<> *atomsInPlay = nullptr,
    const boost::dynamic_bitset<> *bondsInPlay = nullptr) {
  using A = MolAccessor<Mol>;
  Bond::BondStereo stereo = Bond::STEREONONE;
  if (includeChirality) {
    stereo = A::bondStereo(mol, bond);
  }
  Bond::BondType bt =
      A::bondIsAromatic(mol, bond) ? Bond::AROMATIC : A::bondType(mol, bond);
  bondholder res(bt, stereo, otherIdx, 0, A::bondIndex(mol, bond));
  if (includeChirality) {
    res.stype = A::bondStereo(mol, bond);
    if (res.stype == Bond::BondStereo::STEREOCIS ||
        res.stype == Bond::BondStereo::STEREOTRANS) {
      const auto &stereoAtoms = A::stereoAtoms(mol, bond);
      const auto beginIdx = A::beginAtomIndex(mol, bond);
      const auto endIdx = A::endAtomIndex(mol, bond);
      const auto beginAtom = A::atomWithIndex(mol, beginIdx);
      const auto endAtom = A::atomWithIndex(mol, endIdx);
      // Use the same value for cis and trans so neither sorts first here.
      // Either value works: both are above STEREONONE.
      res.bondStereo = Bond::STEREOCIS;
      res.controllingAtoms[0] = &atoms[stereoAtoms[0]];
      res.controllingAtoms[2] = &atoms[stereoAtoms[1]];
      if (A::degree(mol, beginAtom) > 2) {
        for (const auto nbr : A::atomNeighbors(mol, beginAtom)) {
          const auto nbrIdx = A::atomIndex(mol, nbr);
          if (nbrIdx != endIdx &&
              nbrIdx != static_cast<unsigned int>(stereoAtoms[0])) {
            res.controllingAtoms[1] = &atoms[nbrIdx];
          }
        }
      }
      if (A::degree(mol, endAtom) > 2) {
        for (const auto nbr : A::atomNeighbors(mol, endAtom)) {
          const auto nbrIdx = A::atomIndex(mol, nbr);
          if (nbrIdx != beginIdx &&
              nbrIdx != static_cast<unsigned int>(stereoAtoms[1])) {
            res.controllingAtoms[3] = &atoms[nbrIdx];
          }
        }
      }
      if (atomsInPlay && bondsInPlay) {
        for (unsigned int i : {0, 2}) {
          auto bondEndIdx = i == 0 ? beginIdx : endIdx;
          for (auto &ref : std::span(res.controllingAtoms).subspan(i, 2)) {
            if (ref) {
              const auto refIdx = static_cast<unsigned int>(ref - atoms.data());
              const auto refBond = A::bondBetween(mol, bondEndIdx, refIdx);
              if (!(*atomsInPlay)[refIdx] || refBond == A::noBond(mol) ||
                  !(*bondsInPlay)[A::bondIndex(mol, refBond)]) {
                ref = nullptr;
              }
            }
          }
          if (!res.controllingAtoms[i]) {
            if (!res.controllingAtoms[i + 1]) {
              res.bondStereo = res.stype = Bond::STEREONONE;
              break;
            }
            // Switching to the surviving ligand reverses relative parity.
            std::swap(res.controllingAtoms[i], res.controllingAtoms[i + 1]);
            res.stype = res.stype == Bond::STEREOCIS ? Bond::STEREOTRANS
                                                     : Bond::STEREOCIS;
          }
        }
      }
    }

    if (res.stype == Bond::BondStereo::STEREOATROPCCW ||
        res.stype == Bond::BondStereo::STEREOATROPCW) {
      using AtomRef = decltype(A::beginAtom(mol, bond));
      std::pair<AtomRef, std::vector<BondRef>> atropAtomAndBondVecs[2];
      CHECK_INVARIANT(AtropisomerBonds::getAtropisomerAtomsAndBonds(
                          mol, bond, atropAtomAndBondVecs),
                      "Could not find atropisomer controlling atoms")

      const auto controllingIdx = [&](unsigned int end, unsigned int which) {
        const auto &[endAtom, endBonds] = atropAtomAndBondVecs[end];
        return A::otherAtomIndex(mol, endBonds[which],
                                 A::atomIndex(mol, endAtom));
      };
      res.controllingAtoms[0] = &atoms[controllingIdx(0, 0)];
      res.controllingAtoms[2] = &atoms[controllingIdx(1, 0)];
      if (atropAtomAndBondVecs[0].second.size() > 1) {
        res.controllingAtoms[1] = &atoms[controllingIdx(0, 1)];
      }
      if (atropAtomAndBondVecs[1].second.size() > 1) {
        res.controllingAtoms[3] = &atoms[controllingIdx(1, 1)];
      }
    }
  }
  return res;
}

template <class Mol, class AtomRef>
void getBonds(const Mol &mol, AtomRef at, BondholderVector &nbrs,
              bool includeChirality, const std::vector<canon_atom> &atoms) {
  using A = MolAccessor<Mol>;
  const auto atomIndex = A::atomIndex(mol, at);
  for (const auto bond : A::atomBonds(mol, at)) {
    nbrs.push_back(makeBondHolder(mol, bond,
                                  A::otherAtomIndex(mol, bond, atomIndex),
                                  includeChirality, atoms));
  }
  std::sort(nbrs.begin(), nbrs.end(), bondholder::greater);
}

template <class Mol>
void basicInitCanonAtom(const Mol &mol, canon_atom &atom, const int &idx,
                        const std::span<int> neighborIds) {
  using A = MolAccessor<Mol>;
  const auto at = A::atomWithIndex(mol, idx);
  if constexpr (hasAtomPointers<Mol>) {
    atom.atom = at;
  }
  atom.index = idx;
  atom.p_symbol = nullptr;
  atom.degree = A::degree(mol, at);
  TEST_ASSERT(neighborIds.size() >= atom.degree);
  atom.nbrIds = neighborIds.first(atom.degree);
  getNbrs(mol, at, atom.nbrIds);
}

template <class Mol>
void advancedInitCanonAtom(const Mol &mol, canon_atom &atom, const int &idx) {
  using A = MolAccessor<Mol>;
  const auto at = atomOf(mol, atom, idx);
  atom.totalNumHs = A::totalNumHs(mol, at);
  atom.isRingStereoAtom =
      (A::chiralTag(mol, at) == Atom::CHI_TETRAHEDRAL_CW ||
       A::chiralTag(mol, at) == Atom::CHI_TETRAHEDRAL_CCW) &&
      A::hasAtomProp(mol, at, common_properties::_ringStereoAtoms);
  atom.hasRingNbr = hasRingNbr(mol, at);
}

//! The body of Canon::initCanonAtoms.
template <class Mol>
void initCanonAtoms(const Mol &mol, std::vector<canon_atom> &atoms,
                    std::span<int> neighborIds, bool includeChirality,
                    bool includeStereoGroups) {
  using A = MolAccessor<Mol>;
  PRECONDITION(neighborIds.size() >= 2 * A::numBonds(mol),
               "neighbor ID storage is too small");
  for (unsigned int i = 0; i < A::numAtoms(mol); ++i) {
    basicInitCanonAtom(mol, atoms[i], i, neighborIds);
    neighborIds = neighborIds.subspan(atoms[i].degree);
    advancedInitCanonAtom(mol, atoms[i], i);
    atoms[i].bonds.reserve(atoms[i].degree);
    getBonds(mol, atomOf(mol, atoms[i], i), atoms[i].bonds, includeChirality,
             atoms);
  }
  if (includeChirality && includeStereoGroups) {
    for (unsigned int groupIdx = 0; groupIdx < A::numStereoGroups(mol);
         ++groupIdx) {
      const auto groupType = A::stereoGroupType(mol, groupIdx);
      for (const auto atom : A::stereoGroupAtoms(mol, groupIdx)) {
        auto &canonAtom = atoms[A::atomIndex(mol, atom)];
        canonAtom.whichStereoGroup = groupIdx + 1;
        canonAtom.typeOfStereoGroup = groupType;
      }
    }
  }
}

//! The body of Canon::detail::initFragmentCanonAtoms.
template <class Mol>
void initFragmentCanonAtoms(const Mol &mol, std::vector<canon_atom> &atoms,
                            bool includeChirality,
                            const std::vector<std::string> *atomSymbols,
                            const std::vector<std::string> *bondSymbols,
                            const boost::dynamic_bitset<> &atomsInPlay,
                            const boost::dynamic_bitset<> &bondsInPlay,
                            std::span<int> neighborIds, bool needsInit) {
  using A = MolAccessor<Mol>;
  needsInit = true;
  PRECONDITION(!atomSymbols || atomSymbols->size() == A::numAtoms(mol),
               "bad atom symbols");
  PRECONDITION(!bondSymbols || bondSymbols->size() == A::numBonds(mol),
               "bad bond symbols");
  PRECONDITION(neighborIds.size() >= 2 * A::numBonds(mol),
               "neighbor ID storage is too small");
  // start by initializing the atoms
  for (const auto atom : A::atoms(mol)) {
    auto i = A::atomIndex(mol, atom);
    auto &atomsi = atoms[i];
    if constexpr (hasAtomPointers<Mol>) {
      atomsi.atom = atom;
    }
    atomsi.index = i;
    // we don't care about overall degree, so we start that at zero, and
    // then count the degree in the fragment itself below.
    atomsi.degree = 0;
    if (atomsInPlay[i]) {
      if (atomSymbols) {
        atomsi.p_symbol = &(*atomSymbols)[i];
      } else {
        atomsi.p_symbol = nullptr;
      }
      if (needsInit) {
        atomsi.nbrIds = neighborIds.first(A::degree(mol, atom));
        neighborIds = neighborIds.subspan(A::degree(mol, atom));
        advancedInitCanonAtom(mol, atomsi, i);
        atomsi.bonds.reserve(4);
      }
    }
  }

  // now deal with the bonds in the fragment.
  // these set the atomic degrees and update the neighbor lists
  if (needsInit) {
    for (const auto bond : A::bonds(mol)) {
      const auto beginIdx = A::beginAtomIndex(mol, bond);
      const auto endIdx = A::endAtomIndex(mol, bond);
      if (!bondsInPlay[A::bondIndex(mol, bond)] || !atomsInPlay[beginIdx] ||
          !atomsInPlay[endIdx]) {
        continue;
      }
      canon_atom &begAt = atoms[beginIdx];
      canon_atom &endAt = atoms[endIdx];
      begAt.nbrIds[begAt.degree++] = endIdx;
      endAt.nbrIds[endAt.degree++] = beginIdx;
      begAt.bonds.push_back(makeBondHolder(mol, bond, endIdx, includeChirality,
                                           atoms, &atomsInPlay, &bondsInPlay));
      endAt.bonds.push_back(makeBondHolder(mol, bond, beginIdx,
                                           includeChirality, atoms,
                                           &atomsInPlay, &bondsInPlay));
      if (bondSymbols) {
        begAt.bonds.back().p_symbol = &(*bondSymbols)[A::bondIndex(mol, bond)];
        endAt.bonds.back().p_symbol = &(*bondSymbols)[A::bondIndex(mol, bond)];
      }
    }
  } else {
    if (bondSymbols) {
      for (auto &atom : atoms) {
        for (auto &bond : atom.bonds) {
          bond.p_symbol = &(*bondSymbols)[bond.bondIdx];
        }
      }
    }
  }

  // and now we can do the last bit for each atom
  for (size_t i = 0; i < A::numAtoms(mol); ++i) {
    if (!atomsInPlay[i]) {
      continue;
    }
    auto &atomsi = atoms[i];
    if (needsInit) {
      // this is the fix for github #1567: we let the atom's degree
      // in the original molecule influence its degree in the fragment
      atomsi.totalNumHs +=
          (A::degree(mol, A::atomWithIndex(mol, i)) - atomsi.degree);
    }

    // and sort our list of neighboring bonds
    std::sort(atomsi.bonds.begin(), atomsi.bonds.end(), bondholder::greater);
  }
}

//! The body of Canon::rankMolAtoms for a molecule with atoms. \c rings are
//! the molecule's rings.
template <class Mol>
void rankMolAtoms(const Mol &mol, const RingInfo &rings,
                  std::vector<unsigned int> &res, bool breakTies,
                  bool includeChirality, bool includeIsotopes,
                  bool includeAtomMaps, bool includeChiralPresence,
                  bool includeStereoGroups, bool useNonStereoRanks,
                  bool includeRingStereo) {
  using A = MolAccessor<Mol>;
  const auto nAtoms = A::numAtoms(mol);
  res.resize(nAtoms);

  std::vector<canon_atom> atoms(nAtoms);
  std::vector<int> neighborIds(2 * A::numBonds(mol));
  initCanonAtoms(mol, atoms, neighborIds, includeChirality,
                 includeStereoGroups);
  AtomCompareFunctor<Mol> ftor(&atoms.front(), mol);
  ftor.df_useIsotopes = includeIsotopes;
  ftor.df_useChirality = includeChirality;
  ftor.df_useChiralityRings = includeChirality && includeRingStereo;
  ftor.df_useAtomMaps = includeAtomMaps;
  ftor.df_useNonStereoRanks = useNonStereoRanks;
  ftor.df_useChiralPresence = includeChiralPresence;

  std::vector<int> order(nAtoms);
  rankWithFunctor(ftor, rings, breakTies, order, true, includeChirality,
                  includeRingStereo, nullptr, nullptr);

  for (unsigned int i = 0; i < nAtoms; ++i) {
    res[order[i]] = atoms[order[i]].index;
  }
}

//! Checks the arguments of Canon::rankFragmentAtoms.
template <class Mol>
void checkFragmentArguments(const Mol &mol,
                            const boost::dynamic_bitset<> &atomsInPlay,
                            const boost::dynamic_bitset<> &bondsInPlay,
                            const std::vector<std::string> *atomSymbols,
                            const std::vector<std::string> *bondSymbols) {
  using A = MolAccessor<Mol>;
  PRECONDITION(atomsInPlay.size() == A::numAtoms(mol), "bad atomsInPlay size");
  PRECONDITION(bondsInPlay.size() == A::numBonds(mol), "bad bondsInPlay size");
  PRECONDITION(!atomSymbols || atomSymbols->size() == A::numAtoms(mol),
               "bad atomSymbols size");
  PRECONDITION(!bondSymbols || bondSymbols->size() == A::numBonds(mol),
               "bad bondSymbols size");
}

//! The body of Canon::rankFragmentAtoms for a molecule with atoms, after
//! checkFragmentArguments. \c rings are the molecule's rings.
template <class Mol>
void rankFragmentAtoms(const Mol &mol, const RingInfo &rings,
                       std::vector<unsigned int> &res,
                       const boost::dynamic_bitset<> &atomsInPlay,
                       const boost::dynamic_bitset<> &bondsInPlay,
                       const std::vector<std::string> *atomSymbols,
                       const std::vector<std::string> *bondSymbols,
                       bool breakTies, bool includeChirality,
                       bool includeIsotopes, bool includeAtomMaps,
                       bool includeChiralPresence, bool includeRingStereo) {
  using A = MolAccessor<Mol>;
  const auto nAtoms = A::numAtoms(mol);
  res.resize(nAtoms);

  std::vector<canon_atom> atoms(nAtoms);
  std::vector<int> neighborIds(2 * A::numBonds(mol));
  initFragmentCanonAtoms(mol, atoms, includeChirality, atomSymbols, bondSymbols,
                         atomsInPlay, bondsInPlay, neighborIds, true);

  AtomCompareFunctor<Mol> ftor(&atoms.front(), mol, &atomsInPlay, &bondsInPlay);
  ftor.df_useIsotopes = includeIsotopes;
  ftor.df_useChirality = includeChirality;
  ftor.df_useAtomMaps = includeAtomMaps;
  ftor.df_useChiralityRings = includeChirality;
  ftor.df_useChiralPresence = includeChiralPresence;

  std::vector<int> order(nAtoms);
  rankWithFunctor(ftor, rings, breakTies, order, true, includeChirality,
                  includeRingStereo, &atomsInPlay, &bondsInPlay);

  for (unsigned int i = 0; i < nAtoms; ++i) {
    res[order[i]] = atoms[order[i]].index;
  }
}
}  // namespace
}  // namespace RDKit::Shared::NewCanon

#endif
