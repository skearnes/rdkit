//
//  Copyright (C) 2001-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/utils.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDThreads.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDKitQueries.h>
#include <GraphMol/Resonance.h>
#include <GraphMol/MolBundle.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolQueries.h>
#include <RDGeneral/Exceptions.h>

#include "SubstructMatch.h"
#include "SubstructUtils.h"
#include "SubstructDetails.h"
#include "RDMolRecursiveMatches.h"

#include <GraphMol/GenericGroups/GenericGroups.h>
#include <boost/smart_ptr.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <limits>
#include <map>
#include <span>
#include <type_traits>

#ifdef RDK_BUILD_THREADSAFE_SSS
#include <mutex>
#include <thread>
#include <future>
#endif

namespace RDKit::detail {
//! An RDMol's atoms and bonds as the graph that vf2.hpp searches, which the
//! functions below give the interface of a Boost graph.
class RDMolGraph {
 public:
  using vertex_descriptor = atomindex_t;
  using vertex_iterator = boost::counting_iterator<atomindex_t>;
  using adjacency_iterator = const atomindex_t *;
  //! A bond, seen from one of its atoms.
  struct edge_descriptor {
    std::uint32_t bond;
    atomindex_t source;
    atomindex_t target;
  };
  //! Walks the bonds of an atom.
  struct out_edge_iterator {
    const std::uint32_t *bond;
    const atomindex_t *neighbor;
    atomindex_t atom;

    edge_descriptor operator*() const { return {*bond, atom, *neighbor}; }
    out_edge_iterator &operator++() {
      ++bond;
      ++neighbor;
      return *this;
    }
    bool operator==(const out_edge_iterator &other) const {
      return bond == other.bond;
    }
  };

  explicit RDMolGraph(const RDMol &mol)
      : d_numAtoms(mol.getNumAtoms()),
        d_bondStarts(mol.getAtomBondStarts()),
        d_neighbors(mol.getOtherAtomIndices()),
        d_bonds(mol.getBondDataIndices()) {}

  unsigned int numAtoms() const { return d_numAtoms; }
  unsigned int degree(atomindex_t atom) const {
    return d_bondStarts[atom + 1] - d_bondStarts[atom];
  }
  std::pair<adjacency_iterator, adjacency_iterator> neighbors(
      atomindex_t atom) const {
    return {d_neighbors + d_bondStarts[atom],
            d_neighbors + d_bondStarts[atom + 1]};
  }
  std::pair<out_edge_iterator, out_edge_iterator> bonds(
      atomindex_t atom) const {
    const auto begin = d_bondStarts[atom];
    const auto end = d_bondStarts[atom + 1];
    return {{d_bonds + begin, d_neighbors + begin, atom},
            {d_bonds + end, d_neighbors + end, atom}};
  }

 private:
  unsigned int d_numAtoms;
  const std::uint32_t *d_bondStarts;
  const atomindex_t *d_neighbors;
  const std::uint32_t *d_bonds;
};
}  // namespace RDKit::detail

// vf2.hpp calls these as boost::num_vertices and so on, so it finds only
// functions declared before it in namespace boost.
namespace boost {
using RDKit::detail::RDMolGraph;
static auto num_vertices(const RDMolGraph &graph) { return graph.numAtoms(); }
static std::pair<RDMolGraph::vertex_iterator, RDMolGraph::vertex_iterator>
vertices(const RDMolGraph &graph) {
  return {RDMolGraph::vertex_iterator(0),
          RDMolGraph::vertex_iterator(graph.numAtoms())};
}
static auto out_degree(RDMolGraph::vertex_descriptor atom,
                       const RDMolGraph &graph) {
  return graph.degree(atom);
}
static auto adjacent_vertices(RDMolGraph::vertex_descriptor atom,
                              const RDMolGraph &graph) {
  return graph.neighbors(atom);
}
static auto out_edges(RDMolGraph::vertex_descriptor atom,
                      const RDMolGraph &graph) {
  return graph.bonds(atom);
}
static auto source(const RDMolGraph::edge_descriptor &bond,
                   const RDMolGraph &) {
  return bond.source;
}
static auto target(const RDMolGraph::edge_descriptor &bond,
                   const RDMolGraph &) {
  return bond.target;
}
static std::pair<RDMolGraph::edge_descriptor, bool> edge(
    RDMolGraph::vertex_descriptor atom1, RDMolGraph::vertex_descriptor atom2,
    const RDMolGraph &graph) {
  for (auto [bond, end] = graph.bonds(atom1); bond != end; ++bond) {
    if ((*bond).target == atom2) {
      return {*bond, true};
    }
  }
  return {{}, false};
}
}  // namespace boost

#include "vf2.hpp"

namespace RDKit {

namespace detail {

namespace {
template <class Mol>
using Parameters =
    std::conditional_t<std::is_same_v<Mol, RDMol>,
                       RDMolSubstructMatchParameters, SubstructMatchParameters>;

template <class Mol>
bool hasChiralLabel(Shared::AtomHandle<const Mol> at) {
  PRECONDITION(at, "bad atom");
  return at->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ||
         at->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW;
}

template <class Mol>
bool enhancedStereoIsOK(
    Shared::MolHandle<const Mol> mol, Shared::MolHandle<const Mol> query,
    std::unordered_map<unsigned int, unsigned int> &q_to_mol,
    const std::unordered_map<unsigned int, unsigned int> &molStereoGroups,
    const std::unordered_map<unsigned int, bool> &matches) {
  // the index of each atom's query group
  std::unordered_map<unsigned int, unsigned int> molAtomsToQueryGroups;
  constexpr auto noGroup = std::numeric_limits<unsigned int>::max();

  // If the query has stereo groups:
  // * OR only matches AND or OR (not absolute)
  // * AND only matches OR
  for (unsigned int sgIdx = 0; const auto sg : query.getStereoGroups()) {
    const auto groupIdx = sgIdx++;
    if (sg.getGroupType() == StereoGroupType::STEREO_ABSOLUTE) {
      continue;
    }
    // StereoGroup const* matched_mol_group = nullptr;
    const bool is_and = sg.getGroupType() == StereoGroupType::STEREO_AND;
    for (const auto a : sg.getAtoms()) {
      const auto mol_group = molStereoGroups.find(q_to_mol[a->getIdx()]);
      if (mol_group == molStereoGroups.end()) {
        // group matching absolute. not ok.
        return false;
      } else if (is_and && mol.stereoGroupType(mol_group->second) !=
                               StereoGroupType::STEREO_AND) {
        // AND matching OR. not ok.
        return false;
      }

      molAtomsToQueryGroups[q_to_mol[a->getIdx()]] = groupIdx;
    }
  }

  // If the mol has stereo groups:
  // * All atoms must either be the same or opposite, you can't mix
  // * Only one stereogroup must cover all matched atoms in the mol stereo group
  for (const auto sg : mol.getStereoGroups()) {
    if (sg.getGroupType() == StereoGroupType::STEREO_ABSOLUTE) {
      continue;
    }
    bool doesMatch = false;
    bool seen = false;
    auto QGroup = noGroup;

    for (const auto a : sg.getAtoms()) {
      auto thisDoesMatch = matches.find(a->getIdx());
      if (thisDoesMatch == matches.end()) {
        // not matched
        continue;
      }

      auto pos = molAtomsToQueryGroups.find(a->getIdx());
      auto thisQGroup =
          pos == molAtomsToQueryGroups.end() ? noGroup : pos->second;
      if (!seen) {
        doesMatch = thisDoesMatch->second;
        QGroup = thisQGroup;
        seen = true;
      } else if (doesMatch != thisDoesMatch->second) {
        // diastereomer. not ok.
        return false;
      } else if (thisQGroup != QGroup) {
        // mix of groups in query. not ok.
        return false;
      }
    }
  }

  return true;
}

}  // namespace

typedef struct {
  ResonanceMolSupplier &resMolSupplier;
  const ROMol &query;
  const SubstructMatchParameters &params;
} ResSubstructMatchHelperArgs_;

bool insertIfNeeded(std::set<MatchVectType> &matches, const MatchVectType &m) {
  bool shouldInsert = true;
  std::unordered_set<int> matchAsSet;
  std::transform(m.begin(), m.end(),
                 std::inserter(matchAsSet, matchAsSet.begin()),
                 [](const std::pair<int, int> &p) { return p.second; });
  for (auto it = matches.begin(); it != matches.end(); ++it) {
    std::unordered_set<int> existingMatchAsSet;
    std::transform(
        it->begin(), it->end(),
        std::inserter(existingMatchAsSet, existingMatchAsSet.begin()),
        [](const std::pair<int, int> &p) { return p.second; });
    if (matchAsSet == existingMatchAsSet) {
      if (m < *it) {
        matches.erase(it);
      } else {
        shouldInsert = false;
      }
      break;
    }
  }
  if (shouldInsert) {
    matches.insert(m);
  }
  return shouldInsert;
}

bool tryToInsert(std::set<MatchVectType> &matches, const MatchVectType &match,
                 const SubstructMatchParameters &params) {
  if (matches.size() == params.maxMatches) {
    return false;
  }
  if (!params.uniquify) {
    matches.insert(match);
  } else {
    insertIfNeeded(matches, match);
  }
  return true;
}

void ResSubstructMatchHelper_(const ResSubstructMatchHelperArgs_ &args,
                              std::set<MatchVectType> *matches, unsigned int bi,
                              unsigned int ei);

typedef std::vector<
    std::pair<MolGraph::vertex_descriptor, MolGraph::vertex_descriptor>>
    ssPairType;

namespace {
template <class Mol>
FinalCheckState makeFinalCheckState(Shared::MolHandle<const Mol> query,
                                    Shared::MolHandle<const Mol> mol,
                                    const Parameters<Mol> &params) {
  FinalCheckState state;
  if (params.useEnhancedStereo) {
    for (unsigned int sgIdx = 0; const auto sg : mol.getStereoGroups()) {
      const auto groupIdx = sgIdx++;
      if (sg.getGroupType() == StereoGroupType::STEREO_ABSOLUTE) {
        continue;
      }
      for (const auto a : sg.getAtoms()) {
        state.molStereoGroups[a->getIdx()] = groupIdx;
      }
    }
  }
  state.jointRingAtoms = query.collectJRConstraints();
  return state;
}

//! The body of MolMatchFinalCheckFunctor.
template <class Mol>
struct FinalCheck {
  const Shared::MolHandle<const Mol> d_query;
  const Shared::MolHandle<const Mol> d_mol;
  const Parameters<Mol> &d_params;
  FinalCheckState &d_state;

  bool operator()(const std::uint32_t q_c[], const std::uint32_t m_c[]) const;
  bool checkJointRings(
      std::span<const std::uint32_t> queryToMolAtomIndices) const;
};

template <class Mol>
bool FinalCheck<Mol>::checkJointRings(
    const std::span<const std::uint32_t> queryToMolAtomIndices) const {
  const RingInfo *rInfo = d_mol.getRingInfo();
  const auto atomRings = [&rInfo,
                          &queryToMolAtomIndices](unsigned int qAtomIdx) {
    return rInfo->atomMembers(queryToMolAtomIndices[qAtomIdx]);
  };  // ring indices of the atom in mol where aAtomIdx would be mapped to

  for (auto &[joint, excluded] : d_state.jointRingAtoms) {
    if (joint.empty()) {
      continue;
    }
    // 1. The intersection of rings for all joint atoms must NOT be empty:
    // $J_i$: $R_i:=\bigcap_{a_j\in A_i}SSR(a_j)$
    // we can do this with bit-logic => \cap <=> &
    // 2. The intersetion between the rings of every excluded atom and the
    // joint rings must BE empty:
    // $\neg J_i$: \forall a_i \in J_i: $R_i \cap SSR(a_j)=\emptyset$

    // collecting all rings for all jr atoms might be a bit an overhead for
    // atoms with many rings, therefore, we do it atom wise => test all rings
    // for one atoms (using the one with the least ring members should be the
    // most efficent)

    const auto refAtom =
        std::ranges::min_element(joint, {}, [&atomRings](const auto qAtomIdx) {
          return atomRings(qAtomIdx).size();
        });

    bool jointRingExists = false;
    for (const auto ringIdx : atomRings(*refAtom)) {
      const auto containsRing = [&atomRings, ringIdx](const auto qAtomIdx) {
        return std::ranges::binary_search(atomRings(qAtomIdx), ringIdx);
      };

      if (!std::ranges::all_of(joint, containsRing)) {
        continue;
      }

      jointRingExists = true;

      if (std::ranges::any_of(excluded, containsRing)) {
        return false;
      }
    }

    if (!jointRingExists) {
      return false;
    }
  }
  return true;
}

template <class Mol>
bool FinalCheck<Mol>::operator()(const std::uint32_t q_c[],
                                 const std::uint32_t m_c[]) const {
  if (d_params.extraFinalCheck || d_params.useGenericMatchers ||
      d_state.jointRingAtoms.size()) {
    const std::span<const std::uint32_t> aids(m_c, d_query.getNumAtoms());
    if constexpr (std::is_same_v<Mol, ROMol>) {
      if (d_params.useGenericMatchers &&
          !GenericGroups::genericAtomMatcher(d_mol, d_query, aids)) {
        return false;
      }
    }
    if (d_params.extraFinalCheck && !d_params.extraFinalCheck(d_mol, aids)) {
      return false;
    }
    if (d_state.jointRingAtoms.size() && !checkJointRings(aids)) {
      return false;
    }
  }

  FinalCheckState::HashedStorageType match;
  if (d_params.uniquify) {
    match.resize(d_mol.getNumAtoms());
#ifdef RDK_INTERNAL_BITSET_HAS_HASH
    match.reset();
#else
    std::fill(match.begin(), match.end(), 0);
#endif
    for (unsigned int i = 0; i < d_query.getNumAtoms(); ++i) {
      match[m_c[i]] = 1;
    }
    if (d_state.matchesSeen.find(match) != d_state.matchesSeen.end()) {
      return false;
    }
  }

  if (!d_params.useChirality) {
    if (d_params.uniquify) {
      d_state.matchesSeen.insert(match);
    }
    return true;
  }

  std::unordered_map<unsigned int, bool> matches;

  // check chiral atoms:
  for (unsigned int i = 0; i < d_query.getNumAtoms(); ++i) {
    const auto qAt = d_query.getAtomWithIdx(q_c[i]);

    // With less than 3 neighbors we can't establish CW/CCW parity,
    // so query will be a match if it has any kind of chirality.
    if (qAt->getDegree() < 3 || !hasChiralLabel(qAt)) {
      continue;
    }
    const auto mAt = d_mol.getAtomWithIdx(m_c[i]);
    if (!hasChiralLabel(mAt)) {
      if (d_params.specifiedStereoQueryMatchesUnspecified) {
        continue;
      }
      return false;
    }
    if (qAt->getDegree() > mAt->getDegree()) {
      return false;
    }

    INT_LIST qOrder;
    INT_LIST mOrder;
    for (unsigned int j = 0; j < d_query.getNumAtoms(); ++j) {
      const auto qB = d_query.getBondBetweenAtoms(q_c[i], q_c[j]);
      const auto mB = d_mol.getBondBetweenAtoms(m_c[i], m_c[j]);
      if (qB && mB) {
        mOrder.push_back(mB->getIdx());
        qOrder.push_back(qB->getIdx());
        if (mOrder.size() == qAt->getDegree()) {
          break;
        }
      }
    }
    CHECK_INVARIANT(qOrder.size() == qAt->getDegree(), "missing matches");
    CHECK_INVARIANT(qOrder.size() == mOrder.size(), "bad matches");
    int qPermCount = qAt->getPerturbationOrder(qOrder);

    unsigned unmatchedNeighbors = mAt->getDegree() - mOrder.size();
    mOrder.insert(mOrder.end(), unmatchedNeighbors, -1);

    INT_LIST moOrder;
    for (const auto &bond : d_mol.atomBonds(mAt)) {
      const int dbidx = bond->getIdx();
      if (std::find(mOrder.begin(), mOrder.end(), dbidx) != mOrder.end()) {
        moOrder.push_back(dbidx);
      } else {
        moOrder.push_back(-1);
      }
    }

    const int mPermCount =
        static_cast<int>(countSwapsToInterconvert(moOrder, mOrder));

    const bool requireMatch = qPermCount % 2 == mPermCount % 2;
    const bool labelsMatch = qAt->getChiralTag() == mAt->getChiralTag();
    const bool matchOK = requireMatch == labelsMatch;

    // if this is not part of a stereogroup and doesn't match, return false
    const auto msg = d_state.molStereoGroups.find(m_c[i]);
    if (msg == d_state.molStereoGroups.end()) {
      if (!matchOK) {
        return false;
      }
    } else {
      matches[m_c[i]] = matchOK;
    }
  }

  std::unordered_map<unsigned int, unsigned int> q_to_mol;
  for (unsigned int j = 0; j < d_query.getNumAtoms(); ++j) {
    q_to_mol[q_c[j]] = m_c[j];
  }

  if (d_params.useEnhancedStereo) {
    if (!enhancedStereoIsOK(d_mol, d_query, q_to_mol, d_state.molStereoGroups,
                            matches)) {
      return false;
    }
  }

  // now check double bonds
  for (const auto qBnd : d_query.bonds()) {
    if (qBnd->getBondType() != Bond::DOUBLE ||
        qBnd->getStereo() <= Bond::STEREOANY) {
      continue;
    }

    // don't think this can actually happen, but check to be sure:
    if (qBnd->getStereoAtoms().size() != 2) {
      continue;
    }

    const auto mBnd = d_mol.getBondBetweenAtoms(
        q_to_mol[qBnd->getBeginAtomIdx()], q_to_mol[qBnd->getEndAtomIdx()]);
    CHECK_INVARIANT(mBnd, "Matching bond not found");
    if (mBnd->getBondType() != Bond::DOUBLE) {
      continue;
    }

    if (!d_params.specifiedStereoQueryMatchesUnspecified &&
        mBnd->getStereo() <= Bond::STEREOANY) {
      return false;
    }

    // don't think this can actually happen, but check to be sure:
    if (mBnd->getStereoAtoms().size() != 2) {
      continue;
    }

    unsigned int end1Matches = 0;
    unsigned int end2Matches = 0;
    if (q_to_mol[qBnd->getBeginAtomIdx()] == mBnd->getBeginAtomIdx()) {
      // query Begin == mol Begin
      if (q_to_mol[qBnd->getStereoAtoms()[0]] ==
          static_cast<unsigned>(mBnd->getStereoAtoms()[0])) {
        end1Matches = 1;
      }
      if (q_to_mol[qBnd->getStereoAtoms()[1]] ==
          static_cast<unsigned>(mBnd->getStereoAtoms()[1])) {
        end2Matches = 1;
      }
    } else {
      // query End == mol Begin
      if (q_to_mol[qBnd->getStereoAtoms()[0]] ==
          static_cast<unsigned>(mBnd->getStereoAtoms()[1])) {
        end1Matches = 1;
      }
      if (q_to_mol[qBnd->getStereoAtoms()[1]] ==
          static_cast<unsigned>(mBnd->getStereoAtoms()[0])) {
        end2Matches = 1;
      }
    }

    const unsigned totalMatches = end1Matches + end2Matches;
    const auto mStereo =
        Chirality::translateEZLabelToCisTrans(mBnd->getStereo());
    const auto qStereo =
        Chirality::translateEZLabelToCisTrans(qBnd->getStereo());

    if (mStereo == qStereo && totalMatches == 1) {
      return false;
    }
    if (mStereo != qStereo && totalMatches != 1) {
      return false;
    }
  }
  if (d_params.uniquify) {
    d_state.matchesSeen.insert(match);
  }
  return true;
}

}  // namespace
}  // namespace detail

MolMatchFinalCheckFunctor::MolMatchFinalCheckFunctor(
    const ROMol &query, const ROMol &mol, const SubstructMatchParameters &ps)
    : d_query(query),
      d_mol(mol),
      d_params(ps),
      d_state(detail::makeFinalCheckState(Shared::MolHandle(query),
                                          Shared::MolHandle(mol), ps)) {}

bool MolMatchFinalCheckFunctor::operator()(const std::uint32_t q_c[],
                                           const std::uint32_t m_c[]) {
  return detail::FinalCheck<ROMol>{Shared::MolHandle(d_query),
                                   Shared::MolHandle(d_mol), d_params,
                                   d_state}(q_c, m_c);
}

namespace detail {
namespace {
//! \name The graph, atoms, and bonds of a molecule, for the functors below
//! @{
const MolGraph &graph(const ROMol &mol) { return mol.getTopology(); }
const Atom *atom(const ROMol &mol, unsigned int idx) { return mol[idx]; }
const Bond *bond(const ROMol &mol, MolGraph::edge_descriptor edge) {
  return mol[edge];
}
RDMolGraph graph(const RDMol &mol) { return RDMolGraph(mol); }
RDMol::ConstAtomHandle atom(const RDMol &mol, unsigned int idx) {
  return {mol, idx};
}
RDMol::ConstBondHandle bond(const RDMol &mol,
                            RDMolGraph::edge_descriptor edge) {
  return {mol, edge.bond};
}
//! @}

//! What a search of an ROMol keeps in place of RDMolRecursiveMatches: nothing,
//! as MatchSubqueries stores the matches in the query.
struct ROMolRecursiveMatches {};

bool atomCompat(const Atom *a1, const Atom *a2,
                const SubstructMatchParameters &ps,
                const ROMolRecursiveMatches &) {
  return RDKit::atomCompat(a1, a2, ps);
}
bool bondCompat(const Bond *b1, const Bond *b2,
                const SubstructMatchParameters &ps,
                const ROMolRecursiveMatches &) {
  return RDKit::bondCompat(b1, b2, ps);
}
}  // namespace

template <class Mol, class RecursiveMatches>
class AtomLabelFunctor {
 public:
  AtomLabelFunctor(const Mol &query, const Mol &mol, const Parameters<Mol> &ps,
                   const RecursiveMatches &recursiveMatches)
      : d_query(query),
        d_mol(mol),
        d_params(ps),
        d_recursiveMatches(recursiveMatches) {};

  bool operator()(unsigned int i, unsigned int j) const {
    bool res = false;
    if (d_params.useChirality) {
      const auto qAt = atom(d_query, i);
      if (qAt->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ||
          qAt->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW) {
        const auto mAt = atom(d_mol, j);
        if (!d_params.specifiedStereoQueryMatchesUnspecified &&
            mAt->getChiralTag() != Atom::CHI_TETRAHEDRAL_CW &&
            mAt->getChiralTag() != Atom::CHI_TETRAHEDRAL_CCW) {
          return false;
        }
      }
    }
    res = atomCompat(atom(d_query, i), atom(d_mol, j), d_params,
                     d_recursiveMatches);
    return res;
  }

 private:
  const Mol &d_query;
  const Mol &d_mol;
  const Parameters<Mol> &d_params;
  const RecursiveMatches &d_recursiveMatches;
};
template <class Mol, class RecursiveMatches>
class BondLabelFunctor {
 public:
  BondLabelFunctor(const Mol &query, const Mol &mol, const Parameters<Mol> &ps,
                   const RecursiveMatches &recursiveMatches)
      : d_query(query),
        d_mol(mol),
        d_params(ps),
        d_recursiveMatches(recursiveMatches) {};
  template <class Edge>
  bool operator()(Edge i, Edge j) const {
    if (d_params.useChirality) {
      const auto qBnd = bond(d_query, i);
      if (qBnd->getBondType() == Bond::DOUBLE &&
          qBnd->getStereo() > Bond::STEREOANY) {
        const auto mBnd = bond(d_mol, j);
        if (mBnd->getBondType() == Bond::DOUBLE &&
            !d_params.specifiedStereoQueryMatchesUnspecified &&
            mBnd->getStereo() <= Bond::STEREOANY) {
          return false;
        }
      }
    }
    bool res = bondCompat(bond(d_query, i), bond(d_mol, j), d_params,
                          d_recursiveMatches);
    return res;
  }

 private:
  const Mol &d_query;
  const Mol &d_mol;
  const Parameters<Mol> &d_params;
  const RecursiveMatches &d_recursiveMatches;
};
void ResSubstructMatchHelper_(const ResSubstructMatchHelperArgs_ &args,
                              std::set<MatchVectType> *matches, unsigned int bi,
                              unsigned int ei) {
  for (unsigned int i = bi;
       (matches->size() < args.params.maxMatches) && (i < ei); ++i) {
    std::unique_ptr<ROMol> mol{args.resMolSupplier[i]};
    std::vector<MatchVectType> matchesTmp =
        SubstructMatch(*mol, args.query, args.params);
    for (const auto &match : matchesTmp) {
      if (!tryToInsert(*matches, match, args.params)) {
        break;
      }
    }
  }
};

std::vector<RecursiveStructureQuery *> locked;
RecursiveLocker::RecursiveLocker(const size_t numAtoms,
                                 const bool recursionPossible) {
  if (recursionPossible) {
    locked.reserve(numAtoms);
  }
}

RecursiveLocker::~RecursiveLocker() {
  for (auto v : locked) {
    if (df_clearOnDestruct) {
      v->clear();
    }
#ifdef RDK_BUILD_THREADSAFE_SSS
    v->d_mutex.unlock();
#endif
  }
}

// A minimal container which satisfies the vf2_all() output-sequence interface
// but only counts matches instead of storing them.
struct MatchCounter {
  using value_type = ssPairType;

  void clear() { d_count = 0; }
  void resize(size_t) { d_count = 0; }
  void reserve(size_t) {}

  bool empty() const { return d_count == 0; }
  size_t size() const { return d_count; }

  void push_back(const value_type &) { ++d_count; }

 private:
  size_t d_count = 0;
};

namespace {
//! Adds the matches of \c query in \c mol to \c pms, which MatchCounter's
//! interface describes, and returns whether there are any.
template <class Mol, class RecursiveMatches, class Matches>
bool findMatches(const Mol &mol, const Mol &query,
                 const Parameters<Mol> &params,
                 const RecursiveMatches &recursiveMatches, Matches &pms) {
  AtomLabelFunctor atomLabeler(query, mol, params, recursiveMatches);
  BondLabelFunctor bondLabeler(query, mol, params, recursiveMatches);
  const Shared::MolHandle<const Mol> queryHandle(query);
  const Shared::MolHandle<const Mol> molHandle(mol);
  auto finalCheckState = makeFinalCheckState(queryHandle, molHandle, params);
  const FinalCheck<Mol> matchChecker{queryHandle, molHandle, params,
                                     finalCheckState};
  return boost::vf2_all(graph(query), graph(mol), atomLabeler, bondLabeler,
                        matchChecker, pms, params.maxMatches);
}

void checkParameters(const RDMolSubstructMatchParameters &params) {
  if (params.useGenericMatchers) {
    throw ValueErrorException(
        "useGenericMatchers needs the generic group matchers, which RDMol does "
        "not have yet");
  }
}

//! Converts the matches of a query with \c nQueryAtoms atoms.
std::vector<MatchVectType> toMatchVects(const std::vector<ssPairType> &pms,
                                        unsigned int nQueryAtoms) {
  std::vector<MatchVectType> matches;
  matches.reserve(pms.size());
  MatchVectType matchVect(nQueryAtoms);
  for (const auto &pairs : pms) {
    for (const auto &pair : pairs) {
      matchVect[pair.first] = pair;
    }
    matches.push_back(matchVect);
  }
  return matches;
}
}  // namespace
}  // namespace detail

RDMolSubstructMatchParameters::RDMolSubstructMatchParameters(
    const SubstructMatchParameters &params)
    : SubstructMatchParameters(params) {
  if (params.extraFinalCheck || params.extraAtomCheck ||
      params.extraBondCheck) {
    throw ValueErrorException(
        "extraFinalCheck, extraAtomCheck, and extraBondCheck of "
        "SubstructMatchParameters take an ROMol: to search an RDMol, set those "
        "of RDMolSubstructMatchParameters");
  }
}

// ----------------------------------------------
//
// find all matches
std::vector<MatchVectType> SubstructMatch(
    const ROMol &mol, const ROMol &query,
    const SubstructMatchParameters &params) {
  std::vector<MatchVectType> matches;
  const auto &mNumAtoms = mol.getNumAtoms();
  const auto &qNumAtoms = query.getNumAtoms();
  if (!mNumAtoms || !qNumAtoms || qNumAtoms > mNumAtoms) {
    return matches;
  }

  detail::RecursiveLocker locker(query.getNumAtoms(), params.recursionPossible);

  if (params.recursionPossible) {
    detail::SUBQUERY_MAP subqueryMap;
    ROMol::ConstAtomIterator atIt;
    for (const auto atom : query.atoms()) {
      if (atom->hasQuery()) {
        // std::cerr<<"recurse from atom "<<(*atIt)->getIdx()<<std::endl;
        detail::MatchSubqueries(mol, atom->getQuery(), params, subqueryMap,
                                locker.locked);
      }
    }
  }

  std::vector<detail::ssPairType> pms;
  if (detail::findMatches(mol, query, params, detail::ROMolRecursiveMatches(),
                          pms)) {
    matches = detail::toMatchVects(pms, qNumAtoms);
  }
  return matches;
}

unsigned int SubstructMatchCount(const ROMol &mol, const ROMol &query,
                                 const SubstructMatchParameters &params) {
  if (!mol.getNumAtoms() || !query.getNumAtoms()) {
    return 0;
  }

  detail::RecursiveLocker locker(query.getNumAtoms(), params.recursionPossible);

  if (params.recursionPossible) {
    detail::SUBQUERY_MAP subqueryMap;
    for (const auto atom : query.atoms()) {
      if (atom->hasQuery()) {
        detail::MatchSubqueries(mol, atom->getQuery(), params, subqueryMap,
                                locker.locked);
      }
    }
  }

  detail::MatchCounter counter;
  detail::findMatches(mol, query, params, detail::ROMolRecursiveMatches(),
                      counter);
  return static_cast<unsigned int>(counter.size());
}

std::vector<MatchVectType> SubstructMatch(
    const RDMol &mol, const RDMol &query,
    const RDMolSubstructMatchParameters &params) {
  std::vector<MatchVectType> matches;
  const auto qNumAtoms = query.getNumAtoms();
  detail::checkParameters(params);
  if (!mol.getNumAtoms() || !qNumAtoms || qNumAtoms > mol.getNumAtoms()) {
    return matches;
  }
  detail::RDMolRecursiveMatches::BySerialNumber bySerialNumber;
  const detail::RDMolRecursiveMatches recursiveMatches(mol, query, params,
                                                       bySerialNumber);
  std::vector<detail::ssPairType> pms;
  if (detail::findMatches(mol, query, params, recursiveMatches, pms)) {
    matches = detail::toMatchVects(pms, qNumAtoms);
  }
  return matches;
}

unsigned int SubstructMatchCount(const RDMol &mol, const RDMol &query,
                                 const RDMolSubstructMatchParameters &params) {
  detail::checkParameters(params);
  if (!mol.getNumAtoms() || !query.getNumAtoms()) {
    return 0;
  }
  detail::RDMolRecursiveMatches::BySerialNumber bySerialNumber;
  const detail::RDMolRecursiveMatches recursiveMatches(mol, query, params,
                                                       bySerialNumber);
  detail::MatchCounter counter;
  detail::findMatches(mol, query, params, recursiveMatches, counter);
  return static_cast<unsigned int>(counter.size());
}

std::vector<MatchVectType> SubstructMatch(
    const MolBundle &bundle, const ROMol &query,
    const SubstructMatchParameters &params) {
  std::vector<MatchVectType> res;
  for (unsigned int i = 0; i < bundle.size() && res.empty(); ++i) {
    res = SubstructMatch(*bundle[i], query, params);
  }
  return res;
}

std::vector<MatchVectType> SubstructMatch(
    const ROMol &mol, const MolBundle &query,
    const SubstructMatchParameters &params) {
  std::vector<MatchVectType> res;
  for (unsigned int i = 0; i < query.size() && res.empty(); ++i) {
    res = SubstructMatch(mol, *query[i], params);
  }
  return res;
}

std::vector<MatchVectType> SubstructMatch(
    const MolBundle &mol, const MolBundle &query,
    const SubstructMatchParameters &params) {
  std::vector<MatchVectType> res;
  for (unsigned int i = 0; i < mol.size() && res.empty(); ++i) {
    for (unsigned int j = 0; j < query.size() && res.empty(); ++j) {
      res = SubstructMatch(*mol[i], *query[j], params);
    }
  }
  return res;
}

// ----------------------------------------------
//
// find all matches in a ResonanceMolSupplier object
//
//
std::vector<MatchVectType> SubstructMatch(
    ResonanceMolSupplier &resMolSupplier, const ROMol &query,
    const SubstructMatchParameters &params) {
  std::set<MatchVectType> matches;
  detail::ResSubstructMatchHelperArgs_ args = {resMolSupplier, query, params};
  unsigned int nt =
      std::min(resMolSupplier.length(), getNumThreadsToUse(params.numThreads));
  if (nt == 1) {
    detail::ResSubstructMatchHelper_(args, &matches, 0,
                                     resMolSupplier.length());
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  else {
    std::vector<std::future<void>> tg;
    std::vector<std::unique_ptr<std::set<MatchVectType>>> matchesThread(nt);
    unsigned int ei = 0;
    double dpt =
        static_cast<double>(resMolSupplier.length()) / static_cast<double>(nt);
    double dc = 0.0;
    for (unsigned int ti = 0; ti < nt; ++ti) {
      matchesThread[ti] = std::make_unique<std::set<MatchVectType>>();
      unsigned int bi = ei;
      dc += dpt;
      ei = static_cast<unsigned int>(floor(dc));
      tg.emplace_back(std::async(std::launch::async,
                                 detail::ResSubstructMatchHelper_, args,
                                 matchesThread[ti].get(), bi, ei));
    }
    for (auto &fut : tg) {
      fut.get();
    }

    for (unsigned int ti = 0; ti < nt; ++ti) {
      for (const auto &match : *matchesThread[ti]) {
        if (!detail::tryToInsert(matches, match, args.params)) {
          break;
        }
      }
    }
  }
#endif
  return std::vector<MatchVectType>(matches.begin(), matches.end());
}

namespace detail {
namespace {
//! The parameters for the search for a recursive query.
template <class SearchParameters>
SearchParameters recursiveParameters(const SearchParameters &params) {
  SearchParameters lparams = params;
  lparams.maxMatches = std::max(params.maxRecursiveMatches, params.maxMatches);
  lparams.uniquify = false;
  return lparams;
}

//! Returns the atoms of \c mol that the root atom of a recursive query's
//! molecule matches.
template <class Mol, class RecursiveMatches>
std::vector<int> findRootMatches(const Mol &mol, const Mol &query,
                                 const Parameters<Mol> &lparams,
                                 const RecursiveMatches &recursiveMatches) {
  std::vector<int> matches;
  std::vector<detail::ssPairType> pms;
  if (findMatches(mol, query, lparams, recursiveMatches, pms)) {
    matches.reserve(pms.size());
    int rootIdx = 0;
    const bool hasRoot = Shared::MolHandle<const Mol>(query).getPropIfPresent(
        common_properties::_queryRootAtom, rootIdx);
    for (const auto &pairs : pms) {
      if (!hasRoot) {
        matches.push_back(pairs.begin()->second);
      } else {
        bool found = false;
        for (const auto &pairIter : pairs) {
          if (pairIter.first == static_cast<unsigned int>(rootIdx)) {
            matches.push_back(pairIter.second);
            found = true;
            break;
          }
        }
        if (!found) {
          BOOST_LOG(rdErrorLog)
              << "no match found for queryRootAtom" << std::endl;
        }
      }
      if (matches.size() == lparams.maxMatches) {
        break;
      }
    }
  }
  return matches;
}
}  // namespace

unsigned int RecursiveMatcher(const ROMol &mol, const ROMol &query,
                              std::vector<int> &matches,
                              SUBQUERY_MAP &subqueryMap,
                              const SubstructMatchParameters &params,
                              std::vector<RecursiveStructureQuery *> &locked) {
  const auto lparams = recursiveParameters(params);
  for (auto qAtom : query.atoms()) {
    if (qAtom->hasQuery()) {
      MatchSubqueries(mol, qAtom->getQuery(), lparams, subqueryMap, locked);
    }
  }
  matches = findRootMatches(mol, query, lparams, ROMolRecursiveMatches());
  return matches.size();
}

void MatchSubqueries(const ROMol &mol, QueryAtom::QUERYATOM_QUERY *query,
                     const SubstructMatchParameters &params,
                     SUBQUERY_MAP &subqueryMap,
                     std::vector<RecursiveStructureQuery *> &locked) {
  PRECONDITION(query, "bad query");
  if (query->getDescription() == "RecursiveStructure") {
    auto *rsq = (RecursiveStructureQuery *)query;
#ifdef RDK_BUILD_THREADSAFE_SSS
    rsq->d_mutex.lock();
#endif
    locked.push_back(rsq);
    rsq->clear();
    rsq->setInitialized(true);
    bool matchDone = false;
    if (rsq->getSerialNumber() &&
        subqueryMap.find(rsq->getSerialNumber()) != subqueryMap.end()) {
      // we've matched an equivalent serial number before, just
      // copy in the matches:
      matchDone = true;
      auto orsq =
          (const RecursiveStructureQuery *)subqueryMap[rsq->getSerialNumber()];
      for (auto setIter = orsq->beginSet(); setIter != orsq->endSet();
           ++setIter) {
        rsq->insert(*setIter);
      }
    }

    if (!matchDone) {
      ROMol const *queryMol = rsq->getQueryMol();
      // in case we are reusing this query, clear its contents now.
      if (queryMol) {
        std::vector<int> matchStarts;
        unsigned int res = RecursiveMatcher(mol, *queryMol, matchStarts,
                                            subqueryMap, params, locked);
        if (res) {
          for (int &matchStart : matchStarts) {
            rsq->insert(matchStart);
          }
        }
      }
      if (rsq->getSerialNumber()) {
        subqueryMap[rsq->getSerialNumber()] = query;
      }
    }
  }

  // now recurse over our children (these things can be nested)
  for (auto childIt = query->beginChildren(); childIt != query->endChildren();
       ++childIt) {
    MatchSubqueries(mol, childIt->get(), params, subqueryMap, locked);
  }
}

//! Whether a query is a recursive query or has one inside. Every search asks
//! this of every query atom, so it reads descriptions, which is faster than
//! a dynamic_cast.
static bool hasRecursiveQuery(const RDMol::QUERYATOM_QUERY &query) {
  return query.getDescription() == "RecursiveStructure" ||
         std::any_of(
             query.beginChildren(), query.endChildren(),
             [](const auto &child) { return hasRecursiveQuery(*child); });
}

struct RDMolRecursiveMatches::Search {
  const RDMol &mol;
  const RDMolSubstructMatchParameters &params;
  BySerialNumber &bySerialNumber;

  //! The atoms that a recursive query matches, leaving out its negation.
  Atoms findAtoms(const RDMolRecursiveStructureQuery &query) {
    const auto serialNumber = query.getSerialNumber();
    if (serialNumber) {
      if (const auto found = bySerialNumber.find(serialNumber);
          found != bySerialNumber.end()) {
        return found->second;
      }
    }
    auto atoms = std::make_shared<boost::dynamic_bitset<>>(mol.getNumAtoms());
    if (params.recursionPossible) {
      const auto lparams = recursiveParameters(params);
      const auto &queryMol = query.getQueryMol();
      const RDMolRecursiveMatches recursiveMatches(mol, queryMol, lparams,
                                                   bySerialNumber);
      for (const auto atomIdx :
           findRootMatches(mol, queryMol, lparams, recursiveMatches)) {
        atoms->set(atomIdx);
      }
    }
    if (serialNumber) {
      bySerialNumber[serialNumber] = atoms;
    }
    return atoms;
  }
};

RDMolRecursiveMatches::RDMolRecursiveMatches(
    const RDMol &mol, const RDMol &query,
    const RDMolSubstructMatchParameters &params,
    BySerialNumber &bySerialNumber) {
  Search search{mol, params, bySerialNumber};
  for (atomindex_t atomIdx = 0; atomIdx < query.getNumAtoms(); ++atomIdx) {
    const auto *atomQuery = query.getAtomQuery(atomIdx);
    if (atomQuery && hasRecursiveQuery(*atomQuery)) {
      d_atomQueries.resize(query.getNumAtoms());
      d_atomQueries[atomIdx] =
          std::make_unique<QueryNode>(makeNode(*atomQuery, search));
    }
  }
}

RDMolRecursiveMatches::QueryNode RDMolRecursiveMatches::makeNode(
    const RDMol::QUERYATOM_QUERY &query, Search &search) {
  using Kind = QueryNode::Kind;
  using Atom = RDMol::ConstAtomHandle;
  QueryNode node;
  node.query = &query;
  if (!hasRecursiveQuery(query)) {
    return node;
  }
  if (const auto *recursive =
          dynamic_cast<const RDMolRecursiveStructureQuery *>(&query)) {
    node.kind = Kind::Recursive;
    node.atoms = search.findAtoms(*recursive);
    return node;
  }
  if (dynamic_cast<const Queries::AndQuery<int, Atom, true> *>(&query)) {
    node.kind = Kind::And;
  } else if (dynamic_cast<const Queries::OrQuery<int, Atom, true> *>(&query)) {
    node.kind = Kind::Or;
  } else if (dynamic_cast<const Queries::XOrQuery<int, Atom, true> *>(&query)) {
    node.kind = Kind::Xor;
  } else {
    return node;
  }
  for (auto child = query.beginChildren(); child != query.endChildren();
       ++child) {
    node.children.push_back(makeNode(**child, search));
  }
  return node;
}

bool RDMolRecursiveMatches::matches(const QueryNode &node,
                                    RDMol::ConstAtomHandle atom) {
  const auto childMatches = [atom](const QueryNode &child) {
    return matches(child, atom);
  };
  bool res = false;
  switch (node.kind) {
    case QueryNode::Kind::Other:
      return node.query->Match(atom);
    case QueryNode::Kind::Recursive:
      res = node.atoms->test(atom.getIdx());
      break;
    case QueryNode::Kind::And:
      res = std::ranges::all_of(node.children, childMatches);
      break;
    case QueryNode::Kind::Or:
      res = std::ranges::any_of(node.children, childMatches);
      break;
    case QueryNode::Kind::Xor:
      // XOrQuery matches when exactly one child does
      res = std::ranges::count_if(node.children, childMatches) == 1;
      break;
  }
  return res != node.query->getNegation();
}

}  // end of namespace detail

bool AtomCoordsMatchFunctor::operator()(const Atom &queryAtom,
                                        const Atom &targetAtom) const {
  if (!queryAtom.getOwningMol().getNumConformers() ||
      !targetAtom.getOwningMol().getNumConformers()) {
    return false;
  }
  const auto &queryPos = queryAtom.getOwningMol()
                             .getConformer(d_queryConfId)
                             .getAtomPos(queryAtom.getIdx());
  const auto &targetPos = targetAtom.getOwningMol()
                              .getConformer(d_refConfId)
                              .getAtomPos(targetAtom.getIdx());
  return (queryPos - targetPos).lengthSq() <= d_tol2;
};

}  // namespace RDKit
