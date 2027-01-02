//
//  Copyright (C) 2003-2025 Greg Landrum and other RDKit contributors
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "SubstructUtils.h"
#include "RDMolRecursiveMatches.h"
#include <set>
#include <RDGeneral/utils.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDKitQueries.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit {

namespace detail {
// Helper class used by the sortMatchesByDegreeOfCoreSubstitution
// and getMostSubstitutedCoreMatch functions. A penalty of 1.0 is assigned
// to matches for each terminal dummy atom matching hydrogen.
// To make the sort stable in case of ties, a fraction of 1.0
// is added to each score based on match indices.
template <class Mol>
class ScoreMatchesByDegreeOfCoreSubstitution {
 public:
  typedef std::pair<unsigned int, double> IdxScorePair;
  ScoreMatchesByDegreeOfCoreSubstitution(
      const Mol &mol, const Mol &query,
      const std::vector<RDKit::MatchVectType> &matches)
      : d_mol(mol),
        d_query(query),
        d_matches(matches),
        d_sumIndices(0.0),
        d_minIdx(-1),
        d_isSorted(false) {
    PRECONDITION(!matches.empty(), "matches must not be empty");
    auto dbl_na = static_cast<double>(d_mol.getNumAtoms());
    d_sumIndices = std::max(1.0, dbl_na * (dbl_na + 1) / 2.0);
    unsigned int i = 0;
    d_matchIdxVsScore.reserve(d_matches.size());
    for (const auto &match : d_matches) {
      d_matchIdxVsScore.emplace_back(i++, computeScore(match));
    }
  }
  const RDKit::MatchVectType &getMostSubstitutedCoreMatch() {
    if (d_minIdx == -1) {
      d_minIdx = std::min_element(d_matchIdxVsScore.begin(),
                                  d_matchIdxVsScore.end(), compare)
                     ->first;
    }
    return d_matches.at(d_minIdx);
  }
  std::vector<MatchVectType> sortMatchesByDegreeOfCoreSubstitution() {
    if (!d_isSorted) {
      std::sort(d_matchIdxVsScore.begin(), d_matchIdxVsScore.end(), compare);
      d_isSorted = true;
      d_minIdx = d_matchIdxVsScore.front().first;
    }
    std::vector<MatchVectType> res(d_matches.size());
    std::transform(
        d_matchIdxVsScore.begin(), d_matchIdxVsScore.end(), res.begin(),
        [this](const IdxScorePair &pair) { return d_matches.at(pair.first); });
    return res;
  }

 private:
  static bool compare(const IdxScorePair &aPair, const IdxScorePair &bPair) {
    return (aPair.second < bPair.second);
  }
  bool doesRGroupMatchHydrogen(const std::pair<int, int> &pair) const {
    const auto queryAtom = d_query.getAtomWithIdx(pair.first);
    const auto molAtom = d_mol.getAtomWithIdx(pair.second);
    return (molAtom->getAtomicNum() == 1 &&
            isAtomTerminalRGroupOrQueryHydrogen(queryAtom));
  }
  double computeScore(const RDKit::MatchVectType &match) const {
    double penalty = 0.0;
    double i = 0.0;
    for (const auto &pair : match) {
      i += static_cast<double>(pair.second);
      if (doesRGroupMatchHydrogen(pair)) {
        penalty += 1.0;
      }
    }
    penalty += i / d_sumIndices;
    return penalty;
  }
  const Shared::MolHandle<const Mol> d_mol;
  const Shared::MolHandle<const Mol> d_query;
  const std::vector<RDKit::MatchVectType> &d_matches;
  std::vector<IdxScorePair> d_matchIdxVsScore;
  double d_sumIndices;
  int d_minIdx;
  bool d_isSorted;
};
}  // namespace detail

//! The body of propertyCompat, for pointers or handles.
template <class PropsPtr>
static bool propertyCompat(PropsPtr r1, PropsPtr r2,
                           const std::vector<std::string> &properties) {
  PRECONDITION(r1, "bad RDProps");
  PRECONDITION(r2, "bad RDProps");

  for (const auto &prop : properties) {
    std::string prop1;
    bool hasprop1 = r1->getPropIfPresent(prop, prop1);
    std::string prop2;
    bool hasprop2 = r2->getPropIfPresent(prop, prop2);
    if (hasprop1 && hasprop2) {
      if (prop1 != prop2) {
        return false;
      }
    } else if (hasprop1 || hasprop2) {
      // only one has the property
      return false;
    }
  }
  return true;
}

bool propertyCompat(const RDProps *r1, const RDProps *r2,
                    const std::vector<std::string> &properties) {
  return propertyCompat<const RDProps *>(r1, r2, properties);
}

static bool queryMatch(const Atom *a1, const Atom *a2) {
  return static_cast<const QueryAtom *>(a1)->QueryMatch(
      static_cast<const QueryAtom *>(a2));
}
static bool queryMatch(const Bond *b1, const Bond *b2) {
  return static_cast<const QueryBond *>(b1)->QueryMatch(
      static_cast<const QueryBond *>(b2));
}
static bool queryMatch(RDMol::ConstAtomHandle a1, RDMol::ConstAtomHandle a2) {
  return a1->QueryMatch(a2);
}
static bool queryMatch(RDMol::ConstBondHandle b1, RDMol::ConstBondHandle b2) {
  return b1->QueryMatch(b2);
}

//! The body of atomCompat, for atom pointers or handles. \c atomMatch says
//! whether a query atom matches an atom of the molecule.
template <class AtomPtr, class Parameters, class AtomMatch>
static bool atomCompat(AtomPtr a1, AtomPtr a2, const Parameters &ps,
                       const AtomMatch &atomMatch) {
  PRECONDITION(a1, "bad atom");
  PRECONDITION(a2, "bad atom");
  // std::cerr << "\t\tatomCompat: "<< a1 << " " << a1->getIdx() << "-" << a2 <<
  // " " << a2->getIdx() << std::endl;

  if (ps.extraAtomCheckOverridesDefaultCheck && ps.extraAtomCheck) {
    return ps.extraAtomCheck(*a1, *a2);
  }
  bool res;
  if (ps.useQueryQueryMatches && a1->hasQuery() && a2->hasQuery()) {
    res = queryMatch(a1, a2);
  } else {
    res = atomMatch(a1, a2);
  }
  if (!res) {
    return false;
  }
  if (!ps.atomProperties.empty()) {
    if (!propertyCompat(a1, a2, ps.atomProperties)) {
      return false;
    }
  }
  if (ps.extraAtomCheck && !ps.extraAtomCheck(*a1, *a2)) {
    return false;
  }

  return res;
}

//! Atom::Match, as the atomMatch of atomCompat and bondCompat.
static bool matchAtoms(const Atom *a1, const Atom *a2) { return a1->Match(a2); }

bool atomCompat(const Atom *a1, const Atom *a2,
                const SubstructMatchParameters &ps) {
  return atomCompat(a1, a2, ps, matchAtoms);
}
bool detail::atomCompat(RDMol::ConstAtomHandle a1, RDMol::ConstAtomHandle a2,
                        const RDMolSubstructMatchParameters &ps,
                        const RDMolRecursiveMatches &recursiveMatches) {
  return RDKit::atomCompat(a1, a2, ps, recursiveMatches);
}

bool chiralAtomCompat(const Atom *&a1, const Atom *&a2) {
  /// DEPRECATED
  PRECONDITION(a1, "bad atom");
  PRECONDITION(a2, "bad atom");
  bool res = a1->Match(a2);
  if (res) {
    std::string s1, s2;
    bool hascode1 = a1->getPropIfPresent(common_properties::_CIPCode, s1);
    bool hascode2 = a2->getPropIfPresent(common_properties::_CIPCode, s2);
    if (hascode1 || hascode2) {
      res = hascode1 && hascode2 && s1 == s2;
    }
  }
  std::cerr << "\t\tchiralAtomCompat: " << a1 << " " << a1->getIdx() << "-"
            << a2 << " " << a2->getIdx() << std::endl;
  std::cerr << "\t\t    " << res << std::endl;
  return res;
}

//! The body of bondCompat, for bond pointers or handles. \c atomMatch says
//! whether a query atom matches an atom of the molecule.
template <class BondPtr, class Parameters, class AtomMatch>
static bool bondCompat(BondPtr b1, BondPtr b2, const Parameters &ps,
                       const AtomMatch &atomMatch) {
  PRECONDITION(b1, "bad bond");
  PRECONDITION(b2, "bad bond");

  if (ps.extraBondCheckOverridesDefaultCheck && ps.extraBondCheck) {
    return ps.extraBondCheck(*b1, *b2);
  }

  bool res;

  auto isConjugatedSingleOrDoubleBond([](BondPtr bond) {
    return bond->getIsConjugated() && (bond->getBondType() == Bond::SINGLE ||
                                       bond->getBondType() == Bond::DOUBLE);
  });
  auto isSingleOrDoubleBond([](BondPtr bond) {
    return (bond->getBondType() == Bond::SINGLE ||
            bond->getBondType() == Bond::DOUBLE);
  });

  if (ps.useQueryQueryMatches && b1->hasQuery() && b2->hasQuery()) {
    res = queryMatch(b1, b2);
  } else if (ps.aromaticMatchesConjugated && !b1->hasQuery() &&
             !b2->hasQuery() &&
             ((b1->getBondType() == Bond::AROMATIC &&
               b2->getBondType() == Bond::AROMATIC) ||
              (b1->getBondType() == Bond::AROMATIC &&
               isConjugatedSingleOrDoubleBond(b2)) ||
              (b2->getBondType() == Bond::AROMATIC &&
               isConjugatedSingleOrDoubleBond(b1)))) {
    res = true;
  } else if (ps.aromaticMatchesSingleOrDouble && !b1->hasQuery() &&
             !b2->hasQuery() &&
             ((b1->getBondType() == Bond::AROMATIC &&
               b2->getBondType() == Bond::AROMATIC) ||
              (b1->getBondType() == Bond::AROMATIC &&
               isSingleOrDoubleBond(b2)) ||
              (b2->getBondType() == Bond::AROMATIC &&
               isSingleOrDoubleBond(b1)))) {
    res = true;
  } else {
    res = b1->Match(b2);
  }
  if (!res) {
    return false;
  }
  if (b1->getBondType() == Bond::DATIVE && b2->getBondType() == Bond::DATIVE) {
    // for dative bonds we need to make sure that the direction also matches:
    if (!atomMatch(b1->getBeginAtom(), b2->getBeginAtom()) ||
        !atomMatch(b1->getEndAtom(), b2->getEndAtom())) {
      return false;
    }
  }
  if (!ps.bondProperties.empty()) {
    if (!propertyCompat(b1, b2, ps.bondProperties)) {
      return false;
    }
  }
  if (ps.extraBondCheck && !ps.extraBondCheck(*b1, *b2)) {
    return false;
  }

  return res;
}

bool bondCompat(const Bond *b1, const Bond *b2,
                const SubstructMatchParameters &ps) {
  return bondCompat(b1, b2, ps, matchAtoms);
}
bool detail::bondCompat(RDMol::ConstBondHandle b1, RDMol::ConstBondHandle b2,
                        const RDMolSubstructMatchParameters &ps,
                        const RDMolRecursiveMatches &recursiveMatches) {
  return RDKit::bondCompat(b1, b2, ps, recursiveMatches);
}

void removeDuplicates(std::vector<MatchVectType> &matches,
                      unsigned int nAtoms) {
  //
  //  This works by tracking the indices of the atoms in each match vector.
  //  This can lead to unexpected behavior when looking at rings and queries
  //  that don't specify bond orders.  For example querying this molecule:
  //    C1CCC=1
  //  with the pattern constructed from SMARTS C~C~C~C will return a
  //  single match, despite the fact that there are 4 different paths
  //  when valence is considered.  The defense of this behavior is
  //  that the 4 paths are equivalent in the semantics of the query.
  //  Also, OELib returns the same results
  //
  std::unordered_set<std::string> seen;
  std::vector<MatchVectType> res;
  res.reserve(matches.size());
  seen.reserve(matches.size());
  for (const auto &match : matches) {
    std::string val(nAtoms, '0');
    for (const auto &ci : match) {
      val[ci.second] = '1';
    }
    const bool inserted = seen.insert(std::move(val)).second;
    if (inserted) {
      res.push_back(match);
    }
  }
  res.shrink_to_fit();
  matches = std::move(res);
}

const MatchVectType &getMostSubstitutedCoreMatch(
    const ROMol &mol, const ROMol &core,
    const std::vector<MatchVectType> &matches) {
  detail::ScoreMatchesByDegreeOfCoreSubstitution matchScorer(mol, core,
                                                             matches);
  return matchScorer.getMostSubstitutedCoreMatch();
}
const MatchVectType &getMostSubstitutedCoreMatch(
    const RDMol &mol, const RDMol &core,
    const std::vector<MatchVectType> &matches) {
  detail::ScoreMatchesByDegreeOfCoreSubstitution matchScorer(mol, core,
                                                             matches);
  return matchScorer.getMostSubstitutedCoreMatch();
}

std::vector<MatchVectType> sortMatchesByDegreeOfCoreSubstitution(
    const ROMol &mol, const ROMol &core,
    const std::vector<MatchVectType> &matches) {
  detail::ScoreMatchesByDegreeOfCoreSubstitution matchScorer(mol, core,
                                                             matches);
  return matchScorer.sortMatchesByDegreeOfCoreSubstitution();
}
std::vector<MatchVectType> sortMatchesByDegreeOfCoreSubstitution(
    const RDMol &mol, const RDMol &core,
    const std::vector<MatchVectType> &matches) {
  detail::ScoreMatchesByDegreeOfCoreSubstitution matchScorer(mol, core,
                                                             matches);
  return matchScorer.sortMatchesByDegreeOfCoreSubstitution();
}

template <class Mol>
bool isAtomTerminalRGroupOrQueryHydrogen(const Shared::AtomHandle<Mol> &atom) {
  return (atom->getDegree() == 1 && isAtomDummy(atom)) ||
         (atom->hasQuery() &&
          detail::qhelper(atom->getQuery(), 0).find("AtomAtomicNum 1 = val") !=
              std::string::npos);
}
template RDKIT_SUBSTRUCTMATCH_EXPORT bool isAtomTerminalRGroupOrQueryHydrogen(
    const Shared::AtomHandle<const ROMol> &atom);
template RDKIT_SUBSTRUCTMATCH_EXPORT bool isAtomTerminalRGroupOrQueryHydrogen(
    const Shared::AtomHandle<const RWMol> &atom);
template RDKIT_SUBSTRUCTMATCH_EXPORT bool isAtomTerminalRGroupOrQueryHydrogen(
    const Shared::AtomHandle<const RDMol> &atom);
bool isAtomTerminalRGroupOrQueryHydrogen(const Atom *atom) {
  return isAtomTerminalRGroupOrQueryHydrogen(
      Shared::AtomHandle<const ROMol>(atom->getOwningMol(), atom));
}

#define PT_OPT_GET(opt) params.opt = pt.get(#opt, params.opt)
#define PT_OPT_PUT(opt) pt.put(#opt, params.opt);

void updateSubstructMatchParamsFromJSON(SubstructMatchParameters &params,
                                        const std::string &json) {
  if (json.empty()) {
    return;
  }
  std::istringstream ss;
  ss.str(json);
  boost::property_tree::ptree pt;
  boost::property_tree::read_json(ss, pt);
  PT_OPT_GET(useChirality);
  PT_OPT_GET(useEnhancedStereo);
  PT_OPT_GET(aromaticMatchesConjugated);
  PT_OPT_GET(useQueryQueryMatches);
  PT_OPT_GET(recursionPossible);
  PT_OPT_GET(uniquify);
  PT_OPT_GET(maxMatches);
  PT_OPT_GET(maxRecursiveMatches);
  PT_OPT_GET(numThreads);
  PT_OPT_GET(specifiedStereoQueryMatchesUnspecified);
  PT_OPT_GET(aromaticMatchesSingleOrDouble);
}

std::string substructMatchParamsToJSON(const SubstructMatchParameters &params) {
  boost::property_tree::ptree pt;

  PT_OPT_PUT(useChirality);
  PT_OPT_PUT(useEnhancedStereo);
  PT_OPT_PUT(aromaticMatchesConjugated);
  PT_OPT_PUT(useQueryQueryMatches);
  PT_OPT_PUT(recursionPossible);
  PT_OPT_PUT(uniquify);
  PT_OPT_PUT(maxMatches);
  PT_OPT_PUT(maxRecursiveMatches);
  PT_OPT_PUT(numThreads);
  PT_OPT_PUT(specifiedStereoQueryMatchesUnspecified);
  PT_OPT_PUT(aromaticMatchesSingleOrDouble);

  std::stringstream ss;
  boost::property_tree::json_parser::write_json(ss, pt);
  return ss.str();
}

}  // namespace RDKit
