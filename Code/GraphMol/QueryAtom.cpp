
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolQueries.h>
#include <Query/NullQueryAlgebra.h>

#include <memory>
#include <utility>

namespace RDKit {

QueryAtom::~QueryAtom() {
  delete dp_query;
  dp_query = nullptr;
};

Atom *QueryAtom::copy() const {
  auto *res = new QueryAtom(*this);
  return static_cast<Atom *>(res);
}

namespace {
// Target is const Atom * or RDMol::ConstAtomHandle.
template <class Target>
void expandQueryImpl(Queries::Query<int, Target, true> *&dp_query,
                     Queries::Query<int, Target, true> *what,
                     Queries::CompositeQueryType how, bool maintainOrder) {
  using Query = Queries::Query<int, Target, true>;
  PRECONDITION(dp_query, "Can't expand empty query");
  bool thisIsNullQuery = dp_query->getDescription() == "AtomNull";
  bool otherIsNullQuery = what->getDescription() == "AtomNull";

  if (thisIsNullQuery || otherIsNullQuery) {
    mergeNullQueries(dp_query, thisIsNullQuery, what, otherIsNullQuery, how);
    delete what;
    return;
  }

  Query *origQ = dp_query;
  std::string descrip;
  switch (how) {
    case Queries::COMPOSITE_AND:
      dp_query = new Queries::AndQuery<int, Target, true>;
      descrip = "AtomAnd";
      break;
    case Queries::COMPOSITE_OR:
      dp_query = new Queries::OrQuery<int, Target, true>;
      descrip = "AtomOr";
      break;
    case Queries::COMPOSITE_XOR:
      dp_query = new Queries::XOrQuery<int, Target, true>;
      descrip = "AtomXor";
      break;
    default:
      UNDER_CONSTRUCTION("unrecognized combination query");
  }
  dp_query->setDescription(descrip);
  if (maintainOrder) {
    dp_query->addChild(typename Query::CHILD_TYPE(origQ));
    dp_query->addChild(typename Query::CHILD_TYPE(what));
  } else {
    dp_query->addChild(typename Query::CHILD_TYPE(what));
    dp_query->addChild(typename Query::CHILD_TYPE(origQ));
  }
}
}  // namespace

void QueryAtom::expandQuery(QUERYATOM_QUERY *what,
                            Queries::CompositeQueryType how,
                            bool maintainOrder) {
  expandQueryImpl(dp_query, what, how, maintainOrder);
}
void QueryOps::expandAtomQuery(RDMol &mol, unsigned int atomIdx,
                               std::unique_ptr<RDMol::QUERYATOM_QUERY> what,
                               Queries::CompositeQueryType how,
                               bool maintainOrder) {
  PRECONDITION(what, "no query");
  const auto *original = std::as_const(mol).getAtomQuery(atomIdx);
  PRECONDITION(original, "Can't expand empty query");
  auto *query = original->copy();
  expandQueryImpl(query, what.release(), how, maintainOrder);
  mol.setAtomQuery(atomIdx, std::unique_ptr<RDMol::QUERYATOM_QUERY>(query));
}

namespace {
//! For the queries of Atom pointers or of an RDMol's atom handles.
template <class AtomPtr>
struct AtomQueryTraits {
  using BaseQuery = Queries::Query<int, AtomPtr, true>;
  using RangeQuery = Queries::RangeQuery<int, AtomPtr, true>;
  using EqQuery = Queries::EqualityQuery<int, AtomPtr, true>;
  static constexpr std::string_view NullDesc = "AtomNull";
  static constexpr std::string_view OrDesc = "AtomOr";
  static constexpr std::string_view AndDesc = "AtomAnd";
  static bool isEqualityQuery(std::string_view s) {
    static const std::string queries[] = {
        "AtomType", "AtomRingBondCount", "AtomRingSize", "AtomMinRingSize",
        "AtomImplicitValence", "AtomExplicitValence", "AtomTotalValence",
        "AtomAtomicNum", "AtomExplicitDegree", "AtomTotalDegree", "AtomHCount",
        "AtomIsAromatic", "AtomIsAliphatic", "AtomUnsaturated", "AtomMass",
        "AtomFormalCharge", "AtomNegativeFormalCharge", "AtomHybridization",
        "AtomInRing", "AtomInNRings"};
    return std::find(std::begin(queries), std::end(queries), s) !=
           std::end(queries);
  }
};
}  // namespace

bool QueryAtom::Match(Atom const *what) const {
  PRECONDITION(what, "bad query atom");
  PRECONDITION(dp_query, "no query set");
  return dp_query->Match(what);
}
bool QueryAtom::QueryMatch(QueryAtom const *what) const {
  PRECONDITION(what, "bad query atom");
  PRECONDITION(dp_query, "no query set");
  if (!what->hasQuery()) {
    return dp_query->Match(what);
  } else {
    return QueryOps::queriesMatch<AtomQueryTraits<Atom const *>>(
        dp_query, what->getQuery());
  }
}
bool detail::queriesMatch(const RDMol::QUERYATOM_QUERY *query,
                          const RDMol::QUERYATOM_QUERY *what) {
  return QueryOps::queriesMatch<AtomQueryTraits<RDMol::ConstAtomHandle>>(query,
                                                                         what);
}

namespace detail {
bool hasRecursiveQuery(const QueryAtom::QUERYATOM_QUERY *q,
                       bool checkInitialized) {
  if (!q) {
    return false;
  }
  if (q->getDescription() == "RecursiveStructure" &&
      (!checkInitialized ||
       !static_cast<RecursiveStructureQuery const *>(q)->getInitialized())) {
    return true;
  }
  for (auto iter = q->beginChildren(); iter != q->endChildren(); ++iter) {
    if (hasRecursiveQuery(iter->get(), checkInitialized)) {
      return true;
    }
  }
  return false;
}
}  // namespace detail

bool hasUninitializedRecursiveQuery(const Atom &atom) {
  if (!atom.hasQuery()) {
    return false;
  }
  return detail::hasRecursiveQuery(atom.getQuery(), true);
}
bool hasRecursiveQuery(const Atom &atom) {
  if (!atom.hasQuery()) {
    return false;
  }
  return detail::hasRecursiveQuery(atom.getQuery(), false);
}

}  // namespace RDKit
