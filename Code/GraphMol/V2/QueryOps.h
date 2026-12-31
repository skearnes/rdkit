//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/QueryOps.h
//! The query classes of RDMol's atoms and bonds beyond those in Code/Query,
//! after the classes of the same names in v1's QueryOps.h.
#ifndef RD_V2_QUERYOPS_H
#define RD_V2_QUERYOPS_H

#include <DataStructs/BitOps.h>
#include <DataStructs/ExplicitBitVect.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <Query/QueryObjects.h>
#include <RDGeneral/Dict.h>
#include <RDGeneral/export.h>

#include <any>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>

namespace RDKit::v2 {

namespace detail {
//! Gives \c copy the negation, description, and type label of \c query.
template <class Query, class Copy>
void copyLabels(const Query &query, Copy &copy) {
  copy.setNegation(query.getNegation());
  copy.setDescription(query.getDescription());
  copy.setTypeLabel(query.getTypeLabel());
}
}  // namespace detail

//! Matches atoms by a count of rings, or atoms with any rings for a negative
//! value.
class RDKIT_GRAPHMOLV2_EXPORT AtomRingQuery
    : public Queries::EqualityQuery<int, ConstAtomHandle, true> {
 public:
  explicit AtomRingQuery(int value = -1);
  bool Match(const ConstAtomHandle what) const override;
  RDMol::QUERYATOM_QUERY *copy() const override;
};

//! Matches the first atom of each match of another molecule, as recursive
//! SMARTS does.
/*!
  The query does not hold its matches in a molecule: a substructure search
  finds them and keeps them for itself, so searches on several threads can
  share a query. Copies share the query molecule, which is const.
*/
class RDKIT_GRAPHMOLV2_EXPORT RecursiveStructureQuery
    : public RDMol::QUERYATOM_QUERY {
 public:
  //! \param queryMol      the molecule to match, which must not be null
  //! \param serialNumber  queries with the same number, other than 0, have the
  //!                      same matches
  explicit RecursiveStructureQuery(std::shared_ptr<const RDMol> queryMol,
                                   unsigned int serialNumber = 0);

  const RDMol &getQueryMol() const { return *d_queryMol; }
  unsigned int getSerialNumber() const { return d_serialNumber; }

  //! \throws ValueErrorException always, since only a substructure search has
  //! the matches.
  bool Match(const ConstAtomHandle what) const override;
  RDMol::QUERYATOM_QUERY *copy() const override;

 private:
  std::shared_ptr<const RDMol> d_queryMol;
  unsigned int d_serialNumber;
};

//! Matches atoms or bonds that have a property. \c Target is ConstAtomHandle or
//! ConstBondHandle.
template <class Target>
class RDKIT_QUERY_EXPORT HasPropQuery
    : public Queries::EqualityQuery<int, Target, true> {
 public:
  explicit HasPropQuery(std::string propname)
      : d_propname(std::move(propname)) {
    this->setDescription("HasProp");
  }

  const std::string &getPropName() const { return d_propname; }

  bool Match(const Target what) const override {
    return what.hasProp(d_propname) != this->getNegation();
  }
  Queries::Query<int, Target, true> *copy() const override {
    auto res = std::make_unique<HasPropQuery>(d_propname);
    detail::copyLabels(*this, *res);
    return res.release();
  }

 private:
  std::string d_propname;
};

//! Matches atoms or bonds whose property has a value. \c Target is
//! ConstAtomHandle or ConstBondHandle.
/*!
  \c T is a number, whose tolerance is the largest difference that matches;
  std::string, which ignores the tolerance; or ExplicitBitVect, whose tolerance
  is the largest Tanimoto distance that matches. A property of another type
  does not match.
*/
template <class Target, class T>
class RDKIT_QUERY_EXPORT HasPropWithValueQuery
    : public HasPropWithValueQueryBase,
      public Queries::EqualityQuery<int, Target, true> {
 public:
  HasPropWithValueQuery(std::string propname, T value, double tolerance = 0.0)
      : d_propname(std::move(propname)),
        d_value(std::move(value)),
        d_tolerance(tolerance) {
    this->setDescription("HasPropWithValue");
  }

  PairHolder getPair() const override {
    return PairHolder(Dict::Pair(d_propname, d_value));
  }
  double getTolerance() const override { return d_tolerance; }

  bool Match(const Target what) const override {
    return hasValue(what) != this->getNegation();
  }
  Queries::Query<int, Target, true> *copy() const override {
    auto res = std::make_unique<HasPropWithValueQuery>(d_propname, d_value,
                                                       d_tolerance);
    detail::copyLabels(*this, *res);
    return res.release();
  }

 private:
  bool hasValue(const Target &what) const {
    T value{};
    try {
      if (!what.getPropIfPresent(d_propname, value)) {
        return false;
      }
    } catch (const std::bad_any_cast &) {
      return false;
    }
    if constexpr (std::is_same_v<T, std::string>) {
      return value == d_value;
    } else if constexpr (std::is_same_v<T, ExplicitBitVect>) {
      return 1.0 - TanimotoSimilarity(d_value, value) <= d_tolerance;
    } else {
      return Queries::queryCmp(value, d_value, static_cast<T>(d_tolerance)) ==
             0;
    }
  }

  std::string d_propname;
  T d_value;
  double d_tolerance;
};

namespace detail {
//! Converts a query between v1's molecules and v2's, with its children.
/*!
  A query keeps its class, values, negation, description, and type label. The
  function that reads the value it tests becomes the other version's function of
  the same name. A recursive query's molecule converts as toRDMol or toRWMol
  does, and the matches v1 may have stored in the query are dropped.

  \throws ValueErrorException if the query has a class or a function that is not
  one of RDKit's.
*/
RDKIT_GRAPHMOLV2_EXPORT std::unique_ptr<RDMol::QUERYATOM_QUERY> convertQuery(
    const Atom::QUERYATOM_QUERY &query);
//! \overload
RDKIT_GRAPHMOLV2_EXPORT std::unique_ptr<RDMol::QUERYBOND_QUERY> convertQuery(
    const Bond::QUERYBOND_QUERY &query);
//! \overload
RDKIT_GRAPHMOLV2_EXPORT std::unique_ptr<Atom::QUERYATOM_QUERY> convertQuery(
    const RDMol::QUERYATOM_QUERY &query);
//! \overload
RDKIT_GRAPHMOLV2_EXPORT std::unique_ptr<Bond::QUERYBOND_QUERY> convertQuery(
    const RDMol::QUERYBOND_QUERY &query);
}  // namespace detail

}  // namespace RDKit::v2

#endif
