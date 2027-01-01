//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/QueryOps.h>

#include <GraphMol/QueryOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/V2/QueryFunctions.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <array>
#include <functional>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>
#include <typeinfo>
#include <utility>

namespace RDKit::v2 {

AtomRingQuery::AtomRingQuery(int value) {
  setVal(value);
  setDescription("AtomInNRings");
  setDataFunc(QueryFunctions::queryIsAtomInNRings);
}

bool AtomRingQuery::Match(const ConstAtomHandle what) const {
  if (getVal() >= 0) {
    return EqualityQuery::Match(what);
  }
  const bool inRing = TypeConvert(what, Queries::Int2Type<true>()) != 0;
  return inRing != getNegation();
}

RDMol::QUERYATOM_QUERY *AtomRingQuery::copy() const {
  auto res = std::make_unique<AtomRingQuery>(getVal());
  res->setTol(getTol());
  res->setDataFunc(getDataFunc());
  detail::copyLabels(*this, *res);
  return res.release();
}

RecursiveStructureQuery::RecursiveStructureQuery(
    std::shared_ptr<const RDMol> queryMol, unsigned int serialNumber)
    : d_queryMol(std::move(queryMol)), d_serialNumber(serialNumber) {
  PRECONDITION(d_queryMol, "no query molecule");
  setDescription("RecursiveStructure");
}

bool RecursiveStructureQuery::Match(const ConstAtomHandle) const {
  throw ValueErrorException(
      "a recursive query matches only in a substructure search");
}

RDMol::QUERYATOM_QUERY *RecursiveStructureQuery::copy() const {
  auto res =
      std::make_unique<RecursiveStructureQuery>(d_queryMol, d_serialNumber);
  detail::copyLabels(*this, *res);
  return res.release();
}

namespace detail {
namespace {

namespace Functions = QueryFunctions;

template <class Target>
using Query = Queries::Query<int, Target, true>;

template <class Target>
constexpr bool isV1 = std::is_pointer_v<Target>;

template <class Target>
constexpr bool isAtom = std::is_same_v<Target, const Atom *> ||
                        std::is_same_v<Target, ConstAtomHandle>;

// The query classes of v1 or v2 that match a Target.
template <class Target>
using RingQueryFor =
    std::conditional_t<isV1<Target>, RDKit::AtomRingQuery, AtomRingQuery>;
template <class Target>
using RecursiveQueryFor =
    std::conditional_t<isV1<Target>, RDKit::RecursiveStructureQuery,
                       RecursiveStructureQuery>;
template <class Target>
using PropQueryFor =
    std::conditional_t<isV1<Target>, RDKit::HasPropQuery<Target>,
                       HasPropQuery<Target>>;
template <class Target, class T>
using PropWithValueQueryFor =
    std::conditional_t<isV1<Target>, RDKit::HasPropWithValueQuery<Target, T>,
                       HasPropWithValueQuery<Target, T>>;

int isAtomBridgeheadIn(const ConstAtomHandle &at) {
  if (at.getDegree() < 3 || Functions::queryAtomRingBondCount(at) < 3) {
    return 0;
  }
  const auto &rings = at.mol().getRingInfo();
  if (!rings.isSymmSssr()) {
    throw ValueErrorException(
        "a bridgehead query requires a molecule with symmetrized SSSR rings");
  }
  return at.queryIsAtomBridgehead(rings);
}

//! A query function's v1 and v2 versions, and the description of the queries
//! that use it.
template <class V1, class V2>
struct DataFunction {
  std::string_view description;
  int (*v1)(V1);
  int (*v2)(const V2 &);
};

constexpr auto atomFunctions = std::to_array<
    DataFunction<const Atom *, ConstAtomHandle>>({
    {"AtomAtomicNum", queryAtomNum, Functions::queryAtomNum},
    {"AtomExplicitDegree", queryAtomExplicitDegree,
     Functions::queryAtomExplicitDegree},
    {"AtomExplicitValence", queryAtomExplicitValence,
     Functions::queryAtomExplicitValence},
    {"AtomFormalCharge", queryAtomFormalCharge,
     Functions::queryAtomFormalCharge},
    {"AtomHCount", queryAtomHCount, Functions::queryAtomHCount},
    {"AtomHasAliphaticHeteroatomNeighbors", queryAtomHasAliphaticHeteroatomNbrs,
     Functions::queryAtomHasAliphaticHeteroatomNbrs},
    {"AtomHasChiralTag", queryAtomHasChiralTag,
     Functions::queryAtomHasChiralTag},
    {"AtomHasHeteroatomNeighbors", queryAtomHasHeteroatomNbrs,
     Functions::queryAtomHasHeteroatomNbrs},
    {"AtomHasImplicitH", queryAtomHasImplicitH,
     Functions::queryAtomHasImplicitH},
    {"AtomHasRingBond", queryAtomHasRingBond, Functions::queryAtomHasRingBond},
    {"AtomHeavyAtomDegree", queryAtomHeavyAtomDegree,
     Functions::queryAtomHeavyAtomDegree},
    {"AtomHybridization", queryAtomHybridization,
     Functions::queryAtomHybridization},
    {"AtomImplicitHCount", queryAtomImplicitHCount,
     Functions::queryAtomImplicitHCount},
    {"AtomImplicitValence", queryAtomImplicitValence,
     Functions::queryAtomImplicitValence},
    {"AtomInNRings", queryIsAtomInNRings, Functions::queryIsAtomInNRings},
    {"AtomInRing", queryIsAtomInRing, Functions::queryIsAtomInRing},
    {"AtomIsAliphatic", queryAtomAliphatic, Functions::queryAtomAliphatic},
    {"AtomIsAromatic", queryAtomAromatic, Functions::queryAtomAromatic},
    {"AtomIsBridgehead", queryIsAtomBridgehead, isAtomBridgeheadIn},
    {"AtomIsotope", queryAtomIsotope, Functions::queryAtomIsotope},
    {"AtomMass", queryAtomMass, Functions::queryAtomMass},
    {"AtomMinRingSize", queryAtomMinRingSize, Functions::queryAtomMinRingSize},
    {"AtomMissingChiralTag", queryAtomMissingChiralTag,
     Functions::queryAtomMissingChiralTag},
    {"AtomNegativeFormalCharge", queryAtomNegativeFormalCharge,
     Functions::queryAtomNegativeFormalCharge},
    {"AtomNonHydrogenDegree", queryAtomNonHydrogenDegree,
     Functions::queryAtomNonHydrogenDegree},
    {"AtomNumAliphaticHeteroatomNeighbors", queryAtomNumAliphaticHeteroatomNbrs,
     Functions::queryAtomNumAliphaticHeteroatomNbrs},
    {"AtomNumHeteroatomNeighbors", queryAtomNumHeteroatomNbrs,
     Functions::queryAtomNumHeteroatomNbrs},
    {"AtomNumRadicalElectrons", queryAtomNumRadicalElectrons,
     Functions::queryAtomNumRadicalElectrons},
    {"AtomRingBondCount", queryAtomRingBondCount,
     Functions::queryAtomRingBondCount},
    {"AtomTotalDegree", queryAtomTotalDegree, Functions::queryAtomTotalDegree},
    {"AtomTotalValence", queryAtomTotalValence,
     Functions::queryAtomTotalValence},
    {"AtomType", queryAtomType, Functions::queryAtomType},
    {"AtomUnsaturated", queryAtomUnsaturated, Functions::queryAtomUnsaturated},
});

constexpr auto bondFunctions =
    std::to_array<DataFunction<const Bond *, ConstBondHandle>>({
        {"BondDir", queryBondDir, Functions::queryBondDir},
        {"BondInNRings", queryIsBondInNRings, Functions::queryIsBondInNRings},
        {"BondInRing", queryIsBondInRing, Functions::queryIsBondInRing},
        {"BondMinRingSize", queryBondMinRingSize,
         Functions::queryBondMinRingSize},
        {"BondOrder", queryBondOrder, Functions::queryBondOrder},
        {"BondStereo", queryBondHasStereo, Functions::queryBondHasStereo},
        {"DoubleOrAromaticBond", queryBondIsDoubleOrAromatic,
         Functions::queryBondIsDoubleOrAromatic},
        {"SingleOrAromaticBond", queryBondIsSingleOrAromatic,
         Functions::queryBondIsSingleOrAromatic},
        {"SingleOrDoubleBond", queryBondIsSingleOrDouble,
         Functions::queryBondIsSingleOrDouble},
        {"SingleOrDoubleOrAromaticBond", queryBondIsSingleOrDoubleOrAromatic,
         Functions::queryBondIsSingleOrDoubleOrAromatic},
    });

//! The description of the equality query on the same value: without SMARTS's
//! \c range_, \c less_, or \c greater_, and for the names that rdqueries gives
//! its comparisons, such as HCountLess, without their ending.
std::string equalityDescription(std::string description) {
  RDKit::QueryOps::detail::parseRangeQueryType(description);
  for (const std::string_view ending : {"Greater", "Less"}) {
    if (description.ends_with(ending)) {
      description.resize(description.size() - ending.size());
      return description == "AtomNum" ? "AtomAtomicNum" : "Atom" + description;
    }
  }
  return description;
}

[[noreturn]] void throwUnknown(const std::string &description) {
  throw ValueErrorException("do not know how to convert query '" + description +
                            "'");
}

//! Returns \c query as a \c QueryClass if that is exactly its class, or null.
template <class QueryClass, class Target>
const QueryClass *exactCast(const Query<Target> &query) {
  return typeid(query) == typeid(QueryClass)
             ? static_cast<const QueryClass *>(&query)
             : nullptr;
}

//! The function of a \c To query like \c query, which tests the size of a ring.
//! The function depends on the query's class and values.
template <class To, class From>
std::function<int(To)> ringSizeFunction(const Query<From> &query) {
  if constexpr (isAtom<To>) {
    const auto inRange = [](int lower, int upper, bool lowerOpen = false,
                            bool upperOpen = false) {
      return [=](To at) {
        using namespace Functions;
        return queryAtomIsInRingOfSize(at, lower, upper, lowerOpen, upperOpen);
      };
    };
    if (const auto *range =
            exactCast<Queries::RangeQuery<int, From, true>>(query)) {
      const auto [lowerOpen, upperOpen] = range->getEndsOpen();
      return inRange(range->getLower(), range->getUpper(), lowerOpen,
                     upperOpen);
    }
    // LessEqualQuery matches the values that its own is less than or equal to.
    if (const auto *less =
            exactCast<Queries::LessEqualQuery<int, From, true>>(query)) {
      return inRange(less->getVal(), -1);
    }
    if (const auto *greater =
            exactCast<Queries::GreaterEqualQuery<int, From, true>>(query)) {
      return inRange(-1, greater->getVal());
    }
  }
  if (const auto *equals =
          exactCast<Queries::EqualityQuery<int, From, true>>(query)) {
    return [size = equals->getVal()](To target) {
      using namespace Functions;
      if constexpr (isAtom<To>) {
        return queryAtomIsInRingOfSize(target, size);
      } else if constexpr (isV1<To>) {
        // QueryOps.h takes this size only as a template argument
        const auto *rings = target->getOwningMol().getRingInfo();
        return rings->isBondInRingOfSize(target->getIdx(), size) ? size : 0;
      } else {
        return queryBondIsInRingOfSize(target, size);
      }
    };
  }
  throwUnknown(query.getDescription());
}

//! Gives \c result the functions of \c query, which its description names.
template <class To, class From>
void setFunctions(const Query<From> &query, Query<To> &result) {
  const auto description = equalityDescription(query.getDescription());
  if (description == (isAtom<To> ? "AtomNull" : "BondNull")) {
    result.setDataFunc(nullDataFun<To>);
    result.setMatchFunc(nullQueryFun<int>);
    return;
  }
  if (description == (isAtom<To> ? "AtomRingSize" : "BondRingSize")) {
    result.setDataFunc(ringSizeFunction<To>(query));
    return;
  }
  const auto setFrom = [&](const auto &functions) {
    const auto found =
        std::ranges::find(functions, description,
                          [](const auto &row) { return row.description; });
    if (found == functions.end()) {
      throwUnknown(query.getDescription());
    }
    if constexpr (isV1<To>) {
      result.setDataFunc(found->v1);
    } else {
      result.setDataFunc(found->v2);
    }
  };
  if constexpr (isAtom<To>) {
    setFrom(atomFunctions);
  } else {
    setFrom(bondFunctions);
  }
}

//! Converts \c query if its class is \c QueryClass, which compares with one
//! value, or returns null.
template <template <class, class, bool> class QueryClass, class To, class From>
std::unique_ptr<Query<To>> convertComparison(const Query<From> &query) {
  const auto *source = exactCast<QueryClass<int, From, true>>(query);
  if (source == nullptr) {
    return nullptr;
  }
  auto res = std::make_unique<QueryClass<int, To, true>>();
  res->setVal(source->getVal());
  res->setTol(source->getTol());
  return res;
}

template <class To>
std::unique_ptr<Query<To>> convertPropWithValue(
    const HasPropWithValueQueryBase &query) {
  const auto pair = query.getPair();
  const auto convertAs = [&]<class T>() -> std::unique_ptr<Query<To>> {
    const auto value = rdvalue_cast<T>(pair.val);
    if constexpr (std::is_arithmetic_v<T>) {
      return std::make_unique<PropWithValueQueryFor<To, T>>(
          pair.key, value, static_cast<T>(query.getTolerance()));
    } else {
      return std::make_unique<PropWithValueQueryFor<To, T>>(
          pair.key, value, query.getTolerance());
    }
  };
  switch (pair.val.getTag()) {
    case RDTypeTag::IntTag:
      return convertAs.template operator()<int>();
    case RDTypeTag::UnsignedIntTag:
      return convertAs.template operator()<unsigned int>();
    case RDTypeTag::BoolTag:
      return convertAs.template operator()<bool>();
    case RDTypeTag::FloatTag:
      return convertAs.template operator()<float>();
    case RDTypeTag::DoubleTag:
      return convertAs.template operator()<double>();
    case RDTypeTag::StringTag:
      return convertAs.template operator()<std::string>();
    default:
      if (rdvalue_is<ExplicitBitVect>(pair.val)) {
        return convertAs.template operator()<ExplicitBitVect>();
      }
      throw ValueErrorException(
          "do not know how to convert a query on the "
          "value of property '" +
          pair.key + "'");
  }
}

//! Converts a query whose class holds all that it needs to match, or returns
//! null.
template <class To, class From>
std::unique_ptr<Query<To>> convertWithoutFunctions(const Query<From> &query) {
  if (exactCast<Queries::AndQuery<int, From, true>>(query)) {
    return std::make_unique<Queries::AndQuery<int, To, true>>();
  }
  if (exactCast<Queries::OrQuery<int, From, true>>(query)) {
    return std::make_unique<Queries::OrQuery<int, To, true>>();
  }
  if (exactCast<Queries::XOrQuery<int, From, true>>(query)) {
    return std::make_unique<Queries::XOrQuery<int, To, true>>();
  }
  if constexpr (isAtom<From>) {
    if (const auto *recursive = exactCast<RecursiveQueryFor<From>>(query)) {
      if constexpr (isV1<From>) {
        const ROMol *queryMol = recursive->getQueryMol();
        if (queryMol == nullptr) {
          throw ValueErrorException("a recursive query has no molecule");
        }
        return std::make_unique<RecursiveStructureQuery>(
            std::make_shared<const RDMol>(toRDMol(*queryMol)),
            recursive->getSerialNumber());
      } else {
        auto queryMol =
            std::make_unique<ROMol>(toRWMol(recursive->getQueryMol()));
        return std::make_unique<RDKit::RecursiveStructureQuery>(
            queryMol.release(), recursive->getSerialNumber());
      }
    }
  }
  if (const auto *prop = exactCast<PropQueryFor<From>>(query)) {
    return std::make_unique<PropQueryFor<To>>(prop->getPropName());
  }
  if (const auto *prop =
          dynamic_cast<const HasPropWithValueQueryBase *>(&query)) {
    return convertPropWithValue<To>(*prop);
  }
  return nullptr;
}

//! Converts a query that reads a value with the function its description names.
template <class To, class From>
std::unique_ptr<Query<To>> convertWithFunctions(const Query<From> &query) {
  std::unique_ptr<Query<To>> res;
  if (exactCast<Query<From>>(query)) {
    res = std::make_unique<Query<To>>();
  }
  if (!res) {
    res = convertComparison<Queries::EqualityQuery, To>(query);
  }
  if (!res) {
    res = convertComparison<Queries::GreaterQuery, To>(query);
  }
  if (!res) {
    res = convertComparison<Queries::GreaterEqualQuery, To>(query);
  }
  if (!res) {
    res = convertComparison<Queries::LessQuery, To>(query);
  }
  if (!res) {
    res = convertComparison<Queries::LessEqualQuery, To>(query);
  }
  if (const auto *range =
          exactCast<Queries::RangeQuery<int, From, true>>(query)) {
    auto converted = std::make_unique<Queries::RangeQuery<int, To, true>>(
        range->getLower(), range->getUpper());
    const auto [lowerOpen, upperOpen] = range->getEndsOpen();
    converted->setEndsOpen(lowerOpen, upperOpen);
    converted->setTol(range->getTol());
    res = std::move(converted);
  }
  if (const auto *set = exactCast<Queries::SetQuery<int, From, true>>(query)) {
    auto converted = std::make_unique<Queries::SetQuery<int, To, true>>();
    std::for_each(set->beginSet(), set->endSet(),
                  [&](int value) { converted->insert(value); });
    res = std::move(converted);
  }
  if constexpr (isAtom<From>) {
    if (const auto *ring = exactCast<RingQueryFor<From>>(query)) {
      auto converted = std::make_unique<RingQueryFor<To>>(ring->getVal());
      converted->setTol(ring->getTol());
      res = std::move(converted);
    }
  }
  if (!res) {
    throwUnknown(query.getDescription());
  }
  setFunctions(query, *res);
  return res;
}

template <class To, class From>
std::unique_ptr<Query<To>> convert(const Query<From> &query) {
  auto res = convertWithoutFunctions<To>(query);
  if (!res) {
    res = convertWithFunctions<To>(query);
  }
  copyLabels(query, *res);
  for (auto child = query.beginChildren(); child != query.endChildren();
       ++child) {
    res->addChild(convert<To>(**child));
  }
  return res;
}

}  // namespace

std::unique_ptr<RDMol::QUERYATOM_QUERY> convertQuery(
    const Atom::QUERYATOM_QUERY &query) {
  return convert<ConstAtomHandle>(query);
}
std::unique_ptr<RDMol::QUERYBOND_QUERY> convertQuery(
    const Bond::QUERYBOND_QUERY &query) {
  return convert<ConstBondHandle>(query);
}
std::unique_ptr<Atom::QUERYATOM_QUERY> convertQuery(
    const RDMol::QUERYATOM_QUERY &query) {
  return convert<const Atom *>(query);
}
std::unique_ptr<Bond::QUERYBOND_QUERY> convertQuery(
    const RDMol::QUERYBOND_QUERY &query) {
  return convert<const Bond *>(query);
}

}  // namespace detail
}  // namespace RDKit::v2
