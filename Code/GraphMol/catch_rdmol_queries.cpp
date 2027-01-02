//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Runs ROMol's query functions and queries on the atoms and bonds of an ROMol,
// and their RDMol versions on those of toRDMol of the same molecule, and
// compares the results.

#include <catch2/catch_all.hpp>

#include <DataStructs/ExplicitBitVect.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolQueries.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <RDGeneral/Exceptions.h>

#include <functional>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace RDKit;
using RDKit::detail::convertQuery;
using RDKit::test::benchSmiles;
using RDKit::test::chemistryBenchSets;
using RDKit::test::corpus;
using RDKit::test::ringBenchSets;
using RDKit::test::sizeBenchSets;

namespace {

template <class V1, class V2>
struct QueryFunction {
  std::string name;
  std::function<int(const V1 *)> v1;
  std::function<int(const V2 &)> v2;
};

#define ATOM_FUNCTION(name)                        \
  {#name, [](const Atom *at) { return name(at); }, \
   [](const RDMol::ConstAtomHandle &at) { return QueryFunctions::name(at); }}
#define BOND_FUNCTION(name)                            \
  {#name, [](const Bond *bond) { return name(bond); }, \
   [](const RDMol::ConstBondHandle &bond) {            \
     return QueryFunctions::name(bond);                \
   }}

const std::vector<QueryFunction<Atom, RDMol::ConstAtomHandle>> &
atomFunctions() {
  static const std::vector<QueryFunction<Atom, RDMol::ConstAtomHandle>> res = {
      ATOM_FUNCTION(queryAtomAromatic),
      ATOM_FUNCTION(queryAtomAliphatic),
      ATOM_FUNCTION(queryAtomExplicitDegree),
      ATOM_FUNCTION(queryAtomTotalDegree),
      ATOM_FUNCTION(queryAtomNonHydrogenDegree),
      ATOM_FUNCTION(queryAtomHeavyAtomDegree),
      ATOM_FUNCTION(queryAtomHCount),
      ATOM_FUNCTION(queryAtomImplicitHCount),
      ATOM_FUNCTION(queryAtomHasImplicitH),
      ATOM_FUNCTION(queryAtomImplicitValence),
      ATOM_FUNCTION(queryAtomExplicitValence),
      ATOM_FUNCTION(queryAtomTotalValence),
      ATOM_FUNCTION(queryAtomUnsaturated),
      ATOM_FUNCTION(queryAtomNum),
      ATOM_FUNCTION(queryAtomType),
      ATOM_FUNCTION(queryAtomMass),
      ATOM_FUNCTION(queryAtomIsotope),
      ATOM_FUNCTION(queryAtomFormalCharge),
      ATOM_FUNCTION(queryAtomNegativeFormalCharge),
      ATOM_FUNCTION(queryAtomHybridization),
      ATOM_FUNCTION(queryAtomNumRadicalElectrons),
      ATOM_FUNCTION(queryAtomHasChiralTag),
      ATOM_FUNCTION(queryAtomMissingChiralTag),
      ATOM_FUNCTION(queryAtomHasHeteroatomNbrs),
      ATOM_FUNCTION(queryAtomNumHeteroatomNbrs),
      ATOM_FUNCTION(queryAtomHasAliphaticHeteroatomNbrs),
      ATOM_FUNCTION(queryAtomNumAliphaticHeteroatomNbrs),
      ATOM_FUNCTION(queryIsAtomInNRings),
      ATOM_FUNCTION(queryIsAtomInRing),
      ATOM_FUNCTION(queryAtomHasRingBond),
      ATOM_FUNCTION(queryAtomRingBondCount),
      ATOM_FUNCTION(queryAtomMinRingSize),
      {"queryAtomIsInRingOfSize",
       [](const Atom *at) { return queryAtomIsInRingOfSize(at, 6); },
       [](const RDMol::ConstAtomHandle &at) {
         return QueryFunctions::queryAtomIsInRingOfSize(at, 6);
       }},
      {"queryAtomIsInRingOfSize, range",
       [](const Atom *at) {
         return queryAtomIsInRingOfSize(at, 4, 6, true, false);
       },
       [](const RDMol::ConstAtomHandle &at) {
         return QueryFunctions::queryAtomIsInRingOfSize(at, 4, 6, true, false);
       }},
      {"queryIsAtomBridgehead",
       [](const Atom *at) { return queryIsAtomBridgehead(at); },
       [](const RDMol::ConstAtomHandle &at) {
         return static_cast<int>(
             at.queryIsAtomBridgehead(at.mol().getRingInfo()));
       }},
  };
  return res;
}

const std::vector<QueryFunction<Bond, RDMol::ConstBondHandle>> &
bondFunctions() {
  static const std::vector<QueryFunction<Bond, RDMol::ConstBondHandle>> res = {
      BOND_FUNCTION(queryBondOrder),
      BOND_FUNCTION(queryBondIsSingleOrAromatic),
      BOND_FUNCTION(queryBondIsDoubleOrAromatic),
      BOND_FUNCTION(queryBondIsSingleOrDouble),
      BOND_FUNCTION(queryBondIsSingleOrDoubleOrAromatic),
      BOND_FUNCTION(queryBondDir),
      BOND_FUNCTION(queryBondHasStereo),
      BOND_FUNCTION(queryIsBondInNRings),
      BOND_FUNCTION(queryIsBondInRing),
      BOND_FUNCTION(queryBondMinRingSize),
      {"queryBondIsInRingOfSize",
       [](const Bond *bond) { return queryBondIsInRingOfSize<6>(bond); },
       [](const RDMol::ConstBondHandle &bond) {
         return QueryFunctions::queryBondIsInRingOfSize(bond, 6);
       }},
  };
  return res;
}

using AtomQuery = std::unique_ptr<Atom::QUERYATOM_QUERY>;
using BondQuery = std::unique_ptr<Bond::QUERYBOND_QUERY>;

template <class Query>
std::unique_ptr<Query> negated(std::unique_ptr<Query> query) {
  query->setNegation(!query->getNegation());
  return query;
}

//! Queries of every class and description that ROMol makes, except recursive
//! ones.
const std::vector<AtomQuery> &atomQueries() {
  static const auto res = [] {
    std::vector<AtomQuery> queries;
    const auto add = [&](Atom::QUERYATOM_QUERY *query) {
      queries.emplace_back(query);
    };
    // Each comparison on a value, with SMARTS's and rdqueries' names.
    const auto addComparisons = [&](const std::string &description,
                                    const std::string &name,
                                    int func(Atom const *), int value) {
      add(makeAtomSimpleQuery<ATOM_EQUALS_QUERY>(value, func, description));
      add(makeAtomSimpleQuery<ATOM_GREATEREQUAL_QUERY>(
          value, func, "greater_" + description));
      add(makeAtomSimpleQuery<ATOM_LESSEQUAL_QUERY>(value, func,
                                                    "less_" + description));
      add(makeAtomRangeQuery(value, value + 1, false, false, func,
                             "range_" + description));
      add(makeAtomRangeQuery(value - 1, value + 1, true, true, func,
                             "range_" + description));
      add(makeAtomSimpleQuery<ATOM_GREATER_QUERY>(value, func, name + "Less"));
      add(makeAtomSimpleQuery<ATOM_LESS_QUERY>(value, func, name + "Greater"));
    };
    addComparisons("AtomAtomicNum", "AtomNum", queryAtomNum, 7);
    addComparisons("AtomExplicitValence", "ExplicitValence",
                   queryAtomExplicitValence, 3);
    addComparisons("AtomTotalValence", "TotalValence", queryAtomTotalValence,
                   4);
    addComparisons("AtomExplicitDegree", "ExplicitDegree",
                   queryAtomExplicitDegree, 2);
    addComparisons("AtomTotalDegree", "TotalDegree", queryAtomTotalDegree, 3);
    addComparisons("AtomNonHydrogenDegree", "NonHydrogenDegree",
                   queryAtomNonHydrogenDegree, 2);
    addComparisons("AtomHCount", "HCount", queryAtomHCount, 1);
    addComparisons("AtomMass", "Mass", queryAtomMass,
                   14 * massIntegerConversionFactor);
    addComparisons("AtomIsotope", "Isotope", queryAtomIsotope, 2);
    addComparisons("AtomFormalCharge", "FormalCharge", queryAtomFormalCharge,
                   0);
    addComparisons("AtomHybridization", "Hybridization", queryAtomHybridization,
                   Atom::SP2);
    addComparisons("AtomInNRings", "InNRings", queryIsAtomInNRings, 1);
    addComparisons("AtomMinRingSize", "MinRingSize", queryAtomMinRingSize, 6);
    addComparisons("AtomRingBondCount", "RingBondCount", queryAtomRingBondCount,
                   2);
    addComparisons("AtomNumRadicalElectrons", "NumRadicalElectrons",
                   queryAtomNumRadicalElectrons, 0);
    addComparisons("AtomNumHeteroatomNeighbors", "NumHeteroatomNeighbors",
                   queryAtomNumHeteroatomNbrs, 1);
    addComparisons("AtomNumAliphaticHeteroatomNeighbors",
                   "NumAliphaticHeteroatomNeighbors",
                   queryAtomNumAliphaticHeteroatomNbrs, 1);
    add(makeAtomTypeQuery(6, true));
    add(makeAtomImplicitValenceQuery(1));
    add(makeAtomHeavyAtomDegreeQuery(2));
    add(makeAtomImplicitHCountQuery(1));
    add(makeAtomHasImplicitHQuery());
    add(makeAtomAromaticQuery());
    add(makeAtomAliphaticQuery());
    add(makeAtomUnsaturatedQuery());
    add(makeAtomNegativeFormalChargeQuery(1));
    add(makeAtomHasChiralTagQuery());
    add(makeAtomMissingChiralTagQuery());
    add(makeAtomInRingQuery());
    add(makeAtomInNRingsQuery(2));
    add(makeAtomHasRingBondQuery());
    add(makeAtomRingBondCountQuery(3));
    add(makeAtomIsBridgeheadQuery());
    add(makeAtomHasHeteroatomNbrsQuery());
    add(makeAtomHasAliphaticHeteroatomNbrsQuery());
    add(new AtomRingQuery());
    add(new AtomRingQuery(2));
    add(makeAtomInRingOfSizeQuery(6));
    add(makeAtomInRingOfSizeQuery(4, 6, true, false));
    // {k-6}, {k5-}, and {k5-6} in SMARTS.
    for (const std::string smarts : {"[k{-6}]", "[k{5-}]", "[k{5-6}]"}) {
      const std::unique_ptr<RWMol> pattern(SmartsToMol(smarts));
      REQUIRE(pattern);
      add(pattern->getAtomWithIdx(0)->getQuery()->copy());
    }
    add(makeAtomNullQuery());
    add(makeQAtomQuery());
    add(makeQHAtomQuery());
    add(makeAAtomQuery());
    add(makeAHAtomQuery());
    add(makeXAtomQuery());
    add(makeXHAtomQuery());
    add(makeMAtomQuery());
    add(makeMHAtomQuery());

    auto tolerant = std::make_unique<ATOM_EQUALS_QUERY>(7, 1);
    tolerant->setDataFunc(queryAtomNum);
    tolerant->setDescription("AtomAtomicNum");
    add(tolerant.release());
    auto set = std::make_unique<ATOM_SET_QUERY>();
    set->setDataFunc(queryAtomNum);
    set->setDescription("AtomAtomicNum");
    set->insert(7);
    set->insert(8);
    add(set.release());
    auto exclusive = std::make_unique<ATOM_XOR_QUERY>();
    exclusive->setDescription("AtomXor");
    exclusive->addChild(ATOM_XOR_QUERY::CHILD_TYPE(makeAtomAromaticQuery()));
    exclusive->addChild(ATOM_XOR_QUERY::CHILD_TYPE(makeAtomInRingQuery()));
    auto both = std::make_unique<ATOM_AND_QUERY>();
    both->setDescription("AtomAnd");
    both->addChild(ATOM_AND_QUERY::CHILD_TYPE(
        negated(AtomQuery(makeAtomNumQuery(7))).release()));
    both->addChild(ATOM_AND_QUERY::CHILD_TYPE(exclusive.release()));
    add(both.release());

    const auto count = queries.size();
    for (std::size_t i = 0; i < count; ++i) {
      queries.push_back(negated(AtomQuery(queries[i]->copy())));
    }
    return queries;
  }();
  return res;
}

const std::vector<BondQuery> &bondQueries() {
  static const auto res = [] {
    std::vector<BondQuery> queries;
    const auto add = [&](Bond::QUERYBOND_QUERY *query) {
      queries.emplace_back(query);
    };
    add(makeBondOrderEqualsQuery(Bond::DOUBLE));
    add(makeSingleOrAromaticBondQuery());
    add(makeDoubleOrAromaticBondQuery());
    add(makeSingleOrDoubleBondQuery());
    add(makeSingleOrDoubleOrAromaticBondQuery());
    add(makeBondDirEqualsQuery(Bond::ENDUPRIGHT));
    add(makeBondHasStereoQuery());
    add(makeBondIsInRingQuery());
    add(makeBondInRingOfSizeQuery(6));
    add(makeBondMinRingSizeQuery(5));
    add(makeBondInNRingsQuery(1));
    add(makeBondNullQuery());
    add(makeBondSimpleQuery<BOND_GREATEREQUAL_QUERY>(1, queryIsBondInNRings,
                                                     "greater_BondInNRings"));
    add(makeBondSimpleQuery<BOND_LESSEQUAL_QUERY>(1, queryIsBondInNRings,
                                                  "less_BondInNRings"));
    add(makeBondRangeQuery(1, 2, false, false, queryIsBondInNRings,
                           "range_BondInNRings"));
    auto either = std::make_unique<BOND_OR_QUERY>();
    either->setDescription("BondOr");
    either->addChild(
        BOND_OR_QUERY::CHILD_TYPE(makeBondOrderEqualsQuery(Bond::SINGLE)));
    either->addChild(BOND_OR_QUERY::CHILD_TYPE(makeBondIsInRingQuery()));
    add(either.release());

    const auto count = queries.size();
    for (std::size_t i = 0; i < count; ++i) {
      queries.push_back(negated(BondQuery(queries[i]->copy())));
    }
    return queries;
  }();
  return res;
}

//! Checks that two queries of ROMol or RDMol have the same values and labels,
//! and the same children.
template <class Query1, class Query2>
void checkSameLabels(const Query1 &left, const Query2 &right) {
  CHECK(left.getDescription() == right.getDescription());
  // ROMol's recursive queries are set queries, whose full description lists the
  // set.
  if (left.getDescription() != "RecursiveStructure") {
    CHECK(left.getFullDescription() == right.getFullDescription());
  }
  CHECK(left.getTypeLabel() == right.getTypeLabel());
  CHECK(left.getNegation() == right.getNegation());
  REQUIRE(left.endChildren() - left.beginChildren() ==
          right.endChildren() - right.beginChildren());
  auto j = right.beginChildren();
  for (auto i = left.beginChildren(); i != left.endChildren(); ++i, ++j) {
    checkSameLabels(**i, **j);
  }
}

template <class Query>
struct ConvertedQuery {
  const Query &v1;
  decltype(convertQuery(std::declval<const Query &>())) v2;
  std::unique_ptr<Query> back;
};

template <class Query>
std::vector<ConvertedQuery<Query>> convertAll(
    const std::vector<std::unique_ptr<Query>> &queries) {
  std::vector<ConvertedQuery<Query>> res;
  for (const auto &query : queries) {
    INFO(query->getFullDescription());
    auto converted = convertQuery(*query);
    checkSameLabels(*query, *converted);
    auto back = convertQuery(*converted);
    checkSameLabels(*query, *back);
    // The copy, so that a query's answers check its copy too.
    std::remove_reference_t<decltype(converted)> copy(converted->copy());
    checkSameLabels(*converted, *copy);
    res.push_back({*query, std::move(copy), std::move(back)});
  }
  return res;
}

//! Checks that each query matches the same atoms or bonds of both molecules.
void checkQueries(const ROMol &mol) {
  static const auto forAtoms = convertAll(atomQueries());
  static const auto forBonds = convertAll(bondQueries());
  const auto rdmol = toRDMol(mol);
  for (const auto atom : mol.atoms()) {
    const RDMol::ConstAtomHandle handle(rdmol, atom->getIdx());
    for (const auto &[v1, v2, back] : forAtoms) {
      INFO(v1.getFullDescription() << " on atom " << atom->getIdx());
      const bool expected = v1.Match(atom);
      CHECK(v2->Match(handle) == expected);
      CHECK(back->Match(atom) == expected);
    }
  }
  for (const auto bond : mol.bonds()) {
    const RDMol::ConstBondHandle handle(rdmol, bond->getIdx());
    for (const auto &[v1, v2, back] : forBonds) {
      INFO(v1.getFullDescription() << " on bond " << bond->getIdx());
      const bool expected = v1.Match(bond);
      CHECK(v2->Match(handle) == expected);
      CHECK(back->Match(bond) == expected);
    }
  }
}

void checkMol(const ROMol &mol) {
  const auto rdmol = toRDMol(mol);
  for (const auto atom : mol.atoms()) {
    const RDMol::ConstAtomHandle handle(rdmol, atom->getIdx());
    for (const auto &[name, v1, v2] : atomFunctions()) {
      INFO(name << " on atom " << atom->getIdx());
      CHECK(v2(handle) == v1(atom));
    }
  }
  for (const auto bond : mol.bonds()) {
    const RDMol::ConstBondHandle handle(rdmol, bond->getIdx());
    for (const auto &[name, v1, v2] : bondFunctions()) {
      INFO(name << " on bond " << bond->getIdx());
      CHECK(v2(handle) == v1(bond));
    }
  }
  checkQueries(mol);
}

//! Parses the SMILES, skipping those that fail to sanitize, and marks the
//! atoms that could be stereocenters.
void checkSmiles(const std::string &smiles) {
  INFO(smiles);
  std::unique_ptr<RWMol> mol;
  try {
    mol.reset(SmilesToMol(smiles));
  } catch (const MolSanitizeException &) {
    return;
  }
  REQUIRE(mol);
  MolOps::symmetrizeSSSR(*mol);
  MolOps::assignStereochemistry(*mol, true, true, true);
  checkMol(*mol);
}

void checkBenchSets(const std::vector<std::string> &sets) {
  for (const auto &[smiles, label] : benchSmiles(sets)) {
    INFO(label);
    checkSmiles(smiles);
  }
}

}  // namespace

TEST_CASE("Query functions and queries match ROMol") {
  SECTION("corpus") {
    for (const auto &smiles : corpus()) {
      checkSmiles(smiles);
    }
  }
  SECTION("bridgeheads, isotopes, and possible stereocenters") {
    for (const auto smiles :
         {"C1CC2CCC1CC2", "CC12CCN(CC1)C2", "[2H]C([2H])([3H])O", "CC(F)Cl",
          "CC(O)C=CC", "[NH4+]", "[OH-]", "[CH2]", "c1ccc2[nH]ccc2c1"}) {
      checkSmiles(smiles);
    }
  }
  SECTION("ring benchmark sets") { checkBenchSets(ringBenchSets()); }
  SECTION("size benchmark sets") { checkBenchSets(sizeBenchSets()); }
  SECTION("chemistry benchmark sets") { checkBenchSets(chemistryBenchSets()); }
}

TEST_CASE("The implicit valence query counts one kind of hydrogen") {
  // ROMol stores one of the carbon's hydrogens and computes the others. RDMol
  // holds one fixed count, which ROMol's implicit valence leaves out.
  std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  auto *carbon = mol->getAtomWithIdx(0);
  carbon->setNumExplicitHs(1);
  carbon->updatePropertyCache();
  const auto rdmol = toRDMol(*mol);
  const RDMol::ConstAtomHandle handle(rdmol, 0);
  CHECK(queryAtomImplicitValence(carbon) == 2);
  CHECK(QueryFunctions::queryAtomImplicitValence(handle) == 0);
  CHECK(queryAtomExplicitValence(carbon) == 1);
  CHECK(QueryFunctions::queryAtomExplicitValence(handle) == 1);
  CHECK(queryAtomHCount(carbon) == 3);
  CHECK(QueryFunctions::queryAtomHCount(handle) == 3);
}

TEST_CASE("Property queries match ROMol") {
  std::unique_ptr<RWMol> mol(SmilesToMol("CCCCCCCCC"));
  REQUIRE(mol);
  ExplicitBitVect bits(16);
  bits.setBit(1);
  bits.setBit(5);
  ExplicitBitVect otherBits(bits);
  otherBits.setBit(9);
  const auto setProps = [&](auto &&element) {
    switch (element->getIdx()) {
      case 0:
        element->setProp("p", 3);
        break;
      case 1:
        element->setProp("p", 3u);
        break;
      case 2:
        element->setProp("p", 3.25);
        break;
      case 3:
        element->setProp("p", 3.25f);
        break;
      case 4:
        element->setProp("p", true);
        break;
      case 5:
        element->setProp("p", std::string("3"));
        break;
      case 6:
        element->setProp("p", bits);
        break;
      case 7:
        element->setProp("p", otherBits);
        break;
      default:
        break;
    }
  };
  for (auto atom : mol->atoms()) {
    setProps(atom);
  }
  for (auto bond : mol->bonds()) {
    setProps(bond);
  }
  const auto rdmol = toRDMol(*mol);

  const auto check = [&]<class Target>(const Target *) {
    using Query = Queries::Query<int, const Target *, true>;
    std::vector<std::unique_ptr<Query>> queries;
    queries.emplace_back(makeHasPropQuery<Target>("p"));
    queries.emplace_back(makeHasPropQuery<Target>("missing"));
    queries.emplace_back(makePropQuery<Target, int>("p", 3));
    queries.emplace_back(makePropQuery<Target, int>("p", 5, 2));
    queries.emplace_back(makePropQuery<Target, unsigned int>("p", 3u));
    queries.emplace_back(makePropQuery<Target, double>("p", 3.0, 0.5));
    queries.emplace_back(makePropQuery<Target, double>("p", 3.0, 0.1));
    queries.emplace_back(makePropQuery<Target, float>("p", 3.0f, 0.5f));
    queries.emplace_back(makePropQuery<Target, bool>("p", true));
    queries.emplace_back(makePropQuery<Target, std::string>("p", "3"));
    queries.emplace_back(
        makePropQuery<Target, ExplicitBitVect>("p", bits, 0.0));
    queries.emplace_back(
        makePropQuery<Target, ExplicitBitVect>("p", bits, 0.5));
    const auto count = queries.size();
    for (std::size_t i = 0; i < count; ++i) {
      queries.push_back(negated(std::unique_ptr<Query>(queries[i]->copy())));
    }
    const auto converted = convertAll(queries);
    const auto compare = [&](const Target *element, const auto &handle) {
      for (std::size_t i = 0; i < converted.size(); ++i) {
        INFO("query " << i << " on element " << element->getIdx());
        const bool expected = converted[i].v1.Match(element);
        CHECK(converted[i].v2->Match(handle) == expected);
        CHECK(converted[i].back->Match(element) == expected);
      }
    };
    if constexpr (std::is_same_v<Target, Atom>) {
      for (const auto atom : mol->atoms()) {
        compare(atom, RDMol::ConstAtomHandle(rdmol, atom->getIdx()));
      }
    } else {
      for (const auto bond : mol->bonds()) {
        compare(bond, RDMol::ConstBondHandle(rdmol, bond->getIdx()));
      }
    }
  };
  SECTION("atoms") { check(static_cast<const Atom *>(nullptr)); }
  SECTION("bonds") { check(static_cast<const Bond *>(nullptr)); }
}

namespace {
//! Checks that the molecules have the same queries, recursive ones included.
template <class Mol1, class Mol2>
void checkSameQueries(const Mol1 &left, const Mol2 &right);

template <class Query1, class Query2>
void checkSameRecursion(const Query1 &left, const Query2 &right) {
  const auto molOf = [](const auto &query) {
    if constexpr (std::is_same_v<std::decay_t<decltype(query)>,
                                 Atom::QUERYATOM_QUERY>) {
      const auto *recursive =
          dynamic_cast<const RecursiveStructureQuery *>(&query);
      return std::make_pair(recursive ? recursive->getQueryMol() : nullptr,
                            recursive ? recursive->getSerialNumber() : 0);
    } else {
      const auto *recursive =
          dynamic_cast<const RDMolRecursiveStructureQuery *>(&query);
      return std::make_pair(recursive ? &recursive->getQueryMol() : nullptr,
                            recursive ? recursive->getSerialNumber() : 0);
    }
  };
  const auto [leftMol, leftSerial] = molOf(left);
  const auto [rightMol, rightSerial] = molOf(right);
  CHECK(leftSerial == rightSerial);
  REQUIRE((leftMol == nullptr) == (rightMol == nullptr));
  if (leftMol) {
    checkSameQueries(*leftMol, *rightMol);
  }
  auto j = right.beginChildren();
  for (auto i = left.beginChildren(); i != left.endChildren(); ++i, ++j) {
    checkSameRecursion(**i, **j);
  }
}

const Atom::QUERYATOM_QUERY *atomQuery(const ROMol &mol, unsigned int idx) {
  const auto *atom = mol.getAtomWithIdx(idx);
  return atom->hasQuery() ? atom->getQuery() : nullptr;
}
const RDMol::QUERYATOM_QUERY *atomQuery(const RDMol &mol, unsigned int idx) {
  return mol.getAtomQuery(idx);
}
const Bond::QUERYBOND_QUERY *bondQuery(const ROMol &mol, unsigned int idx) {
  const auto *bond = mol.getBondWithIdx(idx);
  return bond->hasQuery() ? bond->getQuery() : nullptr;
}
const RDMol::QUERYBOND_QUERY *bondQuery(const RDMol &mol, unsigned int idx) {
  return mol.getBondQuery(idx);
}

template <class Mol1, class Mol2>
void checkSameQueries(const Mol1 &left, const Mol2 &right) {
  REQUIRE(left.getNumAtoms() == right.getNumAtoms());
  REQUIRE(left.getNumBonds() == right.getNumBonds());
  for (unsigned int i = 0; i < left.getNumAtoms(); ++i) {
    INFO("atom " << i);
    const auto *leftQuery = atomQuery(left, i);
    const auto *rightQuery = atomQuery(right, i);
    REQUIRE((leftQuery == nullptr) == (rightQuery == nullptr));
    if (leftQuery) {
      checkSameLabels(*leftQuery, *rightQuery);
      checkSameRecursion(*leftQuery, *rightQuery);
    }
  }
  for (unsigned int i = 0; i < left.getNumBonds(); ++i) {
    INFO("bond " << i);
    const auto *leftQuery = bondQuery(left, i);
    const auto *rightQuery = bondQuery(right, i);
    REQUIRE((leftQuery == nullptr) == (rightQuery == nullptr));
    if (leftQuery) {
      checkSameLabels(*leftQuery, *rightQuery);
    }
  }
}
}  // namespace

TEST_CASE("Molecules keep their queries") {
  const auto smarts = GENERATE(
      "[#6]-[#8]", "[!C;R]~[N,O;H1]", "C1CC=CC1", "[$([OH]c)]",
      "[!$([NX3]C=O);$(N[$(C=O),$(S=O)])]", "[$(CC)_1][$(CC)_1]",
      "[13C@@H](F)(Cl)[k{5-6}]", "[2H]-[z2,Z{1-}]", "[#6]@;=,:[#7]", "*~*");
  INFO(smarts);
  const std::unique_ptr<RWMol> mol(SmartsToMol(smarts));
  REQUIRE(mol);
  const auto rdmol = toRDMol(*mol);
  checkSameQueries(*mol, rdmol);
  const RDMol copy(rdmol);
  checkSameQueries(rdmol, copy);
  const auto back = toRWMol(copy);
  checkSameQueries(*mol, back);
  CHECK(MolToSmarts(back) == MolToSmarts(*mol));
}

TEST_CASE("A query's own atom or bond properties survive with the query") {
  const std::unique_ptr<RWMol> mol(SmartsToMol("[13C+]=[#8]"));
  REQUIRE(mol);
  const auto back = toRWMol(toRDMol(*mol));
  for (unsigned int i = 0; i < 2; ++i) {
    CHECK(back.getAtomWithIdx(i)->getAtomicNum() ==
          mol->getAtomWithIdx(i)->getAtomicNum());
    CHECK(back.getAtomWithIdx(i)->getIsotope() ==
          mol->getAtomWithIdx(i)->getIsotope());
    CHECK(back.getAtomWithIdx(i)->getFormalCharge() ==
          mol->getAtomWithIdx(i)->getFormalCharge());
  }
  CHECK(back.getBondWithIdx(0)->getBondType() == Bond::DOUBLE);
}

TEST_CASE("A recursive query's stored matches are not converted") {
  RecursiveStructureQuery query(SmartsToMol("CO"), 7);
  query.insert(3);
  query.setInitialized(true);
  const auto converted = convertQuery(query);
  const RDMol mol = toRDMol(*std::unique_ptr<RWMol>(SmilesToMol("CCCO")));
  CHECK_THROWS_WITH(
      converted->Match(RDMol::ConstAtomHandle(mol, 3)),
      Catch::Matchers::ContainsSubstring("only in a substructure search"));
  const auto back = convertQuery(*converted);
  const auto *recursive =
      dynamic_cast<const RecursiveStructureQuery *>(back.get());
  REQUIRE(recursive);
  CHECK(recursive->getSerialNumber() == 7);
  CHECK(!recursive->getInitialized());
  CHECK(recursive->beginSet() == recursive->endSet());
}

TEST_CASE("A bridgehead query requires symmetrized rings") {
  std::unique_ptr<RWMol> mol(SmilesToMol("C1CC2CCC1CC2", 0, false));
  REQUIRE(mol);
  MolOps::findSSSR(*mol);
  mol->updatePropertyCache();
  const auto rdmol = toRDMol(*mol);
  const auto query = convertQuery(*AtomQuery(makeAtomIsBridgeheadQuery()));
  CHECK(!query->Match(RDMol::ConstAtomHandle(rdmol, 0)));
  CHECK_THROWS_WITH(query->Match(RDMol::ConstAtomHandle(rdmol, 2)),
                    Catch::Matchers::ContainsSubstring("symmetrized SSSR"));
}

TEST_CASE("Atom lists match ROMol's") {
  unsigned int numLists = 0;
  for (const char *smarts :
       {"[C,N]", "[#6,#7,O]", "[c,n]", "[!C;!N]", "[!#6]", "[!#1;!#6]", "[#6]",
        "[C,N;D2]", "[C&D2,N]", "[!C]", "*", "[C,$(CO)]", "[D2]"}) {
    CAPTURE(smarts);
    const std::unique_ptr<RWMol> mol(SmartsToMol(smarts));
    REQUIRE(mol);
    const auto rdmol = toRDMol(*mol);
    const Atom *atom = mol->getAtomWithIdx(0);
    REQUIRE(isAtomListQuery(rdmol, 0) == isAtomListQuery(atom));
    if (isAtomListQuery(atom)) {
      std::vector<int> expected;
      getAtomListQueryVals(atom->getQuery(), expected);
      std::vector<int> actual;
      getAtomListQueryVals(rdmol.getAtomQuery(0), actual);
      CHECK(actual == expected);
      ++numLists;
    }
  }
  CHECK(numLists > 4);

  const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  CHECK(!isAtomListQuery(toRDMol(*mol), 0));
}

TEST_CASE("Replacing an atom with a query atom matches ROMol") {
  const auto check = [](std::unique_ptr<RWMol> mol) {
    REQUIRE(mol);
    mol->getAtomWithIdx(0)->setProp(common_properties::_hasMassQuery, 1);
    auto rdmol = toRDMol(*mol);
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      QueryOps::replaceAtomWithQueryAtom(mol.get(), mol->getAtomWithIdx(i));
      QueryOps::replaceAtomWithQueryAtom(rdmol, i);
    }
    checkSameQueries(*mol, rdmol);
  };
  for (const char *smiles :
       {"CCO", "[13CH3][O-]", "[CH2]C", "c1ccccc1", "[2H]*"}) {
    INFO(smiles);
    check(std::unique_ptr<RWMol>(SmilesToMol(smiles)));
  }
  // an atom that has a query keeps it
  check(std::unique_ptr<RWMol>(SmartsToMol("[#6;R]-[N,O]")));

  RDMol mol = toRDMol(*std::unique_ptr<RWMol>(SmilesToMol("CO")));
  CHECK_THROWS_AS(QueryOps::replaceAtomWithQueryAtom(mol, 2), Invar::Invariant);
}

TEST_CASE("Converting a query RDKit does not define throws") {
  using Catch::Matchers::ContainsSubstring;
  AtomQuery atomQuery(makeAtomNumQuery(6));
  atomQuery->setDescription("MyAtomQuery");
  CHECK_THROWS_WITH(convertQuery(*atomQuery), ContainsSubstring("MyAtomQuery"));
  BondQuery bondQuery(makeBondOrderEqualsQuery(Bond::SINGLE));
  bondQuery->setDescription("MyBondQuery");
  CHECK_THROWS_WITH(convertQuery(*bondQuery), ContainsSubstring("MyBondQuery"));

  class MyQuery : public ATOM_EQUALS_QUERY {};
  MyQuery query;
  query.setDescription("AtomAtomicNum");
  CHECK_THROWS_AS(convertQuery(query), ValueErrorException);

  std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  QueryAtom queryAtom(6);
  queryAtom.setQuery(atomQuery.release());
  mol->replaceAtom(0, &queryAtom);
  CHECK_THROWS_AS(toRDMol(*mol), ValueErrorException);
}
