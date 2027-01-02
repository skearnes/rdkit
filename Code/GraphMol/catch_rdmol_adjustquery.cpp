//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! Tests that adjustQueryProperties does the same to RDMol as to ROMol.
#include <catch2/catch_all.hpp>

#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RDMolQueries.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/rdmol_test_checks.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>

#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace RDKit;
using MolOps::AdjustQueryParameters;
using RDKit::test::benchSmiles;
using RDKit::test::checkSame;
using RDKit::test::corpus;
using RDKit::test::propsOf;

namespace {

struct NamedParameters {
  std::string name;
  AdjustQueryParameters params;
};

using Flags = std::uint32_t AdjustQueryParameters::*;
using Switch = bool AdjustQueryParameters::*;

const std::vector<std::pair<Switch, Flags>> switchesWithFlags = {
    {&AdjustQueryParameters::adjustDegree,
     &AdjustQueryParameters::adjustDegreeFlags},
    {&AdjustQueryParameters::adjustRingCount,
     &AdjustQueryParameters::adjustRingCountFlags},
    {&AdjustQueryParameters::makeBondsGeneric,
     &AdjustQueryParameters::makeBondsGenericFlags},
    {&AdjustQueryParameters::makeAtomsGeneric,
     &AdjustQueryParameters::makeAtomsGenericFlags},
    {&AdjustQueryParameters::adjustHeavyDegree,
     &AdjustQueryParameters::adjustHeavyDegreeFlags},
    {&AdjustQueryParameters::adjustRingChain,
     &AdjustQueryParameters::adjustRingChainFlags}};

const std::vector<Switch> switchesWithoutFlags = {
    &AdjustQueryParameters::makeDummiesQueries,
    &AdjustQueryParameters::aromatizeIfPossible,
    &AdjustQueryParameters::useStereoCareForBonds,
    &AdjustQueryParameters::adjustConjugatedFiveRings,
    &AdjustQueryParameters::setMDLFiveRingAromaticity,
    &AdjustQueryParameters::adjustSingleBondsToDegreeOneNeighbors,
    &AdjustQueryParameters::adjustSingleBondsBetweenAromaticAtoms};

//! The defaults, each adjustment alone, and sets of them together.
std::vector<NamedParameters> eachAdjustment() {
  const auto none = AdjustQueryParameters::noAdjustments();
  std::vector<NamedParameters> res = {{"defaults", {}}, {"none", none}};
  auto all = none;
  for (size_t i = 0; i < switchesWithoutFlags.size(); ++i) {
    auto params = none;
    params.*switchesWithoutFlags[i] = true;
    res.push_back({"switch " + std::to_string(i), params});
    all.*switchesWithoutFlags[i] = true;
  }
  for (size_t i = 0; i < switchesWithFlags.size(); ++i) {
    auto params = none;
    const auto &[enabled, flags] = switchesWithFlags[i];
    params.*enabled = true;
    res.push_back({"switch with flags " + std::to_string(i), params});
    all.*enabled = true;
    all.*flags = MolOps::ADJUST_IGNORENONE;
  }
  res.push_back({"everything", all});
  all.makeAtomsGeneric = false;
  res.push_back({"everything but generic atoms", all});
  all.makeBondsGeneric = false;
  res.push_back({"everything but generic atoms and bonds", all});
  return res;
}

//! Each adjustment that has flags, with each of them.
std::vector<NamedParameters> eachFlag() {
  std::vector<NamedParameters> res;
  for (size_t i = 0; i < switchesWithFlags.size(); ++i) {
    const auto &[enabled, flags] = switchesWithFlags[i];
    for (const auto value :
         {MolOps::ADJUST_IGNORENONE, MolOps::ADJUST_IGNORECHAINS,
          MolOps::ADJUST_IGNORERINGS, MolOps::ADJUST_IGNOREDUMMIES,
          MolOps::ADJUST_IGNORENONDUMMIES, MolOps::ADJUST_IGNOREMAPPED,
          MolOps::ADJUST_IGNOREALL}) {
      auto params = AdjustQueryParameters::noAdjustments();
      params.*enabled = true;
      params.*flags = value;
      res.push_back({"switch with flags " + std::to_string(i) + ", flags " +
                         std::to_string(value),
                     params});
    }
  }
  return res;
}

template <class Mol>
std::string adjust(Mol &mol, const AdjustQueryParameters *params) {
  try {
    MolOps::adjustQueryProperties(mol, params);
  } catch (const std::exception &error) {
    return error.what();
  }
  return "";
}

//! Adjusts both types' copies of a molecule and returns the error, if any.
std::string checkAdjust(const RWMol &mol, const AdjustQueryParameters *params) {
  RWMol expected(mol);
  auto actual = toRDMol(mol);
  const auto expectedError = adjust(expected, params);
  const auto actualError = adjust(actual, params);
  CHECK(actualError == expectedError);
  if (expectedError.empty()) {
    checkSame(expected, actual);
  }
  return expectedError;
}

std::unique_ptr<RWMol> parse(const std::string &smiles, bool sanitize = true) {
  v2::SmilesParse::SmilesParserParams params;
  params.sanitize = sanitize;
  params.removeHs = sanitize;
  auto res = v2::SmilesParse::MolFromSmiles(smiles, params);
  REQUIRE(res);
  return res;
}

std::unique_ptr<RWMol> readTestData(const std::string &name) {
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase);
  auto res = v2::FileParsers::MolFromMolFile(
      std::string(rdbase) + "/Code/GraphMol/test_data/" + name);
  REQUIRE(res);
  return res;
}

//! Molecules with the atoms and rings that the adjustments look for.
std::vector<std::string> querySmiles() {
  return {"*c1ccccc1",         "[1*]CC*",
          "[*:1]C1CC1[CH3:2]", "[*:1]c1ccc([2*:3])cc1[CH2:4]C",
          "C1=CCC=C1",         "C1=COCC1",
          "C1=COOO1",          "O=C1C(=O)C(=O)C(=O)C1=O",
          "Cc1cccn1-c1ccccc1", "CC1=CC=CO1",
          "c1ccc2[nH]ccc2c1",  "CC(C)c1ccc(-c2ccccn2)cc1",
          "FC1=CC=CC1=O",      "[2H]C([2H])C",
          "[H]c1ccccc1",       "[H][H]",
          "C[N+](C)(C)CC[O-]", "C/C=C/C",
          "C/C=C\\[*:1]",      "C1CC2(C1)CC2",
          "C12C3C4C1C5C2C3C45"};
}
}  // namespace

TEST_CASE("Each adjustment does the same to RDMol as to ROMol") {
  const UseLegacyStereoPerceptionFixture useLegacy(GENERATE(true, false));
  auto smiles = corpus();
  const auto queries = querySmiles();
  smiles.insert(smiles.end(), queries.begin(), queries.end());
  unsigned int numAdjusted = 0;
  for (const auto &text : smiles) {
    INFO(text);
    const auto mol = parse(text);
    checkAdjust(*mol, nullptr);
    for (const auto &[name, params] : eachAdjustment()) {
      INFO(name);
      numAdjusted += checkAdjust(*mol, &params).empty();
    }
  }
  CHECK(numAdjusted > smiles.size());
}

TEST_CASE("Each flag does the same to RDMol as to ROMol") {
  for (const auto &smiles : querySmiles()) {
    INFO(smiles);
    const auto mol = parse(smiles);
    for (const auto &[name, params] : eachFlag()) {
      INFO(name);
      checkAdjust(*mol, &params);
    }
  }
}

TEST_CASE("Adjusting drug-like molecules matches ROMol") {
  const auto parameters = eachAdjustment();
  size_t i = 0;
  for (const auto &[smiles, label] : benchSmiles()) {
    INFO(label);
    const std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    if (mol) {
      const auto &[name, params] = parameters[i++ % parameters.size()];
      INFO(name);
      checkAdjust(*mol, &params);
    }
  }
}

TEST_CASE("Adjusting molecules with queries matches ROMol") {
  for (const char *smarts :
       {"[#6]-[#8]", "[!C;R]~[N,O;H1]", "C1CC=CC1", "c1cccc1", "[#0]1:c:c:c:c1",
        "[$([OH]c)]-c1ccccc1", "*-[*:1]", "[13C@@H](F)(Cl)[k{5-6}]",
        "[#6]@;=,:[#7]-C"}) {
    INFO(smarts);
    const auto mol = v2::SmilesParse::MolFromSmarts(smarts);
    REQUIRE(mol);
    for (const auto &[name, params] : eachAdjustment()) {
      INFO(name);
      checkAdjust(*mol, &params);
    }
  }
  for (const char *name :
       {"adjustqueryprops_MDLfivering_1.mol",
        "adjustqueryprops_MDLfivering_2.mol",
        "adjustqueryprops_MDLfivering_3.mol",
        "adjustqueryprops_MDLfivering_4.mol", "adjustqueryprops_fivering_1.mol",
        "adjustqueryprops_fivering_2.mol", "adjustqueryprops_fivering_3.mol",
        "adjustqueryprops_fivering_4.mol", "adjustqueryprops_fivering_5.mol",
        "adjustqueryprops_fivering_6.mol"}) {
    INFO(name);
    auto mol = readTestData(name);
    for (const auto &[parametersName, params] : eachAdjustment()) {
      INFO(parametersName);
      checkAdjust(*mol, &params);
    }
    mol->getRingInfo()->reset();
    auto params = AdjustQueryParameters::noAdjustments();
    params.setMDLFiveRingAromaticity = true;
    CHECK(checkAdjust(*mol, &params).empty());
  }
}

TEST_CASE("Adjusting an unsanitized molecule matches ROMol") {
  for (const char *smiles : {"O1C=CC=C1", "C1=CC=CC=C1C", "[CH3][NH2]",
                             "C(C)(C)(C)(C)C", "c1cccc1-*", "[NH2:1]C(=O)*"}) {
    INFO(smiles);
    const auto mol = parse(smiles, false);
    for (const auto &[name, params] : eachAdjustment()) {
      INFO(name);
      checkAdjust(*mol, &params);
    }
    mol->updatePropertyCache(false);
    for (const auto &[name, params] : eachAdjustment()) {
      INFO(name);
      checkAdjust(*mol, &params);
    }
  }
}

TEST_CASE("The stereo care of bonds matches ROMol") {
  const UseLegacyStereoPerceptionFixture useLegacy(GENERATE(true, false));
  auto params = AdjustQueryParameters::noAdjustments();
  params.useStereoCareForBonds = true;
  for (const int value : {-1, 0, 1}) {
    INFO("stereo care " << value);
    auto mol = parse("C/C=C/CC/C=C\\C");
    if (value >= 0) {
      mol->getBondWithIdx(1)->setProp(common_properties::molStereoCare, value);
    }
    CHECK(checkAdjust(*mol, &params).empty());
    auto adjusted = toRDMol(*mol);
    MolOps::adjustQueryProperties(adjusted, &params);
    CHECK((adjusted.getBond(1).getStereo() !=
           BondEnums::BondStereo::STEREONONE) == (value == 1));
    CHECK(adjusted.getBond(5).getStereo() == BondEnums::BondStereo::STEREONONE);
  }
}

TEST_CASE("What a molecule's atoms and bonds carry survives as in ROMol") {
  auto mol = parse(
      "C[C@H](F)c1ccc(*)cc1 "
      "|o1:1,$a;;;;;;;_AP1;;$,(0,0,;1,0,;1,1,;2,0,;3,0,;4,0,;5,0,;6,0,;4,1,;3,1"
      ",),SgD:2,1:name:value::::|");
  mol->setProp("name", "a molecule");
  mol->getAtomWithIdx(0)->setMonomerInfo(
      new AtomPDBResidueInfo(" CA ", 1, "", "ALA", 3, "A"));
  mol->getAtomWithIdx(0)->setProp("atom", 1);
  mol->getBondWithIdx(0)->setProp("bond", 2.5);
  mol->setAtomBookmark(mol->getAtomWithIdx(1), 5);
  mol->setBondBookmark(mol->getBondWithIdx(2), 6);
  REQUIRE(!mol->getStereoGroups().empty());
  REQUIRE(!getSubstanceGroups(*mol).empty());
  for (const auto &[name, params] : eachAdjustment()) {
    INFO(name);
    checkAdjust(*mol, &params);
  }

  auto generic = AdjustQueryParameters::noAdjustments();
  generic.makeAtomsGeneric = true;
  generic.makeBondsGeneric = true;
  auto adjusted = toRDMol(*mol);
  MolOps::adjustQueryProperties(adjusted, &generic);
  CHECK(propsOf(adjusted, RDProperties::Scope::ATOM, 0).contains("atom"));
  CHECK(propsOf(adjusted, RDProperties::Scope::BOND, 0).contains("bond"));
  CHECK(propsOf(adjusted, RDProperties::Scope::MOL).contains("name"));
}

TEST_CASE("A heavy degree counts neither kind of hydrogen") {
  auto params = AdjustQueryParameters::noAdjustments();
  params.adjustHeavyDegree = true;
  params.adjustHeavyDegreeFlags = MolOps::ADJUST_IGNORENONE;
  auto query = toRDMol(*parse("[2H]CC"));
  MolOps::adjustQueryProperties(query, &params);
  const auto propane = toRDMol(*parse("CCC"));
  const auto *methyl = query.getAtomQuery(1);
  REQUIRE(methyl);
  CHECK(methyl->Match(RDMol::ConstAtomHandle(propane, 0)));
  CHECK(!methyl->Match(RDMol::ConstAtomHandle(propane, 1)));
}

TEST_CASE("Adding to an atom's query matches QueryAtom") {
  using Query = Atom::QUERYATOM_QUERY;
  const std::vector<std::pair<std::string, Query *(*)()>> queries = {
      {"null", []() -> Query * { return makeAtomNullQuery(); }},
      {"degree", []() -> Query * { return makeAtomExplicitDegreeQuery(2); }},
      {"element", []() -> Query * { return makeAtomNumQuery(6); }},
      {"not null", []() -> Query * {
         auto *res = makeAtomNullQuery();
         res->setNegation(true);
         return res;
       }}};
  const auto how = GENERATE(Queries::COMPOSITE_AND, Queries::COMPOSITE_OR,
                            Queries::COMPOSITE_XOR);
  const bool maintainOrder = GENERATE(true, false);
  CAPTURE(how, maintainOrder);
  for (const auto &[firstName, makeFirst] : queries) {
    for (const auto &[secondName, makeSecond] : queries) {
      INFO(firstName << " and " << secondName);
      RWMol mol;
      QueryAtom atom;
      atom.setQuery(makeFirst());
      mol.addAtom(&atom);
      auto actual = toRDMol(mol);
      mol.getAtomWithIdx(0)->expandQuery(makeSecond(), how, maintainOrder);
      const std::unique_ptr<Atom::QUERYATOM_QUERY> second(makeSecond());
      QueryOps::expandAtomQuery(actual, 0, RDKit::detail::convertQuery(*second),
                                how, maintainOrder);
      checkSame(mol, actual);
    }
  }
}

TEST_CASE("Adding to an atom's query checks its arguments") {
  auto mol = toRDMol(*parse("CO"));
  const std::unique_ptr<Atom::QUERYATOM_QUERY> query(makeAtomNumQuery(6));
  CHECK_THROWS_WITH(
      QueryOps::expandAtomQuery(mol, 0, RDKit::detail::convertQuery(*query)),
      Catch::Matchers::ContainsSubstring("Can't expand empty query"));
  CHECK_THROWS_WITH(QueryOps::expandAtomQuery(mol, 0, nullptr),
                    Catch::Matchers::ContainsSubstring("no query"));
  CHECK_THROWS_AS(
      QueryOps::expandAtomQuery(mol, 2, RDKit::detail::convertQuery(*query)),
      Invar::Invariant);
  CHECK_THROWS_AS(QueryOps::makeQueryOfAtom(mol, 2), Invar::Invariant);
}
