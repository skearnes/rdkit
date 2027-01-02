//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Searches ROMols, and the RDMols that toRDMol makes of them, for generic
// groups, and compares the matches.

#include <catch2/catch_all.hpp>

#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/GenericGroups/GenericGroups.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RDMolSubstanceGroup.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/SubstanceGroup.h>
#include <GraphMol/rdmol_test_checks.h>
#include <RDGeneral/Exceptions.h>

#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace RDKit;
using v2::SmilesParse::MolFromSmarts;
using v2::SmilesParse::MolFromSmiles;

namespace {

SubstructMatchParameters useGenericMatchers() {
  SubstructMatchParameters params;
  params.useGenericMatchers = true;
  return params;
}

//! The molecules that v1's tests in generic_tests.cpp search.
const std::vector<std::pair<std::unique_ptr<RWMol>, RDMol>> &molecules() {
  static const auto res = [] {
    std::vector<std::pair<std::unique_ptr<RWMol>, RDMol>> mols;
    v2::SmilesParse::SmilesParserParams params;
    params.removeHs = false;
    for (const auto *text : {"O=C",
                             "O=C([H])[H]",
                             "O=C1CCCC1",
                             "O=C1NNN1",
                             "O=CC",
                             "O=CC#C",
                             "O=CC#C[H]",
                             "O=CC#N",
                             "O=CC([H])([H])([H])",
                             "O=CC.CC(C=O)C",
                             "O=CC1=CC=CC2=C1CCCC2",
                             "O=CC1=CC=CC2=C1CCNC2",
                             "O=CC1C(O)C1",
                             "O=CC1C=C1",
                             "O=CC1CC(=O)C1",
                             "O=CC1CC1",
                             "O=CC1CC2C1C2",
                             "O=CC1CC2C=CC1NC2",
                             "O=CC1CC2CCC1C=C2",
                             "O=CC1CC2CCC1CC2",
                             "O=CC1CC2CCC1NC2",
                             "O=CC1CC=CC2C1C=CC1CCC=CC21",
                             "O=CC1CC=CC2C1C=CC1CNC=CC21",
                             "O=CC1CC=CCC1",
                             "O=CC1CCC1",
                             "O=CC1CCC2C1CNC2",
                             "O=CC1CCCC2=C1CCCC2",
                             "O=CC1CCCC2CC=CCC12",
                             "O=CC1CCCCC1",
                             "O=CC1CNC1",
                             "O=CC1OC1",
                             "O=CC=C",
                             "O=CC=C[H]",
                             "O=CC=N",
                             "O=CCC",
                             "O=CCC#C",
                             "O=CCC1CC#C1",
                             "O=CCC1CC1",
                             "O=CCC1CC=C1",
                             "O=CCC1CCC1",
                             "O=CCC1COC1",
                             "O=CCC=C",
                             "O=CCCCC",
                             "O=CCCCC1CCC1",
                             "O=CCCCO",
                             "O=CCN1NNN1",
                             "O=CCO",
                             "O=CC[H]",
                             "O=CN1NC1",
                             "O=CN1NN1",
                             "O=CN1NNNN2N1C2",
                             "O=CN1NNNN2N1N2",
                             "O=CNNN",
                             "O=CO",
                             "O=COC",
                             "O=COC1CC1",
                             "O=COC=C",
                             "O=COCO",
                             "O=CO[H]",
                             "O=C[H]",
                             "O=Cc1ccc(O)cc1",
                             "O=Cc1cccc2c1ccnc2",
                             "O=Cc1ccccc1",
                             "O=Cc1cccnc1"}) {
      auto mol = MolFromSmiles(text, params);
      REQUIRE(mol);
      auto rdmol = toRDMol(*mol);
      mols.emplace_back(std::move(mol), std::move(rdmol));
    }
    return mols;
  }();
  return res;
}

}  // namespace

TEST_CASE("Every generic matcher matches ROMol") {
  const auto params = useGenericMatchers();
  for (const auto &[label, matcher] : GenericGroups::genericMatchers) {
    CAPTURE(label);
    auto query = MolFromSmarts("O=C*");
    REQUIRE(query);
    query->getAtomWithIdx(2)->setProp(common_properties::_QueryAtomGenericLabel,
                                      label);
    const auto rdquery = toRDMol(*query);
    size_t numMatched = 0;
    for (const auto &[mol, rdmol] : molecules()) {
      CAPTURE(MolToSmiles(*mol));
      const auto expected = SubstructMatch(*mol, *query, params);
      CHECK(SubstructMatch(rdmol, rdquery, params) == expected);
      numMatched += !expected.empty();
    }
    // the molecules tell the matchers apart from one that always passes or
    // fails
    CHECK(numMatched > 0);
    CHECK(numMatched < molecules().size());
  }
}

TEST_CASE("Generic queries without a matcher match any atom") {
  const auto params = useGenericMatchers();
  auto query = MolFromSmarts("O=C*");
  REQUIRE(query);
  query->getAtomWithIdx(2)->setProp(common_properties::_QueryAtomGenericLabel,
                                    "Foo");
  const auto mol = v2::SmilesParse::RDMolFromSmiles("O=CCC");
  CHECK(SubstructMatchCount(*mol, toRDMol(*query), params) == 1);
}

TEST_CASE("Generic matchers on an RDMol without rings throw") {
  auto mol = MolFromSmiles("O=CC1CC1");
  REQUIRE(mol);
  mol->getRingInfo()->reset();
  const auto rdmol = toRDMol(*mol);
  auto query = MolFromSmarts("O=C*");
  REQUIRE(query);
  const auto label = GENERATE("ALK", "CBC");
  CAPTURE(label);
  query->getAtomWithIdx(2)->setProp(common_properties::_QueryAtomGenericLabel,
                                    std::string(label));
  const auto rdquery = toRDMol(*query);
  CHECK_THROWS_MATCHES(
      SubstructMatch(rdmol, rdquery, useGenericMatchers()), ValueErrorException,
      Catch::Matchers::MessageMatches(
          Catch::Matchers::ContainsSubstring("MolOps::fastFindRings")));
  // without the matchers, the search does not need the rings
  CHECK(SubstructMatchCount(rdmol, rdquery) == 1);
}

TEST_CASE("setGenericQueriesFromProperties matches ROMol") {
  // an atom whose symbol in the mol block is a generic group, a superatom
  // group named after one, and one of each that is not
  const std::string molBlock = R"CTAB(
  generic groups

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 ARY 0  0  0  0  0  0  0  0  0  0  0  0
   -1.5000    0.0000    0.0000 *   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.5000    0.0000 Pol 0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  0
M  STY  2   1 SUP   2 SUP
M  SAL   1  1   3
M  SMT   1 ALK
M  SAL   2  1   5
M  SMT   2 Me
M  END
)CTAB";
  std::vector<std::unique_ptr<RWMol>> mols;
  mols.push_back(MolFromSmarts("*CO |$ARY_p;foo_p;$|"));
  v2::FileParsers::MolFileParserParams parserParams;
  parserParams.sanitize = false;
  parserParams.removeHs = false;
  mols.push_back(v2::FileParsers::MolFromMolBlock(molBlock, parserParams));
  const auto useAtomLabels = GENERATE(true, false);
  const auto useSGroups = GENERATE(true, false);
  CAPTURE(useAtomLabels, useSGroups);
  size_t numLabels = 0;
  size_t numGroups = 0;
  for (const auto &mol : mols) {
    REQUIRE(mol);
    auto rdmol = toRDMol(*mol);
    GenericGroups::setGenericQueriesFromProperties(*mol, useAtomLabels,
                                                   useSGroups);
    GenericGroups::setGenericQueriesFromProperties(rdmol, useAtomLabels,
                                                   useSGroups);
    for (const auto atom : rdmol.atoms()) {
      const auto v1Atom = mol->getAtomWithIdx(atom.getIdx());
      CAPTURE(atom.getIdx());
      for (const auto &name : {common_properties::_QueryAtomGenericLabel,
                               common_properties::atomLabel}) {
        CAPTURE(name);
        std::string expected;
        std::string value;
        CHECK(atom.getPropIfPresent(name, value) ==
              v1Atom->getPropIfPresent(name, expected));
        CHECK(value == expected);
      }
      if (atom.hasProp(common_properties::_QueryAtomGenericLabel)) {
        ++numLabels;
        CHECK(!atom.hasProp(common_properties::atomLabel));
      }
      REQUIRE(atom.hasQuery() == v1Atom->hasQuery());
      if (atom.hasQuery()) {
        CHECK(rdmol.getAtomQuery(atom.getIdx())->getDescription() ==
              v1Atom->getQuery()->getDescription());
      }
    }
    const auto &sgroups = rdmol.getSubstanceGroups();
    REQUIRE(sgroups.size() == getSubstanceGroups(*mol).size());
    numGroups += sgroups.size();
  }
  CHECK(numLabels == 2u * useAtomLabels + useSGroups);
  CHECK(numGroups == 2u - useSGroups);
}

TEST_CASE("adjustQueryPropertiesWithGenericGroups matches ROMol") {
  auto params = MolOps::AdjustQueryParameters::noAdjustments();
  params.adjustSingleBondsToDegreeOneNeighbors = true;
  for (const char *smiles :
       {"*c1ccccc1 |$ARY_p;;;;;;$|", "*C1CC1* |$Pol_p$|", "*c1ccccc1C"}) {
    CAPTURE(smiles);
    const auto mol = MolFromSmiles(smiles);
    REQUIRE(mol);
    for (const auto *parameters :
         {static_cast<const MolOps::AdjustQueryParameters *>(nullptr),
          static_cast<const MolOps::AdjustQueryParameters *>(&params)}) {
      const std::unique_ptr<ROMol> expected(
          GenericGroups::adjustQueryPropertiesWithGenericGroups(*mol,
                                                                parameters));
      auto actual = toRDMol(*mol);
      GenericGroups::adjustQueryPropertiesWithGenericGroups(actual, parameters);
      test::checkSame(*expected, actual);
    }
  }
}
