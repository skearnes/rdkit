//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Searches ROMols, and the RDMols that toRDMol makes of them, and compares the
// matches.

#include <catch2/catch_all.hpp>

#include <GraphMol/MolOps.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RDMolQueries.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/Substruct/SubstructUtils.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <future>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace RDKit;
using RDKit::test::benchSmiles;
using RDKit::test::corpus;
using v2::SmilesParse::MolFromSmarts;
using v2::SmilesParse::MolFromSmiles;
using v2::SmilesParse::RDMolFromSmarts;
using v2::SmilesParse::RDMolFromSmiles;

namespace {

//! A molecule as an ROMol and as an RDMol.
struct MolPair {
  std::string text;
  std::unique_ptr<RWMol> romol;
  RDMol rdmol;

  MolPair(std::string name, std::unique_ptr<RWMol> mol)
      : text(std::move(name)), romol(std::move(mol)), rdmol(toRDMol(*romol)) {}
};

MolPair smiles(const std::string &text) {
  auto mol = MolFromSmiles(text);
  REQUIRE(mol);
  return {text, std::move(mol)};
}

MolPair smarts(const std::string &text) {
  auto mol = MolFromSmarts(text);
  REQUIRE(mol);
  return {text, std::move(mol)};
}

//! The corpus and the benchmark molecules that parse.
const std::vector<MolPair> &molecules() {
  static const std::vector<MolPair> res = [] {
    std::vector<std::string> all = corpus();
    for (const auto &[text, label] : benchSmiles()) {
      all.push_back(text);
    }
    std::vector<MolPair> pairs;
    for (const auto &text : all) {
      std::unique_ptr<RWMol> mol;
      try {
        mol = MolFromSmiles(text);
      } catch (const MolSanitizeException &) {
      }
      if (mol) {
        pairs.emplace_back(text, std::move(mol));
      }
    }
    return pairs;
  }();
  return res;
}

//! The queries of the SMARTS files in $RDBASE/Data/SmartsLib.
std::vector<MolPair> libraryQueries() {
  const char *rdbase = std::getenv("RDBASE");
  if (!rdbase) {
    throw std::runtime_error("RDBASE is required to find Data/SmartsLib");
  }
  std::vector<MolPair> res;
  for (const std::string name : {"RLewis_smarts.txt", "patty_rules.txt"}) {
    const auto path = std::string(rdbase) + "/Data/SmartsLib/" + name;
    std::ifstream in(path);
    if (!in) {
      throw std::runtime_error("cannot read " + path);
    }
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#' || line[0] == ' ') {
        continue;
      }
      res.push_back(smarts(line.substr(0, line.find_first_of(" \t"))));
    }
  }
  return res;
}

//! Queries that read stereo, rings, hydrogens, recursion, and bond types.
std::vector<MolPair> featureQueries() {
  std::vector<MolPair> res;
  for (const auto *text : {"*",
                           "[#6]~[#7,#8]",
                           "[$(CO),$(CN)]",
                           "[!$(CO)]",
                           "[C;!$(C=O)]",
                           "[$([#6]-[$([#8]-[H1,H2])])]",
                           "[$(C[$(O[$(C=O)])])]",
                           "[$(*~[#8]);$(*~[#7]);!$(*=O)]",
                           "[$(CO),$(CN);!$(C(O)N)]C",
                           "[D3]~[D1]",
                           "[r5,r6]1~*~*~*~*~1",
                           "[R2]@[R2]",
                           "c:c-!@c",
                           "[#6]=,:[#6]",
                           "C[C@H](N)C(=O)O",
                           "C[C@@H](N)C(=O)O",
                           "[C@](F)(Cl)Br",
                           "[C@@H](O)C",
                           "F/C=C/F",
                           "F/C=C\\Cl",
                           "C/C=C/C",
                           "[*]-[Fe]",
                           "N->[Fe]",
                           "[$(N)]->[*]",
                           "[13CH3]",
                           "[+1,-1]",
                           "[CH2]C",
                           "[#6;X4;H2]-[#6;X4]",
                           "a1aaaaa1",
                           "[!#1;!$([#6]);$(*-[#6])]"}) {
    res.push_back(smarts(text));
  }
  for (const auto *text : {"CCO", "c1ccccc1", "C[C@H](N)C(=O)O", "F/C=C/F",
                           "C1CCCCC1", "*C", "C=C"}) {
    res.push_back(smiles(text));
  }
  return res;
}

//! Checks that a search finds the same matches for both.
void checkSearch(const MolPair &mol, const MolPair &query,
                 const SubstructMatchParameters &params = {}) {
  const auto expected = SubstructMatch(*mol.romol, *query.romol, params);
  const auto matches = SubstructMatch(mol.rdmol, query.rdmol, params);
  const auto expectedCount =
      SubstructMatchCount(*mol.romol, *query.romol, params);
  const auto count = SubstructMatchCount(mol.rdmol, query.rdmol, params);
  // Catch2 formats an INFO and records a CHECK on every pass, which would take
  // longer than the searches
  if (matches != expected || count != expectedCount) {
    INFO("molecule " << mol.text << ", query " << query.text);
    CHECK(matches == expected);
    CHECK(count == expectedCount);
  }
}

//! Checks that a search finds the same matches for both, and how many.
void checkSearch(const MolPair &mol, const MolPair &query,
                 const SubstructMatchParameters &params, size_t numMatches) {
  checkSearch(mol, query, params);
  INFO("molecule " << mol.text << ", query " << query.text);
  CHECK(SubstructMatch(mol.rdmol, query.rdmol, params).size() == numMatches);
}

}  // namespace

TEST_CASE("Substructure searches match ROMol for the SMARTS libraries") {
  const auto queries = libraryQueries();
  REQUIRE(queries.size() > 400);
  const auto &mols = molecules();
  for (size_t i = 0; i < mols.size(); i += 3) {
    for (const auto &query : queries) {
      checkSearch(mols[i], query);
    }
  }
}

TEST_CASE("Substructure search parameters match ROMol") {
  using Params = SubstructMatchParameters;
  const auto &[name, change] =
      GENERATE(table<std::string, std::function<void(Params &)>>({
          {"defaults", [](Params &) {}},
          {"useChirality", [](Params &ps) { ps.useChirality = true; }},
          {"useEnhancedStereo",
           [](Params &ps) { ps.useChirality = ps.useEnhancedStereo = true; }},
          {"specifiedStereoQueryMatchesUnspecified",
           [](Params &ps) {
             ps.useChirality = true;
             ps.specifiedStereoQueryMatchesUnspecified = true;
           }},
          {"aromaticMatchesConjugated",
           [](Params &ps) { ps.aromaticMatchesConjugated = true; }},
          {"aromaticMatchesSingleOrDouble",
           [](Params &ps) { ps.aromaticMatchesSingleOrDouble = true; }},
          {"useQueryQueryMatches",
           [](Params &ps) { ps.useQueryQueryMatches = true; }},
          {"recursionPossible",
           [](Params &ps) { ps.recursionPossible = false; }},
          {"uniquify", [](Params &ps) { ps.uniquify = false; }},
          {"maxMatches", [](Params &ps) { ps.maxMatches = 2; }},
          {"maxRecursiveMatches",
           [](Params &ps) { ps.maxMatches = ps.maxRecursiveMatches = 1; }},
      }));
  INFO(name);
  Params params;
  change(params);
  const auto queries = featureQueries();
  const auto &mols = molecules();
  for (size_t i = 0; i < mols.size(); i += i < corpus().size() ? 1 : 7) {
    for (const auto &query : queries) {
      checkSearch(mols[i], query, params);
    }
  }
}

TEST_CASE("Queries search queries as with ROMol") {
  const auto queries = featureQueries();
  SubstructMatchParameters params;
  params.useQueryQueryMatches = GENERATE(false, true);
  CAPTURE(params.useQueryQueryMatches);
  for (const auto &mol : queries) {
    // some queries read the molecule's rings and hydrogens
    MolOps::findSSSR(*mol.romol);
    mol.romol->updatePropertyCache(false);
    const MolPair target(mol.text, std::make_unique<RWMol>(*mol.romol));
    for (const auto &query : queries) {
      checkSearch(target, query, params);
    }
  }
}

TEST_CASE("Query atoms without computed valences have ROMol's hydrogens") {
  const auto target = smarts("[#6]~[#7,#8]-[#1]");
  REQUIRE(target.rdmol.getAtom(0).needsUpdatePropertyCache());
  for (const auto *query :
       {"[H0]", "[h0]", "[H1]", "[h]", "[X1]", "[X2]", "[#6H0]~[#7,#8;H1]"}) {
    checkSearch(target, smarts(query), {});
  }
  const auto &atom = *target.romol->getAtomWithIdx(1);
  using enum AtomEnums::NeighborType;
  CHECK(target.rdmol.getAtomNumHs(1, IMPLICIT) == atom.getTotalNumHs());
  CHECK(target.rdmol.getAtomNumHs(1, ALL) == atom.getTotalNumHs(true));
  CHECK(target.rdmol.getAtomDegree(1, ALL) == atom.getTotalDegree());
}

TEST_CASE("Enhanced stereo matches ROMol") {
  const std::vector<std::string> forms = {"C[C@H](F)[C@H](O)Cl",
                                          "C[C@@H](F)[C@@H](O)Cl",
                                          "C[C@H](F)[C@@H](O)Cl",
                                          "C[C@H](F)[C@H](O)Cl |&1:1,3|",
                                          "C[C@H](F)[C@H](O)Cl |o1:1,3|",
                                          "C[C@@H](F)[C@@H](O)Cl |&1:1,3|",
                                          "C[C@H](F)[C@H](O)Cl |&1:1,&2:3|",
                                          "C[C@H](F)[C@H](O)Cl |a:1,o1:3|",
                                          "C[C@H](F)[C@@H](O)Cl |o1:1,3|",
                                          "CC(F)C(O)Cl"};
  SubstructMatchParameters params;
  params.useChirality = true;
  params.useEnhancedStereo = true;
  size_t numMatches = 0;
  for (const auto &mol : forms) {
    for (const auto &query : forms) {
      const auto molecule = smiles(mol);
      const auto pattern = smiles(query);
      checkSearch(molecule, pattern, params);
      numMatches += SubstructMatchCount(molecule.rdmol, pattern.rdmol, params);
    }
  }
  CHECK(numMatches > forms.size());
  CHECK(numMatches < forms.size() * forms.size());
}

TEST_CASE("Recursive queries match ROMol") {
  SECTION("negated, nested, and under every operator") {
    const auto mol = smiles("OCC(N)C(=O)OCCO");
    for (const auto &[text, numMatches] :
         std::vector<std::pair<std::string, size_t>>{
             {"[$(CO)]", 4},
             {"[!$(CO)]", 6},
             {"[C;!$(CO)]", 1},
             {"[$(C[$(OC)])]", 4},
             {"[$(CO),$(CN)]", 5},
             {"[$(CO);$(C=O)]", 1},
             {"[$(CO)]~[!$(CO)]", 7},
         }) {
      checkSearch(mol, smarts(text), {}, numMatches);
    }
  }
  SECTION("symmetric") { checkSearch(smiles("CC"), smarts("[$(CC)]"), {}, 2); }
  SECTION("exclusive or") {
    // SMARTS has no operator for it, and the serial numbers keep the two
    // queries from sharing matches
    auto query = MolFromSmarts("[$(CO)_1]");
    query->getAtomWithIdx(0)->expandQuery(
        MolFromSmarts("[$(CN)_2]")->getAtomWithIdx(0)->getQuery()->copy(),
        Queries::COMPOSITE_XOR);
    checkSearch(smiles("OCC(N)CN.OCN"), {"xor", std::move(query)}, {}, 3);
  }
  SECTION("shared by serial number") {
    checkSearch(smiles("OCCN"), smarts("[$(CO)_100]~[!$(CO)_100]"), {}, 2);
    // the second query takes the matches of the first
    checkSearch(smiles("OCCN"), smarts("[$(CO)_100]~[$(CN)_100]"), {}, 0);
    checkSearch(smiles("OCCN"), smarts("[$(CO)_100]~[$(CN)_101]"), {}, 1);
  }
  SECTION("a root atom other than the first") {
    auto inner = MolFromSmarts("OC");
    inner->setProp(common_properties::_queryRootAtom, 1);
    auto query = MolFromSmarts("[#6]");
    query->getAtomWithIdx(0)->setQuery(
        new RecursiveStructureQuery(new ROMol(*inner)));
    checkSearch(smiles("CCO"), {"root", std::move(query)}, {}, 1);
  }
  SECTION("on the atoms of a dative bond") {
    checkSearch(smiles("CN->[Fe]"), smarts("[$(NC)]->[Fe]"), {}, 1);
    checkSearch(smiles("CN->[Fe]"), smarts("[$(NO)]->[Fe]"), {}, 0);
  }
  SECTION("with recursion off, match nothing") {
    SubstructMatchParameters params;
    params.recursionPossible = false;
    checkSearch(smiles("CCO"), smarts("[$(CO)]"), params, 0);
    checkSearch(smiles("CCO"), smarts("[!$(CO)]"), params, 3);
  }
}

TEST_CASE("Joint ring constraints match ROMol") {
  const auto fused = smiles("C1CCC2CCCCC2C1");
  const auto linked = smiles("C1CCCCC1C1CCCCC1");
  const auto joint = smarts("C~C~C~C |jr:0,3|");
  const auto disjoint = smarts("C~C~C~C |jr:0,1,-3|");
  const auto anyPath = smarts("[C&R]~[C&R]~[C&R]~[C&R]");
  checkSearch(fused, anyPath);
  checkSearch(linked, anyPath);
  for (const auto &mol : {std::cref(fused), std::cref(linked)}) {
    for (const auto &query : {std::cref(joint), std::cref(disjoint)}) {
      checkSearch(mol, query);
      const auto count =
          SubstructMatchCount(mol.get().rdmol, query.get().rdmol);
      CHECK(count > 0);
      CHECK(count < SubstructMatchCount(mol.get().rdmol, anyPath.rdmol));
    }
  }
}

TEST_CASE("Atom and bond properties match ROMol") {
  auto mol = MolFromSmiles("CCCC");
  mol->getAtomWithIdx(1)->setProp("label", "a");
  mol->getAtomWithIdx(2)->setProp("number", 3);
  mol->getBondWithIdx(1)->setProp("label", "b");
  auto query = MolFromSmiles("CC");
  SubstructMatchParameters params;
  params.uniquify = false;
  SECTION("atoms") {
    params.atomProperties = {"label", "number"};
    query->getAtomWithIdx(0)->setProp("label", "a");
    query->getAtomWithIdx(1)->setProp("number", 3);
    checkSearch({"mol", std::move(mol)}, {"query", std::move(query)}, params,
                1);
  }
  SECTION("bonds") {
    params.bondProperties = {"label"};
    query->getBondWithIdx(0)->setProp("label", "b");
    checkSearch({"mol", std::move(mol)}, {"query", std::move(query)}, params,
                2);
  }
}

TEST_CASE("RDMol's search functions take an RDMol and its handles") {
  const auto mol = RDMolFromSmiles("CCO");
  const auto query = RDMolFromSmarts("[#6,#8]~[#6,#8]");
  RDMolSubstructMatchParameters params;
  params.uniquify = false;
  REQUIRE(SubstructMatchCount(*mol, *query, params) == 4);

  SECTION("the atom check") {
    params.extraAtomCheck = [](const RDMol::ConstAtomHandle &queryAtom,
                               const RDMol::ConstAtomHandle &atom) {
      return queryAtom.getIdx() != 0 || atom.getAtomicNum() == 8;
    };
    CHECK(SubstructMatch(*mol, *query, params) ==
          std::vector<MatchVectType>{{{0, 2}, {1, 1}}});
    SECTION("alone") {
      const auto nitrogens = RDMolFromSmarts("N~N");
      CHECK(SubstructMatchCount(*mol, *nitrogens, params) == 0);
      params.extraAtomCheckOverridesDefaultCheck = true;
      CHECK(SubstructMatchCount(*mol, *nitrogens, params) == 1);
    }
  }
  SECTION("the bond check") {
    params.extraBondCheck = [](const RDMol::ConstBondHandle &,
                               const RDMol::ConstBondHandle &bond) {
      return bond.getIdx() == 1;
    };
    CHECK(SubstructMatchCount(*mol, *query, params) == 2);
  }
  SECTION("the final check") {
    params.extraFinalCheck = [&mol](const RDMol &searched,
                                    std::span<const unsigned int> match) {
      return &searched == mol.get() && match[0] == 0;
    };
    CHECK(SubstructMatch(*mol, *query, params) ==
          std::vector<MatchVectType>{{{0, 0}, {1, 1}}});
  }
}

TEST_CASE("Searching an RDMol takes ROMol's parameters without functions") {
  const auto mol = RDMolFromSmiles("CCO");
  const auto query = RDMolFromSmarts("CC");
  SubstructMatchParameters params;
  params.uniquify = false;
  CHECK(SubstructMatchCount(*mol, *query, params) == 2);

  const auto takesAnROMol = Catch::Matchers::ContainsSubstring(
      "set those of RDMolSubstructMatchParameters");
  SECTION("the atom check") {
    params.extraAtomCheck = [](const Atom &, const Atom &) { return true; };
  }
  SECTION("the bond check") {
    params.extraBondCheck = [](const Bond &, const Bond &) { return true; };
  }
  SECTION("the final check") {
    params.extraFinalCheck = [](const ROMol &, std::span<const unsigned int>) {
      return true;
    };
  }
  CHECK_THROWS_MATCHES(SubstructMatch(*mol, *query, params),
                       ValueErrorException,
                       Catch::Matchers::MessageMatches(takesAnROMol));
}

TEST_CASE("The templates for one match and all matches take an RDMol") {
  const auto mol = RDMolFromSmiles("CCO");
  const auto query = RDMolFromSmarts("C");
  MatchVectType match;
  CHECK(SubstructMatch(*mol, *query, match));
  CHECK(match == MatchVectType{{0, 0}});
  std::vector<MatchVectType> matches;
  CHECK(SubstructMatch(*mol, *query, matches) == 2);
}

TEST_CASE("The most substituted matches of a core are ROMol's") {
  const auto core = smarts("[*:1]c1cc([*:2])ccc1[*:3]");
  for (const auto &[smiles, numHydrogens] :
       std::vector<std::pair<std::string, int>>{
           {"c1ccc(-c2ccc(-c3ccccc3)c(-c3ccccc3)c2)cc1", 0},
           {"c1ccc(-c2ccccc2-c2ccccc2)cc1", 1},
           {"c1ccccc1", 3}}) {
    CAPTURE(smiles);
    const auto mol = MolFromSmiles(smiles);
    REQUIRE(mol);
    MolOps::addHs(*mol);
    const auto rdMol = toRDMol(*mol);
    const auto matches = SubstructMatch(rdMol, core.rdmol);
    const auto &best = getMostSubstitutedCoreMatch(rdMol, core.rdmol, matches);
    CHECK(best == getMostSubstitutedCoreMatch(*mol, *core.romol, matches));
    CHECK(std::ranges::count_if(best, [&](const auto &pair) {
            return core.romol->getAtomWithIdx(pair.first)->getAtomicNum() ==
                       0 &&
                   mol->getAtomWithIdx(pair.second)->getAtomicNum() == 1;
          }) == numHydrogens);
    CHECK(sortMatchesByDegreeOfCoreSubstitution(rdMol, core.rdmol, matches) ==
          sortMatchesByDegreeOfCoreSubstitution(*mol, *core.romol, matches));
    CHECK_THROWS_AS(getMostSubstitutedCoreMatch(rdMol, core.rdmol, {}),
                    Invar::Invariant);
  }
}

TEST_CASE("Empty molecules have no matches") {
  const RDMol empty;
  const auto mol = RDMolFromSmiles("C");
  CHECK(SubstructMatch(empty, *mol).empty());
  CHECK(SubstructMatch(*mol, empty).empty());
  CHECK(SubstructMatchCount(*mol, empty) == 0);
}

TEST_CASE("Atoms and bonds match atoms and bonds as in ROMol") {
  const auto queries = featureQueries();
  for (size_t i = 0; i < corpus().size(); ++i) {
    const auto &mol = molecules()[i];
    for (const auto &query : queries) {
      INFO("molecule " << mol.text << ", query " << query.text);
      for (const auto qAtom : query.romol->atoms()) {
        if (hasRecursiveQuery(*qAtom)) {
          continue;
        }
        const RDMol::ConstAtomHandle queryAtom(query.rdmol, qAtom->getIdx());
        for (const auto atom : mol.romol->atoms()) {
          CHECK(queryAtom.Match({mol.rdmol, atom->getIdx()}) ==
                qAtom->Match(atom));
        }
      }
      for (const auto qBond : query.romol->bonds()) {
        const RDMol::ConstBondHandle queryBond(query.rdmol, qBond->getIdx());
        for (const auto bond : mol.romol->bonds()) {
          CHECK(queryBond.Match({mol.rdmol, bond->getIdx()}) ==
                qBond->Match(bond));
        }
      }
    }
  }
  const auto recursive = RDMolFromSmarts("[$(CO)]");
  const RDMol::ConstAtomHandle atom(*recursive, 0);
  CHECK_THROWS_AS(atom.Match(atom), ValueErrorException);
}

TEST_CASE("Searches on several threads share a recursive query", "[threads]") {
  const auto query =
      RDMolFromSmarts("[$([#6][$([#8])]),$([#6]=[#8]);!$([#6]#*)]~[!$(*=O)]");
  std::vector<RDMol> mols;
  for (size_t i = 0; i < molecules().size(); i += 20) {
    mols.push_back(molecules()[i].rdmol);
  }
  const auto search = [&query = std::as_const(*query), &mols] {
    std::vector<std::vector<MatchVectType>> res;
    for (const RDMol &mol : mols) {
      res.push_back(SubstructMatch(mol, query));
    }
    return res;
  };
  const auto expected = search();

  constexpr unsigned int numThreads = 4;
  std::vector<std::future<std::vector<std::vector<MatchVectType>>>> futures;
  for (unsigned int thread = 0; thread < numThreads; ++thread) {
    futures.push_back(std::async(std::launch::async, search));
  }
  for (auto &future : futures) {
    CHECK(future.get() == expected);
  }
}
