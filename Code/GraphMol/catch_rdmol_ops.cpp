//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Each test runs a v1 MolOps function on an ROMol and its v2 port on
// toRDMol of the same molecule, and compares the results.

#include <catch2/catch_all.hpp>

#include <GraphMol/MolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RDMolOps.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>

#include <algorithm>
#include <exception>
#include <functional>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace RDKit;
using RDKit::v2::RDMol;
using RDKit::v2::toRDMol;
using RDKit::v2::test::benchSmiles;
using RDKit::v2::test::corpus;
using SymmetrizeSSSRAlgorithm = RDKit::MolOps::SymmetrizeSSSRAlgorithm;

namespace {

//! Parses with sanitization, or without it for SMILES that fail to sanitize.
std::unique_ptr<RWMol> parse(const std::string &smiles) {
  try {
    if (std::unique_ptr<RWMol> mol(SmilesToMol(smiles)); mol) {
      return mol;
    }
  } catch (const MolSanitizeException &) {
  }
  SmilesParserParams params;
  params.sanitize = false;
  return std::unique_ptr<RWMol>(SmilesToMol(smiles, params));
}

//! Molecules whose rings exercise the ring finding algorithms.
const std::vector<std::string> &ringSmiles() {
  static const std::vector<std::string> smiles = {
      "CCO",
      "C1CC1.C1CCC1.CC.[Na+]",
      "C1CCCCCCCCCCCCCCCCCCCCCCC1",
      "C1CC2(C1)CCC2",
      "C1CC2CCC1CC2",
      "C1C2CC1CCC2",
      "C12C3C4C1C5C2C3C45",
      "C1C2CC3CC1CC(C2)C3",
      "c1cc2ccc3cccc4ccc(c1)c2c34",
      "[H]C1([H])CC1",
      // From the comments in findRingsD2nodes.
      "C12=CON=C1C(C4)CC3CC2CC4C3",
      "SC(C3C1CC(C3)CC(C2S)(O)C1)2S",
      "CC1=CC=C(C=C1)S(=O)(=O)O[CH]2[CH]3CO[CH](O3)[CH]4OC(C)(C)O[CH]24",
  };
  return smiles;
}

using Edges = std::vector<std::pair<unsigned int, unsigned int>>;

//! Carbons joined by single bonds along \c edges.
std::unique_ptr<RWMol> graphMol(unsigned int numAtoms, const Edges &edges) {
  auto mol = std::make_unique<RWMol>();
  for (unsigned int i = 0; i < numAtoms; ++i) {
    mol->addAtom(new Atom(6), false, true);
  }
  for (const auto &[begin, end] : edges) {
    mol->addBond(begin, end, Bond::SINGLE);
  }
  mol->updatePropertyCache(false);
  return mol;
}

//! The graph of an n-gonal prism: two n-membered rings, joined atom to atom.
std::tuple<std::string, unsigned int, Edges> prism(unsigned int n) {
  Edges edges;
  for (unsigned int i = 0; i < n; ++i) {
    edges.emplace_back(i, (i + 1) % n);
    edges.emplace_back(n + i, n + (i + 1) % n);
    edges.emplace_back(i, n + i);
  }
  return {std::to_string(n) + "-gonal prism", 2 * n, edges};
}

//! A connected graph: a ring of 6 to 19 atoms plus random chords, with no
//! atom of degree above 4.
std::tuple<unsigned int, Edges> randomGraph(std::mt19937 &rng) {
  const unsigned int n = 6 + rng() % 14;
  Edges edges;
  std::set<std::pair<unsigned int, unsigned int>> seen;
  std::vector<unsigned int> degrees(n, 0);
  auto add = [&](unsigned int a, unsigned int b) {
    if (a == b || degrees[a] >= 4 || degrees[b] >= 4 ||
        !seen.insert(std::minmax(a, b)).second) {
      return;
    }
    edges.emplace_back(a, b);
    ++degrees[a];
    ++degrees[b];
  };
  for (unsigned int i = 0; i < n; ++i) {
    add(i, (i + 1) % n);
  }
  const unsigned int numChords = 2 + rng() % n;
  for (unsigned int i = 0; i < numChords; ++i) {
    const unsigned int a = rng() % n;
    add(a, rng() % n);
  }
  return {n, edges};
}

//! The bond graph of FileParsers' Issue3514824.mol.
Edges issue3514824() {
  return {{0, 2},   {0, 23},  {1, 4},   {1, 22},  {1, 23},  {2, 4},   {3, 21},
          {3, 4},   {3, 24},  {3, 25},  {4, 15},  {5, 20},  {5, 9},   {5, 22},
          {6, 7},   {6, 16},  {6, 24},  {7, 18},  {7, 25},  {8, 19},  {8, 14},
          {9, 16},  {9, 11},  {10, 14}, {10, 21}, {11, 15}, {12, 19}, {12, 13},
          {13, 18}, {14, 17}, {14, 18}, {15, 20}, {16, 17}};
}

//! A chain of \c chainLength atoms, then a separate fragment with \c edges.
std::tuple<std::string, unsigned int, Edges> afterChain(
    unsigned int chainLength, unsigned int numAtoms, const Edges &edges) {
  Edges result;
  for (unsigned int i = 0; i + 1 < chainLength; ++i) {
    result.emplace_back(i, i + 1);
  }
  for (const auto &[begin, end] : edges) {
    result.emplace_back(chainLength + begin, chainLength + end);
  }
  return {std::to_string(chainLength) + "-atom chain beside a cage",
          chainLength + numAtoms, result};
}

std::vector<std::vector<int>> toVectors(const RingInfo::RingsView &rings) {
  std::vector<std::vector<int>> result;
  for (const auto ring : rings) {
    result.emplace_back(ring.begin(), ring.end());
  }
  return result;
}

void checkSameRings(const RingInfo &expected, const RingInfo &actual) {
  REQUIRE(actual.isInitialized() == expected.isInitialized());
  CHECK(actual.areRingFamiliesInitialized() ==
        expected.areRingFamiliesInitialized());
  if (!expected.isInitialized()) {
    return;
  }
  CHECK(actual.getRingType() == expected.getRingType());
  CHECK(toVectors(actual.atomRings()) == toVectors(expected.atomRings()));
  CHECK(toVectors(actual.bondRings()) == toVectors(expected.bondRings()));
  CHECK(actual.atomRingFamilies() == expected.atomRingFamilies());
  CHECK(actual.bondRingFamilies() == expected.bondRingFamilies());
}

//! A ring finding call in v1 and in v2. Each returns its count of rings, or
//! 0 for functions that return nothing, and fills the rings it returns.
struct RingOperation {
  std::string name;
  std::function<int(ROMol &, VECT_INT_VECT &, bool, bool)> v1;
  std::function<int(RDMol &, VECT_INT_VECT &, bool, bool)> v2;
};

const std::vector<RingOperation> &ringOperations() {
  static const std::vector<RingOperation> operations = {
      {"findSSSR",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return MolOps::findSSSR(mol, rings, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return v2::MolOps::findSSSR(mol, rings, dative, hydrogen);
       }},
      {"findSSSR without returned rings",
       [](ROMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         return MolOps::findSSSR(mol, nullptr, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         return v2::MolOps::findSSSR(mol, nullptr, dative, hydrogen);
       }},
      {"symmetrizeSSSR RDL",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::RDL,
                                       true, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return v2::MolOps::symmetrizeSSSR(
             mol, rings, SymmetrizeSSSRAlgorithm::RDL, true, dative, hydrogen);
       }},
      {"symmetrizeSSSR LEGACY",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return MolOps::symmetrizeSSSR(
             mol, rings, SymmetrizeSSSRAlgorithm::LEGACY, true, dative,
             hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return v2::MolOps::symmetrizeSSSR(mol, rings,
                                           SymmetrizeSSSRAlgorithm::LEGACY,
                                           true, dative, hydrogen);
       }},
      {"symmetrizeSSSR DEFAULT, legacy ring finding off",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(false);
         return MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(false);
         return v2::MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       }},
      {"symmetrizeSSSR DEFAULT, legacy ring finding on",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(true);
         return MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(true);
         return v2::MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       }},
      {"symmetrizeSSSR RDL after findSSSR, keeping ring families",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         MolOps::findSSSR(mol, nullptr, dative, hydrogen);
         return MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::RDL,
                                       false, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         v2::MolOps::findSSSR(mol, nullptr, dative, hydrogen);
         return v2::MolOps::symmetrizeSSSR(
             mol, rings, SymmetrizeSSSRAlgorithm::RDL, false, dative, hydrogen);
       }},
      {"symmetrizeSSSR LEGACY after findSSSR, keeping ring families",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         MolOps::findSSSR(mol, nullptr, dative, hydrogen);
         return MolOps::symmetrizeSSSR(
             mol, rings, SymmetrizeSSSRAlgorithm::LEGACY, false, dative,
             hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         v2::MolOps::findSSSR(mol, nullptr, dative, hydrogen);
         return v2::MolOps::symmetrizeSSSR(mol, rings,
                                           SymmetrizeSSSRAlgorithm::LEGACY,
                                           false, dative, hydrogen);
       }},
      {"fastFindRings",
       [](ROMol &mol, VECT_INT_VECT &, bool, bool) {
         MolOps::fastFindRings(mol);
         return 0;
       },
       [](RDMol &mol, VECT_INT_VECT &, bool, bool) {
         v2::MolOps::fastFindRings(mol);
         return 0;
       }},
      {"findRingFamilies",
       [](ROMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       },
       [](RDMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         v2::MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       }},
      {"findRingFamilies after fastFindRings",
       [](ROMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         MolOps::fastFindRings(mol);
         MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       },
       [](RDMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         v2::MolOps::fastFindRings(mol);
         v2::MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       }},
  };
  return operations;
}

//! Runs \c call, returning the exception's message if it throws.
template <typename Call>
std::string errorFrom(Call call) {
  try {
    call();
  } catch (const std::exception &e) {
    return e.what();
  }
  return "";
}

//! Runs every ring operation on a copy of \c mol and on toRDMol of it, both
//! with their ring information reset, and checks that the results match.
void checkRingOperations(const ROMol &mol, bool includeDativeBonds = false,
                         bool includeHydrogenBonds = false) {
  for (const auto &operation : ringOperations()) {
    INFO(operation.name);
    RWMol v1Mol(mol);
    v1Mol.getRingInfo()->reset();
    RDMol v2Mol = toRDMol(v1Mol);
    VECT_INT_VECT v1Rings, v2Rings;
    int v1Count = -1, v2Count = -1;
    const auto v1Error = errorFrom([&] {
      v1Count = operation.v1(v1Mol, v1Rings, includeDativeBonds,
                             includeHydrogenBonds);
    });
    const auto v2Error = errorFrom([&] {
      v2Count = operation.v2(v2Mol, v2Rings, includeDativeBonds,
                             includeHydrogenBonds);
    });
    CHECK(v2Error == v1Error);
    CHECK(v2Count == v1Count);
    CHECK(v2Rings == v1Rings);
    checkSameRings(*v1Mol.getRingInfo(), v2Mol.getRingInfo());
  }
}

}  // namespace

TEST_CASE("Ring finding matches v1 on the corpus and ring examples") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  for (const auto &s : smiles) {
    INFO(s);
    const auto mol = parse(s);
    REQUIRE(mol);
    checkRingOperations(*mol);
  }
}

TEST_CASE("Ring finding matches v1 on the benchmark sets") {
  for (const auto &[smiles, label] : benchSmiles()) {
    INFO(label << ": " << smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    checkRingOperations(*mol);
  }
}

TEST_CASE("Ring finding matches v1 on an empty molecule") {
  checkRingOperations(RWMol());
}

TEST_CASE("Ring finding matches v1 on cages") {
  // Prisms have only degree-3 atoms, so the Figueras search starts from one
  // in one ring (n = 3) or two (n = 6) smallest rings. The chorded ring's
  // symmetrized rings depend on the order in which the search visits atoms.
  // The Issue 3514824 graphs are the bond graphs of FileParsers'
  // Issue3514824.mol and Issue3514824.2.mol, on which the search misses rings
  // until it looks for rings through bonds between ring atoms. That search
  // looks only at bonds whose index is below the fragment's bond count, so
  // behind a 40-atom chain it finds none and falls back to fastFindRings'
  // heuristic.
  const auto [name, numAtoms, edges] = GENERATE(
      prism(3), prism(5), prism(6),
      std::make_tuple(std::string("12-membered ring with two chords"), 12u,
                      Edges{{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 6},
                            {6, 7}, {7, 8}, {8, 9}, {9, 10}, {10, 11}, {11, 0},
                            {7, 4}, {0, 5}}),
      std::make_tuple(std::string("Issue 3514824"), 26u, issue3514824()),
      afterChain(40, 26, issue3514824()),
      std::make_tuple(std::string("Issue 3514824, second molecule"), 19u,
                      Edges{{0, 2},   {0, 16},  {1, 15},  {1, 2},   {1, 17},
                            {1, 18},  {2, 10},  {3, 14},  {3, 6},   {3, 16},
                            {4, 5},   {4, 11},  {4, 17},  {5, 13},  {5, 18},
                            {6, 11},  {6, 8},   {7, 9},   {7, 15},  {8, 10},
                            {9, 12},  {9, 13},  {10, 14}, {11, 12}}));
  INFO(name);
  checkRingOperations(*graphMol(numAtoms, edges));
}

TEST_CASE("Ring finding matches v1 on random graphs") {
  std::mt19937 rng(42);
  for (unsigned int i = 0; i < 1000; ++i) {
    const auto [numAtoms, edges] = randomGraph(rng);
    std::ostringstream description;
    for (const auto &[begin, end] : edges) {
      description << begin << "-" << end << " ";
    }
    INFO(description.str());
    checkRingOperations(*graphMol(numAtoms, edges));
  }
}

TEST_CASE("Ring finding matches v1 for bonds that may not close rings") {
  const auto [bondType, includeDativeBonds, includeHydrogenBonds] = GENERATE(
      std::make_tuple(Bond::DATIVE, false, false),
      std::make_tuple(Bond::DATIVE, true, false),
      std::make_tuple(Bond::DATIVEONE, false, false),
      std::make_tuple(Bond::DATIVEONE, true, false),
      std::make_tuple(Bond::HYDROGEN, false, false),
      std::make_tuple(Bond::HYDROGEN, false, true),
      std::make_tuple(Bond::ZERO, true, true));
  CAPTURE(bondType, includeDativeBonds, includeHydrogenBonds);
  const bool closesRings = (bondType == Bond::HYDROGEN)
                               ? includeHydrogenBonds
                               : bondType != Bond::ZERO && includeDativeBonds;

  SECTION("a ring bond") {
    const auto mol = parse("C1CCCCC1");
    REQUIRE(mol);
    mol->getBondWithIdx(0)->setBondType(bondType);
    checkRingOperations(*mol, includeDativeBonds, includeHydrogenBonds);
    RDMol rdmol = toRDMol(*mol);
    CHECK(v2::MolOps::findSSSR(rdmol, nullptr, includeDativeBonds,
                               includeHydrogenBonds) == (closesRings ? 1 : 0));
  }
  SECTION("a fusion bond") {
    const auto mol = parse("C1CCC2CCCCC2C1");
    REQUIRE(mol);
    const auto fusion = mol->getBondBetweenAtoms(3, 8);
    REQUIRE(fusion);
    fusion->setBondType(bondType);
    checkRingOperations(*mol, includeDativeBonds, includeHydrogenBonds);
    RDMol rdmol = toRDMol(*mol);
    VECT_INT_VECT rings;
    const int numRings = v2::MolOps::symmetrizeSSSR(
        rdmol, rings, SymmetrizeSSSRAlgorithm::LEGACY, true, includeDativeBonds,
        includeHydrogenBonds);
    CHECK(numRings == (closesRings ? 2 : 1));
  }
}
