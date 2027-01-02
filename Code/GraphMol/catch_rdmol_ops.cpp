//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Each test runs an ROMol MolOps function on an ROMol and its RDMol port on
// toRDMol of the same molecule, and compares the results.

#include <catch2/catch_all.hpp>

#include <GraphMol/Atropisomers.h>
#include <GraphMol/Bridgeheads.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/Rings.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/SubstanceGroup.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <Query/EqualityQuery.h>
#include <Query/OrQuery.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <functional>
#include <list>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

using namespace RDKit;
using RDKit::test::benchSmiles;
using RDKit::test::chemistryBenchSets;
using RDKit::test::corpus;
using RDKit::test::ringBenchSets;
using RDKit::test::sizeBenchSets;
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

//! A ring finding call in ROMol and in RDMol. Each returns its count of rings,
//! or 0 for functions that return nothing, and fills the rings it returns.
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
         return MolOps::findSSSR(mol, rings, dative, hydrogen);
       }},
      {"findSSSR without returned rings",
       [](ROMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         return MolOps::findSSSR(mol, nullptr, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         return MolOps::findSSSR(mol, nullptr, dative, hydrogen);
       }},
      {"symmetrizeSSSR RDL",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::RDL,
                                       true, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         return MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::RDL,
                                       true, dative, hydrogen);
       }},
      {"symmetrizeSSSR DEFAULT, legacy ring finding off",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(false);
         return MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(false);
         return MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       }},
      // RDMol has no legacy ring finding, so it matches ROMol with it off.
      {"symmetrizeSSSR DEFAULT, legacy ring finding on",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(false);
         return MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         UseLegacyRingFindingFixture legacy(true);
         return MolOps::symmetrizeSSSR(mol, rings, dative, hydrogen);
       }},
      {"symmetrizeSSSR RDL after findSSSR, keeping ring families",
       [](ROMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         MolOps::findSSSR(mol, nullptr, dative, hydrogen);
         return MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::RDL,
                                       false, dative, hydrogen);
       },
       [](RDMol &mol, VECT_INT_VECT &rings, bool dative, bool hydrogen) {
         MolOps::findSSSR(mol, nullptr, dative, hydrogen);
         return MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::RDL,
                                       false, dative, hydrogen);
       }},
      {"fastFindRings",
       [](ROMol &mol, VECT_INT_VECT &, bool, bool) {
         MolOps::fastFindRings(mol);
         return 0;
       },
       [](RDMol &mol, VECT_INT_VECT &, bool, bool) {
         MolOps::fastFindRings(mol);
         return 0;
       }},
      {"findRingFamilies",
       [](ROMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       },
       [](RDMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       }},
      {"findRingFamilies after fastFindRings",
       [](ROMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         MolOps::fastFindRings(mol);
         MolOps::findRingFamilies(mol, dative, hydrogen);
         return 0;
       },
       [](RDMol &mol, VECT_INT_VECT &, bool dative, bool hydrogen) {
         MolOps::fastFindRings(mol);
         MolOps::findRingFamilies(mol, dative, hydrogen);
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

  // Symmetrizing into a separate RingInfo finds what symmetrizeSSSR stores
  // on the molecule, and leaves the molecule's rings unset.
  INFO("symmetrizeSSSR into a separate RingInfo");
  RWMol v1Mol(mol);
  v1Mol.getRingInfo()->reset();
  const RDMol v2Mol = toRDMol(v1Mol);
  RDMol inPlace(v2Mol);
  VECT_INT_VECT expectedRings;
  int expectedCount = -1, count = -1;
  RingInfo rings;
  const auto expectedError = errorFrom([&] {
    expectedCount = MolOps::symmetrizeSSSR(
        inPlace, expectedRings, SymmetrizeSSSRAlgorithm::RDL, true,
        includeDativeBonds, includeHydrogenBonds);
  });
  const auto error = errorFrom([&] {
    count = MolOps::symmetrizeSSSR(v2Mol, rings, includeDativeBonds,
                                   includeHydrogenBonds);
  });
  CHECK(error == expectedError);
  CHECK(count == expectedCount);
  if (expectedError.empty()) {
    checkSameRings(inPlace.getRingInfo(), rings);
  }
  CHECK_FALSE(v2Mol.getRingInfo().isInitialized());
}

}  // namespace

TEST_CASE("Ring finding matches ROMol on the corpus and ring examples") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  for (const auto &s : smiles) {
    INFO(s);
    const auto mol = parse(s);
    REQUIRE(mol);
    checkRingOperations(*mol);
  }
}

TEST_CASE("Ring finding matches ROMol on the benchmark sets") {
  for (const auto &[smiles, label] : benchSmiles()) {
    INFO(label << ": " << smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    checkRingOperations(*mol);
  }
}

TEST_CASE("RDMol's symmetrizeSSSR has no legacy algorithm") {
  std::unique_ptr<RWMol> v1Mol(SmilesToMol("C12C3C4C1C5C2C3C45"));
  RDMol mol = toRDMol(*v1Mol);
  VECT_INT_VECT rings;
  REQUIRE(MolOps::findSSSR(mol, rings) == 5);
  CHECK_THROWS_WITH(
      MolOps::symmetrizeSSSR(mol, rings, SymmetrizeSSSRAlgorithm::LEGACY),
      Catch::Matchers::ContainsSubstring("no legacy ring finding"));
  // It raises before touching the ring information.
  CHECK(mol.getRingInfo().numRings() == 5);
}

TEST_CASE("symmetrizeSSSR replaces what a separate RingInfo held") {
  // The target holds another molecule's rings and ring families, and the
  // molecule holds fastFindRings' rings, which the call leaves in place.
  const auto naphthalene = parse("c1ccc2ccccc2c1");
  const auto benzene = parse("c1ccccc1");
  REQUIRE(naphthalene);
  REQUIRE(benzene);
  RDMol mol = toRDMol(*naphthalene);
  MolOps::fastFindRings(mol);
  RDMol other = toRDMol(*benzene);
  MolOps::findRingFamilies(other);
  RingInfo rings = other.getRingInfo();
  REQUIRE(rings.areRingFamiliesInitialized());

  CHECK(MolOps::symmetrizeSSSR(mol, rings) == 2);
  RDMol inPlace(mol);
  MolOps::symmetrizeSSSR(inPlace);
  checkSameRings(inPlace.getRingInfo(), rings);
  CHECK(mol.getRingInfo().getRingType() == FIND_RING_TYPE_FAST);
}

TEST_CASE("Ring finding matches ROMol on an empty molecule") {
  checkRingOperations(RWMol());
}

TEST_CASE("Ring finding matches ROMol on cages") {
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

TEST_CASE("Ring finding matches ROMol on random graphs") {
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

TEST_CASE("Ring finding matches ROMol for bonds that may not close rings") {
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
    CHECK(MolOps::findSSSR(rdmol, nullptr, includeDativeBonds,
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
    const int numRings =
        MolOps::symmetrizeSSSR(rdmol, rings, SymmetrizeSSSRAlgorithm::RDL, true,
                               includeDativeBonds, includeHydrogenBonds);
    CHECK(numRings == (closesRings ? 2 : 1));
  }
}

namespace {
using SanitizeFlags = RDKit::MolOps::SanitizeFlags;
using AromaticityModel = RDKit::MolOps::AromaticityModel;

//! A sanitization step's ROMol and RDMol functions, and how to prepare a
//! molecule for it.
struct SanitizationStep {
  std::string name;
  std::function<void(RWMol &)> v1;
  std::function<void(RDMol &)> v2;
  //! Brings a molecule from the parser to the state sanitizeMol leaves it in
  //! before this step.
  std::function<void(RWMol &)> prepare;
  //! For adjustHs, the perception steps that follow the property cache. The
  //! conversions recompute valences, so they run on an ROMol copy after the
  //! conversion, and the bonds and flags they set are copied to both
  //! molecules, which keep their older valences.
  std::function<void(RWMol &)> perceive;
  //! Whether the step can change how an atom's hydrogens are stored without
  //! changing their number.
  bool movesHydrogens = false;
  //! Whether the molecules match after the step throws. addHs can throw
  //! between adding a bond, which clears an ROMol atom's valence cache, and
  //! updating the cache.
  bool matchesAfterError = true;
  //! Whether the step changes a parsed branch example. The parser gives
  //! atropisomer stereo only to bonds between sp2 atoms, which
  //! cleanupAtropisomers keeps, so its tests set the stereo themselves.
  bool changesParsedMolecules = true;
};

//! Runs the sanitizeMol operations in \c ops, with a non-strict property
//! cache so that molecules with valence errors still reach later steps.
std::function<void(RWMol &)> sanitizeWith(unsigned int ops) {
  return [ops](RWMol &mol) {
    unsigned int failed = 0;
    RDKit::MolOps::sanitizeMol(mol, failed,
                               ops & ~SanitizeFlags::SANITIZE_PROPERTIES);
  };
}

//! The molecule property in which a step stores what its function returns.
constexpr const char *stepResult = "stepResult";

//! A step that runs ROMol's setAromaticity and RDMol's with the same model, and
//! stores the count each returns.
SanitizationStep aromaticityStep(std::string name, unsigned int prepareOps,
                                 AromaticityModel model,
                                 bool movesHydrogens = false) {
  return {std::move(name),
          [=](RWMol &mol) {
            mol.setProp(stepResult,
                        RDKit::MolOps::setAromaticity(mol, model));
          },
          [=](RDMol &mol) {
            mol.setMolProp(stepResult, MolOps::setAromaticity(mol, model));
          },
          sanitizeWith(prepareOps),
          {},
          movesHydrogens};
}

//! A step that runs ROMol's Kekulize and RDMol's with the same arguments.
SanitizationStep kekulizeStep(std::string name, unsigned int prepareOps,
                              bool markAtomsBonds, bool canonical,
                              unsigned int maxBackTracks = 100) {
  return {std::move(name),
          [=](RWMol &mol) {
            RDKit::MolOps::Kekulize(mol, markAtomsBonds, canonical,
                                    maxBackTracks);
          },
          [=](RDMol &mol) {
            MolOps::Kekulize(mol, markAtomsBonds, canonical, maxBackTracks);
          },
          sanitizeWith(prepareOps),
          {},
          false};
}

//! A step that runs ROMol's KekulizeIfPossible and RDMol's with the same
//! arguments.
SanitizationStep kekulizeIfPossibleStep(std::string name,
                                        unsigned int prepareOps,
                                        bool canonical) {
  return {std::move(name),
          [=](RWMol &mol) {
            RDKit::MolOps::KekulizeIfPossible(mol, true, canonical);
          },
          [=](RDMol &mol) { MolOps::KekulizeIfPossible(mol, true, canonical); },
          sanitizeWith(prepareOps),
          {},
          false};
}

//! Runs \c sanitize, which sanitizes with an operationThatFailed, and passes
//! that to \c store, also when \c sanitize throws.
template <typename Sanitize, typename Store>
void sanitizeAndStore(Sanitize sanitize, Store store) {
  unsigned int failed = 0;
  try {
    sanitize(failed);
  } catch (...) {
    store(static_cast<int>(failed));
    throw;
  }
  store(static_cast<int>(failed));
}

//! A step that runs ROMol's sanitizeMol and RDMol's with \c ops on a molecule
//! as the parser leaves it, and stores operationThatFailed.
SanitizationStep sanitizeStep(std::string name, unsigned int ops) {
  return {std::move(name),
          [=](RWMol &mol) {
            sanitizeAndStore(
                [&](unsigned int &failed) {
                  RDKit::MolOps::sanitizeMol(mol, failed, ops);
                },
                [&](int failed) { mol.setProp(stepResult, failed); });
          },
          [=](RDMol &mol) {
            sanitizeAndStore(
                [&](unsigned int &failed) {
                  MolOps::sanitizeMol(mol, failed, ops);
                },
                [&](int failed) { mol.setMolProp(stepResult, failed); });
          },
          [](RWMol &) {},
          {},
          (ops & SanitizeFlags::SANITIZE_ADJUSTHS) != 0};
}

//! Appends to \c steps sanitizeMol with every operation, with none, and
//! without each one.
std::vector<SanitizationStep> withSanitizeSteps(
    std::vector<SanitizationStep> steps) {
  const std::vector<std::pair<std::string, unsigned int>> operations = {
      {"cleanUp", SanitizeFlags::SANITIZE_CLEANUP},
      {"cleanUpOrganometallics",
       SanitizeFlags::SANITIZE_CLEANUP_ORGANOMETALLICS},
      {"strict property cache", SanitizeFlags::SANITIZE_PROPERTIES},
      {"symmetrizeSSSR", SanitizeFlags::SANITIZE_SYMMRINGS},
      {"Kekulize", SanitizeFlags::SANITIZE_KEKULIZE},
      {"assignRadicals", SanitizeFlags::SANITIZE_FINDRADICALS},
      {"setAromaticity", SanitizeFlags::SANITIZE_SETAROMATICITY},
      {"setConjugation", SanitizeFlags::SANITIZE_SETCONJUGATION},
      {"setHybridization", SanitizeFlags::SANITIZE_SETHYBRIDIZATION},
      {"cleanupAtropisomers", SanitizeFlags::SANITIZE_CLEANUPATROPISOMERS},
      {"cleanupChirality", SanitizeFlags::SANITIZE_CLEANUPCHIRALITY},
      {"adjustHs", SanitizeFlags::SANITIZE_ADJUSTHS},
  };
  steps.push_back(sanitizeStep("sanitizeMol", SanitizeFlags::SANITIZE_ALL));
  steps.push_back(sanitizeStep("sanitizeMol with no operations",
                               SanitizeFlags::SANITIZE_NONE));
  for (const auto &[name, flag] : operations) {
    steps.push_back(sanitizeStep("sanitizeMol without " + name,
                                 SanitizeFlags::SANITIZE_ALL & ~flag));
  }
  return steps;
}

//! A function object for an overloaded function that takes only a molecule.
#define CALL(function) [](auto &mol) { function(mol); }

const std::vector<SanitizationStep> &sanitizationSteps() {
  constexpr unsigned int beforeKekulize =
      SanitizeFlags::SANITIZE_CLEANUP |
      SanitizeFlags::SANITIZE_CLEANUP_ORGANOMETALLICS;
  constexpr unsigned int beforeRadicals =
      SanitizeFlags::SANITIZE_CLEANUP |
      SanitizeFlags::SANITIZE_CLEANUP_ORGANOMETALLICS |
      SanitizeFlags::SANITIZE_KEKULIZE | SanitizeFlags::SANITIZE_SYMMRINGS;
  constexpr unsigned int beforeAromaticity =
      beforeRadicals | SanitizeFlags::SANITIZE_FINDRADICALS;
  constexpr unsigned int beforeConjugation =
      beforeAromaticity | SanitizeFlags::SANITIZE_SETAROMATICITY;
  // MMFF94's model reads hybridization, which sanitizeMol sets after
  // aromaticity.
  constexpr unsigned int beforeMMFF = SanitizeFlags::SANITIZE_ALL &
                                      ~SanitizeFlags::SANITIZE_SETAROMATICITY;
  constexpr unsigned int beforeHybridization =
      beforeConjugation | SanitizeFlags::SANITIZE_SETCONJUGATION;
  constexpr unsigned int beforeAtropisomers =
      beforeHybridization | SanitizeFlags::SANITIZE_SETHYBRIDIZATION;
  constexpr unsigned int beforeChirality =
      beforeAtropisomers | SanitizeFlags::SANITIZE_CLEANUPATROPISOMERS;
  constexpr unsigned int perceptionBeforeAdjustHs =
      (beforeHybridization | SanitizeFlags::SANITIZE_SETHYBRIDIZATION |
       SanitizeFlags::SANITIZE_CLEANUPATROPISOMERS |
       SanitizeFlags::SANITIZE_CLEANUPCHIRALITY) &
      ~(SanitizeFlags::SANITIZE_CLEANUP |
        SanitizeFlags::SANITIZE_CLEANUP_ORGANOMETALLICS);
  static const std::vector<SanitizationStep> steps = withSanitizeSteps({
      {"cleanUp",
       CALL(RDKit::MolOps::cleanUp),
       CALL(MolOps::cleanUp),
       [](RWMol &) {},
       {},
       false},
      {"cleanUpOrganometallics",
       CALL(RDKit::MolOps::cleanUpOrganometallics),
       CALL(MolOps::cleanUpOrganometallics),
       CALL(RDKit::MolOps::cleanUp),
       {},
       false},
      {"assignRadicals",
       CALL(RDKit::MolOps::assignRadicals),
       CALL(MolOps::assignRadicals),
       sanitizeWith(beforeRadicals),
       {},
       false},
      {"setConjugation",
       CALL(RDKit::MolOps::setConjugation),
       CALL(MolOps::setConjugation),
       sanitizeWith(beforeConjugation),
       {},
       false},
      {"setHybridization",
       CALL(RDKit::MolOps::setHybridization),
       CALL(MolOps::setHybridization),
       sanitizeWith(beforeHybridization),
       {},
       false},
      {"adjustHs", [](RWMol &mol) { RDKit::MolOps::adjustHs(mol); },
       CALL(MolOps::adjustHs),
       sanitizeWith(SanitizeFlags::SANITIZE_CLEANUP |
                    SanitizeFlags::SANITIZE_CLEANUP_ORGANOMETALLICS),
       sanitizeWith(perceptionBeforeAdjustHs), true},
      kekulizeStep("Kekulize", beforeKekulize, true, false),
      kekulizeStep("Kekulize canonical", beforeKekulize, true, true),
      kekulizeStep("Kekulize keeping aromatic flags", beforeKekulize, false,
                   false),
      kekulizeStep("Kekulize canonical keeping aromatic flags", beforeKekulize,
                   false, true),
      kekulizeStep("Kekulize without backtracking", beforeKekulize, true, false,
                   0),
      kekulizeStep("Kekulize without cleanup", 0, true, false),
      kekulizeIfPossibleStep("KekulizeIfPossible", beforeKekulize, false),
      kekulizeIfPossibleStep("KekulizeIfPossible canonical", beforeKekulize,
                             true),
      aromaticityStep("setAromaticity", beforeAromaticity,
                      AromaticityModel::AROMATICITY_DEFAULT),
      aromaticityStep("setAromaticity simple", beforeAromaticity,
                      AromaticityModel::AROMATICITY_SIMPLE),
      aromaticityStep("setAromaticity MDL", beforeAromaticity,
                      AromaticityModel::AROMATICITY_MDL),
      aromaticityStep("setAromaticity MMFF94", beforeMMFF,
                      AromaticityModel::AROMATICITY_MMFF94, true),
      aromaticityStep("setAromaticity without ring information", beforeKekulize,
                      AromaticityModel::AROMATICITY_DEFAULT),
      {"setMMFFAromaticity",
       CALL(RDKit::MolOps::setMMFFAromaticity),
       CALL(MolOps::setMMFFAromaticity),
       sanitizeWith(beforeMMFF),
       {},
       true},
      {"cleanupAtropisomers",
       [](RWMol &mol) { RDKit::MolOps::cleanupAtropisomers(mol); },
       CALL(MolOps::cleanupAtropisomers),
       sanitizeWith(beforeAtropisomers),
       {},
       false,
       true,
       false},
      // Without hybridization, both compute it on a copy.
      {"cleanupAtropisomers without hybridization",
       [](RWMol &mol) { RDKit::MolOps::cleanupAtropisomers(mol); },
       CALL(MolOps::cleanupAtropisomers),
       sanitizeWith(beforeHybridization),
       {},
       false,
       true,
       false},
      {"cleanupChirality",
       CALL(RDKit::MolOps::cleanupChirality),
       CALL(MolOps::cleanupChirality),
       sanitizeWith(beforeChirality),
       {},
       false},
  });
  return steps;
}

const SanitizationStep &step(const char *name) {
  const auto &steps = sanitizationSteps();
  const auto it =
      std::ranges::find(steps, std::string_view(name), &SanitizationStep::name);
  REQUIRE(it != steps.end());
  return *it;
}

//! Describes the atom, bond, stereo group, substance group, conformer, and
//! ring fields the sanitization steps, removeHs, and addHs set, one string per
//! atom, bond, group, or conformer, and one for the rings.
/*!
  Hydrogen counts are totals from a copy with an updated property cache. With
  \c exactStoredHs, the description says how each atom stores its hydrogens;
  without it, only whether it stores any, since where v1's adjustHs and
  removeHs raise the explicit-hydrogen count, v2's fix the count.
*/
std::vector<std::string> describe(const ROMol &mol, bool exactStoredHs) {
  RWMol copy(mol);
  copy.updatePropertyCache(false);
  std::vector<std::string> res;
  for (const auto atom : copy.atoms()) {
    const auto stored = mol.getAtomWithIdx(atom->getIdx());
    std::ostringstream out;
    out << "atom " << atom->getIdx() << ": Z " << atom->getAtomicNum()
        << " charge " << atom->getFormalCharge() << " radicals "
        << atom->getNumRadicalElectrons() << " hybridization "
        << static_cast<int>(atom->getHybridization()) << " aromatic "
        << atom->getIsAromatic()
        << " Hs " << atom->getTotalNumHs() << " cached "
        << !stored->needsUpdatePropertyCache() << " chiral "
        << static_cast<int>(atom->getChiralTag()) << " isotope "
        << atom->getIsotope() << " map " << atom->getAtomMapNum();
    unsigned int permutation = 0;
    if (atom->getPropIfPresent(common_properties::_chiralPermutation,
                               permutation)) {
      out << " permutation " << permutation;
    }
    std::vector<unsigned int> isotopicHs;
    if (atom->getPropIfPresent(common_properties::_isotopicHs, isotopicHs)) {
      out << " isotopic Hs";
      for (const auto isotope : isotopicHs) {
        out << " " << isotope;
      }
    }
    int unknownStereo = 0;
    if (atom->getPropIfPresent(common_properties::_UnknownStereo,
                               unknownStereo)) {
      out << " unknown stereo " << unknownStereo;
    }
    int isImplicit = 0;
    if (atom->getPropIfPresent(common_properties::isImplicit, isImplicit)) {
      out << " implicit " << isImplicit;
    }
    if (const auto info =
            dynamic_cast<const AtomPDBResidueInfo *>(atom->getMonomerInfo())) {
      out << " residue '" << info->getName() << "' " << info->getSerialNumber()
          << " '" << info->getAltLoc() << "' " << info->getResidueName() << " "
          << info->getResidueNumber() << " '" << info->getChainId() << "' "
          << info->getOccupancy() << " " << info->getTempFactor() << " "
          << info->getIsHeteroAtom();
    } else if (atom->getMonomerInfo()) {
      out << " monomer " << atom->getMonomerInfo()->getName();
    }
    if (exactStoredHs) {
      out << " noImplicit " << stored->getNoImplicit() << " explicit Hs "
          << stored->getNumExplicitHs();
    } else {
      out << " stored Hs "
          << (stored->getNoImplicit() || stored->getNumExplicitHs() > 0);
    }
    res.push_back(out.str());
  }
  for (const auto bond : copy.bonds()) {
    std::ostringstream out;
    out << "bond " << bond->getIdx() << ": " << bond->getBeginAtomIdx()
        << "-" << bond->getEndAtomIdx() << " type "
        << static_cast<int>(bond->getBondType()) << " dir "
        << static_cast<int>(bond->getBondDir()) << " aromatic "
        << bond->getIsAromatic() << " conjugated "
        << bond->getIsConjugated() << " stereo "
        << static_cast<int>(bond->getStereo()) << " stereo atoms";
    for (const auto atomIdx : bond->getStereoAtoms()) {
      out << " " << atomIdx;
    }
    res.push_back(out.str());
  }
  for (const auto &group : mol.getStereoGroups()) {
    std::ostringstream out;
    out << "stereo group: type " << static_cast<int>(group.getGroupType())
        << " read " << group.getReadId() << " write " << group.getWriteId()
        << " atoms";
    for (const auto atom : group.getAtoms()) {
      out << " " << atom->getIdx();
    }
    out << " bonds";
    for (const auto bond : group.getBonds()) {
      out << " " << bond->getIdx();
    }
    res.push_back(out.str());
  }
  for (const auto &group : getSubstanceGroups(mol)) {
    std::string type;
    group.getPropIfPresent("TYPE", type);
    std::ostringstream out;
    out << "substance group: type " << type << " atoms";
    for (const auto atomIdx : group.getAtoms()) {
      out << " " << atomIdx;
    }
    out << " parent atoms";
    for (const auto atomIdx : group.getParentAtoms()) {
      out << " " << atomIdx;
    }
    out << " bonds";
    for (const auto bondIdx : group.getBonds()) {
      out << " " << bondIdx;
    }
    out << " attach points";
    for (const auto &point : group.getAttachPoints()) {
      out << " (" << point.aIdx << " " << point.lvIdx << " " << point.id
          << ")";
    }
    out << " cstates";
    for (const auto &cstate : group.getCStates()) {
      out << " " << cstate.bondIdx;
    }
    res.push_back(out.str());
  }
  for (auto conf = mol.beginConformers(); conf != mol.endConformers();
       ++conf) {
    std::ostringstream out;
    out << "conformer " << (*conf)->getId() << " 3D " << (*conf)->is3D() << ":";
    // The compiler may round the two types' arithmetic differently.
    const auto rounded = [](double value) {
      return std::round(value * 1e4) / 1e4 + 0.0;
    };
    for (const auto &position : (*conf)->getPositions()) {
      out << " (" << rounded(position.x) << " " << rounded(position.y) << " "
          << rounded(position.z) << ")";
    }
    res.push_back(out.str());
  }
  const auto rings = mol.getRingInfo();
  if (rings->isInitialized()) {
    std::ostringstream out;
    out << "rings: type " << static_cast<int>(rings->getRingType())
        << " families " << rings->areRingFamiliesInitialized() << " atoms";
    for (const auto &ring : toVectors(rings->atomRings())) {
      out << " (";
      for (const auto atomIdx : ring) {
        out << " " << atomIdx;
      }
      out << " )";
    }
    out << " bonds";
    for (const auto &ring : toVectors(rings->bondRings())) {
      out << " (";
      for (const auto bondIdx : ring) {
        out << " " << bondIdx;
      }
      out << " )";
    }
    res.push_back(out.str());
  }
  for (const auto key :
       {common_properties::numArom, common_properties::_MMFFSanitized,
        std::string_view(stepResult)}) {
    int value = 0;
    if (mol.getPropIfPresent(key, value)) {
      res.push_back(std::string(key) + " " + std::to_string(value));
    }
  }
  return res;
}

//! Copies \c from's bond types, aromaticity flags, and radical counts onto
//! both molecules. Setting them leaves valence caches as they are.
void copyPerception(const ROMol &from, RWMol &v1Mol, RDMol &v2Mol) {
  for (const auto bond : from.bonds()) {
    v1Mol.getBondWithIdx(bond->getIdx())->setBondType(bond->getBondType());
    v1Mol.getBondWithIdx(bond->getIdx())->setIsAromatic(bond->getIsAromatic());
    v2Mol.getBond(bond->getIdx())
        .setBondType(static_cast<BondEnums::BondType>(bond->getBondType()));
    v2Mol.getBond(bond->getIdx()).setIsAromatic(bond->getIsAromatic());
  }
  for (const auto atom : from.atoms()) {
    v1Mol.getAtomWithIdx(atom->getIdx())->setIsAromatic(atom->getIsAromatic());
    v1Mol.getAtomWithIdx(atom->getIdx())
        ->setNumRadicalElectrons(atom->getNumRadicalElectrons());
    v2Mol.getAtom(atom->getIdx()).setIsAromatic(atom->getIsAromatic());
    v2Mol.getAtom(atom->getIdx())
        .setNumRadicalElectrons(atom->getNumRadicalElectrons());
  }
}

//! Runs a step's ROMol function on \c mol and its RDMol port on toRDMol of it,
//! and checks that the results match. Returns whether ROMol changed the
//! molecule.
bool checkStep(const SanitizationStep &step, const ROMol &mol) {
  INFO(step.name);
  // The ROMol molecule goes through RDMol first, so that both store hydrogens
  // the same way.
  RDMol v2Mol = toRDMol(mol);
  RWMol v1Mol = toRWMol(v2Mol);
  if (step.perceive) {
    RWMol perceived(v1Mol);
    try {
      step.perceive(perceived);
    } catch (const MolSanitizeException &) {
      return false;
    }
    copyPerception(perceived, v1Mol, v2Mol);
  }
  const auto before = describe(v1Mol, !step.movesHydrogens);
  const auto v1Error = errorFrom([&] { step.v1(v1Mol); });
  const auto v2Error = errorFrom([&] { step.v2(v2Mol); });
  CHECK(v2Error == v1Error);
  if (!step.matchesAfterError && !v1Error.empty()) {
    return false;
  }
  const auto after = describe(v1Mol, !step.movesHydrogens);
  CHECK(describe(toRWMol(v2Mol), !step.movesHydrogens) == after);
  return after != before;
}

//! Parses \c smiles without sanitization and prepares it for \c step.
//! Returns null if the steps before it fail.
std::unique_ptr<RWMol> prepare(const std::string &smiles,
                               const SanitizationStep &step) {
  SmilesParserParams params;
  params.sanitize = false;
  std::unique_ptr<RWMol> mol(SmilesToMol(smiles, params));
  REQUIRE(mol);
  try {
    step.prepare(*mol);
  } catch (const MolSanitizeException &) {
    return nullptr;
  }
  return mol;
}

//! Molecules for the branches of the sanitization steps.
const std::vector<std::string> &sanitizationSmiles() {
  static const std::vector<std::string> smiles = {
      // cleanUp: nitro, azide, and charged nitrogens; P=O beside P=C or P=N;
      // halogen oxides; and atoms whose fixed hydrogens make them
      // hypervalent.
      "CN(=O)=O",
      "C[N+](=O)=O",
      "CN(=[O+]C)=O",
      "C1=CC=CN(=O)=C1",
      "CN=N#N",
      "O=[n+]1occcc1",
      "[NH](=O)=O",
      "CC=P(=O)O",
      "C=P(=O)O",
      "CN=P(=O)O",
      "CC=[PH]=O",
      "CP(=O)(=O)O",
      "OCl(=O)(=O)=O",
      "OCl(=O)=O",
      "OCl=O",
      "CCl(=O)=O",
      "[ClH](=O)=O",
      "OBr(=O)=O",
      "OI(=O)(=O)=O",
      // cleanUpOrganometallics: hypervalent atoms bonded to one metal, to
      // two, or to a metal that already has a dative bond; hydrogens that
      // make an atom hypervalent; and atoms that take no dative bonds.
      "CN(C)(C)[Fe]",
      "CN(C)([Fe])[Co]",
      "CN(C)([Co])[Co]",
      "CN(C)(C)->[Co]N(C)(C)[Fe]",
      "CN(C)([Co])[Fe]N(C)(C)C",
      "[NH3][Fe]",
      "[NH3+][Fe]",
      "c1cccc[n+]1[Fe]",
      "c1cccn1[Fe]",
      "[Fe]C1=CC=C[CH]1",
      "[Fe][cH]1cccc1",
      "C[Al](C)(C)[Fe]",
      "[Fe][H][Fe]",
      "[Fe]F[Fe]",
      "C[Fe](C)(C)(C)(C)C",
      "F[Fe]",
      "[H][Fe]",
      "[Fe][Fe]",
      // assignRadicals: fixed counts with and without radicals, metals with
      // and without bonds, and an unusual charge.
      "[CH3]",
      "[CH2]",
      "[CH]",
      "[O]",
      "[N]",
      "[NH]",
      "[SH3]",
      "[PH4]",
      "[B]",
      "[He]",
      "[H]",
      "C[C]C",
      "[Fe]",
      "[Fe]C",
      "[Na]",
      "[Na+]",
      "[Fe+9]",
      "[CoH2]",
      // CXSMILES radicals on a plain dummy make it a query atom; an isotope
      // keeps it a plain atom.
      "[1*] |^1:0|",
      "[1*]C |^1:0|",
      "[C]1=CC=CC=C1",
      "C |^1:0|",
      // adjustHs: the disappearing hydrogen.
      "O=C1NC=CC2=C1C=CC=C2",
      "O=c1[nH]ccc2ccccc12",
      "C1=CC=CN1",
      // setConjugation and setHybridization: chiral tags with matching and
      // mismatched degrees, dummy atoms, heavy elements, hypervalent and
      // dative cases, and conjugated systems.
      "F[C@H](Cl)Br",
      "F[C@@H](Cl)Br",
      "F[C@](Cl)Br",
      "F[C@](Cl)=C",
      "F[Pt@SP1H]",
      "F[Pt@SP1](F)(F)(F)F",
      "F[As@TB1H]",
      "F[S@OH1H]",
      "F[Pt@SP1](Cl)(Br)I",
      "F[Pt@SP1]Cl",
      "F[Pt@SP1]",
      "F[As@TB1](Cl)(Br)(I)C",
      "F[As@TB1]",
      "F[S@TB1](F)(F)(F)(F)F",
      "F[S@OH1](F)(F)(F)(F)F",
      "F[S@OH1]",
      "*C",
      "[U](F)(F)F",
      "[UH3]",
      "[U]",
      "F[Np](F)(F)(F)(F)F",
      "[Fe]<-[nH]1cccc1",
      "FP(F)(F)(F)F",
      "FS(F)(F)(F)(F)F",
      "F[Xe](F)(F)(F)(F)(F)F",
      "CC(=O)O->[Cu]",
      "N->[Fe]",
      "O=CO",
      "C=CC=C",
      "C=CC=O",
      "C#CC=C",
      "Pc1ccccc1",
      "CP1(C)=CC=CN=C1C",
      "C=C[NH2+]C",
      "C=CS(=O)(=O)C",
      "C=C[SH]C",
      "C=COC=C",
      "C=C[O-]",
      "C=C[CH2+]",
      "C=C[CH2]",
      "[NH]=C",
      "C=C[NH]=C",
      "C=C[N]C",
      // Kekulize: fused and separate aromatic systems, heteroatoms that keep
      // or lose their hydrogens, hypervalent heteroatoms, N-oxides, charged,
      // early, and radical atoms, dummy atoms beside aromatic and
      // non-aromatic atoms, aromatic atoms outside rings, and rings that
      // cannot be kekulized.
      "c1ccccc1",
      "c1ccc2ccccc2c1",
      "c1ccc2cc3ccccc3cc2c1",
      "c1cc2ccc3cccc4ccc(c1)c2c34",
      "c1ccc(-c2ccccc2)cc1",
      "c1ccccc1.c1ccncc1",
      "c1cc[nH]c1",
      "[H]n1cccc1",
      "c1cc[nH+]cc1",
      "c1cc[pH]c1",
      "[2H]c1ccccc1",
      "c1cc[pH]cc1",
      "c1cc[pH2]cc1",
      "c1cc[sH]c1",
      "c1ccscc1",
      "O=s1cccc1",
      "c1cc2cccc[nH]2c1",
      "C[nH]1ccccc1",
      "[Fe]<-c1ccccc1",
      "c1ccc2c(c1)c1ccccc1[n]2 |^1:12|",
      "c1ccc2[nH]ccc2c1",
      "Cn1cccc1",
      "c1ccoc1",
      "c1ccsc1",
      "O=n1ccccc1",
      "[O-][n+]1ccccc1",
      "O=p1ccccc1",
      "c1cc[cH-]c1",
      "c1ccc[cH+]cc1",
      "c1cc[b-]cc1",
      "c1cc[bH-]c1",
      "[c]1ccccc1",
      "C1=CC=C[c]1",
      "*1ccccc1",
      "*1cccc1",
      "c1cc*cc1",
      "c1ccc2*ccc2c1",
      "*1c*c*c1",
      "C*1ccccc1",
      "C*1cccc1",
      "*1CCc2ccccc21",
      "c1ccc2c(c1)**2",
      "c1cc2c(c1)C*2",
      "c1ccc2c(c1):C:*:2",
      "*1:*:*:*:*:*:1",
      "c1ccccc1C(=O)c1ccco1",
      "Cc",
      "cc",
      "c1ccccc1c",
      "c1cccc1",
      "n1cccc1",
      "c1ccccc1-c1cccc1",
      "C1=CC=Cc2c1cccc2",
      // setAromaticity: fused systems whose rings share one bond, more than
      // one bond, or an atom; macrocycles alone and fused to benzene; neutral
      // and charged ethers and thioethers in macrocycles; exocyclic double
      // bonds to more and less electronegative atoms; charged rings and
      // radicals, including radical carbons with no electron of their own;
      // third-row, Se, Te, and As atoms; triple and cumulated double bonds in
      // rings; an atom above its default valence only with its hydrogens;
      // rings whose aromaticity MMFF94 decides from a neighboring ring, a
      // charged N or S, or an exocyclic double bond; a four-membered ring
      // fused to rings of 24 and 26 atoms, aromatic only as a pair and only
      // when the large ring is small enough to join a fused system;
      // [4]circulene, whose central ring passes Huckel only with two of its
      // neighbors, a set the search reaches after every bond is aromatic;
      // ladders of six and seven four-membered rings, aromatic only as a
      // whole and only up to six rings; and dummy atoms with exocyclic and
      // ring double bonds.
      "c1ccc2cccc2cc1",
      "C1=CC2=CC=C3C2=C1C=C3",
      "c1ccc2c(c1)c1ccccc1c1ccccc21",
      "c1cc2ccc3cccc4ccc(c1)c2c34",
      "C1=CC2=CC=C1C=C2",
      "C1=CC2C=CC1C2",
      "C1=CC2=NC1=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=C2)N5",
      "C1=CC=CC=CC=CC=CC=CC=CC=CC=CC=CC=CC=C1",
      "c1ccc2c(c1)C=CC=CC=CC=CC=CC=CC=CC=CC=CC=CC=C2",
      "C1=CC=COC=CC=C1",
      "C1=CC=CSC=CC=C1",
      "C1=CC=CC=CSC=CC=CC=C1",
      "C1=CC=C[O+]=CC=CC1",
      "C1=CC=C[O-]C=CC=C1",
      "O=c1cccc[nH]1",
      "S=c1cccc[nH]1",
      "C=C1C=CC=C1",
      "O=C1C=CC=C1",
      "O=C1C=CC=CC=C1",
      "C=C1C=CC=CC=C1",
      "O=C1C=CC(=O)C=C1",
      "C1=CC=C[CH+]C=C1",
      "C1=C[CH+]1",
      "C1=CC=C[CH-]1",
      "C1=CC=C[CH]1",
      "C1=C[N]C=C1",
      "c1cc[se]c1",
      "c1cc[te]c1",
      "C1=C[SiH2]C=C1",
      "C1=C[AsH]C=C1",
      "C1#CC=CC=C1",
      "C1=C=NC=N1",
      "C[n+]1ccccc1",
      "C1=CC=CC1=C1C=CC=C1",
      "C1=CC=C2C=CC=CC2=C1",
      "C1=CC=CC=CC=CC=CNC2=C(C=C2)NC=CC=CC=CC=CC=C1",
      "C1=CC=CC=CC=CC=CC=CNC2=C(C=C2)NC=CC=CC=CC=CC=C1",
      "C1=CC2=C3C4=C1C=CC1=C4C3=C(C=C2)C=C1",
      "C=C1NN2N1N1N2N2N3N4NC(=C)N4N3N12",
      "C=C1NN2N1N1N2N2N3N4N5NC(=C)N5N4N3N12",
      "C=*1C=CC=C1",
      "*1=CC(=C)C=C1",
      "C=C1C=CC=C=C1",
      "[NH]1=CC=CC=C1",
      "C1=CC=C[OH+]C=CC=C1",
      "CC1=CC=CC=C1 |^1:1|",
      "C=C1C=CC=CC=C1 |^1:1|",
      "C1=CC=C[SH+]1",
      "C1=CC=C[N+]1=O",
      "O=C1C=CC=N1",
      // cleanupChirality: square planar, trigonal bipyramidal, and octahedral
      // atoms whose total degree, counting their hydrogens, is below, inside,
      // and above each tag's range, and stereo groups. The parser drops
      // tetrahedral tags from sp and sp2 atoms, so the tests below set those.
      "[Pt@SP1]F",
      "F[Pt@SP1]F",
      "F[Pt@SP2](F)(F)(F)F",
      "[Pt@SP1H3]F",
      "[Pt@SP1H4]F",
      "[As@TB1]F",
      "F[As@TB7](F)(F)(F)F",
      "F[As@TB1](F)(F)(F)(F)F",
      "[S@OH1]F",
      "F[S@OH9](F)(F)(F)(F)F",
      "F[S@OH1](F)(F)(F)(F)(F)F",
      "C=[C@](F)C[C@H](F)Cl |&1:1,4,o2:4|",
      // sanitizeMol: a valence error, and a ring system that index-order
      // Kekulization cannot kekulize within its backtracking budget, from
      // rdkit/rdkit discussion 8606.
      "C(C)(C)(C)(C)C",
      "O=c1c2c(c(=O)c3c1c1c4cccc5cccc(c54)c1c1c4cccc5cccc(c54)c31)c1c3cccc4"
      "cccc(c43)c1c1c3cccc4cccc(c43)c21",
  };
  return smiles;
}

//! Returns parse(smiles), parsing each SMILES once for all the steps.
const RWMol &parsedOnce(const std::string &smiles) {
  static std::map<std::string, std::unique_ptr<RWMol>> parsed;
  auto &mol = parsed[smiles];
  if (!mol) {
    mol = parse(smiles);
    REQUIRE(mol);
  }
  return *mol;
}

//! Runs \c step on \c smiles prepared for it, and on the sanitized molecule.
//! The conversions recompute the valences that sanitizeMol leaves stale
//! between its steps, so a prepared molecule can lose hydrogens that
//! sanitizeMol keeps with adjustHs; the sanitized molecule has them. Returns
//! whether the step changed the prepared molecule.
bool checkStepOn(const SanitizationStep &step, const std::string &smiles) {
  INFO(smiles);
  bool changed = false;
  if (const auto mol = prepare(smiles, step); mol) {
    changed = checkStep(step, *mol);
  }
  checkStep(step, parsedOnce(smiles));
  return changed;
}

}  // namespace

// Each test case runs each step in a section named for the step, so that
// `-c "<step name>"` runs one step.

TEST_CASE("Sanitization steps match ROMol on their branch examples") {
  for (const auto &step : sanitizationSteps()) {
    DYNAMIC_SECTION(step.name) {
      int changed = 0;
      for (const auto &smiles : sanitizationSmiles()) {
        changed += checkStepOn(step, smiles);
      }
      CHECK((changed > 0) == step.changesParsedMolecules);
    }
  }
}

TEST_CASE("Sanitization steps match ROMol on the corpus and ring examples") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  for (const auto &step : sanitizationSteps()) {
    DYNAMIC_SECTION(step.name) {
      for (const auto &s : smiles) {
        checkStepOn(step, s);
      }
    }
  }
}

namespace {

//! Checks each sanitization step on the molecules of the named benchmark sets.
void checkSanitizationOn(const std::vector<std::string> &sets) {
  const auto molecules = benchSmiles(sets);
  for (const auto &step : sanitizationSteps()) {
    DYNAMIC_SECTION(step.name) {
      for (const auto &[smiles, label] : molecules) {
        INFO(label);
        checkStepOn(step, smiles);
      }
    }
  }
}

}  // namespace

// The benchmark sets are split across test cases so that sharded runs spread
// them over processes.
TEST_CASE("Sanitization steps match ROMol on the ring benchmark sets") {
  checkSanitizationOn(ringBenchSets());
}

TEST_CASE("Sanitization steps match ROMol on the size benchmark sets") {
  checkSanitizationOn(sizeBenchSets());
}

TEST_CASE("Sanitization steps match ROMol on the chemistry benchmark sets") {
  checkSanitizationOn(chemistryBenchSets());
}

TEST_CASE("Sanitization steps match ROMol on an empty molecule") {
  for (const auto &step : sanitizationSteps()) {
    DYNAMIC_SECTION(step.name) { checkStep(step, RWMol()); }
  }
}

TEST_CASE("assignRadicals keeps the radicals of atoms with computed counts") {
  // A computed count leaves room for the radicals, so assignRadicals would
  // find the same number for most counts; it would not find this one.
  const auto mol = parse("CC");
  REQUIRE(mol);
  mol->getAtomWithIdx(0)->setNumRadicalElectrons(4);
  REQUIRE(!mol->getAtomWithIdx(0)->getNoImplicit());
  RDMol rdmol = toRDMol(*mol);
  REQUIRE(!rdmol.getAtom(0).getImplicitHsFixed());
  MolOps::assignRadicals(rdmol);
  CHECK(rdmol.getAtom(0).getNumRadicalElectrons() == 4);
  checkStep(step("assignRadicals"), *mol);
}

TEST_CASE(
    "Conjugation and hybridization match ROMol across bonds that add no "
    "valence") {
  // Such bonds don't count toward an atom's coordination in countAtomElec, so
  // an atom with one can be a conjugation candidate with four substituents.
  // A zero-order bond and the begin atom of a dative bond take no orbital.
  const auto [bondType, swap] =
      GENERATE(std::make_tuple(Bond::ZERO, false),
               std::make_tuple(Bond::DATIVE, false),
               std::make_tuple(Bond::DATIVE, true),
               std::make_tuple(Bond::DATIVEONE, false),
               std::make_tuple(Bond::DATIVEL, false),
               std::make_tuple(Bond::HYDROGEN, false));
  CAPTURE(bondType, swap);
  const auto smiles = GENERATE(std::string("CN(C)C.[Fe]"),
                               std::string("C=CC=C.[Fe]"));
  INFO(smiles);
  const auto mol = parse(smiles);
  REQUIRE(mol);
  mol->addBond(1u, 4u, bondType);
  if (swap) {
    auto bond = mol->getBondBetweenAtoms(1, 4);
    bond->setBeginAtomIdx(4);
    bond->setEndAtomIdx(1);
  }
  mol->updatePropertyCache(false);
  checkStep(step("setConjugation"), *mol);
  RDKit::MolOps::setConjugation(*mol);
  checkStep(step("setHybridization"), *mol);
}

TEST_CASE("Hybridization matches ROMol for each chiral tag and degree") {
  const auto tag = GENERATE(
      Atom::CHI_UNSPECIFIED, Atom::CHI_TETRAHEDRAL, Atom::CHI_TETRAHEDRAL_CW,
      Atom::CHI_TETRAHEDRAL_CCW, Atom::CHI_SQUAREPLANAR,
      Atom::CHI_TRIGONALBIPYRAMIDAL, Atom::CHI_OCTAHEDRAL, Atom::CHI_OTHER);
  const auto smiles = GENERATE(
      std::string("[Pt]"), std::string("[Pt]F"), std::string("[Pt](F)F"),
      std::string("[PtH2](F)F"), std::string("[Pt](F)(F)F"),
      std::string("[Pt](F)(F)(F)F"), std::string("[Pt](F)(F)(F)(F)F"),
      std::string("[Pt](F)(F)(F)(F)(F)F"),
      std::string("[Pt](F)(F)(F)(F)(F)(F)F"), std::string("C(=C)F"),
      std::string("C(F)(Cl)Br"));
  CAPTURE(tag, smiles);
  const auto &hybridization = step("setHybridization");
  const auto mol = prepare(smiles, hybridization);
  REQUIRE(mol);
  mol->getAtomWithIdx(0)->setChiralTag(tag);
  checkStep(hybridization, *mol);
}

TEST_CASE("cleanUpOrganometallics counts every kind of dative bond") {
  // The nitrogen's bond goes to the metal with fewer dative bonds; another
  // ligand's dative bond to one metal sends it to the other.
  const auto bondType =
      GENERATE(Bond::DATIVE, Bond::DATIVEONE, Bond::DATIVEL, Bond::DATIVER);
  const unsigned int metal = GENERATE(4u, 5u);
  CAPTURE(bondType, metal);
  SmilesParserParams params;
  params.sanitize = false;
  const std::unique_ptr<RWMol> mol(
      SmilesToMol("CN(C)(C)[Fe].[Co].C", params));
  REQUIRE(mol);
  mol->addBond(1u, 5u, Bond::SINGLE);
  mol->addBond(6u, metal, bondType);
  const auto &organometallics = step("cleanUpOrganometallics");
  RWMol v1Mol(*mol);
  organometallics.v1(v1Mol);
  const auto dative = v1Mol.getBondBetweenAtoms(1, metal == 4 ? 5 : 4);
  REQUIRE(dative);
  CHECK(dative->getBondType() == Bond::DATIVE);
  CHECK(checkStep(organometallics, *mol));
}

TEST_CASE("countAtomElec matches ROMol") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), sanitizationSmiles().begin(),
                sanitizationSmiles().end());
  for (const auto &[s, label] : benchSmiles()) {
    smiles.push_back(s);
  }
  for (const auto &s : smiles) {
    INFO(s);
    const auto parsed = parse(s);
    REQUIRE(parsed);
    parsed->updatePropertyCache(false);
    const RDMol rdmol = toRDMol(*parsed);
    const RWMol mol = toRWMol(rdmol);
    for (const auto atom : mol.atoms()) {
      INFO("atom " << atom->getIdx());
      CHECK(MolOps::countAtomElec(rdmol, atom->getIdx()) ==
            RDKit::MolOps::countAtomElec(atom));
    }
  }
}

TEST_CASE("countAtomElec counts bonds without valence that have order queries") {
  // The carbon has three single bonds and an unspecified one, so whether the
  // unspecified bond counts decides whether it is more than 3-coordinated.
  enum class BondQuery { None, BondOrder, ComplexBondOrder, Other };
  const auto query = GENERATE(BondQuery::None, BondQuery::BondOrder,
                              BondQuery::ComplexBondOrder, BondQuery::Other);
  CAPTURE(int(query));
  const auto parsed = parse("[C](C)(C)(C)C");
  REQUIRE(parsed);
  parsed->getBondWithIdx(3)->setBondType(Bond::UNSPECIFIED);
  RDMol rdmol = toRDMol(*parsed);
  RWMol mol = toRWMol(rdmol);

  QueryBond queryBond(Bond::UNSPECIFIED);
  std::unique_ptr<RDMol::QUERYBOND_QUERY> rdQuery;
  switch (query) {
    case BondQuery::None:
      break;
    case BondQuery::BondOrder:
      queryBond.setQuery(makeBondOrderEqualsQuery(Bond::SINGLE));
      rdQuery = std::make_unique<RDMol::QUERYBOND_QUERY>();
      rdQuery->setDescription("BondOrder");
      rdQuery->setTypeLabel("BondOrder");
      break;
    case BondQuery::ComplexBondOrder: {
      queryBond.setQuery(makeBondOrderEqualsQuery(Bond::SINGLE));
      queryBond.expandQuery(makeBondOrderEqualsQuery(Bond::DOUBLE),
                            Queries::COMPOSITE_OR);
      auto orQuery = std::make_unique<
          Queries::OrQuery<int, RDMol::ConstBondHandle, true>>();
      for (int i = 0; i < 2; ++i) {
        auto child = std::make_shared<RDMol::QUERYBOND_QUERY>();
        child->setDescription("BondOrder");
        child->setTypeLabel("BondOrder");
        orQuery->addChild(child);
      }
      rdQuery = std::move(orQuery);
      break;
    }
    case BondQuery::Other:
      queryBond.setQuery(makeBondIsInRingQuery());
      rdQuery = std::make_unique<RDMol::QUERYBOND_QUERY>();
      rdQuery->setDescription("BondInRing");
      break;
  }
  if (query != BondQuery::None) {
    mol.replaceBond(3, &queryBond);
    rdmol.setBondQuery(3, std::move(rdQuery));
  }
  const auto v1Bond = mol.getBondWithIdx(3);
  REQUIRE(v1Bond->hasQuery() == rdmol.hasBondQuery(3));
  if (v1Bond->hasQuery()) {
    REQUIRE(v1Bond->getQuery()->getTypeLabel() ==
            rdmol.getBondQuery(3)->getTypeLabel());
  }
  const int expected = RDKit::MolOps::countAtomElec(mol.getAtomWithIdx(0));
  CHECK(MolOps::countAtomElec(rdmol, 0) == expected);
  CHECK(expected == ((query == BondQuery::None || query == BondQuery::Other)
                         ? 1
                         : -1));
}

TEST_CASE("isMetal matches ROMol") {
  for (unsigned int atomicNum = 0; atomicNum <= 118; ++atomicNum) {
    INFO(atomicNum);
    const Atom atom(atomicNum);
    AtomData data;
    data.setAtomicNum(atomicNum);
    CHECK(QueryOps::isMetal(data) == QueryOps::isMetal(atom));
  }
}

TEST_CASE("Kekulize matches ROMol with wedged and dashed bonds") {
  // Kekulize starts at the wide end of a wedged or dashed bond and tries such
  // bonds last for a double bond.
  const auto smiles = GENERATE("Cc1ccccc1", "c1ccc2ccccc2c1",
                               "Oc1cccc2ccccc12", "c1ccc2[nH]ccc2c1");
  const auto dir = GENERATE(Bond::BEGINWEDGE, Bond::BEGINDASH);
  CAPTURE(smiles, int(dir));
  const auto mol = parse(smiles);
  REQUIRE(mol);
  for (const auto &name : {"Kekulize", "Kekulize canonical"}) {
    for (const auto bond : mol->bonds()) {
      CAPTURE(bond->getIdx());
      RWMol wedged(*mol);
      wedged.getBondWithIdx(bond->getIdx())->setBondDir(dir);
      checkStep(step(name), wedged);
    }
  }
}

TEST_CASE("KekulizeFragment matches ROMol") {
  const auto smiles =
      GENERATE("c1ccc2ccccc2c1", "c1ccc(-c2ccccc2)cc1", "c1ccc2cc3ccccc3cc2c1",
               "c1ccc2[nH]ccc2c1", "Cc1ccccc1", "c1ccccc1c");
  const bool markAtomsBonds = GENERATE(true, false);
  const bool canonical = GENERATE(false, true);
  CAPTURE(smiles, markAtomsBonds, canonical);
  const auto mol = parse(smiles);
  REQUIRE(mol);
  const RDMol base = toRDMol(*mol);
  const RWMol v1Base = toRWMol(base);
  const auto numAtoms = v1Base.getNumAtoms();
  const auto numBonds = v1Base.getNumBonds();

  // Each ring alone, each ring's bonds among all atoms, each ring's atoms
  // among all bonds, and every atom and bond but one bond.
  std::vector<std::pair<boost::dynamic_bitset<>, boost::dynamic_bitset<>>>
      fragments;
  const auto ringInfo = v1Base.getRingInfo();
  const auto atomRings = ringInfo->atomRings();
  const auto bondRings = ringInfo->bondRings();
  for (unsigned int ring = 0; ring < ringInfo->numRings(); ++ring) {
    boost::dynamic_bitset<> ringAtoms(numAtoms), ringBonds(numBonds);
    for (const auto atomIdx : atomRings[ring]) {
      ringAtoms.set(atomIdx);
    }
    for (const auto bondIdx : bondRings[ring]) {
      ringBonds.set(bondIdx);
    }
    boost::dynamic_bitset<> allAtoms(numAtoms), allBonds(numBonds);
    allAtoms.set();
    allBonds.set();
    fragments.emplace_back(ringAtoms, ringBonds);
    fragments.emplace_back(allAtoms, ringBonds);
    fragments.emplace_back(ringAtoms, allBonds);
  }
  for (unsigned int bondIdx = 0; bondIdx < numBonds; ++bondIdx) {
    boost::dynamic_bitset<> allAtoms(numAtoms), bonds(numBonds);
    allAtoms.set();
    bonds.set();
    bonds.reset(bondIdx);
    fragments.emplace_back(allAtoms, bonds);
  }
  for (const auto &[atoms, bonds] : fragments) {
    CAPTURE(atoms, bonds);
    RWMol v1Mol(v1Base);
    RDMol v2Mol(base);
    const auto v1Error = errorFrom([&] {
      RDKit::MolOps::details::KekulizeFragment(v1Mol, atoms, bonds,
                                               markAtomsBonds, canonical);
    });
    const auto v2Error = errorFrom([&] {
      MolOps::details::KekulizeFragment(v2Mol, atoms, bonds, markAtomsBonds,
                                        canonical);
    });
    CHECK(v2Error == v1Error);
    CHECK(describe(toRWMol(v2Mol), true) == describe(v1Mol, true));
  }
}

TEST_CASE("hasBondTypeQuery matches ROMol") {
  using V1Query = Queries::Query<int, const Bond *, true>;
  using V1OrQuery = Queries::OrQuery<int, const Bond *, true>;
  using V2OrQuery = Queries::OrQuery<int, RDMol::ConstBondHandle, true>;
  CHECK(!QueryOps::hasBondTypeQuery(nullptr));
  const std::vector<std::pair<std::string, std::string>> labels = {
      {"BondOrder", "BondOrder"},     {"BondOrder", ""},
      {"SingleOrAromaticBond", ""},   {"SingleOrDoubleBond", "BondInRing"},
      {"BondInRing", ""},             {"BondInRing", "BondOrder"},
      {"", ""}};
  for (const auto &[description, typeLabel] : labels) {
    for (const bool nested : {false, true}) {
      CAPTURE(description, typeLabel, nested);
      auto v1 = std::make_shared<V1Query>();
      v1->setDescription(description);
      v1->setTypeLabel(typeLabel);
      auto v2 = std::make_shared<RDMol::QUERYBOND_QUERY>();
      v2->setDescription(description);
      v2->setTypeLabel(typeLabel);
      if (nested) {
        V1OrQuery v1Parent;
        v1Parent.setDescription("BondOr");
        v1Parent.addChild(v1);
        V2OrQuery v2Parent;
        v2Parent.setDescription("BondOr");
        v2Parent.addChild(v2);
        CHECK(QueryOps::hasBondTypeQuery(&v2Parent) ==
              QueryOps::hasBondTypeQuery(v1Parent));
      } else {
        CHECK(QueryOps::hasBondTypeQuery(v2.get()) ==
              QueryOps::hasBondTypeQuery(*v1));
      }
    }
  }
}

TEST_CASE("Kekulize leaves rings with bond order queries alone") {
  const bool bondOrderQuery = GENERATE(true, false);
  const bool canonical = GENERATE(false, true);
  CAPTURE(bondOrderQuery, canonical);
  const auto parsed = parse("Cc1ccccc1");
  REQUIRE(parsed);
  RDMol rdmol = toRDMol(*parsed);
  RWMol mol = toRWMol(rdmol);

  QueryBond queryBond(Bond::AROMATIC);
  queryBond.setIsAromatic(true);
  auto rdQuery = std::make_unique<RDMol::QUERYBOND_QUERY>();
  if (bondOrderQuery) {
    queryBond.setQuery(makeBondOrderEqualsQuery(Bond::AROMATIC));
    rdQuery->setDescription("BondOrder");
    rdQuery->setTypeLabel("BondOrder");
  } else {
    queryBond.setQuery(makeBondIsInRingQuery());
    rdQuery->setDescription("BondInRing");
  }
  mol.replaceBond(1, &queryBond);
  rdmol.setBondQuery(1, std::move(rdQuery));
  REQUIRE(mol.getBondWithIdx(1)->getIsAromatic());

  RDKit::MolOps::Kekulize(mol, true, canonical);
  MolOps::Kekulize(rdmol, true, canonical);
  bool anyDouble = false;
  for (const auto bond : mol.bonds()) {
    CAPTURE(bond->getIdx());
    const auto &v2Bond = rdmol.getBond(bond->getIdx());
    CHECK(int(v2Bond.getBondType()) == int(bond->getBondType()));
    CHECK(v2Bond.getIsAromatic() == bond->getIsAromatic());
    anyDouble |= bond->getBondType() == Bond::DOUBLE;
  }
  for (const auto atom : mol.atoms()) {
    CAPTURE(atom->getIdx());
    CHECK(rdmol.getAtom(atom->getIdx()).getIsAromatic() ==
          atom->getIsAromatic());
  }
  CHECK(anyDouble == !bondOrderQuery);
}

TEST_CASE("Canonical Kekulize of a molecule with an aromatic query atom") {
  const auto parsed = parse("Cc1ccc(O)cc1");
  REQUIRE(parsed);
  RDMol rdmol = toRDMol(*parsed);
  RWMol mol = toRWMol(rdmol);
  const unsigned int atomIdx = 2;
  QueryAtom queryAtom(*mol.getAtomWithIdx(atomIdx));
  queryAtom.setQuery(makeAtomNumQuery(6));
  mol.replaceAtom(atomIdx, &queryAtom);
  auto rdQuery = std::make_unique<RDMol::QUERYATOM_QUERY>();
  rdQuery->setDescription("AtomAtomicNum");
  rdmol.setAtomQuery(atomIdx, std::move(rdQuery));
  REQUIRE(mol.getAtomWithIdx(atomIdx)->getIsAromatic());

  RDKit::MolOps::Kekulize(mol, true, true);
  MolOps::Kekulize(rdmol, true, true);
  for (const auto bond : mol.bonds()) {
    CAPTURE(bond->getIdx());
    CHECK(int(rdmol.getBond(bond->getIdx()).getBondType()) ==
          int(bond->getBondType()));
  }
}

namespace {
//! Parses \c smiles, kekulizes it, and returns it with a copy converted to
//! RDMol and back, so that both store hydrogens the same way.
std::pair<RWMol, RDMol> kekulized(const std::string &smiles) {
  const auto parsed = parse(smiles);
  REQUIRE(parsed);
  RDKit::MolOps::Kekulize(*parsed, true);
  RDMol rdmol = toRDMol(*parsed);
  return {toRWMol(rdmol), std::move(rdmol)};
}
}  // namespace

TEST_CASE("setAromaticity matches ROMol for the models the steps leave out") {
  const std::string smiles = "C1=CC=CC=C1.C1=CC=CN1.O=C1C=CC=C1";

  SECTION("the RDKit model") {
    auto [mol, rdmol] = kekulized(smiles);
    const int v1Count = RDKit::MolOps::setAromaticity(
        mol, AromaticityModel::AROMATICITY_RDKIT);
    const int v2Count =
        MolOps::setAromaticity(rdmol, AromaticityModel::AROMATICITY_RDKIT);
    CHECK(v2Count == v1Count);
    CHECK(v1Count == 2);
    CHECK(describe(toRWMol(rdmol), true) == describe(mol, true));
  }
  SECTION("a custom function") {
    auto [mol, rdmol] = kekulized(smiles);
    const int v1Count = RDKit::MolOps::setAromaticity(
        mol, AromaticityModel::AROMATICITY_CUSTOM,
        [](RWMol &m) { return int(m.getNumBonds()); });
    const int v2Count =
        MolOps::setAromaticity(rdmol, AromaticityModel::AROMATICITY_CUSTOM,
                               [](RDMol &m) { return int(m.getNumBonds()); });
    CHECK(v2Count == v1Count);
    CHECK(v1Count == int(mol.getNumBonds()));
    CHECK(describe(toRWMol(rdmol), true) == describe(mol, true));
  }
  SECTION("a custom model without a function, or an unknown model") {
    const auto model = GENERATE(AromaticityModel::AROMATICITY_CUSTOM,
                                static_cast<AromaticityModel>(0x3));
    CAPTURE(model);
    auto [mol, rdmol] = kekulized(smiles);
    const auto v1Error =
        errorFrom([&] { RDKit::MolOps::setAromaticity(mol, model); });
    const auto v2Error =
        errorFrom([&] { MolOps::setAromaticity(rdmol, model); });
    CHECK(!v1Error.empty());
    CHECK(v2Error == v1Error);
  }
}

namespace {
//! An RDMol query with the description, negation, and children of an ROMol
//! query, and the value of each equality query.
template <class V2Data, class V1Data>
std::unique_ptr<Queries::Query<int, V2Data, true>> mirrorQuery(
    const Queries::Query<int, V1Data, true> &query) {
  std::unique_ptr<Queries::Query<int, V2Data, true>> result;
  if (const auto *equals =
          dynamic_cast<const Queries::EqualityQuery<int, V1Data, true> *>(
              &query)) {
    auto v2Equals =
        std::make_unique<Queries::EqualityQuery<int, V2Data, true>>();
    v2Equals->setVal(equals->getVal());
    result = std::move(v2Equals);
  } else {
    result = std::make_unique<Queries::Query<int, V2Data, true>>();
  }
  result->setDescription(query.getDescription());
  result->setNegation(query.getNegation());
  for (auto child = query.beginChildren(); child != query.endChildren();
       ++child) {
    result->addChild(mirrorQuery<V2Data>(**child));
  }
  return result;
}
}  // namespace

TEST_CASE("isComplexQuery matches ROMol") {
  CHECK(!QueryOps::isComplexQuery(
      static_cast<const RDMol::QUERYBOND_QUERY *>(nullptr)));
  CHECK(!QueryOps::isComplexQuery(
      static_cast<const RDMol::QUERYATOM_QUERY *>(nullptr)));

  SECTION("bonds") {
    const auto bondOrder = [](Bond::BondType type, bool negated = false) {
      auto *query = makeBondOrderEqualsQuery(type);
      query->setNegation(negated);
      return query;
    };
    const auto queryBond = [](Bond::QUERYBOND_QUERY *query) {
      auto bond = std::make_unique<QueryBond>();
      bond->setQuery(query);
      return bond;
    };
    const auto combine = [&](Bond::QUERYBOND_QUERY *first,
                             Bond::QUERYBOND_QUERY *second,
                             Queries::CompositeQueryType how) {
      auto bond = queryBond(first);
      bond->expandQuery(second, how);
      return bond;
    };
    auto *threeOrders = new BOND_OR_QUERY;
    threeOrders->setDescription("BondOr");
    for (const auto type : {Bond::SINGLE, Bond::AROMATIC, Bond::SINGLE}) {
      threeOrders->addChild(BOND_OR_QUERY::CHILD_TYPE(bondOrder(type)));
    }
    std::vector<std::tuple<std::string, std::unique_ptr<QueryBond>, bool>>
        cases;
    cases.emplace_back("single", queryBond(bondOrder(Bond::SINGLE)), false);
    cases.emplace_back("not single", queryBond(bondOrder(Bond::SINGLE, true)),
                       true);
    cases.emplace_back("single or aromatic",
                       queryBond(makeSingleOrAromaticBondQuery()), false);
    cases.emplace_back("in ring", queryBond(makeBondIsInRingQuery()), true);
    cases.emplace_back("single, or aromatic",
                       combine(bondOrder(Bond::SINGLE),
                               bondOrder(Bond::AROMATIC),
                               Queries::COMPOSITE_OR),
                       false);
    cases.emplace_back("single, or double",
                       combine(bondOrder(Bond::SINGLE), bondOrder(Bond::DOUBLE),
                               Queries::COMPOSITE_OR),
                       true);
    cases.emplace_back("single, or not aromatic",
                       combine(bondOrder(Bond::SINGLE),
                               bondOrder(Bond::AROMATIC, true),
                               Queries::COMPOSITE_OR),
                       true);
    cases.emplace_back("single, or in ring",
                       combine(bondOrder(Bond::SINGLE), makeBondIsInRingQuery(),
                               Queries::COMPOSITE_OR),
                       true);
    cases.emplace_back("single and aromatic",
                       combine(bondOrder(Bond::SINGLE),
                               bondOrder(Bond::AROMATIC),
                               Queries::COMPOSITE_AND),
                       true);
    cases.emplace_back("single xor aromatic",
                       combine(bondOrder(Bond::SINGLE),
                               bondOrder(Bond::AROMATIC),
                               Queries::COMPOSITE_XOR),
                       true);
    cases.emplace_back("three orders", queryBond(threeOrders), true);
    for (const auto &[name, bond, expected] : cases) {
      INFO(name);
      CHECK(isComplexQuery(bond.get()) == expected);
      const auto mirrored =
          mirrorQuery<RDMol::ConstBondHandle>(*bond->getQuery());
      CHECK(QueryOps::isComplexQuery(mirrored.get()) == expected);
    }
  }

  SECTION("a bond order RDMol cannot read") {
    auto orQuery =
        std::make_unique<Queries::OrQuery<int, RDMol::ConstBondHandle, true>>();
    orQuery->setDescription("BondOr");
    for (int i = 0; i < 2; ++i) {
      auto child = std::make_shared<RDMol::QUERYBOND_QUERY>();
      child->setDescription("BondOrder");
      orQuery->addChild(child);
    }
    CHECK(QueryOps::isComplexQuery(orQuery.get()));
  }

  SECTION("atoms") {
    const auto queryAtom = [](Atom::QUERYATOM_QUERY *query,
                              bool negated = false) {
      query->setNegation(negated);
      auto atom = std::make_unique<QueryAtom>();
      atom->setQuery(query);
      return atom;
    };
    const auto expand = [](std::unique_ptr<QueryAtom> atom,
                           Atom::QUERYATOM_QUERY *query,
                           Queries::CompositeQueryType how) {
      atom->expandQuery(query, how);
      return atom;
    };
    const auto notInRing = [] {
      auto *query = makeAtomInRingQuery();
      query->setNegation(true);
      return query;
    };
    std::vector<std::tuple<std::string, std::unique_ptr<QueryAtom>, bool>>
        cases;
    cases.emplace_back("carbon", queryAtom(makeAtomNumQuery(6)), false);
    cases.emplace_back("aromatic carbon",
                       queryAtom(makeAtomTypeQuery(6, true)), false);
    cases.emplace_back("any atom", queryAtom(makeAtomNullQuery()), false);
    cases.emplace_back("not carbon", queryAtom(makeAtomNumQuery(6), true),
                       true);
    cases.emplace_back("in ring", queryAtom(makeAtomInRingQuery()), true);
    cases.emplace_back("carbon or nitrogen",
                       expand(queryAtom(makeAtomNumQuery(6)),
                              makeAtomNumQuery(7), Queries::COMPOSITE_OR),
                       true);
    cases.emplace_back("carbon xor nitrogen",
                       expand(queryAtom(makeAtomNumQuery(6)),
                              makeAtomNumQuery(7), Queries::COMPOSITE_XOR),
                       true);
    cases.emplace_back("carbon in ring",
                       expand(queryAtom(makeAtomNumQuery(6)),
                              makeAtomInRingQuery(), Queries::COMPOSITE_AND),
                       false);
    cases.emplace_back("neutral, in ring",
                       expand(queryAtom(makeAtomInRingQuery()),
                              makeAtomFormalChargeQuery(0),
                              Queries::COMPOSITE_AND),
                       true);
    cases.emplace_back("carbon, not in ring",
                       expand(queryAtom(makeAtomNumQuery(6)), notInRing(),
                              Queries::COMPOSITE_AND),
                       true);
    cases.emplace_back(
        "neutral carbon in ring",
        expand(expand(queryAtom(makeAtomNumQuery(6)), makeAtomInRingQuery(),
                      Queries::COMPOSITE_AND),
               makeAtomFormalChargeQuery(0), Queries::COMPOSITE_AND),
        false);
    cases.emplace_back(
        "carbon or nitrogen, in ring",
        expand(expand(queryAtom(makeAtomNumQuery(6)), makeAtomNumQuery(7),
                      Queries::COMPOSITE_OR),
               makeAtomInRingQuery(), Queries::COMPOSITE_AND),
        true);
    for (const auto &[name, atom, expected] : cases) {
      INFO(name);
      CHECK(isComplexQuery(atom.get()) == expected);
      const auto mirrored =
          mirrorQuery<RDMol::ConstAtomHandle>(*atom->getQuery());
      CHECK(QueryOps::isComplexQuery(mirrored.get()) == expected);
    }
  }
}

TEST_CASE("setAromaticity skips rings of dummy query atoms as ROMol does") {
  // A ring counts for aromaticity only if one of its atoms is not a dummy:
  // atomic number 0 without a query, or an AtomNull query that is not negated.
  const auto [description, negated] =
      GENERATE(std::make_pair(std::string("AtomNull"), false),
               std::make_pair(std::string("AtomNull"), true),
               std::make_pair(std::string("AtomAtomicNum"), false));
  CAPTURE(description, negated);
  auto [mol, rdmol] = kekulized("C1=CC=CC=C1");
  for (unsigned int atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    QueryAtom queryAtom(*mol.getAtomWithIdx(atomIdx));
    queryAtom.setQuery(description == "AtomNull" ? makeAtomNullQuery()
                                                 : makeAtomNumQuery(6));
    queryAtom.getQuery()->setNegation(negated);
    mol.replaceAtom(atomIdx, &queryAtom);
    auto rdQuery = std::make_unique<RDMol::QUERYATOM_QUERY>();
    rdQuery->setDescription(description);
    rdQuery->setNegation(negated);
    rdmol.setAtomQuery(atomIdx, std::move(rdQuery));
    CHECK(QueryOps::isAtomDummy(rdmol, atomIdx) ==
          isAtomDummy(mol.getAtomWithIdx(atomIdx)));
  }
  const int v1Count = RDKit::MolOps::setAromaticity(mol);
  CHECK(MolOps::setAromaticity(rdmol) == v1Count);
  CHECK(v1Count == (description == "AtomNull" && !negated ? 0 : 1));
  for (const auto atom : mol.atoms()) {
    CHECK(rdmol.getAtom(atom->getIdx()).getIsAromatic() ==
          atom->getIsAromatic());
  }
}

TEST_CASE("isAtomDummy matches ROMol for atoms without queries") {
  const auto mol = parse("*C");
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  for (const auto atom : mol->atoms()) {
    CAPTURE(atom->getIdx());
    CHECK(QueryOps::isAtomDummy(rdmol, atom->getIdx()) == isAtomDummy(atom));
  }
  CHECK(QueryOps::isAtomDummy(rdmol, 0));
}

TEST_CASE("setAromaticity stops at pairs of rings in systems over 300 rings") {
  // A row of 302 five-membered carbon rings, each sharing a bond with the
  // next. No ring or pair of rings has 4n+2 electrons, so without the limit
  // the search would go on to every set of up to six rings.
  constexpr unsigned int numRings = 302;
  RWMol mol;
  // Ring i has the atoms a[i], b[i], c[i], b[i + 1], and a[i + 1].
  std::vector<unsigned int> a, b, c;
  for (unsigned int i = 0; i <= numRings; ++i) {
    a.push_back(mol.addAtom(new Atom(6), false, true));
    b.push_back(mol.addAtom(new Atom(6), false, true));
    if (i < numRings) {
      c.push_back(mol.addAtom(new Atom(6), false, true));
    }
  }
  const auto addBond = [&mol](unsigned int begin, unsigned int end,
                              bool isDouble) {
    mol.addBond(begin, end, isDouble ? Bond::DOUBLE : Bond::SINGLE);
  };
  // Each atom gets one double bond: a[0]=b[0], c[i]=b[i + 1], and
  // a[2k + 1]=a[2k + 2].
  addBond(a[0], b[0], true);
  for (unsigned int i = 0; i < numRings; ++i) {
    addBond(b[i], c[i], false);
    addBond(c[i], b[i + 1], true);
    addBond(a[i], a[i + 1], i % 2 == 1);
    addBond(a[i + 1], b[i + 1], false);
  }
  mol.updatePropertyCache();
  RDMol rdmol = toRDMol(mol);
  RWMol v1Mol = toRWMol(rdmol);
  CHECK(RDKit::MolOps::setAromaticity(v1Mol) == 0);
  CHECK(MolOps::setAromaticity(rdmol) == 0);
  CHECK(rdmol.getRingInfo().numRings() == numRings);
}

namespace {
//! A step that runs an ROMol function and its RDMol port on a molecule as it
//! is.
SanitizationStep unpreparedStep(std::string name,
                                std::function<void(RWMol &)> v1,
                                std::function<void(RDMol &)> v2) {
  return {std::move(name), std::move(v1), std::move(v2), [](RWMol &) {}, {},
          false};
}

//! Gives a bond atropisomer stereo, with a neighbor of each end as its stereo
//! atoms. Returns false if an end has no other neighbor.
bool setAtropisomer(RWMol &mol, unsigned int bondIdx,
                    Bond::BondStereo stereo) {
  Bond *bond = mol.getBondWithIdx(bondIdx);
  const auto otherNeighbor = [&mol, bond](const Atom *atom) {
    for (const auto neighbor : mol.atomNeighbors(atom)) {
      if (neighbor != bond->getOtherAtom(atom)) {
        return int(neighbor->getIdx());
      }
    }
    return -1;
  };
  const int begin = otherNeighbor(bond->getBeginAtom());
  const int end = otherNeighbor(bond->getEndAtom());
  if (begin < 0 || end < 0) {
    return false;
  }
  bond->setStereoAtoms(begin, end);
  bond->setStereo(stereo);
  return true;
}

//! Adds a stereo group of the given atoms and bonds, with read and write IDs.
void addStereoGroup(RWMol &mol, StereoGroupType type,
                    const std::vector<unsigned int> &atoms,
                    const std::vector<unsigned int> &bonds, unsigned int readId,
                    unsigned int writeId) {
  std::vector<Atom *> groupAtoms;
  for (const auto idx : atoms) {
    groupAtoms.push_back(mol.getAtomWithIdx(idx));
  }
  std::vector<Bond *> groupBonds;
  for (const auto idx : bonds) {
    groupBonds.push_back(mol.getBondWithIdx(idx));
  }
  auto groups = mol.getStereoGroups();
  groups.emplace_back(type, std::move(groupAtoms), std::move(groupBonds),
                      readId);
  groups.back().setWriteId(writeId);
  mol.setStereoGroups(std::move(groups));
}
}  // namespace

TEST_CASE(
    "cleanupChirality matches ROMol for each tag, permutation, and degree") {
  // Atoms from sp to sp3, and of total degree 0 to 7, with hydrogens computed
  // or fixed.
  const auto smiles =
      GENERATE(as<std::string>{}, "C#CC=CC", "CC(F)(Cl)Br", "[Pt]", "F[Pt]",
               "[PtH2](F)F", "F[Pt](F)(F)F", "F[As](F)(F)(F)F",
               "F[S](F)(F)(F)(F)F", "F[Xe](F)(F)(F)(F)(F)F");
  CAPTURE(smiles);
  const auto mol = parse(smiles);
  REQUIRE(mol);
  int changed = 0;
  for (const auto atom : mol->atoms()) {
    for (const auto tag :
         {Atom::CHI_TETRAHEDRAL_CW, Atom::CHI_TETRAHEDRAL_CCW,
          Atom::CHI_TETRAHEDRAL, Atom::CHI_SQUAREPLANAR,
          Atom::CHI_TRIGONALBIPYRAMIDAL, Atom::CHI_OCTAHEDRAL,
          Atom::CHI_OTHER}) {
      // No permutation, and each tag's largest permutation and the next.
      for (const int permutation : {-1, 0, 1, 2, 3, 4, 20, 21, 30, 31}) {
        CAPTURE(atom->getIdx(), tag, permutation);
        RWMol copy(*mol);
        copy.getAtomWithIdx(atom->getIdx())->setChiralTag(tag);
        if (permutation >= 0) {
          copy.getAtomWithIdx(atom->getIdx())
              ->setProp(common_properties::_chiralPermutation,
                        static_cast<unsigned int>(permutation));
        }
        changed += checkStep(step("cleanupChirality"), copy);
      }
    }
  }
  CHECK(changed > 0);
}

namespace {
//! Sets atom 1's chiral tag and permutation, runs ROMol's and RDMol's
//! cleanupChirality, and checks that both keep the tag only when keepTag is
//! true and leave the given permutation.
void checkCleanupChirality(const std::string &smiles, Atom::ChiralType tag,
                           unsigned int permutation, bool keepTag,
                           unsigned int expectedPermutation) {
  CAPTURE(smiles, tag, permutation);
  const auto mol = parse(smiles);
  REQUIRE(mol);
  auto *atom = mol->getAtomWithIdx(1);
  atom->setChiralTag(tag);
  atom->setProp(common_properties::_chiralPermutation, permutation);
  RDMol rdmol = toRDMol(*mol);

  RDKit::MolOps::cleanupChirality(*mol);
  CHECK(atom->getChiralTag() == (keepTag ? tag : Atom::CHI_UNSPECIFIED));
  CHECK(atom->getProp<unsigned int>(common_properties::_chiralPermutation) ==
        expectedPermutation);

  MolOps::cleanupChirality(rdmol);
  CHECK(rdmol.getAtom(1).getChiralTag() ==
        (keepTag ? static_cast<AtomEnums::ChiralType>(tag)
                 : AtomEnums::ChiralType::CHI_UNSPECIFIED));
  unsigned int v2Permutation = 0;
  CHECK(rdmol.getAtomPropIfPresent(common_properties::_chiralPermutation, 1,
                                   v2Permutation));
  CHECK(v2Permutation == expectedPermutation);
}
}  // namespace

// ROMol and RDMol share cleanupChirality's body, so comparing them cannot catch
// a change to it; these pin what it does.
TEST_CASE("cleanupChirality keeps tetrahedral tags only on sp3 atoms") {
  checkCleanupChirality("CC(F)(Cl)Br", Atom::CHI_TETRAHEDRAL_CW, 0, true, 0);
  checkCleanupChirality("C=C(F)Cl", Atom::CHI_TETRAHEDRAL_CW, 0, false, 0);
  checkCleanupChirality("C=C(F)Cl", Atom::CHI_TETRAHEDRAL, 1, false, 1);
}

TEST_CASE("cleanupChirality resets permutations above each tag's limit") {
  const auto [smiles, tag, limit] =
      GENERATE(table<std::string, Atom::ChiralType, unsigned int>(
          {{"CC(F)(Cl)Br", Atom::CHI_TETRAHEDRAL, 2},
           {"F[Pt](F)(F)F", Atom::CHI_SQUAREPLANAR, 3},
           {"F[Pt](F)(F)F", Atom::CHI_TRIGONALBIPYRAMIDAL, 20},
           {"F[Pt](F)(F)F", Atom::CHI_OCTAHEDRAL, 30}}));
  checkCleanupChirality(smiles, tag, limit, true, limit);
  checkCleanupChirality(smiles, tag, limit + 1, true, 0);
}

TEST_CASE("cleanupChirality keeps non-tetrahedral tags only at their degrees") {
  // Atom 1 has total degree 1, 2, 4, 5, 6, or 7.
  const auto [smiles, tag, keepTag] =
      GENERATE(table<std::string, Atom::ChiralType, bool>(
          {{"F[Pt]", Atom::CHI_SQUAREPLANAR, false},
           {"F[Pt]F", Atom::CHI_SQUAREPLANAR, true},
           {"F[Pt](F)(F)F", Atom::CHI_SQUAREPLANAR, true},
           {"F[As](F)(F)(F)F", Atom::CHI_SQUAREPLANAR, false},
           {"F[Pt]", Atom::CHI_TRIGONALBIPYRAMIDAL, false},
           {"F[Pt]F", Atom::CHI_TRIGONALBIPYRAMIDAL, true},
           {"F[As](F)(F)(F)F", Atom::CHI_TRIGONALBIPYRAMIDAL, true},
           {"F[S](F)(F)(F)(F)F", Atom::CHI_TRIGONALBIPYRAMIDAL, false},
           {"F[Pt]", Atom::CHI_OCTAHEDRAL, false},
           {"F[Pt]F", Atom::CHI_OCTAHEDRAL, true},
           {"F[S](F)(F)(F)(F)F", Atom::CHI_OCTAHEDRAL, true},
           {"F[Xe](F)(F)(F)(F)(F)F", Atom::CHI_OCTAHEDRAL, false}}));
  checkCleanupChirality(smiles, tag, 1, keepTag, 1);
}

TEST_CASE("Stereo group cleanup matches ROMol") {
  // Atom 1 is sp2 and atoms 3 and 17 sp3; bond 10-11 joins the two rings.
  auto mol = parse("C=C(F)[C@H](Cl)c1ccccc1-c1ccccc1[C@@H](F)Br");
  REQUIRE(mol);
  const Bond *biaryl = mol->getBondBetweenAtoms(10, 11);
  REQUIRE(biaryl);
  const unsigned int atropBond = biaryl->getIdx();
  const Bond *chain = mol->getBondBetweenAtoms(3, 5);
  REQUIRE(chain);
  const unsigned int plainBond = chain->getIdx();
  REQUIRE(setAtropisomer(*mol, atropBond, Bond::STEREOATROPCW));
  // Groups whose atoms all, partly, or never lose their tags, with bonds
  // that keep or lack atropisomer stereo, and groups with one or both atoms
  // of the atropisomer bond.
  addStereoGroup(*mol, StereoGroupType::STEREO_OR, {3}, {}, 1, 2);
  addStereoGroup(*mol, StereoGroupType::STEREO_AND, {1, 17}, {}, 3, 4);
  addStereoGroup(*mol, StereoGroupType::STEREO_AND, {1}, {}, 5, 6);
  addStereoGroup(*mol, StereoGroupType::STEREO_OR, {17}, {atropBond}, 7, 8);
  addStereoGroup(*mol, StereoGroupType::STEREO_OR, {3}, {plainBond}, 9, 10);
  addStereoGroup(*mol, StereoGroupType::STEREO_ABSOLUTE, {}, {atropBond}, 0,
                 0);
  addStereoGroup(*mol, StereoGroupType::STEREO_AND, {1}, {atropBond}, 11, 12);
  addStereoGroup(*mol, StereoGroupType::STEREO_AND, {10, 3}, {}, 13, 14);
  addStereoGroup(*mol, StereoGroupType::STEREO_OR, {10, 11, 3}, {}, 15, 16);

  SECTION("cleanupChirality, with a tetrahedral tag on an sp2 atom") {
    const auto tag =
        GENERATE(Atom::CHI_TETRAHEDRAL_CW, Atom::CHI_TETRAHEDRAL_CCW,
                 Atom::CHI_TETRAHEDRAL);
    CAPTURE(tag);
    mol->getAtomWithIdx(1)->setChiralTag(tag);
    CHECK(checkStep(step("cleanupChirality"), *mol));
  }
  SECTION("cleanupChirality, with no tag to remove") {
    // Groups keep their untagged atom 1 and their bond without atropisomer
    // stereo, since only a tag that goes sends them to cleanupStereoGroups.
    CHECK_FALSE(checkStep(step("cleanupChirality"), *mol));
  }
  SECTION("cleanupStereoGroups") {
    CHECK(checkStep(
        unpreparedStep(
            "cleanupStereoGroups",
            [](RWMol &m) { RDKit::Chirality::cleanupStereoGroups(m); },
            CALL(Chirality::cleanupStereoGroups)),
        *mol));
  }
  SECTION("a group added after cleanupStereoGroups") {
    RDMol rdmol = toRDMol(*mol);
    RWMol v1Mol = toRWMol(rdmol);
    RDKit::Chirality::cleanupStereoGroups(v1Mol);
    Chirality::cleanupStereoGroups(rdmol);
    addStereoGroup(v1Mol, StereoGroupType::STEREO_OR, {17}, {atropBond}, 17,
                   0);
    rdmol.getStereoGroups()->addGroup(StereoGroupType::STEREO_OR, {17},
                                      {atropBond}, 17);
    CHECK(describe(toRWMol(rdmol), true) == describe(v1Mol, true));
  }
  SECTION("cleanupStereoGroups keeps the IDs of groups that lose nothing") {
    // ROMol and RDMol share the body, so comparing them cannot catch a change
    // to it. Atom 1 has no tag, atoms 10 and 11 are aromatic, and bond 3-5 has
    // no atropisomer stereo: groups that lose them keep only their read IDs,
    // and groups left with no atoms go.
    RDMol rdmol = toRDMol(*mol);
    RDKit::Chirality::cleanupStereoGroups(*mol);
    Chirality::cleanupStereoGroups(rdmol);
    const std::vector<std::pair<unsigned int, unsigned int>> expected{
        {1, 2}, {3, 0}, {7, 8}, {9, 0}, {0, 0}, {13, 0}, {15, 0}};
    std::vector<std::pair<unsigned int, unsigned int>> v1Ids;
    for (const auto &group : mol->getStereoGroups()) {
      v1Ids.emplace_back(group.getReadId(), group.getWriteId());
    }
    CHECK(v1Ids == expected);
    const auto *groups = rdmol.getStereoGroups();
    REQUIRE(groups);
    std::vector<std::pair<unsigned int, unsigned int>> v2Ids;
    for (uint32_t groupIdx = 0; groupIdx < groups->getNumGroups();
         ++groupIdx) {
      v2Ids.emplace_back(groups->getReadID(groupIdx),
                         groups->getWriteID(groupIdx));
    }
    CHECK(v2Ids == expected);
  }
  SECTION("cleanupAtropisomerStereoGroups") {
    CHECK(checkStep(unpreparedStep(
                        "cleanupAtropisomerStereoGroups",
                        [](RWMol &m) {
                          RDKit::Atropisomers::cleanupAtropisomerStereoGroups(
                              m);
                        },
                        CALL(Atropisomers::cleanupAtropisomerStereoGroups)),
                    *mol));
  }
}

TEST_CASE("cleanupAtropisomers keeps atropisomer stereo between sp2 atoms") {
  // ROMol and RDMol share the body, so comparing them cannot catch a change to
  // it. The bonds run, from begin atom to end atom, sp2 to sp2, sp2 to sp3, and
  // sp3 to sp2.
  const auto [smiles, begin, end, keep] =
      GENERATE(table<std::string, unsigned int, unsigned int, bool>(
          {{"c1ccccc1-c1ccccc1", 5, 6, true},
           {"c1ccccc1C(C)(C)C", 5, 6, false},
           {"CC(C)(C)c1ccccc1", 1, 4, false}}));
  CAPTURE(smiles);
  auto mol = parse(smiles);
  REQUIRE(mol);
  const Bond *bond = mol->getBondBetweenAtoms(begin, end);
  REQUIRE(bond);
  REQUIRE(bond->getBeginAtomIdx() == begin);
  const unsigned int bondIdx = bond->getIdx();
  REQUIRE(setAtropisomer(*mol, bondIdx, Bond::STEREOATROPCW));
  RDMol rdmol = toRDMol(*mol);

  RDKit::MolOps::cleanupAtropisomers(*mol);
  MolOps::cleanupAtropisomers(rdmol);
  const auto expected = keep ? Bond::STEREOATROPCW : Bond::STEREONONE;
  CHECK(mol->getBondWithIdx(bondIdx)->getStereo() == expected);
  CHECK(rdmol.getBond(bondIdx).getStereo() ==
        static_cast<BondEnums::BondStereo>(expected));
}

TEST_CASE(
    "cleanupAtropisomers matches ROMol for each bond, hybridization, and "
    "ring") {
  // Bonds with an sp or sp3 end, and bonds between sp2 atoms outside rings
  // and in rings of 6, 7, and 8 atoms. Each molecule also has a biaryl bond
  // with atropisomer stereo, which stays when its atoms are sp2.
  const auto smiles = GENERATE(as<std::string>{}, "CC(C)C(C)C", "CC=CC=CC",
                               "CC#CC", "C1=CC=CC=C1C", "C1=CC=CC=CC1",
                               "C1=CC=CC=CC=C1");
  const auto hybridization =
      GENERATE(as<std::string>{}, "set", "unset", "unset on the first atom",
               "set on the first atom only");
  const auto rings =
      GENERATE(as<std::string>{}, "SSSR", "missing", "from fastFindRings");
  CAPTURE(smiles, hybridization, rings);
  const auto mol = parse(smiles + ".Cc1ccccc1-c1ccccc1C");
  REQUIRE(mol);
  const Bond *biaryl = nullptr;
  for (const auto bond : mol->bonds()) {
    if (bond->getBondType() == Bond::SINGLE &&
        bond->getBeginAtom()->getIsAromatic() &&
        bond->getEndAtom()->getIsAromatic() &&
        !mol->getRingInfo()->numBondRings(bond->getIdx())) {
      biaryl = bond;
    }
  }
  REQUIRE(biaryl);
  const unsigned int biarylIdx = biaryl->getIdx();
  int changed = 0;
  for (const auto bond : mol->bonds()) {
    for (const auto stereo : {Bond::STEREOATROPCW, Bond::STEREOATROPCCW}) {
      CAPTURE(bond->getIdx(), stereo);
      RWMol copy(*mol);
      REQUIRE(setAtropisomer(copy, biarylIdx, Bond::STEREOATROPCCW));
      if (!setAtropisomer(copy, bond->getIdx(), stereo)) {
        continue;
      }
      // Groups that hold an atom of the bond and another atom, an atom of the
      // biaryl bond, another atom alone, and the bond itself.
      const unsigned int begin = bond->getBeginAtomIdx();
      unsigned int other = 0;
      while (other == begin || other == bond->getEndAtomIdx()) {
        ++other;
      }
      addStereoGroup(copy, StereoGroupType::STEREO_OR, {begin, other}, {}, 1,
                     2);
      addStereoGroup(copy, StereoGroupType::STEREO_AND,
                     {copy.getBondWithIdx(biarylIdx)->getBeginAtomIdx()}, {},
                     3, 4);
      addStereoGroup(copy, StereoGroupType::STEREO_AND, {other}, {}, 5, 6);
      addStereoGroup(copy, StereoGroupType::STEREO_ABSOLUTE, {},
                     {bond->getIdx()}, 0, 0);
      if (hybridization != "set") {
        for (const auto atom : copy.atoms()) {
          const bool first = atom->getIdx() == 0;
          if ((hybridization == "unset") ||
              (hybridization == "unset on the first atom" && first) ||
              (hybridization == "set on the first atom only" && !first)) {
            atom->setHybridization(Atom::UNSPECIFIED);
          }
        }
      }
      if (rings == "missing") {
        copy.getRingInfo()->reset();
      } else if (rings == "from fastFindRings") {
        copy.getRingInfo()->reset();
        RDKit::MolOps::fastFindRings(copy);
      }
      changed += checkStep(step("cleanupAtropisomers"), copy);
    }
  }
  CHECK(changed > 0);
}

TEST_CASE(
    "cleanupAtropisomers matches ROMol on a molecule built atom by atom") {
  // Atropisomer bonds join the amide N 3 to a ring and two rings at atoms
  // 18 and 19. The amide N is sp2 only once conjugation is set, and nothing
  // has set the property cache, conjugation, hybridization, or rings.
  const auto parsed = parse("CC(=O)N(C)C1=CC=CC=C1C.CC1=CC=CC=C1C1=CC=CC=C1C");
  REQUIRE(parsed);
  RWMol mol;
  for (const auto atom : parsed->atoms()) {
    mol.addAtom(new Atom(atom->getAtomicNum()), false, true);
  }
  for (const auto bond : parsed->bonds()) {
    mol.addBond(bond->getBeginAtomIdx(), bond->getEndAtomIdx(),
                bond->getBondType());
  }
  REQUIRE(mol.needsUpdatePropertyCache());
  for (const auto &[begin, end] : {std::pair{3u, 5u}, std::pair{18u, 19u}}) {
    const Bond *bond = mol.getBondBetweenAtoms(begin, end);
    REQUIRE(bond);
    REQUIRE(setAtropisomer(mol, bond->getIdx(), Bond::STEREOATROPCW));
  }
  addStereoGroup(mol, StereoGroupType::STEREO_OR, {3, 18}, {}, 1, 2);
  checkStep(step("cleanupAtropisomers"), mol);
  // ROMol finds the rings and keeps both bonds' stereo.
  RWMol v1Mol(mol);
  RDKit::MolOps::cleanupAtropisomers(v1Mol);
  CHECK(v1Mol.getRingInfo()->isInitialized());
  for (const auto &[begin, end] : {std::pair{3u, 5u}, std::pair{18u, 19u}}) {
    CHECK(v1Mol.getBondBetweenAtoms(begin, end)->getStereo() ==
          Bond::STEREOATROPCW);
  }
}

TEST_CASE("sanitizeMol matches ROMol on molecules with ring information") {
  // The second ring closes only through dative bonds, which sanitizeMol's
  // ring finding leaves out.
  SmilesParserParams params;
  params.sanitize = false;
  std::unique_ptr<RWMol> mol(
      SmilesToMol("C1CCCCC1C1CN->[Cu]<-NC1", params));
  REQUIRE(mol);
  VECT_INT_VECT rings;
  SECTION("from fastFindRings") { RDKit::MolOps::fastFindRings(*mol); }
  SECTION("from findSSSR with dative bonds") {
    RDKit::MolOps::findSSSR(*mol, rings, true);
    CHECK(rings.size() == 2);
  }
  SECTION("from symmetrizeSSSR with dative bonds") {
    RDKit::MolOps::symmetrizeSSSR(*mol, rings, true);
    CHECK(rings.size() == 2);
  }
  REQUIRE(mol->getRingInfo()->isInitialized());
  checkStep(step("sanitizeMol"), *mol);
  RWMol v1Mol(*mol);
  RDKit::MolOps::sanitizeMol(v1Mol);
  CHECK(v1Mol.getRingInfo()->numRings() == 1);
}

TEST_CASE("sanitizeMol matches ROMol on atropisomer stereo it clears") {
  // Bond 1-3 has an sp3 end, so cleanupAtropisomers clears its stereo; the
  // biaryl bond 8-9 keeps its own.
  const auto parsed = parse("CC(F)c1ccccc1-c1ccccc1C");
  REQUIRE(parsed);
  RWMol mol(*parsed);
  for (const auto &[begin, end] : {std::pair{1u, 3u}, std::pair{8u, 9u}}) {
    const Bond *bond = mol.getBondBetweenAtoms(begin, end);
    REQUIRE(bond);
    REQUIRE(setAtropisomer(mol, bond->getIdx(), Bond::STEREOATROPCW));
  }
  RWMol v1Mol(mol);
  RDKit::MolOps::sanitizeMol(v1Mol);
  CHECK(v1Mol.getBondBetweenAtoms(1, 3)->getStereo() == Bond::STEREONONE);
  CHECK(v1Mol.getBondBetweenAtoms(8, 9)->getStereo() == Bond::STEREOATROPCW);
  for (const auto &step : sanitizationSteps()) {
    if (step.name.starts_with("sanitizeMol")) {
      DYNAMIC_SECTION(step.name) { checkStep(step, mol); }
    }
  }
}

namespace {

using RemoveHsParameters = RDKit::MolOps::RemoveHsParameters;

//! Parses as parse does, keeping the hydrogen atoms in the SMILES.
std::unique_ptr<RWMol> parseWithHs(const std::string &smiles) {
  SmilesParserParams params;
  params.removeHs = false;
  try {
    if (std::unique_ptr<RWMol> mol(SmilesToMol(smiles, params)); mol) {
      return mol;
    }
  } catch (const MolSanitizeException &) {
  }
  params.sanitize = false;
  return std::unique_ptr<RWMol>(SmilesToMol(smiles, params));
}

//! A step that runs ROMol's and RDMol's removeHs with \c ps.
SanitizationStep removeHsStep(std::string name, const RemoveHsParameters &ps,
                              bool sanitize) {
  return {std::move(name),
          [=](RWMol &mol) { RDKit::MolOps::removeHs(mol, ps, sanitize); },
          [=](RDMol &mol) { MolOps::removeHs(mol, ps, sanitize); },
          [](RWMol &) {},
          {},
          true};
}

//! removeHs with the default parameters and with each one flipped, and
//! removeAllHs, each with and without sanitization.
const std::vector<SanitizationStep> &removeHsSteps() {
  static const std::vector<SanitizationStep> steps = [] {
    const std::vector<std::pair<std::string, bool RemoveHsParameters::*>>
        fields = {
            {"removeDegreeZero", &RemoveHsParameters::removeDegreeZero},
            {"removeHigherDegrees", &RemoveHsParameters::removeHigherDegrees},
            {"removeOnlyHNeighbors",
             &RemoveHsParameters::removeOnlyHNeighbors},
            {"removeIsotopes", &RemoveHsParameters::removeIsotopes},
            {"removeAndTrackIsotopes",
             &RemoveHsParameters::removeAndTrackIsotopes},
            {"removeDummyNeighbors",
             &RemoveHsParameters::removeDummyNeighbors},
            {"removeDefiningBondStereo",
             &RemoveHsParameters::removeDefiningBondStereo},
            {"removeWithWedgedBond",
             &RemoveHsParameters::removeWithWedgedBond},
            {"removeWithQuery", &RemoveHsParameters::removeWithQuery},
            {"removeMapped", &RemoveHsParameters::removeMapped},
            {"removeInSGroups", &RemoveHsParameters::removeInSGroups},
            {"showWarnings", &RemoveHsParameters::showWarnings},
            {"removeNonimplicit", &RemoveHsParameters::removeNonimplicit},
            {"updateExplicitCount",
             &RemoveHsParameters::updateExplicitCount},
            {"removeHydrides", &RemoveHsParameters::removeHydrides},
            {"removeNontetrahedralNeighbors",
             &RemoveHsParameters::removeNontetrahedralNeighbors},
        };
    std::vector<SanitizationStep> res;
    for (const bool sanitize : {true, false}) {
      const std::string suffix = sanitize ? "" : " without sanitization";
      res.push_back(
          removeHsStep("removeHs" + suffix, RemoveHsParameters(), sanitize));
      for (const auto &[name, field] : fields) {
        RemoveHsParameters ps;
        ps.*field = !(ps.*field);
        res.push_back(removeHsStep("removeHs with " + name + " " +
                                       (ps.*field ? "true" : "false") + suffix,
                                   ps, sanitize));
      }
      res.push_back(
          {"removeAllHs" + suffix,
           [=](RWMol &mol) { RDKit::MolOps::removeAllHs(mol, sanitize); },
           [=](RDMol &mol) { MolOps::removeAllHs(mol, sanitize); },
           [](RWMol &) {},
           {},
           true});
    }
    return res;
  }();
  return steps;
}

//! SMILES with hydrogens in the graph for the removeHs branches.
const std::vector<std::string> &removeHsSmiles() {
  static const std::vector<std::string> smiles = {
      // No neighbors, two neighbors, and only hydrogen neighbors
      "[H]", "[H].C", "[2H]", "[CH3][H-][CH3]", "[BH2]1[H][BH2][H]1",
      "[H][H]", "[H][H].[H]C", "[2H][H]",
      // Isotopes, including stereocenters whose hydrogens differ only in
      // isotope
      "[2H]C([2H])([2H])C", "[2H]C([H])([H])[H]", "[2H][C@]([H])(F)Cl",
      "[3H][C@@]([2H])(F)Cl",
      // Map numbers
      "[H:1]C", "[2H:2]CC",
      // Dummy and non-tetrahedral neighbors
      "[H]*", "*[H]", "F[Pt@SP1]([H])(Cl)Br", "[H][As@TB1](F)(Cl)(Br)I",
      "[H][Co@OH1](F)(Cl)(Br)(I)N", "[H][Pt@SP3](F)(Cl)Br",
      // Hydrides
      "[H-].[Na+]", "[H-][B](F)(F)F", "[Li][H-]",
      // Hydrogens on double bonds with stereo
      "[H]/N=C/C", "[H]/N=C(/F)Cl", "[H]/C(F)=C/F", "F/C([H])=C/F",
      "[H]/C=C/[H]", "C/C([H])=N/O", "[H]/C(C)=C(/F)Cl",
      // Stereocenters that lose one or two hydrogens
      "[H][C@@](F)(Cl)Br", "[H][C@]1(F)CCC1", "F[C@@]([H])([H])Cl",
      "C[C@@H]([H])F", "[H][C@@]([H])([H])F",
      // Aromatic N and P, and atoms outside their default valence
      "[H]n1cccc1", "[H]p1cccc1", "[H]c1ccccc1", "[H][c-]1cccc1",
      "[H][c+]1cccccc1", "[H]S(=O)(=O)C", "[H]S([H])(=O)=O",
      "[H]P(=O)(O)O", "[H]P([H])(=O)O", "[H]I(=O)=O", "[H][N+](C)(C)C",
      "[H]S(F)(F)(F)F",
      // A directed bond to a hydrogen whose direction moves to another bond
      // from the same atom, and is flipped
      "F/C=C(/[H])Cl",
      // Stereo groups
      "[H][C@@](F)(Cl)C[C@H](F)Cl |o1:1,5|",
      "[H][C@@](F)(Cl)C([H])([H])[C@H](F)Cl |&1:1,7|"};
  return smiles;
}

//! Mol blocks with coordinates, a wedged or wavy bond to a hydrogen, and
//! hydrogens that set double-bond stereo.
const std::vector<std::string> &removeHsMolBlocks() {
  static const std::vector<std::string> blocks = {
      R"MOL(
  wedged hydrogen on a stereocenter

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.5000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990   -0.7500    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
   -1.2990   -0.7500    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
    0.5000   -0.2000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  1
M  END
)MOL",
      R"MOL(
  wavy bond to a hydrogen

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500    1.2990    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500   -1.2990    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  4
M  END
)MOL",
      R"MOL(
  hydrogens on a double bond with stereo

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500    1.2990    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500   -1.2990    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.2500   -1.2990    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
    2.2500    1.2990    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  1  3  1  0
  1  4  1  0
  2  5  1  0
  2  6  1  0
M  END
)MOL",
      R"MOL(
  imine hydrogen that sets double-bond stereo

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500    1.2990    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.2500    1.2990    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
    2.2500   -1.2990    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  1  3  1  0
  2  4  1  0
  2  5  1  0
M  END
)MOL"};
  return blocks;
}

//! A bond, by its atoms, and the direction to give it.
struct BondDirection {
  unsigned int begin;
  unsigned int end;
  Bond::BondDir dir;
};

//! Returns parseWithHs(smiles), with each bond in \c directions given its
//! direction.
RWMol withBondDirs(const std::string &smiles,
                   const std::vector<BondDirection> &directions) {
  const auto parsed = parseWithHs(smiles);
  REQUIRE(parsed);
  RWMol mol(*parsed);
  for (const auto &direction : directions) {
    Bond *bond = mol.getBondBetweenAtoms(direction.begin, direction.end);
    REQUIRE(bond);
    bond->setBondDir(direction.dir);
  }
  return mol;
}

//! Returns parseWithHs(smiles), with its bond between \c begin and \c end
//! given direction \c dir.
RWMol withBondDir(const std::string &smiles, unsigned int begin,
                  unsigned int end, Bond::BondDir dir) {
  return withBondDirs(smiles, {{begin, end, dir}});
}

//! Returns parseWithHs(smiles), with atom \c atomIdx given \c tag. A bare
//! atom in SMILES has a computed count, which a bracket atom with a chiral tag
//! cannot.
RWMol withChiralTag(const std::string &smiles, unsigned int atomIdx,
                    Atom::ChiralType tag) {
  const auto parsed = parseWithHs(smiles);
  REQUIRE(parsed);
  RWMol mol(*parsed);
  mol.getAtomWithIdx(atomIdx)->setChiralTag(tag);
  return mol;
}

//! Returns parseWithHs(smiles), with atom \c atomIdx given a computed count,
//! which a charged atom in SMILES cannot have.
RWMol withComputedCount(const std::string &smiles, unsigned int atomIdx) {
  const auto parsed = parseWithHs(smiles);
  REQUIRE(parsed);
  RWMol mol(*parsed);
  mol.getAtomWithIdx(atomIdx)->setNoImplicit(false);
  mol.updatePropertyCache(false);
  return mol;
}

//! Returns parseWithHs(smiles), with bond \c bondIdx given stereo atoms
//! \c first and \c second and stereo \c stereo.
RWMol withBondStereo(const std::string &smiles, unsigned int bondIdx,
                     unsigned int first, unsigned int second,
                     Bond::BondStereo stereo) {
  const auto parsed = parseWithHs(smiles);
  REQUIRE(parsed);
  RWMol mol(*parsed);
  Bond *bond = mol.getBondWithIdx(bondIdx);
  bond->setStereoAtoms(first, second);
  bond->setStereo(stereo);
  return mol;
}

//! Returns parseWithHs(smiles), with atom \c atomIdx given a stale
//! _isotopicHs entry, which removeHs with removeAndTrackIsotopes clears
//! before it records the isotopes of the hydrogens it removes.
RWMol withIsotopicHs(const std::string &smiles, unsigned int atomIdx) {
  const auto parsed = parseWithHs(smiles);
  REQUIRE(parsed);
  RWMol mol(*parsed);
  mol.getAtomWithIdx(atomIdx)->setProp(common_properties::_isotopicHs,
                                       std::vector<unsigned int>{3});
  return mol;
}

//! A substance group's members, for withSubstanceGroup.
struct GroupMembers {
  std::string type;
  std::vector<unsigned int> atoms = {};
  std::vector<unsigned int> parentAtoms = {};
  std::vector<unsigned int> bonds = {};
  std::vector<std::pair<unsigned int, int>> attachPoints = {};
  std::vector<unsigned int> cstates = {};
};

//! Returns parseWithHs(smiles) with a substance group of \c members.
RWMol withSubstanceGroup(const std::string &smiles,
                         const GroupMembers &members) {
  const auto parsed = parseWithHs(smiles);
  REQUIRE(parsed);
  RWMol mol(*parsed);
  SubstanceGroup group(&mol, members.type);
  for (const auto atomIdx : members.atoms) {
    group.addAtomWithIdx(atomIdx);
  }
  for (const auto atomIdx : members.parentAtoms) {
    group.addParentAtomWithIdx(atomIdx);
  }
  for (const auto bondIdx : members.bonds) {
    group.addBondWithIdx(bondIdx);
  }
  for (const auto &[atomIdx, leavingIdx] : members.attachPoints) {
    group.addAttachPoint(atomIdx, leavingIdx, "1");
  }
  for (const auto bondIdx : members.cstates) {
    group.addCState(bondIdx, RDGeom::Point3D(1, 0, 0));
  }
  addSubstanceGroup(mol, group);
  return mol;
}

//! Molecules with hydrogens in the graph for the removeHs branches, with a
//! label for each: removeHsSmiles, removeHsMolBlocks, and molecules edited to
//! reach the branches neither can. The conversions do not carry queries, so
//! a hydrogen query has a test of its own.
const std::vector<std::pair<std::string, RWMol>> &removeHsMolecules() {
  static const std::vector<std::pair<std::string, RWMol>> molecules = [] {
    std::vector<std::pair<std::string, RWMol>> res;
    for (const auto &smiles : removeHsSmiles()) {
      const auto mol = parseWithHs(smiles);
      REQUIRE(mol);
      res.emplace_back(smiles, *mol);
    }
    for (const auto &block : removeHsMolBlocks()) {
      v2::FileParsers::MolFileParserParams params;
      params.removeHs = false;
      const auto mol = v2::FileParsers::MolFromMolBlock(block, params);
      REQUIRE(mol);
      res.emplace_back(block.substr(0, block.find('\n', 1)), *mol);
    }

    res.emplace_back("wedged bond to a hydrogen",
                     withBondDir("[H][C@@](F)(Cl)Br", 1, 0,
                                 Bond::BondDir::BEGINWEDGE));
    res.emplace_back("dashed bond to a hydrogen",
                     withBondDir("[H][C@@](F)(Cl)Br", 1, 0,
                                 Bond::BondDir::BEGINDASH));
    res.emplace_back("wavy bond from a heavy atom",
                     withBondDir("FC(Cl)[H]", 1, 3, Bond::BondDir::UNKNOWN));
    res.emplace_back("wavy bond from a hydrogen",
                     withBondDir("[H]C(F)Cl", 0, 1, Bond::BondDir::UNKNOWN));
    res.emplace_back(
        "directed bond to a hydrogen beside another directed bond",
        withBondDirs("[H]C(F)Cl", {{0, 1, Bond::BondDir::ENDUPRIGHT},
                                   {1, 2, Bond::BondDir::ENDUPRIGHT}}));
    res.emplace_back("directed bond to a hydrogen on an imine without stereo",
                     withBondDir("[H]N=CC", 0, 1, Bond::BondDir::ENDUPRIGHT));

    for (const auto &smiles :
         {"FC(Cl)(Br)[H]", "FC(Cl)([H])[H]", "FC([H])([H])[H]",
          "FC(Cl)([2H])[H]", "FC(Cl)([2H])[2H]", "FC([2H])([H])[H]"}) {
      res.emplace_back(std::string(smiles) + " with a computed count",
                       withChiralTag(smiles, 1,
                                     Atom::ChiralType::CHI_TETRAHEDRAL_CW));
    }

    // A hydrogen that is a stereo atom of a bond. In [H]C(F)=CF bond 2 is
    // the double bond, between atoms 1 and 3; in FC=C(F)[H] it is bond 1,
    // between atoms 1 and 2; in [H]C(=CF)F it is bond 1, and the double-bond
    // partner precedes the other neighbor; in [H]N=CC it is bond 1, at an
    // atom with no other neighbor; in [H]C(F)CF bond 2 is single.
    const std::vector<std::tuple<std::string, std::string, unsigned int,
                                 unsigned int, unsigned int, Bond::BondStereo>>
        stereoAtoms = {
            {"hydrogen first stereo atom of a trans bond", "[H]C(F)=CF", 2, 0,
             4, Bond::BondStereo::STEREOTRANS},
            {"hydrogen first stereo atom of a cis bond", "[H]C(F)=CF", 2, 0, 4,
             Bond::BondStereo::STEREOCIS},
            {"hydrogen first stereo atom of an E bond", "[H]C(F)=CF", 2, 0, 4,
             Bond::BondStereo::STEREOE},
            {"hydrogen stereo atom of an any bond", "[H]C(F)=CF", 2, 0, 4,
             Bond::BondStereo::STEREOANY},
            {"hydrogen second stereo atom of a trans bond", "FC=C(F)[H]", 1, 0,
             4, Bond::BondStereo::STEREOTRANS},
            {"hydrogen stereo atom beside the double-bond partner",
             "[H]C(=CF)F", 1, 0, 3, Bond::BondStereo::STEREOCIS},
            {"hydrogen stereo atom of a single bond", "[H]C(F)CF", 2, 0, 4,
             Bond::BondStereo::STEREOATROPCW},
            {"hydrogen stereo atom on a directed bond", "[H]/C(F)=C/F", 2, 0,
             4, Bond::BondStereo::STEREOTRANS},
            {"hydrogen stereo atom of an imine without directions", "[H]N=CC",
             1, 0, 3, Bond::BondStereo::STEREOTRANS},
        };
    for (const auto &[label, smiles, bondIdx, first, second, stereo] :
         stereoAtoms) {
      res.emplace_back(label,
                       withBondStereo(smiles, bondIdx, first, second, stereo));
    }

    res.emplace_back("stale isotopic hydrogens", withIsotopicHs("CC[H]", 0));

    // Computed counts on atoms that keep a removed hydrogen for one reason
    // only: aromatic carbons in valence 3 for may_need_extra_H, and aromatic
    // N and P in valence 4 for their element.
    for (const auto &smiles : {"[H][c-]1cccc1", "[H][c+]1cccccc1",
                               "[H][n+]1ccccc1", "[H][p+]1ccccc1"}) {
      res.emplace_back(std::string(smiles) + " with a computed count",
                       withComputedCount(smiles, 1));
    }
    // A lone hydrogen with a computed count and no radical has an implicit
    // hydrogen.
    RWMol loneHydrogen = withComputedCount("[H]", 0);
    loneHydrogen.getAtomWithIdx(0)->setNumRadicalElectrons(0);
    loneHydrogen.updatePropertyCache(false);
    res.emplace_back("[H] with a computed count", loneHydrogen);

    // Atoms 0 C, 1 C, 2 H, 3 H, 4 O, 5 H; bonds 0 C-C, 1 C-H2, 2 C-H3,
    // 3 C-O, 4 O-H5.
    const std::vector<std::pair<std::string, GroupMembers>> groups = {
        {"hydrogens in a substance group",
         {.type = "SRU", .atoms = {1, 2, 3}}},
        {"substance group of hydrogens only", {.type = "DAT", .atoms = {5}}},
        {"substance group with hydrogen parent atoms",
         {.type = "SRU", .atoms = {1, 2, 3}, .parentAtoms = {2, 3}}},
        {"substance group of hydrogen parent atoms only",
         {.type = "SRU", .atoms = {2, 3}, .parentAtoms = {2, 3}}},
        {"substance group crossing a bond to a hydrogen",
         {.type = "SUP", .atoms = {4}, .bonds = {4}}},
        {"hydrogen attach point",
         {.type = "SUP", .atoms = {0, 1, 2}, .attachPoints = {{2, -1}}}},
        {"hydrogen leaving atom",
         {.type = "SUP", .atoms = {0, 1}, .attachPoints = {{1, 3}}}},
        {"cstate on a bond to a hydrogen",
         {.type = "SUP", .atoms = {1}, .bonds = {2}, .cstates = {2}}},
    };
    for (const auto &[label, members] : groups) {
      res.emplace_back(label, withSubstanceGroup("CC([H])([H])O[H]", members));
    }

    const auto conformers = parseWithHs("[H]C([H])([H])O[H]");
    REQUIRE(conformers);
    RWMol conformerMol(*conformers);
    for (const int sign : {1, -1}) {
      auto conf = new Conformer(conformerMol.getNumAtoms());
      for (unsigned int atomIdx = 0; atomIdx < conformerMol.getNumAtoms();
           ++atomIdx) {
        conf->setAtomPos(atomIdx,
                         RDGeom::Point3D(sign * atomIdx, 2.0 * atomIdx, 0.5));
      }
      conformerMol.addConformer(conf, true);
    }
    res.emplace_back("two conformers", conformerMol);

    // Hydrogens interleaved with the heavy atoms (addHs puts them at the end),
    // so that removed hydrogens and kept atoms alternate.
    const auto stereo = parse("C/C=C/[C@H](N)[C@@H](O)C(=O)N[C@@H](C)C(=O)O");
    REQUIRE(stereo);
    RDKit::MolOps::addHs(*stereo);
    std::vector<unsigned int> heavyAtoms;
    std::vector<unsigned int> hydrogens;
    for (const auto atom : stereo->atoms()) {
      (atom->getAtomicNum() == 1 ? hydrogens : heavyAtoms)
          .push_back(atom->getIdx());
    }
    std::vector<unsigned int> order;
    for (std::size_t i = 0; i < std::max(heavyAtoms.size(), hydrogens.size());
         ++i) {
      if (i < heavyAtoms.size()) {
        order.push_back(heavyAtoms[i]);
      }
      if (i < hydrogens.size()) {
        order.push_back(hydrogens[i]);
      }
    }
    const std::unique_ptr<ROMol> interleaved(
        RDKit::MolOps::renumberAtoms(*stereo, order));
    res.emplace_back("hydrogens among the heavy atoms", RWMol(*interleaved));
    return res;
  }();
  return molecules;
}

//! Returns parse(smiles) with ROMol's addHs, or null if addHs throws. Molecules
//! with conformers get coordinates for the hydrogens.
std::unique_ptr<RWMol> withHydrogens(const std::string &smiles) {
  auto mol = parse(smiles);
  REQUIRE(mol);
  mol->updatePropertyCache(false);
  RDKit::MolOps::AddHsParameters params;
  params.addCoords = mol->getNumConformers() > 0;
  try {
    RDKit::MolOps::addHs(*mol, params);
  } catch (const std::exception &) {
    return nullptr;
  }
  return mol;
}

}  // namespace

TEST_CASE("removeHs matches ROMol on its branch examples") {
  for (const auto &step : removeHsSteps()) {
    DYNAMIC_SECTION(step.name) {
      int changed = 0;
      for (const auto &[label, mol] : removeHsMolecules()) {
        INFO(label);
        changed += checkStep(step, mol);
      }
      CHECK(changed > 0);
    }
  }
}

TEST_CASE("removeHs matches ROMol on the corpus and ring examples") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  for (const auto &step : removeHsSteps()) {
    DYNAMIC_SECTION(step.name) {
      for (const auto &s : smiles) {
        INFO(s);
        const auto parsed = parseWithHs(s);
        REQUIRE(parsed);
        checkStep(step, *parsed);
        if (const auto mol = withHydrogens(s); mol) {
          checkStep(step, *mol);
        }
      }
    }
  }
}

namespace {

//! Checks each removeHs step on the molecules of the named benchmark sets.
void checkRemoveHsOn(const std::vector<std::string> &sets) {
  const auto molecules = benchSmiles(sets);
  for (const auto &step : removeHsSteps()) {
    DYNAMIC_SECTION(step.name) {
      for (const auto &[smiles, label] : molecules) {
        INFO(label);
        if (const auto mol = withHydrogens(smiles); mol) {
          checkStep(step, *mol);
        }
      }
    }
  }
}

}  // namespace

// Split by group of benchmark sets, as the sanitization test cases are.
TEST_CASE("removeHs matches ROMol on the ring benchmark sets") {
  checkRemoveHsOn(ringBenchSets());
}

TEST_CASE("removeHs matches ROMol on the size benchmark sets") {
  checkRemoveHsOn(sizeBenchSets());
}

TEST_CASE("removeHs matches ROMol on the chemistry benchmark sets") {
  checkRemoveHsOn(chemistryBenchSets());
}

TEST_CASE("removeHs matches ROMol on an empty molecule") {
  for (const auto &step : removeHsSteps()) {
    DYNAMIC_SECTION(step.name) { checkStep(step, RWMol()); }
  }
}

TEST_CASE("removeHs treats a hydrogen query as ROMol does") {
  // removeHs without removeWithQuery keeps the query; removeAllHs removes it.
  const std::string removal = GENERATE(as<std::string>{}, "removeHs",
                                       "removeHs with removeWithQuery",
                                       "removeAllHs");
  CAPTURE(removal);
  const auto parsed = parseWithHs("[H]C");
  REQUIRE(parsed);
  RWMol mol(*parsed);
  RDMol rdmol = toRDMol(mol);
  QueryAtom queryAtom(1);
  mol.replaceAtom(0, &queryAtom);
  auto rdQuery = std::make_unique<RDMol::QUERYATOM_QUERY>();
  rdQuery->setDescription("AtomAtomicNum");
  rdmol.setAtomQuery(0, std::move(rdQuery));
  if (removal == "removeAllHs") {
    RDKit::MolOps::removeAllHs(mol);
    MolOps::removeAllHs(rdmol);
  } else {
    RemoveHsParameters ps;
    ps.removeWithQuery = removal == "removeHs with removeWithQuery";
    RDKit::MolOps::removeHs(mol, ps);
    MolOps::removeHs(rdmol, ps);
  }
  REQUIRE(mol.getNumAtoms() == (removal == "removeHs" ? 2 : 1));
  CHECK(rdmol.getNumAtoms() == mol.getNumAtoms());
  const unsigned int carbon = mol.getNumAtoms() - 1;
  rdmol.updatePropertyCache(false);
  CHECK(rdmol.getAtomNumHs(carbon, AtomEnums::NeighborType::IMPLICIT) ==
        mol.getAtomWithIdx(carbon)->getTotalNumHs());
}

TEST_CASE("removeHs rejects a molecule with a batch edit in progress") {
  const auto parsed = parseWithHs("[H]C([H])([H])O[H]");
  REQUIRE(parsed);
  RDMol rdmol = toRDMol(*parsed);
  const unsigned int numAtoms = rdmol.getNumAtoms();
  rdmol.beginBatchEdit();
  REQUIRE(rdmol.isInBatchEdit());
  const auto inBatchEdit = Catch::Matchers::Message(
      "Hs can't be removed from a molecule with a batch edit in progress");
  CHECK_THROWS_MATCHES(MolOps::removeHs(rdmol), ValueErrorException,
                       inBatchEdit);
  CHECK_THROWS_MATCHES(MolOps::removeAllHs(rdmol), ValueErrorException,
                       inBatchEdit);
  CHECK(rdmol.isInBatchEdit());
  CHECK(rdmol.getNumAtoms() == numAtoms);

  rdmol.commitBatchEdit();
  CHECK_FALSE(rdmol.isInBatchEdit());
  MolOps::removeHs(rdmol);
  CHECK(rdmol.getNumAtoms() == 2);
}

TEST_CASE("removeHs keeps a substance group without its hydrogens") {
  // Atoms 0 C, 1 C, 2 H, 3 H, 4 O, 5 H. Each group keeps carbon 1 and loses
  // the hydrogens, which renumbers the oxygen to 2.
  RemoveHsParameters ps;
  ps.removeInSGroups = true;
  SECTION("atoms") {
    RDMol rdmol = toRDMol(withSubstanceGroup(
        "CC([H])([H])O[H]", {.type = "SRU", .atoms = {1, 2, 3, 4}}));
    MolOps::removeHs(rdmol, ps);
    CHECK(rdmol.getNumAtoms() == 3);
    REQUIRE(rdmol.getSubstanceGroups().size() == 1);
    CHECK(rdmol.getSubstanceGroups()[0].getAtoms() ==
          std::vector<unsigned int>{1, 2});
  }
  SECTION("leaving atom") {
    RDMol rdmol = toRDMol(withSubstanceGroup(
        "CC([H])([H])O[H]",
        {.type = "SUP", .atoms = {0, 1, 4}, .attachPoints = {{1, 3}}}));
    MolOps::removeHs(rdmol, ps);
    CHECK(rdmol.getNumAtoms() == 3);
    REQUIRE(rdmol.getSubstanceGroups().size() == 1);
    const auto &group = rdmol.getSubstanceGroups()[0];
    CHECK(group.getAtoms() == std::vector<unsigned int>{0, 1, 2});
    REQUIRE(group.getAttachPoints().size() == 1);
    CHECK(group.getAttachPoints()[0].aIdx == 1);
    CHECK(group.getAttachPoints()[0].lvIdx == -1);
  }
}

namespace {

using AddHsParameters = RDKit::MolOps::AddHsParameters;

//! A step that runs ROMol's and RDMol's addHs with \c ps on every atom, or
//! with \c everyOther on those with an even index.
SanitizationStep addHsStep(std::string name, const AddHsParameters &ps,
                           bool everyOther = false) {
  const auto atoms = [everyOther](unsigned int numAtoms) {
    std::vector<unsigned int> res;
    for (unsigned int atomIdx = 0; atomIdx < numAtoms; ++atomIdx) {
      if (!everyOther || atomIdx % 2 == 0) {
        res.push_back(atomIdx);
      }
    }
    return res;
  };
  return {std::move(name),
          [=](RWMol &mol) {
            const auto onlyOnAtoms = atoms(mol.getNumAtoms());
            RDKit::MolOps::addHs(mol, ps, everyOther ? &onlyOnAtoms : nullptr);
          },
          [=](RDMol &mol) {
            const auto onlyOnAtoms = atoms(mol.getNumAtoms());
            MolOps::addHs(mol, ps, everyOther ? &onlyOnAtoms : nullptr);
          },
          [](RWMol &) {},
          {},
          false,
          false};
}

//! addHs with the default parameters, with each one set, and on some atoms.
const std::vector<SanitizationStep> &addHsSteps() {
  static const std::vector<SanitizationStep> steps = {
      addHsStep("addHs", {}),
      addHsStep("addHs with explicitOnly", {.explicitOnly = true}),
      addHsStep("addHs with addCoords", {.addCoords = true}),
      addHsStep("addHs with addResidueInfo", {.addResidueInfo = true}),
      addHsStep("addHs with skipQueries", {.skipQueries = true}),
      addHsStep("addHs on every other atom", {}, true),
      addHsStep("addHs on every other atom with the other parameters",
                {.explicitOnly = true,
                 .addCoords = true,
                 .addResidueInfo = true,
                 .skipQueries = true},
                true),
      {"setTerminalAtomCoords",
       [](RWMol &mol) {
         for (const auto atom : mol.atoms()) {
           if (atom->getDegree() == 1) {
             const auto neighbor = *mol.atomNeighbors(atom).begin();
             RDKit::MolOps::setTerminalAtomCoords(mol, atom->getIdx(),
                                                  neighbor->getIdx());
           }
         }
       },
       [](RDMol &mol) {
         for (const auto atom : Shared::MolHandle(mol).atoms()) {
           if (atom.getDegree() == 1) {
             MolOps::setTerminalAtomCoords(mol, atom.getIdx(),
                                           atom.neighborDescriptors()[0]);
           }
         }
       },
       [](RWMol &) {},
       {}},
  };
  return steps;
}

//! Returns \c mol with one conformer for each of \c ids, in 3D or 2D, and its
//! atoms at the positions that \c position returns.
RWMol withConformers(
    const ROMol &mol, bool is3D, const std::vector<unsigned int> &ids,
    const std::function<RDGeom::Point3D(unsigned int)> &position) {
  RWMol res(mol);
  for (const auto id : ids) {
    auto conf = std::make_unique<Conformer>(res.getNumAtoms());
    conf->set3D(is3D);
    conf->setId(id);
    for (unsigned int atomIdx = 0; atomIdx < res.getNumAtoms(); ++atomIdx) {
      conf->setAtomPos(atomIdx, position(atomIdx));
    }
    res.addConformer(conf.release(), false);
  }
  return res;
}

//! Returns copies of \c mol with conformers that reach the branches of
//! setTerminalAtomCoords. The first has conformers in general positions, of
//! which two share an ID. In the others, atoms coincide or neighbors are
//! opposite each other, for which addHs can throw.
std::vector<RWMol> conformerMolecules(const ROMol &mol) {
  using RDGeom::Point3D;
  std::mt19937 generator(42);
  const auto next = [&generator] {
    return static_cast<double>(generator() % 10000) / 2500. - 2.;
  };
  const auto lattice = [&generator](unsigned int size) {
    return static_cast<double>(generator() % size);
  };
  RWMol bare(mol);
  bare.clearConformers();
  RWMol general = withConformers(bare, true, {0, 0}, [&](unsigned int) {
    return Point3D(next(), next(), next());
  });
  general = withConformers(general, false, {1}, [&](unsigned int) {
    return Point3D(next(), next(), 0.);
  });
  general = withConformers(general, true, {2}, [&](unsigned int) {
    return Point3D(next(), next(), 0.);
  });
  std::vector<RWMol> res = {general};
  res.push_back(withConformers(bare, true, {0}, [](unsigned int atomIdx) {
    return Point3D(1.5 * atomIdx, 0., 0.);
  }));
  res.push_back(withConformers(bare, false, {0}, [](unsigned int atomIdx) {
    return Point3D(0., 1.5 * atomIdx, 0.);
  }));
  res.push_back(withConformers(bare, true, {0}, [](unsigned int atomIdx) {
    return Point3D(1.5 * (atomIdx / 2), 0., 0.);
  }));
  for (int i = 0; i < 3; ++i) {
    res.push_back(withConformers(bare, true, {0}, [&](unsigned int) {
      return Point3D(lattice(3), lattice(3), lattice(2));
    }));
    res.push_back(withConformers(bare, false, {0}, [&](unsigned int) {
      return Point3D(lattice(3), lattice(3), 0.);
    }));
  }
  return res;
}

//! Molecules for the addHs branches, each with a label for test output.
const std::vector<std::pair<std::string, RWMol>> &addHsMolecules() {
  static const std::vector<std::pair<std::string, RWMol>> molecules = [] {
    std::vector<std::pair<std::string, RWMol>> res;
    for (const std::string smiles : {"C",
                                     "CC",
                                     "C=C",
                                     "C#C",
                                     "C=CC",
                                     "C=C=C",
                                     "CC=O",
                                     "c1ccccc1",
                                     "c1cc[nH]c1",
                                     "N",
                                     "NC",
                                     "O",
                                     "OC=C",
                                     "CNC",
                                     "CC(C)C",
                                     "C1CC1",
                                     "C[C@H](F)Cl",
                                     "C[C@@H](F)Cl",
                                     "F[C@H](Cl)[C@@H](F)Br",
                                     "F/C=C/F",
                                     "B",
                                     "[BH4-]",
                                     "[NH4+]",
                                     "[CH3]",
                                     "[CH2]C",
                                     "[H]",
                                     "[H][H]",
                                     "[2H]C",
                                     "[13CH4]",
                                     "[SiH3]C",
                                     "CS(C)(=O)=O",
                                     "[SH3]C",
                                     "[PH3](F)F",
                                     "[PH2](F)(F)F",
                                     "[SH2](F)(F)(F)F",
                                     "[PtH](F)(Cl)Br",
                                     "[FeH2]",
                                     "[ClH2+]",
                                     "*",
                                     "[*H]",
                                     "[*H2]C",
                                     "C.[OH2].[NaH]",
                                     "C[C@H](F)Cl |&1:1|",
                                     "OC[C@@H](O)C(=O)N[C@@H](C)C(=O)O"}) {
      const auto parsed = parseWithHs(smiles);
      REQUIRE(parsed);
      res.emplace_back(smiles, *parsed);
      for (const auto &mol : conformerMolecules(*parsed)) {
        res.emplace_back(smiles + " with conformers", mol);
      }
    }
    for (const auto &[label, mol] : removeHsMolecules()) {
      res.emplace_back(label, mol);
    }
    for (const std::string smarts : {"C[#6]C", "C~CC", "[C,N]C", "CC"}) {
      RWMol mol(*std::unique_ptr<RWMol>(SmartsToMol(smarts)));
      for (const auto atom : mol.atoms()) {
        atom->setNoImplicit(false);
      }
      mol.updatePropertyCache(false);
      res.emplace_back("SMARTS " + smarts, mol);
    }

    // Isotopes that removeHs recorded, all of them or more than the atom has
    // hydrogens for.
    for (const std::vector<unsigned int> &isotopes :
         {std::vector<unsigned int>{2}, {2, 3, 2}, {2, 2, 2, 2, 3}}) {
      for (const std::string smiles : {"CC", "[CH3]C"}) {
        RWMol mol(*parseWithHs(smiles));
        mol.getAtomWithIdx(0)->setProp(common_properties::_isotopicHs,
                                       isotopes);
        res.emplace_back(smiles + " with " + std::to_string(isotopes.size()) +
                             " isotopic hydrogens",
                         mol);
      }
    }

    // Residues: two in one chain, one in another, one that is a heteroatom,
    // and atoms with no residue or with other monomer information.
    RWMol residues(*parseWithHs("NCC(=O)NCC(=O)O.CCCCCCCC.O.CO"));
    for (const auto atom : residues.atoms()) {
      const unsigned int atomIdx = atom->getIdx();
      if (atomIdx < 18) {
        atom->setMonomerInfo(new AtomPDBResidueInfo(
            " C" + std::to_string(atomIdx), 10 + atomIdx, "",
            atomIdx < 9 ? "GLY" : "UNK", atomIdx < 4 ? 1 : 2,
            atomIdx < 9 ? "A" : "B", "", 1.0, 0.0, atomIdx == 17));
      }
    }
    residues.getAtomWithIdx(18)->setMonomerInfo(
        new AtomMonomerInfo(AtomMonomerInfo::OTHER, "other"));
    res.emplace_back("residues", residues);
    RWMol longResidue(
        *parseWithHs("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"));
    for (const auto atom : longResidue.atoms()) {
      atom->setMonomerInfo(new AtomPDBResidueInfo(" C  ", 0, "", "UNK", 1));
    }
    res.emplace_back("residue with over 99 hydrogens", longResidue);
    return res;
  }();
  return molecules;
}

}  // namespace

TEST_CASE("addHs matches ROMol on its branch examples") {
  for (const auto &step : addHsSteps()) {
    DYNAMIC_SECTION(step.name) {
      int changed = 0;
      for (const auto &[label, mol] : addHsMolecules()) {
        INFO(label);
        changed += checkStep(step, mol);
      }
      CHECK(changed > 0);
    }
  }
}

namespace {

//! Checks each addHs step on the molecules, without and with conformers.
void checkAddHs(const std::vector<std::string> &smiles) {
  for (const auto &step : addHsSteps()) {
    DYNAMIC_SECTION(step.name) {
      for (const auto &s : smiles) {
        INFO(s);
        const auto parsed = parse(s);
        REQUIRE(parsed);
        parsed->updatePropertyCache(false);
        checkStep(step, *parsed);
        checkStep(step, conformerMolecules(*parsed)[0]);
      }
    }
  }
}

//! Checks each addHs step on the molecules of the named benchmark sets.
void checkAddHsOnBenchSets(const std::vector<std::string> &sets) {
  std::vector<std::string> smiles;
  for (const auto &[benchmark, label] : benchSmiles(sets)) {
    smiles.push_back(benchmark);
  }
  checkAddHs(smiles);
}

}  // namespace

TEST_CASE("addHs matches ROMol on the corpus and ring examples") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  smiles.insert(smiles.end(), sanitizationSmiles().begin(),
                sanitizationSmiles().end());
  checkAddHs(smiles);
}

// Split by group of benchmark sets, as the sanitization test cases are.
TEST_CASE("addHs matches ROMol on the ring benchmark sets") {
  checkAddHsOnBenchSets(ringBenchSets());
}

TEST_CASE("addHs matches ROMol on the size benchmark sets") {
  checkAddHsOnBenchSets(sizeBenchSets());
}

TEST_CASE("addHs matches ROMol on the chemistry benchmark sets") {
  checkAddHsOnBenchSets(chemistryBenchSets());
}

TEST_CASE("addHs matches ROMol on an empty molecule") {
  for (const auto &step : addHsSteps()) {
    INFO(step.name);
    checkStep(step, RWMol());
  }
}

TEST_CASE("addHs without parameters takes ROMol's arguments") {
  const auto parsed = parse("C[NH3+]");
  REQUIRE(parsed);
  const RWMol mol = conformerMolecules(*parsed)[0];
  const std::vector<unsigned int> nitrogen = {1};
  const auto check = [&mol](auto addHydrogens) {
    RWMol v1Mol(mol);
    RDMol v2Mol = toRDMol(mol);
    addHydrogens(v1Mol);
    addHydrogens(v2Mol);
    CHECK(describe(toRWMol(v2Mol), true) == describe(v1Mol, true));
    return v2Mol.getNumAtoms();
  };
  CHECK(check([](auto &m) { MolOps::addHs(m); }) == 8);
  CHECK(check([](auto &m) { MolOps::addHs(m, true); }) == 5);
  CHECK(check([](auto &m) { MolOps::addHs(m, false, true); }) == 8);
  CHECK(check([&](auto &m) { MolOps::addHs(m, false, true, &nitrogen); }) == 5);
  CHECK(check([](auto &m) { MolOps::addHs(m, false, false, nullptr, true); }) ==
        8);
}

TEST_CASE("addHs rejects atoms that the molecule does not have") {
  const auto parsed = parse("CO");
  REQUIRE(parsed);
  RDMol mol = toRDMol(*parsed);
  const std::vector<unsigned int> atoms = {0, 2};
  CHECK_THROWS_AS(MolOps::addHs(mol, AddHsParameters(), &atoms),
                  Invar::Invariant);
  CHECK(mol.getNumAtoms() == 2);
  CHECK_THROWS_AS(MolOps::setTerminalAtomCoords(mol, 2, 0), Invar::Invariant);
  CHECK_THROWS_AS(MolOps::setTerminalAtomCoords(mol, 0, 2), Invar::Invariant);
}

TEST_CASE("addHs keeps the residue information of a hydrogen that has it") {
  const auto check = [](auto mol, auto infoOf) {
    const auto hydrogens = [&mol, &infoOf] {
      std::vector<std::string> res;
      for (unsigned int i = 3; i < mol.getNumAtoms(); ++i) {
        const auto info =
            dynamic_cast<const AtomPDBResidueInfo *>(infoOf(mol, i));
        REQUIRE(info);
        res.push_back(info->getName() +
                      std::to_string(info->getSerialNumber()) + " in " +
                      std::to_string(info->getResidueNumber()));
      }
      return res;
    };
    const std::vector<unsigned int> first = {0};
    MolOps::addHs(mol, {.addResidueInfo = true}, &first);
    std::vector<std::string> expected = {" H1 3 in 1", " H2 4 in 1",
                                         " H3 5 in 1"};
    CHECK(hydrogens() == expected);
    MolOps::addHs(mol, {.addResidueInfo = true});
    expected.insert(expected.end(), {" H4 5 in 1", " H5 6 in 1", " H1 7 in 2",
                                     " H2 8 in 2", " H3 9 in 2"});
    CHECK(hydrogens() == expected);
  };
  RWMol mol(*parse("CCC"));
  for (const auto atom : mol.atoms()) {
    const int serial = atom->getIdx() + 1;
    atom->setMonomerInfo(
        new AtomPDBResidueInfo(" C  ", serial, "", "UNK", serial == 3 ? 2 : 1));
  }
  SECTION("ROMol") {
    check(RWMol(mol), [](const RWMol &m, unsigned int atomIdx) {
      return m.getAtomWithIdx(atomIdx)->getMonomerInfo();
    });
  }
  SECTION("RDMol") {
    check(toRDMol(mol), [](const RDMol &m, unsigned int atomIdx) {
      return m.getAtomMonomerInfo(atomIdx);
    });
  }
}

TEST_CASE("removeHs undoes addHs") {
  for (const auto &smiles : corpus()) {
    INFO(smiles);
    const auto parsed = parse(smiles);
    REQUIRE(parsed);
    parsed->updatePropertyCache(false);
    RDMol mol = toRDMol(*parsed);
    RemoveHsParameters ps;
    MolOps::removeHs(mol, ps, false);
    const auto expected = describe(toRWMol(mol), false);
    MolOps::addHs(mol);
    CHECK_FALSE(MolOps::needsHs(mol));
    MolOps::removeHs(mol, ps, false);
    CHECK(describe(toRWMol(mol), false) == expected);
  }
}

TEST_CASE("needsHs matches ROMol") {
  for (const auto &[label, stored] : addHsMolecules()) {
    INFO(label);
    RWMol mol(stored);
    mol.updatePropertyCache(false);
    RDMol rdmol = toRDMol(mol);
    CHECK(MolOps::needsHs(rdmol) == RDKit::MolOps::needsHs(mol));
    MolOps::addHs(rdmol);
    CHECK_FALSE(MolOps::needsHs(rdmol));
  }
}

namespace {

//! Checks that RDMol's distance matrices equal ROMol's for each option.
void checkDistanceMat(const ROMol &mol) {
  const RDMol rdmol = toRDMol(mol);
  const std::size_t numAtoms = mol.getNumAtoms();
  for (const bool useBO : {false, true}) {
    for (const bool useAtomWts : {false, true}) {
      INFO("useBO " << useBO << ", useAtomWts " << useAtomWts);
      const double *expected =
          RDKit::MolOps::getDistanceMat(mol, useBO, useAtomWts, true);
      const auto actual = MolOps::getDistanceMat(rdmol, useBO, useAtomWts);
      REQUIRE(actual.size() == numAtoms * numAtoms);
      CHECK(std::equal(actual.begin(), actual.end(), expected));
    }
  }
}

}  // namespace

TEST_CASE("getDistanceMat matches ROMol on the corpus and ring examples") {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  for (const auto &s : smiles) {
    INFO(s);
    const auto mol = parse(s);
    REQUIRE(mol);
    checkDistanceMat(*mol);
  }
}

TEST_CASE("getDistanceMat matches ROMol on the benchmark sets") {
  for (const auto &[smiles, label] : benchSmiles()) {
    INFO(label << ": " << smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    checkDistanceMat(*mol);
  }
}

TEST_CASE("getDistanceMat matches ROMol on an empty molecule") {
  checkDistanceMat(RWMol());
}

TEST_CASE(
    "getDistanceMat matches ROMol for bonds without order and dummy atoms") {
  // With useBO a bond without order is longer than the 1e8 between atoms that
  // no path joins, and a dummy atom's weight divides by its atomic number of 0.
  RWMol mol;
  for (const int atomicNum : {6, 0, 8, 7, 6}) {
    mol.addAtom(new Atom(atomicNum), false, true);
  }
  mol.addBond(0u, 1u, Bond::ZERO);
  mol.addBond(1u, 2u, Bond::HYDROGEN);
  mol.addBond(2u, 3u, Bond::DATIVE);
  mol.addBond(3u, 4u, Bond::TRIPLE);
  checkDistanceMat(mol);
  const auto distances = MolOps::getDistanceMat(toRDMol(mol), true, true);
  CHECK(distances[0 * 5 + 1] > 1e8);
  CHECK(std::isinf(distances[1 * 5 + 1]));
  CHECK(distances[3 * 5 + 4] == 1.0 / 3.0);
}

TEST_CASE("get3DDistanceMat matches ROMol") {
  const auto mol = parse("OCC(=O)Nc1ccc(Cl)cc1");
  REQUIRE(mol);
  // Two conformers at different positions, the second with ID 7.
  for (const int id : {0, 7}) {
    auto *conf = new Conformer(mol->getNumAtoms());
    conf->setId(id);
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      conf->setAtomPos(i, RDGeom::Point3D(1.1 * i, 0.4 * ((i * 7) % 5),
                                          0.3 * (id + 1) * (i % 4)));
    }
    mol->addConformer(conf, false);
  }
  const RDMol rdmol = toRDMol(*mol);
  const std::size_t numAtoms = mol->getNumAtoms();
  for (const int confId : {-1, 0, 7}) {
    for (const bool useAtomWts : {false, true}) {
      INFO("confId " << confId << ", useAtomWts " << useAtomWts);
      const double *expected =
          RDKit::MolOps::get3DDistanceMat(*mol, confId, useAtomWts, true);
      const auto actual = MolOps::get3DDistanceMat(rdmol, confId, useAtomWts);
      REQUIRE(actual.size() == numAtoms * numAtoms);
      CHECK(std::equal(actual.begin(), actual.end(), expected));
    }
  }
  CHECK_THROWS_WITH(MolOps::get3DDistanceMat(rdmol, 3),
                    "Can't find conformation with ID: 3");
  CHECK_THROWS_WITH(MolOps::get3DDistanceMat(toRDMol(*parse("CCO"))),
                    "No conformations available on the molecule");
}

namespace {

//! Each problem's type, message, and atoms.
using Problems = std::vector<
    std::tuple<std::string, std::string, std::vector<unsigned int>>>;

template <class Mol>
Problems chemistryProblems(const Mol &mol, unsigned int sanitizeOps) {
  Problems res;
  for (const auto &problem :
       MolOps::detectChemistryProblems(mol, sanitizeOps)) {
    std::vector<unsigned int> atoms;
    if (const auto *atom =
            dynamic_cast<const AtomSanitizeException *>(problem.get())) {
      atoms.push_back(atom->getAtomIdx());
    } else if (const auto *kekulize =
                   dynamic_cast<const KekulizeException *>(problem.get())) {
      atoms = kekulize->getAtomIndices();
    }
    res.emplace_back(problem->getType(), problem->what(), atoms);
  }
  return res;
}

//! Checks that the functions that only read a molecule give RDMol's answers
//! as ROMol's.
void checkMoleculeQueries(const ROMol &mol) {
  const RDMol rdmol = toRDMol(mol);
  const unsigned int numAtoms = mol.getNumAtoms();
  CHECK(MolOps::getFormalCharge(rdmol) == MolOps::getFormalCharge(mol));

  boost::dynamic_bitset<> oddBonds(mol.getNumBonds());
  for (unsigned int bond = 1; bond < mol.getNumBonds(); bond += 2) {
    oddBonds.set(bond);
  }
  for (const bool useBO : {false, true}) {
    for (const int emptyVal : {0, -3}) {
      for (const auto *bonds :
           {static_cast<const boost::dynamic_bitset<> *>(nullptr),
            static_cast<const boost::dynamic_bitset<> *>(&oddBonds)}) {
        INFO("useBO " << useBO << ", emptyVal " << emptyVal << ", all bonds "
                      << !bonds);
        const double *expected = MolOps::getAdjacencyMatrix(
            mol, useBO, emptyVal, true, nullptr, bonds);
        const auto actual =
            MolOps::getAdjacencyMatrix(rdmol, useBO, emptyVal, bonds);
        REQUIRE(actual.size() == std::size_t(numAtoms) * numAtoms);
        CHECK(std::equal(actual.begin(), actual.end(), expected));
      }
    }
  }

  for (unsigned int end = 1; end < numAtoms; ++end) {
    CHECK(MolOps::getShortestPath(rdmol, 0, end) ==
          MolOps::getShortestPath(mol, 0, end));
    CHECK(MolOps::getShortestPath(rdmol, end, end / 2) ==
          MolOps::getShortestPath(mol, end, end / 2));
  }

  ROMol withRings(mol);
  CHECK(MolOps::findBridgeheadAtoms(rdmol) ==
        MolOps::findBridgeheadAtoms(withRings));
  CHECK(MolOps::findBridgeheads(rdmol) == MolOps::findBridgeheads(withRings));
  for (const auto atom : MolOps::findBridgeheadAtoms(rdmol)) {
    CHECK(MolOps::findBridgeheadAtoms(rdmol, {atom}) ==
          MolOps::findBridgeheadAtoms(withRings, {atom}));
    CHECK(MolOps::findBridgeheads(rdmol, {atom}) ==
          MolOps::findBridgeheads(withRings, {atom}));
  }

  for (const bool includeIsotopes : {false, true}) {
    for (const bool includeAtomMaps : {false, true}) {
      INFO("isotopes " << includeIsotopes << ", maps " << includeAtomMaps);
      CHECK(
          Chirality::findMesoCenters(rdmol, includeIsotopes, includeAtomMaps) ==
          Chirality::findMesoCenters(mol, includeIsotopes, includeAtomMaps));
    }
  }

  CHECK(chemistryProblems(rdmol, MolOps::SANITIZE_ALL) ==
        chemistryProblems(mol, MolOps::SANITIZE_ALL));
}

}  // namespace

TEST_CASE("molecule queries match ROMol on the corpus and ring examples") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(), ringSmiles().begin(), ringSmiles().end());
  for (const char *extra :
       {"[Na+].[Cl-].CC(=O)[O-]", "C1CC2CCC1CC2", "C1CC2CCC1C2",
        "OC(=O)[C@H](O)[C@@H](O)C(=O)O", "N[C@H]1CC[C@@H](O)CC1",
        "OC(=O)[C@H](O)[C@H](O)C(=O)O", "C[C@H](F)[13CH2]C[C@H](F)C",
        "C[C@H](F)[CH2:1]C[C@H](F)C", "O->[Fe]<-O", "C1C2CC3CC1CC(C2)C3"}) {
    smiles.emplace_back(extra);
  }
  for (const auto &s : smiles) {
    INFO(s);
    const auto mol = parse(s);
    REQUIRE(mol);
    checkMoleculeQueries(*mol);
  }
}

TEST_CASE("molecule queries match ROMol on the benchmark sets") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  for (const auto &[smiles, label] : benchSmiles()) {
    INFO(label << ": " << smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    checkMoleculeQueries(*mol);
  }
}

TEST_CASE("shortest paths match ROMol at their edges") {
  const auto mol = parse("CCO.N");
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  CHECK(MolOps::getShortestPath(rdmol, 2, 0) == std::list<int>{2, 1, 0});
  CHECK(MolOps::getShortestPath(rdmol, 0, 3).empty());
  CHECK_THROWS_AS(MolOps::getShortestPath(rdmol, 0, 4), Invar::Invariant);
  CHECK_THROWS_AS(MolOps::getShortestPath(rdmol, -1, 0), Invar::Invariant);
  CHECK_THROWS_AS(MolOps::getShortestPath(rdmol, 1, 1), Invar::Invariant);
}

TEST_CASE("chemistry problems match ROMol") {
  unsigned int numProblems = 0;
  for (const char *smiles :
       {"CFC", "CN(C)(C)C.CO(C)C", "c1cccc1", "c1cccc1.CFC.c1ccc2cccc2c1",
        "CN(=O)=O", "C[n]1cccc1", "cC", "c1ccccc1-c", "CC"}) {
    SmilesParserParams params;
    params.sanitize = false;
    params.removeHs = false;
    const std::unique_ptr<RWMol> mol(SmilesToMol(smiles, params));
    REQUIRE(mol);
    const RDMol rdmol = toRDMol(*mol);
    for (const unsigned int sanitizeOps :
         {static_cast<unsigned int>(MolOps::SANITIZE_ALL),
          static_cast<unsigned int>(MolOps::SANITIZE_NONE),
          static_cast<unsigned int>(MolOps::SANITIZE_PROPERTIES),
          static_cast<unsigned int>(MolOps::SANITIZE_KEKULIZE),
          static_cast<unsigned int>(MolOps::SANITIZE_CLEANUP |
                                    MolOps::SANITIZE_PROPERTIES)}) {
      INFO(smiles << ", operations " << sanitizeOps);
      const auto actual = chemistryProblems(rdmol, sanitizeOps);
      CHECK(actual == chemistryProblems(*mol, sanitizeOps));
      numProblems += actual.size();
    }
  }
  CHECK(numProblems > 10);
}

TEST_CASE("bridgeheads of a molecule without rings found") {
  for (const char *smiles : {"C1CC2CCC1CC2", "C1CC2CCC1C2",
                             "C1C2CC3CC1CC(C2)C3", "c1ccc2ccccc2c1"}) {
    INFO(smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    RDMol rdmol = toRDMol(*mol);
    const auto bridgeheads = MolOps::findBridgeheads(rdmol);
    const auto atoms = MolOps::findBridgeheadAtoms(rdmol);
    rdmol.getRingInfo().reset();
    const RDMol &withoutRings = rdmol;
    CHECK(MolOps::findBridgeheads(withoutRings) == bridgeheads);
    CHECK(MolOps::findBridgeheadAtoms(withoutRings) == atoms);
    CHECK_FALSE(withoutRings.getRingInfo().isInitialized());
  }
}

TEST_CASE("numPiElectrons matches ROMol") {
  std::vector<std::string> smiles = corpus();
  for (const char *extra : {"C[N+](C)=O", "[NH4+]", "C->[Fe]", "c1cc[nH]c1",
                            "N#CC=C=C", "O=S(=O)(O)O", "[CH2]C=O"}) {
    smiles.emplace_back(extra);
  }
  for (const auto &s : smiles) {
    INFO(s);
    std::unique_ptr<RWMol> mol;
    try {
      mol.reset(SmilesToMol(s));
    } catch (const MolSanitizeException &) {
      continue;
    }
    if (!mol) {
      continue;
    }
    RWMol withHs(*mol);
    RDKit::MolOps::addHs(withHs);
    for (const RWMol *m : {mol.get(), &withHs}) {
      const RDMol rdmol = toRDMol(*m);
      for (const auto atom : m->atoms()) {
        CHECK(numPiElectrons(rdmol, atom->getIdx()) == numPiElectrons(*atom));
      }
    }
  }
}
