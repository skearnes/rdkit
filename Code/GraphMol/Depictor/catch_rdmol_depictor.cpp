//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include <GraphMol/Chirality.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/Depictor/DepictUtils.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MolTransforms/MolTransforms.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_checks.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <Geometry/Transform3D.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/utils.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using RDDepict::Compute2DCoordParameters;
using RDDepict::ConstrainedDepictionParams;

namespace {
using Positions = std::vector<std::vector<double>>;

Positions positions(const ROMol &mol, unsigned int confId) {
  Positions res;
  for (const auto &pos : mol.getConformer(confId).getPositions()) {
    res.push_back({pos.x, pos.y, pos.z});
  }
  return res;
}
Positions positions(const RDMol &mol, unsigned int confId) {
  Positions res;
  const double *pos = mol.getConformerPositions(confId);
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i, pos += 3) {
    res.push_back({pos[0], pos[1], pos[2]});
  }
  return res;
}

//! Checks that two functions, or overloads, add the same conformer.
template <class Compute>
void checkSameCoordinates(const ROMol &mol, const Compute &compute) {
  ROMol expected(mol);
  RDMol actual = toRDMol(mol);
  const unsigned int expectedId = compute(expected);
  const unsigned int actualId = compute(actual);
  CHECK(actualId == expectedId);
  REQUIRE(actual.getNumConformers() == expected.getNumConformers());
  CHECK(!actual.is3DConformer(actualId));
  CHECK(positions(actual, actualId) == positions(expected, expectedId));
}

//! Sets of parameters that take different paths through the depictor.
std::vector<std::pair<std::string, Compute2DCoordParameters>> parameterSets() {
  std::vector<std::pair<std::string, Compute2DCoordParameters>> res;
  const auto add = [&res](const std::string &name) -> auto & {
    res.emplace_back(name, Compute2DCoordParameters());
    return res.back().second;
  };
  add("defaults");
  add("canonOrient").canonOrient = true;
  add("useRingTemplates").useRingTemplates = true;
  add("usePathAngleExpansion").usePathAngleExpansion = false;
  auto &sampling = add("sampling");
  sampling.nFlipsPerSample = 3;
  sampling.nSamples = 5;
  sampling.sampleSeed = 7;
  sampling.permuteDeg4Nodes = true;
  return res;
}

std::unique_ptr<RWMol> parse(const std::string &smiles) {
  std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
  REQUIRE(mol);
  return mol;
}

//! A file of ring templates that is removed when it goes out of scope, which
//! also restores the default templates.
class TemplateFile {
 public:
  TemplateFile(const std::string &name, const std::string &text)
      : d_path((std::filesystem::temp_directory_path() / name).string()) {
    std::ofstream(d_path) << text;
  }
  TemplateFile(const TemplateFile &) = delete;
  TemplateFile &operator=(const TemplateFile &) = delete;
  ~TemplateFile() {
    std::filesystem::remove(d_path);
    RDDepict::loadDefaultRingSystemTemplates();
  }
  const std::string &path() const { return d_path; }

 private:
  std::string d_path;
};
}  // namespace

TEST_CASE("RDMols get ROMol's 2D coordinates") {
  // RDMol's stereo perception is never the legacy one.
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto sets = parameterSets();
  for (const auto &[name, params] : sets) {
    for (const auto &[smiles, label] : test::benchSmiles()) {
      INFO(name << " " << label << " " << smiles);
      checkSameCoordinates(*parse(smiles), [&params](auto &mol) {
        return RDDepict::compute2DCoords(mol, params);
      });
    }
    for (const auto &smiles : test::corpus()) {
      INFO(name << " " << smiles);
      checkSameCoordinates(*parse(smiles), [&params](auto &mol) {
        return RDDepict::compute2DCoords(mol, params);
      });
    }
  }
}

TEST_CASE("RDMols' nontetrahedral centers are drawn as ROMol's are") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto smiles = GENERATE(
      "Cl[Pt@SP1](Cl)(<-[NH3])<-[NH3]", "Cl[Pt@SP2](Cl)(<-[NH3])<-[NH3]",
      "C1[Pt@SP2](CCC1)(<-[NH3])<-[NH3]", "O[Fe@TB1](F)(Cl)(Br)I",
      "O[Fe@TB7](F)(Cl)(Br)I", "O[Fe@TB4](F)(Cl)Br", "C1C[Fe@TB3](F)(Cl)N1",
      "O[Co@OH1](F)(Cl)(Br)(I)N", "O[Co@OH12](F)(Cl)(Br)(I)N",
      "C1C[Co@OH5]2(Cl)(Br)(N1)NCCN2");
  INFO(smiles);
  checkSameCoordinates(
      *parse(smiles), [](auto &mol) { return RDDepict::compute2DCoords(mol); });
}

TEST_CASE("RDMols take coordinates from a map as ROMols do") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto mol = parse("CC(C)c1ccc2c(c1)CC(N)C2/C=C/Cl");
  const std::vector<RDGeom::INT_POINT2D_MAP> maps = {
      {},
      {{3, {5.0, -2.0}}},
      {{0, {0.0, 0.0}}, {1, {1.5, 0.0}}, {2, {2.25, 1.3}}},
      // part of a ring, which is then embedded onto it
      {{3, {0.0, 0.0}}, {4, {0.0, 1.5}}, {5, {1.3, 2.25}}},
      {{3, {0.0, 0.0}},
       {4, {0.0, 1.6}},
       {5, {1.4, 2.4}},
       {6, {2.8, 1.6}},
       {7, {2.8, 0.0}},
       {8, {1.4, -0.8}}}};
  for (const auto &coordMap : maps) {
    INFO(coordMap.size() << " atoms");
    for (const bool canonOrient : {false, true}) {
      checkSameCoordinates(*mol, [&](auto &mol) {
        return RDDepict::compute2DCoords(mol, &coordMap, canonOrient);
      });
    }
  }
  auto rdmol = toRDMol(*mol);
  const auto confId = RDDepict::compute2DCoords(rdmol, &maps.back());
  const auto coords = positions(rdmol, confId);
  for (const auto &[atomIdx, point] : maps.back()) {
    CHECK(coords[atomIdx] == std::vector<double>{point.x, point.y, 0.0});
  }
}

TEST_CASE("2D coordinates can join an RDMol's conformers or replace them") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto mol = parse("CCO |(0,0,0;1.5,0,0;2,1.2,0.5)|");
  mol->getConformer().setId(4);
  for (const bool clearConfs : {false, true}) {
    INFO(clearConfs);
    const auto compute = [&](auto &mol) {
      Compute2DCoordParameters params;
      params.clearConfs = clearConfs;
      return RDDepict::compute2DCoords(mol, params);
    };
    checkSameCoordinates(*mol, compute);
    const auto mimic = [&](auto &mol) {
      return RDDepict::compute2DCoordsMimicDistMat(mol, nullptr, true,
                                                   clearConfs);
    };
    checkSameCoordinates(*mol, mimic);

    auto rdmol = toRDMol(*mol);
    const auto before = positions(rdmol, 4);
    const auto confId = compute(rdmol);
    if (clearConfs) {
      CHECK(confId == 0);
      CHECK(rdmol.getNumConformers() == 1);
    } else {
      CHECK(confId == 5);
      CHECK(rdmol.getNumConformers() == 2);
      CHECK(positions(rdmol, 4) == before);
      CHECK(rdmol.is3DConformer(4));
    }
  }
}

TEST_CASE("Computing 2D coordinates changes nothing else of an RDMol") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  for (const auto &smiles : test::corpus()) {
    INFO(smiles);
    SmilesParserParams params;
    params.sanitize = false;
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles, params));
    REQUIRE(mol);
    // the parser finds rings and stereo even if it doesn't sanitize
    mol->getRingInfo()->reset();
    mol->clearProp(common_properties::_StereochemDone);
    mol->clearConformers();
    mol->updatePropertyCache(false);

    auto actual = toRDMol(*mol);
    REQUIRE(!actual.getRingInfo().isInitialized());
    REQUIRE(!actual.getIsStereochemDone());
    RDDepict::compute2DCoordsMimicDistMat(actual);
    actual.clearConformers();
    test::checkSame(*mol, actual);
    RDDepict::compute2DCoords(actual);
    actual.clearConformers();
    test::checkSame(*mol, actual);
  }
}

TEST_CASE("RDMols' 2D coordinates can mimic a distance matrix") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  for (const auto &[smiles, label] : test::benchSmiles({"size_00_20"})) {
    INFO(label << " " << smiles);
    const auto mol = parse(smiles);
    const unsigned int numAtoms = mol->getNumAtoms();
    RDDepict::DOUBLE_SMART_PTR dmat(new double[numAtoms * numAtoms]);
    for (unsigned int i = 0; i < numAtoms; ++i) {
      for (unsigned int j = 0; j < numAtoms; ++j) {
        // a few pairs are ignored
        dmat[i * numAtoms + j] =
            (i + j) % 7 ? 1.5 * std::abs(static_cast<double>(i) - j) : -1.0;
      }
    }
    checkSameCoordinates(*mol, [&dmat](auto &mol) {
      return RDDepict::compute2DCoordsMimicDistMat(mol, &dmat, false, true, 0.7,
                                                   2, 10, 11, false);
    });
    checkSameCoordinates(*mol, [](auto &mol) {
      return RDDepict::compute2DCoordsMimicDistMat(mol);
    });
  }
}

TEST_CASE("RDMols use the ring templates that are set, added, and restored") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto mol = parse("C1CC2CCC1C2");
  const auto compute = [](auto &mol) {
    Compute2DCoordParameters params;
    params.useRingTemplates = true;
    return RDDepict::compute2DCoords(mol, params);
  };
  const auto coordinates = [&mol, &compute] {
    checkSameCoordinates(*mol, compute);
    auto rdmol = toRDMol(*mol);
    return positions(rdmol, compute(rdmol));
  };
  const auto original = coordinates();
  {
    const TemplateFile first(
        "rdmol_depictor_first.smi",
        "*1~*~*2~*~*~*~1~*~2 |(0,0,;2,0,;4,0,;4,2,;2,2,;0,2,;2,1,)|\n");
    RDDepict::setRingSystemTemplates(first.path());
    const auto set = coordinates();
    CHECK(set != original);

    const TemplateFile second(
        "rdmol_depictor_second.smi",
        "*1~*~*2~*~*~*~1~*~2 |(0,0,;3,0,;6,0,;6,3,;3,3,;0,3,;3,1,)|\n");
    RDDepict::addRingSystemTemplates(second.path());
    // the template added last comes first
    const auto added = coordinates();
    CHECK(added != original);
    CHECK(added != set);

    const TemplateFile bad("rdmol_depictor_bad.smi", "*1~*~*~*~1\n");
    CHECK_THROWS_MATCHES(
        RDDepict::setRingSystemTemplates(bad.path()), RDDepict::DepictException,
        Catch::Matchers::MessageMatches(
            ContainsSubstring("Template missing coordinates")));
    CHECK_THROWS_AS(RDDepict::addRingSystemTemplates(bad.path()),
                    RDDepict::DepictException);
    CHECK(coordinates() == added);
  }
  CHECK(coordinates() == original);
}

TEST_CASE("RDMols' 2D coordinates do not come from CoordGen") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto mol = parse("CC(C)c1ccc2c(c1)CC(N)C2/C=C/Cl");
  struct PreferCoordGen {
    PreferCoordGen() { RDDepict::preferCoordGen = true; }
    ~PreferCoordGen() { RDDepict::preferCoordGen = false; }
  };
  auto expected = toRDMol(*mol);
  RDDepict::compute2DCoords(expected);
  const PreferCoordGen prefer;
  auto actual = toRDMol(*mol);
  RDDepict::compute2DCoords(actual);
  CHECK(positions(actual, 0) == positions(expected, 0));
}

TEST_CASE("RDMols without atoms, and unsanitized ones, get 2D coordinates") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto compute = [](auto &mol) { return RDDepict::compute2DCoords(mol); };
  const auto mimic = [](auto &mol) {
    return RDDepict::compute2DCoordsMimicDistMat(mol);
  };
  SmilesParserParams params;
  params.sanitize = false;
  for (const auto &smiles : {"", "c1ccccc1C(F)(Cl)Br", "CN(C)(C)(C)C",
                             "C/C=C/C.[Na]Cl", "C1CC1C=C1CCCC1"}) {
    INFO(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles, params));
    REQUIRE(mol);
    checkSameCoordinates(*mol, compute);
    mol->updatePropertyCache(false);
    checkSameCoordinates(*mol, mimic);
  }
}

TEST_CASE("A bond length applies to one thread until it goes out of scope",
          "[threads]") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto length = [](const ROMol &mol) {
    auto rdmol = toRDMol(mol);
    const auto coords = positions(rdmol, RDDepict::compute2DCoords(rdmol));
    return std::hypot(coords[0][0] - coords[1][0], coords[0][1] - coords[1][1]);
  };
  for (const auto &smiles :
       {"CCO", "c1ccccc1", "Cl[Pt@SP1](Cl)(<-N)<-N", "Cl[As@TB1](F)(Br)(N)S",
        "Cl[Co@OH1](F)(Br)(N)(S)O"}) {
    INFO(smiles);
    const auto mol = parse(smiles);
    CHECK_THAT(length(*mol), WithinAbs(1.5, 1e-5));
    {
      const RDDepict::ScopedBondLength outer(3.0);
      CHECK_THAT(length(*mol), WithinAbs(3.0, 1e-5));
      {
        const RDDepict::ScopedBondLength inner(1.0);
        CHECK_THAT(length(*mol), WithinAbs(1.0, 1e-5));
        // neither sets a length
        const RDDepict::ScopedBondLength zero(0.0);
        const RDDepict::ScopedBondLength negative(-1.0);
        CHECK_THAT(length(*mol), WithinAbs(1.0, 1e-5));
      }
      CHECK_THAT(length(*mol), WithinAbs(3.0, 1e-5));
      double other = 0.0;
      std::thread([&] { other = length(*mol); }).join();
      CHECK_THAT(other, WithinAbs(1.5, 1e-5));
    }
    CHECK_THAT(length(*mol), WithinAbs(1.5, 1e-5));
  }
}

TEST_CASE("Sampling an RDMol with a seed leaves the shared generator alone") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  auto mol = toRDMol(*parse("CC(C)(C)c1ccc(cc1)C(C)(C)CCOCC(C)(C)C"));
  Compute2DCoordParameters params;
  params.nFlipsPerSample = 3;
  params.nSamples = 5;
  params.permuteDeg4Nodes = true;
  const auto before = getRandomGenerator(42);
  params.sampleSeed = 7;
  RDDepict::compute2DCoords(mol, params);
  RDDepict::compute2DCoordsMimicDistMat(mol);
  CHECK(getRandomGenerator() == before);
  params.sampleSeed = 0;
  RDDepict::compute2DCoords(mol, params);
  CHECK(getRandomGenerator() != before);
}

TEST_CASE("Threads sample RDMols with their own seeds and bond lengths",
          "[threads]") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto mol = toRDMol(*parse("CC(C)(C)c1ccc(cc1)C(C)(C)CCOCC(C)(C)C"));
  const auto compute = [&mol](int thread) {
    const RDDepict::ScopedBondLength scope(1.0 + thread);
    Compute2DCoordParameters params;
    params.nFlipsPerSample = 3;
    params.nSamples = 5;
    params.sampleSeed = 1 + thread;
    params.permuteDeg4Nodes = true;
    RDMol copy(mol);
    return positions(copy, RDDepict::compute2DCoords(copy, params));
  };
  constexpr int numThreads = 4;
  std::vector<Positions> expected;
  for (int i = 0; i < numThreads; ++i) {
    expected.push_back(compute(i));
  }
  std::vector<int> numWrong(numThreads);
  std::vector<std::thread> threads;
  for (int i = 0; i < numThreads; ++i) {
    threads.emplace_back([&compute, &expected, &numWrong, i] {
      for (int repeat = 0; repeat < 20; ++repeat) {
        numWrong[i] += compute(i) != expected[i];
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  CHECK(numWrong == std::vector<int>(numThreads));
}

TEST_CASE("Threads draw RDMols while the ring templates change", "[threads]") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const TemplateFile templates(
      "rdmol_depictor_threads.smi",
      "*1~*~*2~*~*~*~1~*~2 |(0,0,;2,0,;4,0,;4,2,;2,2,;0,2,;2,1,)|\n");
  const auto mol = toRDMol(*parse("C1CC2CCC1C2"));
  const auto compute = [&mol] {
    Compute2DCoordParameters params;
    params.useRingTemplates = true;
    RDMol copy(mol);
    return positions(copy, RDDepict::compute2DCoords(copy, params));
  };
  const auto original = compute();
  RDDepict::setRingSystemTemplates(templates.path());
  const auto set = compute();
  RDDepict::loadDefaultRingSystemTemplates();

  constexpr int numThreads = 4;
  std::vector<int> numWrong(numThreads);
  std::vector<std::thread> threads;
  for (int i = 0; i < numThreads; ++i) {
    threads.emplace_back([&compute, &original, &set, &wrong = numWrong[i]] {
      for (int repeat = 0; repeat < 50; ++repeat) {
        const auto coords = compute();
        wrong += coords != original && coords != set;
      }
    });
  }
  for (int repeat = 0; repeat < 5; ++repeat) {
    RDDepict::setRingSystemTemplates(templates.path());
    RDDepict::addRingSystemTemplates(templates.path());
    RDDepict::loadDefaultRingSystemTemplates();
  }
  for (auto &thread : threads) {
    thread.join();
  }
  CHECK(numWrong == std::vector<int>(numThreads));
}

namespace {
//! Runs a function, or its overloads, on both types of molecule, and checks
//! that they return the same or fail with the same message, and leave the same
//! molecule. Returns whether they succeeded.
template <class Change>
bool checkSameChange(const ROMol &mol, const Change &change) {
  using Result = decltype(change(std::declval<ROMol &>()));
  const auto attempt = [&change](auto &target) {
    std::pair<std::optional<Result>, std::string> res;
    try {
      res.first = change(target);
    } catch (const RDDepict::DepictException &e) {
      res.second = std::string("DepictException: ") + e.what();
    } catch (const ConformerException &e) {
      res.second = std::string("ConformerException: ") + e.what();
    } catch (const Invar::Invariant &) {
      res.second = "Invariant";
    }
    return res;
  };
  ROMol expected(mol);
  RDMol actual = toRDMol(mol);
  const auto expectedResult = attempt(expected);
  CHECK(attempt(actual) == expectedResult);
  // Inverting a bond's wedging makes ROMol's property an int. An RDMol's bonds
  // share the unsigned type that the mol block's parser gives it.
  for (auto *bond : expected.bonds()) {
    for (const auto &name : {common_properties::_MolFileBondStereo,
                             common_properties::_MolFileBondCfg}) {
      unsigned int value = 0;
      if (bond->getPropIfPresent(name, value)) {
        bond->setProp(name, value);
      }
    }
  }
  test::checkSame(expected, actual);
  return expectedResult.first.has_value();
}

//! The molecule with 2D coordinates as read from a mol block, whose bonds keep
//! the block's wedging as properties.
std::unique_ptr<ROMol> throughMolBlock(const ROMol &mol) {
  ROMol drawn(mol);
  RDDepict::compute2DCoords(drawn);
  std::unique_ptr<ROMol> res(MolBlockToMol(MolToMolBlock(drawn)));
  REQUIRE(res);
  return res;
}

//! Turns the coordinates over, as well as in the plane.
void turnOver(ROMol &mol) {
  RDGeom::Transform3D flip;
  flip.SetRotation(M_PI, RDGeom::Point3D(std::cos(0.3), std::sin(0.3), 0.0));
  MolTransforms::transformConformer(mol.getConformer(), flip);
}

std::unique_ptr<ROMol> parseQuery(const std::string &smarts) {
  std::unique_ptr<ROMol> query(SmartsToMol(smarts));
  REQUIRE(query);
  return query;
}

//! A molecule whose dummy atoms match any atom.
std::unique_ptr<ROMol> parseReference(const std::string &smiles) {
  auto res = parse(smiles);
  auto params = MolOps::AdjustQueryParameters::noAdjustments();
  params.makeDummiesQueries = true;
  MolOps::adjustQueryProperties(*res, &params);
  return res;
}

//! A molecule with the coordinates to match, and a query that maps it to other
//! molecules or null.
struct Reference {
  std::string label;
  std::unique_ptr<ROMol> mol;
  std::unique_ptr<ROMol> pattern;
};
std::vector<Reference> references() {
  std::vector<Reference> res;
  const auto add = [&res](const std::string &smiles,
                          const std::string &pattern = "") {
    res.push_back({smiles + " " + pattern, parseReference(smiles),
                   pattern.empty() ? nullptr : parseQuery(pattern)});
    RDDepict::compute2DCoords(*res.back().mol);
  };
  add("c1ccncc1");
  add("*c1ccnc(*)c1");
  add("Oc1ccccc1*");
  add("*C1CCCCC1*");
  add("c1ccncc1", "a1aaaaa1");
  add("Cc1ccncc1", "[*:3]a1a([*:1])aa([*:2])aa1");
  add("Fc1ccncc1", "[#1,*]c1ccncc1");
  add("CC(=O)O", "C(=O)O");
  add("c1ccncc1", "C1CC1");
  // R groups next to queries, which the template is searched without
  for (const char *smarts : {"*-a1a(-*)aaaa1", "[#1]-[#6]1~*~*~[#7]~*~*~1"}) {
    res.push_back({smarts, parseQuery(smarts), nullptr});
    res.back().mol->updatePropertyCache(false);
    RDDepict::compute2DCoords(*res.back().mol);
  }
  return res;
}

//! Molecules that share ring systems with references(), or do not.
std::vector<std::unique_ptr<RWMol>> moleculesToMatch() {
  std::vector<std::unique_ptr<RWMol>> res;
  for (const char *smiles :
       {"Cc1cc(Cl)ncc1[C@H](F)CC", "C[C@@H](O)c1ccnc(Br)c1", "c1ccncc1",
        "Oc1ccccc1[C@](C)(F)Cl", "Oc1ccccc1", "OC(=O)[C@@H]1CCCC[C@H]1N",
        "C1CCCCC1", "CC(=O)O", "C[C@H](N)C(=O)O",
        "n1ccc(cc1)[C@H]1CC[C@@H](C)CC1", "O"}) {
    res.push_back(parse(smiles));
  }
  return res;
}

//! Each switch of ConstrainedDepictionParams alone and with others.
std::vector<std::pair<std::string, ConstrainedDepictionParams>>
constrainedParameterSets() {
  std::vector<std::pair<std::string, ConstrainedDepictionParams>> res;
  for (const bool alignOnly : {false, true}) {
    for (const bool allowRGroups : {false, true}) {
      for (const bool acceptFailure : {false, true}) {
        for (const bool adjustMolBlockWedging : {false, true}) {
          ConstrainedDepictionParams params;
          params.alignOnly = alignOnly;
          params.allowRGroups = allowRGroups;
          params.acceptFailure = acceptFailure;
          params.adjustMolBlockWedging = adjustMolBlockWedging;
          params.useRingTemplates = acceptFailure;
          std::ostringstream name;
          name << "alignOnly " << alignOnly << ", allowRGroups " << allowRGroups
               << ", acceptFailure " << acceptFailure
               << ", adjustMolBlockWedging " << adjustMolBlockWedging;
          res.emplace_back(name.str(), params);
        }
      }
    }
  }
  return res;
}
}  // namespace

TEST_CASE("RDMols are drawn to match a 2D reference as ROMols are") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto refs = references();
  const auto sets = constrainedParameterSets();
  unsigned int succeeded = 0;
  unsigned int failed = 0;
  for (const auto &mol : moleculesToMatch()) {
    const auto drawn = throughMolBlock(*mol);
    auto flipped = std::make_unique<ROMol>(*drawn);
    turnOver(*flipped);
    for (const ROMol *start : {static_cast<const ROMol *>(mol.get()),
                               static_cast<const ROMol *>(drawn.get()),
                               static_cast<const ROMol *>(flipped.get())}) {
      for (const auto &[label, reference, pattern] : refs) {
        const RDMol rdReference = toRDMol(*reference);
        std::unique_ptr<RDMol> rdPattern;
        if (pattern) {
          rdPattern = std::make_unique<RDMol>(toRDMol(*pattern));
        }
        for (const auto &[name, params] : sets) {
          CAPTURE(MolToSmiles(*mol), start == drawn.get(), label, name);
          const bool done = checkSameChange(*start, [&](auto &target) {
            if constexpr (std::is_same_v<decltype(target), RDMol &>) {
              return RDDepict::generateDepictionMatching2DStructure(
                  target, rdReference, -1, rdPattern.get(), params);
            } else {
              return RDDepict::generateDepictionMatching2DStructure(
                  target, *reference, -1, pattern.get(), params);
            }
          });
          ++(done ? succeeded : failed);
        }
      }
    }
  }
  CHECK(succeeded > 1000);
  CHECK(failed > 100);
}

TEST_CASE("RDMols take a map to a 2D reference as ROMols do") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto reference = parse("Cc1ccncc1F");
  RDDepict::compute2DCoords(*reference);
  auto second = std::make_unique<Conformer>(reference->getConformer());
  for (auto &pos : second->getPositions()) {
    pos.x = 2.0 - pos.x;
  }
  second->setId(4);
  reference->addConformer(second.release());
  const auto rdReference = toRDMol(*reference);

  const auto start = throughMolBlock(*parse("C[C@@H](O)c1cc(F)nc(Cl)c1"));
  for (const MatchVectType &match :
       {MatchVectType{{1, 3}, {2, 4}, {3, 5}, {4, 7}, {5, 8}, {6, 10}},
        MatchVectType{{1, 3}}, MatchVectType{}, MatchVectType{{0, 1}, {1, 3}},
        // past the end
        MatchVectType{{9, 1}}, MatchVectType{{1, 99}},
        MatchVectType(8, {1, 1})}) {
    for (const int refConfId : {-1, 0, 4, 7}) {
      for (const bool alignOnly : {false, true}) {
        if (alignOnly && match.empty()) {
          continue;
        }
        CAPTURE(match.size(), refConfId, alignOnly);
        ConstrainedDepictionParams params;
        params.alignOnly = alignOnly;
        checkSameChange(*start, [&](auto &target) {
          if constexpr (std::is_same_v<decltype(target), RDMol &>) {
            RDDepict::generateDepictionMatching2DStructure(
                target, rdReference, match, refConfId, params);
          } else {
            RDDepict::generateDepictionMatching2DStructure(
                target, *reference, match, refConfId, params);
          }
          return target.getNumConformers();
        });
      }
    }
  }
}

TEST_CASE("Matching a reference keeps the conformer that is asked for") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto reference = parse("c1ccncc1");
  RDDepict::compute2DCoords(*reference);
  const auto rdReference = toRDMol(*reference);
  auto start = throughMolBlock(*parse("C[C@@H](O)c1ccnc(Br)c1"));
  auto second = std::make_unique<Conformer>(start->getConformer());
  for (auto &pos : second->getPositions()) {
    pos.y = -2.0 * pos.y;
  }
  second->setId(3);
  start->addConformer(second.release());
  for (const int confId : {-1, 0, 3, 5}) {
    for (const bool alignOnly : {false, true}) {
      CAPTURE(confId, alignOnly);
      ConstrainedDepictionParams params;
      params.alignOnly = alignOnly;
      params.existingConfId = confId;
      const bool done = checkSameChange(*start, [&](auto &target) {
        if constexpr (std::is_same_v<decltype(target), RDMol &>) {
          return RDDepict::generateDepictionMatching2DStructure(
              target, rdReference, -1, nullptr, params);
        } else {
          return RDDepict::generateDepictionMatching2DStructure(
              target, *reference, -1, nullptr, params);
        }
      });
      // without alignOnly, the conformer only says whether to keep the wedging
      CHECK(done == (confId != 5 || !alignOnly));
    }
  }
}

TEST_CASE("Inverting mol block wedging swaps wedged and hashed bonds") {
  const auto start = toRDMol(*parse("CCCC"));
  for (const auto &[name, values, inverted] :
       {std::tuple{common_properties::_MolFileBondStereo, std::array{1, 6, 4},
                   std::array{6, 1, 4}},
        std::tuple{common_properties::_MolFileBondCfg, std::array{1, 3, 2},
                   std::array{3, 1, 2}}}) {
    CAPTURE(name);
    RDMol mol(start);
    for (unsigned int i = 0; i < 3; ++i) {
      mol.setSingleBondProp(name, i, values[i]);
    }
    Chirality::invertMolBlockWedgingInfo(mol);
    for (unsigned int i = 0; i < 3; ++i) {
      CHECK(mol.getBondProp<int>(name, i) == inverted[i]);
    }
    Chirality::clearMolBlockWedgingInfo(mol);
    CHECK(!mol.hasBondProp(name, 0));
  }
}

TEST_CASE("The conformer of a reference that is asked for is matched") {
  const auto start = throughMolBlock(*parse("C[C@@H](O)c1ccnc(Br)c1"));
  auto turned = std::make_unique<Conformer>(start->getConformer());
  for (auto &pos : turned->getPositions()) {
    pos = {pos.x + 4.0, -pos.y, 0.0};
  }
  turned->setId(7);
  const auto mol = toRDMol(*start);
  start->addConformer(turned.release());
  const auto reference = toRDMol(*start);
  const auto wedging = [](const RDMol &mol) {
    std::vector<unsigned int> res;
    for (unsigned int i = 0; i < mol.getNumBonds(); ++i) {
      unsigned int value = 0;
      if (mol.getBondPropIfPresent(common_properties::_MolFileBondStereo, i,
                                   value) &&
          value) {
        res.push_back(value);
      }
    }
    return res;
  };
  const auto original = wedging(mol);
  REQUIRE(original.size() == 1);
  for (const int confId : {-1, 0, 7}) {
    for (const bool alignOnly : {false, true}) {
      CAPTURE(confId, alignOnly);
      ConstrainedDepictionParams params;
      params.alignOnly = alignOnly;
      RDMol drawn(mol);
      RDDepict::generateDepictionMatching2DStructure(drawn, reference, confId,
                                                     nullptr, params);
      REQUIRE(drawn.getNumConformers() == 1);
      const auto actual = positions(drawn, -1);
      const auto expected = positions(reference, confId);
      for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        for (unsigned int k = 0; k < 2; ++k) {
          CHECK_THAT(actual[i][k], WithinAbs(expected[i][k], 1e-3));
        }
      }
      // a wedged bond is hashed once the drawing is turned over
      const unsigned int other = original.front() == 1 ? 6 : 1;
      CHECK(wedging(drawn) ==
            std::vector<unsigned int>{confId == 7 ? other : original.front()});
    }
  }
}

TEST_CASE("An RDMol can be its own reference") {
  auto mol = toRDMol(*throughMolBlock(*parse("C[C@@H](O)c1ccnc(Br)c1")));
  const auto before = positions(mol, 0);
  const auto match =
      RDDepict::generateDepictionMatching2DStructure(mol, mol, -1);
  CHECK(match.size() == mol.getNumAtoms());
  REQUIRE(mol.getNumConformers() == 1);
  const auto after = positions(mol, 0);
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    for (unsigned int k = 0; k < 3; ++k) {
      CHECK_THAT(after[i][k], WithinAbs(before[i][k], 1e-6));
    }
  }
}

TEST_CASE("The overloads with flags match a reference as ROMol's do") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto reference = parseReference("*c1ccncc1*");
  RDDepict::compute2DCoords(*reference);
  const auto rdReference = toRDMol(*reference);
  const auto start = parse("Cc1ccncc1");
  for (const bool acceptFailure : {false, true}) {
    for (const bool allowOptionalAttachments : {false, true}) {
      CAPTURE(acceptFailure, allowOptionalAttachments);
      const bool done = checkSameChange(*start, [&](auto &target) {
        if constexpr (std::is_same_v<decltype(target), RDMol &>) {
          return RDDepict::generateDepictionMatching2DStructure(
              target, rdReference, -1, nullptr, acceptFailure, true,
              allowOptionalAttachments);
        } else {
          return RDDepict::generateDepictionMatching2DStructure(
              target, *reference, -1, nullptr, acceptFailure, true,
              allowOptionalAttachments);
        }
      });
      CHECK(done == (acceptFailure || allowOptionalAttachments));
    }
  }
  const MatchVectType match{{1, 1}, {2, 2}, {3, 3}};
  CHECK(checkSameChange(*start, [&](auto &target) {
    if constexpr (std::is_same_v<decltype(target), RDMol &>) {
      RDDepict::generateDepictionMatching2DStructure(target, rdReference, match,
                                                     -1, true);
    } else {
      RDDepict::generateDepictionMatching2DStructure(target, *reference, match,
                                                     -1, true);
    }
    return target.getNumConformers();
  }));
}

TEST_CASE("RDMols are drawn to mimic a 3D reference as ROMols are") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  // coordinates out of the plane
  const auto lift = [](ROMol &mol) {
    RDDepict::compute2DCoords(mol);
    for (auto &pos : mol.getConformer().getPositions()) {
      pos.z = std::sin(pos.x) + 0.5 * pos.y;
    }
  };
  const auto reference = parse("OCC(C)CCN");
  lift(*reference);
  const auto rdReference = toRDMol(*reference);
  const std::unique_ptr<RWMol> pattern(SmartsToMol("OCC"));
  const auto rdPattern = toRDMol(*pattern);
  const std::unique_ptr<RWMol> other(SmartsToMol("S"));
  const auto rdOther = toRDMol(*other);
  const std::unique_ptr<RWMol> empty(new RWMol());
  const auto rdEmpty = toRDMol(*empty);
  const std::vector<std::pair<const ROMol *, const RDMol *>> patterns{
      {nullptr, nullptr},
      {pattern.get(), &rdPattern},
      {other.get(), &rdOther},
      {empty.get(), &rdEmpty}};
  for (const char *smiles :
       {"OCC(C)CCN", "OCCCC", "OCC(C)CCCN", "CCCCO", "SCC", "O"}) {
    for (const auto &[pattern, rdPattern] : patterns) {
      for (const bool acceptFailure : {false, true}) {
        for (const int refConfId : {-1, 3}) {
          CAPTURE(smiles, pattern ? MolToSmarts(*pattern) : "none",
                  acceptFailure, refConfId);
          const auto draw = [&](auto &mol) {
            std::string res;
            try {
              if constexpr (std::is_same_v<decltype(mol), RDMol &>) {
                RDDepict::generateDepictionMatching3DStructure(
                    mol, rdReference, refConfId, rdPattern, acceptFailure);
              } else {
                RDDepict::generateDepictionMatching3DStructure(
                    mol, *reference, refConfId, const_cast<ROMol *>(pattern),
                    acceptFailure);
              }
            } catch (const RDDepict::DepictException &e) {
              res = e.what();
            } catch (const ConformerException &e) {
              res = e.what();
            } catch (const Invar::Invariant &) {
              res = "Invariant";
            }
            return res;
          };
          const auto mol = parse(smiles);
          ROMol expected(*mol);
          RDMol actual = toRDMol(*mol);
          const auto error = draw(expected);
          CHECK(draw(actual) == error);
          REQUIRE(actual.getNumConformers() == expected.getNumConformers());
          CHECK(actual.getNumConformers() == error.empty());
          if (error.empty()) {
            CHECK(positions(actual, 0) == positions(expected, 0));
          }
          // drawing changes only the conformers
          actual.clearConformers();
          test::checkSame(*mol, actual);
        }
      }
    }
  }
}

TEST_CASE("The conformer of a 3D reference that is asked for is mimicked") {
  const auto mol = parse("OCCCCN");
  RDDepict::compute2DCoords(*mol);
  ROMol onlyFolded(*mol);
  MolTransforms::setDihedralDeg(onlyFolded.getConformer(), 1, 2, 3, 4, 0.0);
  ROMol both(*mol);
  auto folded = std::make_unique<Conformer>(onlyFolded.getConformer());
  folded->setId(7);
  both.addConformer(folded.release());
  const auto draw = [&mol](const RDMol &reference, int confId) {
    RDMol drawn = toRDMol(*mol);
    RDDepict::generateDepictionMatching3DStructure(drawn, reference, confId);
    return positions(drawn, -1);
  };
  const auto expected = draw(toRDMol(onlyFolded), -1);
  CHECK(draw(toRDMol(both), 7) == expected);
  CHECK(draw(toRDMol(both), 0) != expected);
  CHECK(draw(toRDMol(both), 0) == draw(toRDMol(*mol), -1));
}

TEST_CASE("RDMols' drawings are straightened and normalized as ROMols' are") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto check = [](const ROMol &start) {
    for (const int confId : {-1, 2, 9}) {
      for (const bool minimizeRotation : {false, true}) {
        CAPTURE(confId, minimizeRotation);
        checkSameChange(start, [&](auto &mol) {
          RDDepict::straightenDepiction(mol, confId, minimizeRotation);
          return 0;
        });
      }
      for (const int canonicalize : {-1, 0, 1}) {
        for (const double scaleFactor : {-1.0, 0.0, 1.0, 2.5}) {
          CAPTURE(confId, canonicalize, scaleFactor);
          checkSameChange(start, [&](auto &mol) {
            return RDDepict::normalizeDepiction(mol, confId, canonicalize,
                                                scaleFactor);
          });
        }
      }
    }
  };
  for (const auto &smiles : test::corpus()) {
    CAPTURE(smiles);
    auto mol = parse(smiles);
    RDDepict::compute2DCoords(*mol);
    RDGeom::Transform3D turn;
    turn.SetRotation(0.4, RDGeom::Point3D(0.0, 0.0, 1.0));
    MolTransforms::transformConformer(mol->getConformer(), turn);
    auto second = std::make_unique<Conformer>(mol->getConformer());
    for (auto &pos : second->getPositions()) {
      pos = RDGeom::Point3D(1.3 * pos.y + 2.0, 1.3 * pos.x, 0.0);
    }
    second->setId(2);
    mol->addConformer(second.release());
    check(*mol);
  }
  check(*parse("CCO"));
  check(*parse("O"));
}
