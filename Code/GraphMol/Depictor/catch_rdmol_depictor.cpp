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

#include <GraphMol/Conformer.h>
#include <GraphMol/Depictor/DepictUtils.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/rdmol_test_checks.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/utils.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using RDDepict::Compute2DCoordParameters;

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
