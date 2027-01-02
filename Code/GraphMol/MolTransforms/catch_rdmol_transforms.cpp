//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Tests of MolTransforms' functions on a conformer of an RDMol, which give what
// those on a Conformer do.
#include <catch2/catch_all.hpp>

#include <Geometry/Transform3D.h>
#include <Geometry/point.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MolTransforms/MolTransforms.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConformer.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_checks.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <typeinfo>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using ConstConformer = RDMolConformer<const RDMol>;
using MutableConformer = RDMolConformer<RDMol>;

namespace {
//! Adds a conformer with the ID and random positions.
void addRandomConformer(RWMol &mol, unsigned int confId, bool is3D,
                        std::mt19937 &generator) {
  std::uniform_real_distribution<double> coordinate(-5.0, 5.0);
  auto conf = std::make_unique<Conformer>(mol.getNumAtoms());
  conf->setId(confId);
  conf->set3D(is3D);
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    const double x = coordinate(generator);
    const double y = coordinate(generator);
    const double z = is3D ? coordinate(generator) : 0.0;
    conf->setAtomPos(i, RDGeom::Point3D(x, y, z));
  }
  mol.addConformer(conf.release());
}

//! Molecules with hydrogens, and conformers with IDs 7 and 2.
const std::vector<std::unique_ptr<RWMol>> &molecules() {
  static const auto res = [] {
    std::vector<std::unique_ptr<RWMol>> mols;
    std::mt19937 generator(42);
    for (const auto &[smiles, label] :
         test::benchSmiles({"size_00_20", "rings_3"})) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
      REQUIRE(mol);
      mol->clearConformers();
      if (mols.size() % 2) {
        MolOps::addHs(*mol);
      }
      addRandomConformer(*mol, 7, true, generator);
      addRandomConformer(*mol, 2, false, generator);
      mols.push_back(std::move(mol));
    }
    return mols;
  }();
  return res;
}

//! What a call returns, or the exception that it throws.
struct Outcome {
  std::string error;
  std::vector<double> values;
};

Outcome outcomeOf(const std::function<std::vector<double>()> &call) {
  try {
    return {"", call()};
  } catch (const std::exception &e) {
    return {std::string(typeid(e).name()) + ": " + e.what(), {}};
  }
}

//! The largest difference between the values of two lists of the same size.
//! NaNs match each other alone.
double largestDifference(const std::vector<double> &expected,
                         const std::vector<double> &actual) {
  REQUIRE(actual.size() == expected.size());
  double res = 0.0;
  for (std::size_t i = 0; i < expected.size(); ++i) {
    if (std::isnan(expected[i]) != std::isnan(actual[i])) {
      return std::numeric_limits<double>::infinity();
    }
    res = std::max(res, std::abs(expected[i] - actual[i]));
  }
  return res;
}

void checkSameOutcome(const Outcome &expected, const Outcome &actual) {
  CHECK(actual.error == expected.error);
  CHECK(largestDifference(expected.values, actual.values) < 1e-8);
}

template <class Conf>
std::vector<double> positionsOf(const Conf &conf) {
  std::vector<double> res;
  for (unsigned int i = 0; i < conf.getNumAtoms(); ++i) {
    const auto pos = conf.getAtomPos(i);
    res.insert(res.end(), {pos.x, pos.y, pos.z});
  }
  return res;
}

std::vector<double> valuesOf(const RDGeom::Transform3D &trans) {
  return {trans.getData(), trans.getData() + trans.getDataSize()};
}

//! Checks that measure returns or throws the same for both types.
template <class Measure>
void checkSameMeasurement(const ROMol &mol, const RDMol &rdmol, int confId,
                          Measure measure) {
  checkSameOutcome(
      outcomeOf([&] { return measure(mol.getConformer(confId)); }),
      outcomeOf([&] { return measure(ConstConformer(rdmol, confId)); }));
}

//! Checks that change has the same effect on both types, on the conformer with
//! the ID alone.
template <class Change>
void checkSameChange(const ROMol &mol, int confId, Change change) {
  RWMol expected(mol);
  auto actual = toRDMol(mol);
  checkSameOutcome(outcomeOf([&] {
                     change(expected.getConformer(confId));
                     return std::vector<double>();
                   }),
                   outcomeOf([&] {
                     change(MutableConformer(actual, confId));
                     return std::vector<double>();
                   }));
  for (auto conf = expected.beginConformers(); conf != expected.endConformers();
       ++conf) {
    const auto id = static_cast<int>((*conf)->getId());
    INFO("positions of conformer " << id);
    checkSameOutcome({"", positionsOf(**conf)},
                     {"", positionsOf(ConstConformer(actual, id))});
  }
  actual.clearConformers();
  expected.clearConformers();
  test::checkSame(expected, actual);
}

//! Calls visit with the atoms of each path of four atoms that no atom repeats.
void forEachPath(const ROMol &mol,
                 const std::function<void(unsigned int, unsigned int,
                                          unsigned int, unsigned int)> &visit) {
  for (const auto *bond : mol.bonds()) {
    const auto *j = bond->getBeginAtom();
    const auto *k = bond->getEndAtom();
    for (const auto *i : mol.atomNeighbors(j)) {
      for (const auto *l : mol.atomNeighbors(k)) {
        if (i != k && l != j && i != l) {
          visit(i->getIdx(), j->getIdx(), k->getIdx(), l->getIdx());
        }
      }
    }
  }
}
}  // namespace

TEST_CASE("RDMolConformer names a conformer by its ID or index") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  std::mt19937 generator(1);
  addRandomConformer(*mol, 7, true, generator);
  addRandomConformer(*mol, 2, false, generator);
  addRandomConformer(*mol, 2, true, generator);
  auto rdmol = toRDMol(*mol);

  CHECK(RDMolConformer(rdmol).getId() == 7);
  const RDMolConformer second(rdmol, 2);
  CHECK(second.getId() == 2);
  CHECK(second.getIndex() == 1);
  CHECK(!second.is3D());
  CHECK(second.getNumAtoms() == 2);
  CHECK(&second.getOwningMol() == &rdmol);
  CHECK_THROWS_AS(RDMolConformer(rdmol, 3), ConformerException);

  // the index reaches a conformer whose ID another one has
  const auto third = MutableConformer::byIndex(rdmol, 2);
  CHECK(third.getId() == 2);
  CHECK(third.is3D());
  CHECK_THROWS_AS(MutableConformer::byIndex(rdmol, 3), Invar::Invariant);

  auto conf = mol->beginConformers();
  for (const auto &actual : {MutableConformer(rdmol, 7), second, third}) {
    CHECK(positionsOf(actual) == positionsOf(**conf));
    CHECK(actual.getPositions().size() == 2);
    const auto copy = actual.copyPositions();
    REQUIRE(copy.size() == 2);
    CHECK(copy[1].x == actual.getPositions()[1].x);
    ++conf;
  }

  third.setAtomPos(1, RDGeom::Point3D(1, 2, 3));
  const ConstConformer read = third;
  CHECK(read.getIndex() == 2);
  CHECK(read.getAtomPos(1).y == 2);
  CHECK(second.getAtomPos(1).y != 2);
  CHECK_THROWS_AS(read.getAtomPos(2), Invar::Invariant);
  CHECK_THROWS_AS(third.setAtomPos(2, RDGeom::Point3D()), Invar::Invariant);
}

TEST_CASE("RDMol conformers' centers and axes match ROMol's") {
  for (const auto &mol : molecules()) {
    INFO(MolToSmiles(*mol));
    const auto rdmol = toRDMol(*mol);
    std::vector<double> weights;
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      weights.push_back(1.0 + i % 3);
    }
    const std::vector<double> noWeights;
    for (const int confId : {-1, 7, 2, 3}) {
      INFO("conformer " << confId);
      for (const bool ignoreHs : {false, true}) {
        INFO("ignore hydrogens: " << ignoreHs);
        for (const auto *w :
             {static_cast<const std::vector<double> *>(nullptr),
              static_cast<const std::vector<double> *>(&weights), &noWeights}) {
          checkSameMeasurement(*mol, rdmol, confId, [&](const auto &conf) {
            const auto res = MolTransforms::computeCentroid(conf, ignoreHs, w);
            return std::vector<double>{res.x, res.y, res.z};
          });
        }
        const RDGeom::Point3D center(1, 2, 3);
        for (const auto *c :
             {static_cast<const RDGeom::Point3D *>(nullptr), &center}) {
          for (const bool normalizeCovar : {false, true}) {
            checkSameMeasurement(*mol, rdmol, confId, [&](const auto &conf) {
              std::vector<double> eigenVals(3, 0.0);
              const std::unique_ptr<RDGeom::Transform3D> trans(
                  MolTransforms::computeCanonicalTransform(
                      conf, c, normalizeCovar, ignoreHs, eigenVals.data()));
              auto res = valuesOf(*trans);
              res.insert(res.end(), eigenVals.begin(), eigenVals.end());
              return res;
            });
          }
        }
      }
    }
  }
}

#ifdef RDK_HAS_EIGEN3
TEST_CASE("RDMol conformers' principal axes and moments match ROMol's") {
  for (const auto &molecule : molecules()) {
    INFO(MolToSmiles(*molecule));
    const auto rdmol = toRDMol(*molecule);
    // the functions store their results on an ROMol
    const auto mol = std::make_unique<RWMol>(*molecule);
    std::vector<double> weights;
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      weights.push_back(1.0 + i % 3);
    }
    // An RDMol stores nothing, so the second conformer does not get the values
    // of the first.
    for (const int confId : {7, 2}) {
      INFO("conformer " << confId);
      const auto &conf = mol->getConformer(confId);
      const ConstConformer rdconf(rdmol, confId);
      for (const bool ignoreHs : {false, true}) {
        for (const auto *w :
             {static_cast<const std::vector<double> *>(nullptr),
              static_cast<const std::vector<double> *>(&weights)}) {
          const bool force = true;
          Eigen::Matrix3d axes, expectedAxes;
          Eigen::Vector3d moments, expectedMoments;
          REQUIRE(MolTransforms::computePrincipalAxesAndMoments(
              conf, expectedAxes, expectedMoments, ignoreHs, force, w));
          REQUIRE(MolTransforms::computePrincipalAxesAndMoments(
              rdconf, axes, moments, ignoreHs, w));
          CHECK(axes.isApprox(expectedAxes, 1e-8));
          CHECK(moments.isApprox(expectedMoments, 1e-8));
          REQUIRE(
              MolTransforms::computePrincipalAxesAndMomentsFromGyrationMatrix(
                  conf, expectedAxes, expectedMoments, ignoreHs, force, w));
          REQUIRE(
              MolTransforms::computePrincipalAxesAndMomentsFromGyrationMatrix(
                  rdconf, axes, moments, ignoreHs, w));
          CHECK(axes.isApprox(expectedAxes, 1e-8));
          CHECK(moments.isApprox(expectedMoments, 1e-8));
        }
      }
    }
  }
}
#endif

TEST_CASE("RDMol conformers' lengths, angles, and dihedrals match ROMol's") {
  for (const auto &mol : molecules()) {
    INFO(MolToSmiles(*mol));
    const auto rdmol = toRDMol(*mol);
    const auto numAtoms = mol->getNumAtoms();
    for (const int confId : {7, 2}) {
      const auto check = [&](unsigned int i, unsigned int j, unsigned int k,
                             unsigned int l) {
        INFO("conformer " << confId << ", atoms " << i << " " << j << " " << k
                          << " " << l);
        checkSameMeasurement(*mol, rdmol, confId, [=](const auto &conf) {
          return std::vector<double>{MolTransforms::getBondLength(conf, i, j)};
        });
        checkSameMeasurement(*mol, rdmol, confId, [=](const auto &conf) {
          return std::vector<double>{MolTransforms::getAngleRad(conf, i, j, k),
                                     MolTransforms::getAngleDeg(conf, i, j, k)};
        });
        checkSameMeasurement(*mol, rdmol, confId, [=](const auto &conf) {
          return std::vector<double>{
              MolTransforms::getDihedralRad(conf, i, j, k, l),
              MolTransforms::getDihedralDeg(conf, i, j, k, l)};
        });
      };
      forEachPath(*mol, check);
      // an atom that isn't there, and one named twice
      check(numAtoms, 0, 0, 0);
      check(0, numAtoms, 0, 0);
      check(0, 1, numAtoms, 0);
      check(0, 1, 2, numAtoms);
      check(0, 0, 1, 2);
      check(0, 1, 1, 2);
      check(0, 1, 2, 2);
    }
  }
}

TEST_CASE("Moving an RDMol's conformer matches moving an ROMol's") {
  RDGeom::Transform3D trans;
  trans.SetRotation(0.7, RDGeom::Point3D(0.6, 0.0, 0.8));
  trans.SetTranslation(RDGeom::Point3D(1, -2, 3));
  for (const auto &mol : molecules()) {
    INFO(MolToSmiles(*mol));
    for (const int confId : {7, 2}) {
      checkSameChange(*mol, confId, [&trans](auto &&conf) {
        MolTransforms::transformConformer(conf, trans);
      });
      const RDGeom::Point3D center(1, 2, 3);
      for (const auto *c :
           {static_cast<const RDGeom::Point3D *>(nullptr), &center}) {
        for (const bool ignoreHs : {false, true}) {
          checkSameChange(*mol, confId, [=](auto &&conf) {
            MolTransforms::canonicalizeConformer(conf, c, ignoreHs, ignoreHs);
          });
        }
      }
      checkSameChange(*mol, confId, [](auto &&conf) {
        MolTransforms::canonicalizeMol(conf.getOwningMol(), true, false);
      });
    }
  }
}

TEST_CASE("Setting lengths, angles, and dihedrals of an RDMol matches ROMol") {
  for (const auto &mol : molecules()) {
    INFO(MolToSmiles(*mol));
    const auto numAtoms = mol->getNumAtoms();
    unsigned int numPaths = 0;
    const auto check = [&](unsigned int i, unsigned int j, unsigned int k,
                           unsigned int l) {
      // each path tests one conformer
      const int confId = ++numPaths % 2 ? 7 : 2;
      INFO("conformer " << confId << ", atoms " << i << " " << j << " " << k
                        << " " << l);
      checkSameChange(*mol, confId, [=](auto &&conf) {
        MolTransforms::setBondLength(conf, i, j, 1.7);
      });
      checkSameChange(*mol, confId, [=](auto &&conf) {
        MolTransforms::setAngleRad(conf, i, j, k, 1.9);
      });
      checkSameChange(*mol, confId, [=](auto &&conf) {
        MolTransforms::setAngleDeg(conf, i, j, k, 100.0);
      });
      checkSameChange(*mol, confId, [=](auto &&conf) {
        MolTransforms::setDihedralRad(conf, i, j, k, l, -2.5);
      });
      checkSameChange(*mol, confId, [=](auto &&conf) {
        MolTransforms::setDihedralDeg(conf, i, j, k, l, 60.0);
      });
    };
    forEachPath(*mol, [&](unsigned int i, unsigned int j, unsigned int k,
                          unsigned int l) {
      if (numPaths < 12) {
        check(i, j, k, l);
      }
    });
    // atoms that aren't there, aren't bonded, or are named twice
    check(numAtoms, 0, 0, 0);
    check(0, 1, 2, numAtoms);
    check(0, numAtoms - 1, 1, 2);
    check(0, 1, 1, 0);
  }
}

TEST_CASE("Measurements of an RDMol throw as those of an ROMol do") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CC1CC1CCO"));
  std::mt19937 generator(1);
  addRandomConformer(*mol, 0, true, generator);
  auto rdmol = toRDMol(*mol);
  const RDMolConformer conf(rdmol);
  CHECK_THROWS_WITH(MolTransforms::setBondLength(conf, 1, 2, 1.0),
                    ContainsSubstring("must not belong to a ring"));
  CHECK_THROWS_WITH(MolTransforms::setBondLength(conf, 0, 6, 1.0),
                    ContainsSubstring("must be bonded"));
  CHECK_THROWS_WITH(MolTransforms::setAngleRad(conf, 1, 2, 3, 1.0),
                    ContainsSubstring("must not both belong to a ring"));
  CHECK_THROWS_WITH(MolTransforms::setDihedralRad(conf, 0, 1, 2, 3, 1.0),
                    ContainsSubstring("must not belong to a ring"));
  conf.setAtomPos(5, conf.getAtomPos(4));
  CHECK_THROWS_WITH(MolTransforms::getAngleRad(conf, 4, 5, 6),
                    ContainsSubstring("identical 3D coordinates"));
  CHECK_THROWS_WITH(MolTransforms::setDihedralRad(conf, 3, 4, 5, 6, 1.0),
                    ContainsSubstring("identical 3D coordinates"));
  CHECK_THROWS_AS(MolTransforms::getBondLength(conf, 0, 7), Invar::Invariant);
}

TEST_CASE("Canonicalizing an RDMol reaches conformers that share an ID") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CCO"));
  std::mt19937 generator(1);
  addRandomConformer(*mol, 3, true, generator);
  addRandomConformer(*mol, 3, true, generator);
  auto rdmol = toRDMol(*mol);
  MolTransforms::canonicalizeMol(rdmol);
  MolTransforms::canonicalizeMol(*mol);
  std::uint32_t index = 0;
  for (auto conf = mol->beginConformers(); conf != mol->endConformers();
       ++conf) {
    checkSameOutcome(
        {"", positionsOf(**conf)},
        {"", positionsOf(ConstConformer::byIndex(rdmol, index++))});
  }
}

TEST_CASE("Threads measure one shared const RDMol", "[threads]") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CC(C)CC(N)C(=O)O"));
  std::mt19937 generator(1);
  addRandomConformer(*mol, 0, true, generator);
  const auto rdmol = toRDMol(*mol);
  const auto measure = [&rdmol] {
    const RDMolConformer conf(rdmol);
    auto res = valuesOf(*MolTransforms::computeCanonicalTransform(conf));
#ifdef RDK_HAS_EIGEN3
    Eigen::Matrix3d axes;
    Eigen::Vector3d moments;
    MolTransforms::computePrincipalAxesAndMoments(conf, axes, moments);
    res.insert(res.end(), moments.begin(), moments.end());
#endif
    res.push_back(MolTransforms::getDihedralDeg(conf, 0, 1, 3, 4));
    return res;
  };
  std::vector<std::vector<double>> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&measure, &result] { result = measure(); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == measure());
  }
}
