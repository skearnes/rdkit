//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Tests of the force fields of RDMols, which are those of ROMols.
#include <catch2/catch_all.hpp>

#include <ForceField/ForceField.h>
#include <ForceField/UFF/DistanceConstraint.h>
#include <ForceField/UFF/Params.h>
#include <Geometry/point.h>
#include <GraphMol/DistGeomHelpers/Embedder.h>
#include <GraphMol/ForceFieldHelpers/FFConvenience.h>
#include <GraphMol/ForceFieldHelpers/UFF/AtomTyper.h>
#include <GraphMol/ForceFieldHelpers/UFF/Builder.h>
#include <GraphMol/ForceFieldHelpers/UFF/UFF.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConformer.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_checks.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

using namespace RDKit;

namespace {
//! A molecule with its hydrogens, and conformers whose IDs are 7, 2, and 4.
std::unique_ptr<RWMol> embed(const std::string &smiles) {
  auto mol = v2::SmilesParse::MolFromSmiles(smiles);
  REQUIRE(mol);
  MolOps::addHs(*mol);
  auto params = DGeomHelpers::ETKDGv3;
  params.randomSeed = 42;
  params.useRandomCoords = true;
  REQUIRE(DGeomHelpers::EmbedMultipleConfs(*mol, 3, params).size() == 3);
  const int confIds[] = {7, 2, 4};
  for (auto conf = mol->beginConformers(); conf != mol->endConformers();
       ++conf) {
    (*conf)->setId(confIds[(*conf)->getId()]);
  }
  return mol;
}

//! Molecules with every kind of contribution, and some without parameters.
const std::vector<std::string> smilesToTest{
    "CCO",
    "CC(=O)[O-].[NH4+]",
    "CNC(=O)c1ccccc1",
    "C=CC1CC1",
    "C1CCC1",
    "C1=CC=CN1",
    "CC#N",
    "CSSC",
    "OO",
    "CP(C)C",
    "C[As](C)C",
    "CS(=O)(=O)O",
    "C[Si](C)(C)Br",
    "OB(O)c1ccccc1I",
    "FP(F)(F)(F)F",
    "Cl[Pt@SP1](Cl)(<-N)<-N",
    "F[Ti@OH1-2](F)(F)(F)(F)F",
    "*CC",
    "CC*",
};

//! The IDs and positions of the conformers.
template <class Mol>
std::vector<double> conformersOf(const Mol &molecule) {
  const Shared::MolHandle mol(molecule);
  std::vector<double> res;
  for (auto conf = mol.beginConformers(); conf != mol.endConformers(); ++conf) {
    res.push_back((*conf)->getId());
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      const auto pos = (*conf)->getAtomPos(i);
      res.insert(res.end(), {pos.x, pos.y, pos.z});
    }
  }
  return res;
}

std::vector<double> coordinatesOf(const RDGeom::POINT3D_VECT &positions) {
  std::vector<double> res;
  for (const auto &pos : positions) {
    res.insert(res.end(), {pos.x, pos.y, pos.z});
  }
  return res;
}

//! Checks that two lists have the same size, and values that differ by no more
//! than the tolerance times the largest of them, or the tolerance if larger.
void checkClose(const std::vector<double> &actual,
                const std::vector<double> &expected, double tolerance) {
  REQUIRE(actual.size() == expected.size());
  double largest = 1.0;
  double difference = 0.0;
  for (std::size_t i = 0; i < expected.size(); ++i) {
    largest = std::max(largest, std::abs(expected[i]));
    // a NaN is as far as can be from anything
    const double here = std::abs(actual[i] - expected[i]);
    difference = here <= difference ? difference : here;
  }
  CHECK(difference <= tolerance * largest);
}

//! Checks that two force fields have the same points, contributions, energy,
//! and gradient. The contributions may come in different orders.
void checkSameForceField(ForceFields::ForceField &actual,
                         ForceFields::ForceField &expected) {
  actual.initialize();
  expected.initialize();
  REQUIRE(actual.numPoints() == expected.numPoints());
  CHECK(actual.dimension() == expected.dimension());
  for (unsigned int i = 0; i < expected.numPoints(); ++i) {
    for (unsigned int j = 0; j < 3; ++j) {
      CHECK((*actual.positions()[i])[j] == (*expected.positions()[i])[j]);
    }
  }
  std::vector<double> actualContribs;
  std::vector<double> expectedContribs;
  const double actualEnergy = actual.calcEnergy(&actualContribs);
  const double expectedEnergy = expected.calcEnergy(&expectedContribs);
  std::sort(actualContribs.begin(), actualContribs.end());
  std::sort(expectedContribs.begin(), expectedContribs.end());
  checkClose(actualContribs, expectedContribs, 1e-12);
  checkClose({actualEnergy}, {expectedEnergy}, 1e-10);
  std::vector<double> actualGradient(3 * actual.numPoints());
  std::vector<double> expectedGradient(3 * expected.numPoints());
  actual.calcGrad(actualGradient.data());
  expected.calcGrad(expectedGradient.data());
  checkClose(actualGradient, expectedGradient, 1e-10);
}

std::vector<double> flatten(
    const std::vector<std::pair<int, double>> &results) {
  std::vector<double> res;
  for (const auto &[needsMore, energy] : results) {
    res.insert(res.end(), {static_cast<double>(needsMore), energy});
  }
  return res;
}
}  // namespace

TEST_CASE("UFF atom types of an RDMol match ROMol's") {
  for (const std::string smiles :
       {"CCO",        "c1ccccc1C#N", "[Fe+2]",        "[Fe+3]",
        "[Fe]",       "[Na+].[Cl-]", "[Mg+2]",        "[NH4+]",
        "CP(C)(C)=O", "OP(O)(O)=O",  "S(=O)(=O)(O)O", "CSC",
        "[Cu+]",      "[U]",         "[Og]",          "*C",
        "B",          "[H][H]",      "c1ccsc1",       "C[N+](C)(C)C",
        "[Al+3]",     "O=[Ti]=O",    "F[Xe]F",        "Cl[Pd](Cl)(Cl)Cl",
        "[Zn+2]"}) {
    CAPTURE(smiles);
    const auto mol = v2::SmilesParse::MolFromSmiles(smiles);
    REQUIRE(mol);
    const auto rdmol = toRDMol(*mol);
    CHECK(UFF::getAtomTypes(rdmol) == UFF::getAtomTypes(*mol));
    for (const auto atom : mol->atoms()) {
      const auto idx = atom->getIdx();
      CHECK(UFF::Tools::getAtomLabel(rdmol, idx) ==
            UFF::Tools::getAtomLabel(atom));
      for (const bool tolerate : {false, true}) {
        std::string expected = "key";
        std::string actual = "key";
        UFF::Tools::addAtomChargeFlags(atom, expected, tolerate);
        UFF::Tools::addAtomChargeFlags(rdmol, idx, actual, tolerate);
        CHECK(actual == expected);
      }
    }
    std::string key;
    // the argument that is out of range
    CHECK_THROWS_WITH(UFF::Tools::getAtomLabel(rdmol, rdmol.getNumAtoms()),
                      "atomIdx");
    CHECK_THROWS_WITH(
        UFF::Tools::addAtomChargeFlags(rdmol, rdmol.getNumAtoms(), key),
        "atomIdx");
  }
}

TEST_CASE("UFF parameters of an RDMol match ROMol's") {
  for (const std::string smiles :
       {"CC(=O)NO", "C=CCS", "CC(C)=O", "OOSC", "N#CC1CC1", "CP(C)C", "*CO",
        "O=CC=N", "C[As](C)O"}) {
    CAPTURE(smiles);
    const auto mol = v2::SmilesParse::MolFromSmiles(smiles);
    REQUIRE(mol);
    const auto rdmol = toRDMol(*mol);
    const auto numAtoms = mol->getNumAtoms();
    // one past the last atom gives the same exception
    const auto outcomeOf = [](const auto &call) {
      try {
        return call();
      } catch (const Invar::Invariant &) {
        return std::vector<double>{-1.0};
      }
    };
    const auto bond = [&](const auto &m, unsigned int i, unsigned int j) {
      return outcomeOf([&] {
        ForceFields::UFF::UFFBond params;
        return UFF::getUFFBondStretchParams(m, i, j, params)
                   ? std::vector{params.kb, params.r0}
                   : std::vector<double>();
      });
    };
    const auto vdw = [&](const auto &m, unsigned int i, unsigned int j) {
      return outcomeOf([&] {
        ForceFields::UFF::UFFVdW params;
        return UFF::getUFFVdWParams(m, i, j, params)
                   ? std::vector{params.x_ij, params.D_ij}
                   : std::vector<double>();
      });
    };
    const auto angle = [&](const auto &m, unsigned int i, unsigned int j,
                           unsigned int k) {
      return outcomeOf([&] {
        ForceFields::UFF::UFFAngle params;
        return UFF::getUFFAngleBendParams(m, i, j, k, params)
                   ? std::vector{params.ka, params.theta0}
                   : std::vector<double>();
      });
    };
    const auto torsion = [&](const auto &m, unsigned int i, unsigned int j,
                             unsigned int k, unsigned int l) {
      return outcomeOf([&] {
        ForceFields::UFF::UFFTor params;
        return UFF::getUFFTorsionParams(m, i, j, k, l, params)
                   ? std::vector{params.V}
                   : std::vector<double>();
      });
    };
    const auto inversion = [&](const auto &m, unsigned int i, unsigned int j,
                               unsigned int k, unsigned int l) {
      return outcomeOf([&] {
        ForceFields::UFF::UFFInv params;
        return UFF::getUFFInversionParams(m, i, j, k, l, params)
                   ? std::vector{params.K}
                   : std::vector<double>();
      });
    };
    for (unsigned int i = 0; i <= numAtoms; ++i) {
      for (unsigned int j = 0; j <= numAtoms; ++j) {
        CAPTURE(i, j);
        CHECK(bond(rdmol, i, j) == bond(*mol, i, j));
        CHECK(vdw(rdmol, i, j) == vdw(*mol, i, j));
        for (unsigned int k = 0; k <= numAtoms; ++k) {
          CAPTURE(k);
          CHECK(angle(rdmol, i, j, k) == angle(*mol, i, j, k));
          for (unsigned int l = 0; l <= numAtoms; ++l) {
            CAPTURE(l);
            CHECK(torsion(rdmol, i, j, k, l) == torsion(*mol, i, j, k, l));
            CHECK(inversion(rdmol, i, j, k, l) == inversion(*mol, i, j, k, l));
          }
        }
      }
    }
    ForceFields::UFF::UFFVdW params;
    CHECK_THROWS_WITH(UFF::getUFFVdWParams(rdmol, numAtoms, 0, params),
                      "idx[i]");
  }
}

TEST_CASE("UFF force fields of an RDMol match ROMol's") {
  for (const auto &smiles : smilesToTest) {
    CAPTURE(smiles);
    const auto mol = embed(smiles);
    const auto rdmol = toRDMol(*mol);
    for (const int confId : {-1, 2}) {
      for (const double vdwThresh : {2.0, 100.0}) {
        for (const bool ignoreInterfrag : {false, true}) {
          CAPTURE(confId, vdwThresh, ignoreInterfrag);
          const std::unique_ptr<ForceFields::ForceField> expected(
              UFF::constructForceField(*mol, vdwThresh, confId,
                                       ignoreInterfrag));
          // what the vector held is gone
          RDGeom::POINT3D_VECT positions(1);
          const auto actual = UFF::constructForceField(
              rdmol, positions, vdwThresh, confId, ignoreInterfrag);
          REQUIRE(positions.size() == mol->getNumAtoms());
          for (std::size_t i = 0; i < positions.size(); ++i) {
            CHECK(actual->positions()[i] == &positions[i]);
          }
          checkSameForceField(*actual, *expected);

          RDGeom::POINT3D_VECT positions2;
          const auto actual2 = UFF::constructForceField(
              rdmol, positions2, UFF::getAtomTypes(rdmol).first, vdwThresh,
              confId, ignoreInterfrag);
          checkSameForceField(*actual2, *expected);
        }
      }
    }
    RDGeom::POINT3D_VECT positions;
    CHECK_THROWS_AS(UFF::constructForceField(rdmol, positions, 100.0, 3),
                    ConformerException);
    UFF::AtomicParamVect tooFew(mol->getNumAtoms() - 1);
    CHECK_THROWS_AS(UFF::constructForceField(rdmol, positions, tooFew),
                    Invar::Invariant);
    // the molecule is as it was
    CHECK(conformersOf(rdmol) == conformersOf(*mol));
  }
}

TEST_CASE("Molecules without UFF parameters have the same force fields") {
  // no contributions, since every bond and angle has the sulfur
  const auto noContribs = embed("FS(F)(F)(F)(F)F");
  auto rdNoContribs = toRDMol(*noContribs);
  const std::unique_ptr<ForceFields::ForceField> expected(
      UFF::constructForceField(*noContribs));
  RDGeom::POINT3D_VECT positions;
  const auto actual = UFF::constructForceField(rdNoContribs, positions);
  checkSameForceField(*actual, *expected);
  CHECK(actual->contribs().empty());
  CHECK(UFF::UFFOptimizeMolecule(rdNoContribs) == std::pair(0, 0.0));
  CHECK(conformersOf(rdNoContribs) == conformersOf(*noContribs));

  // the angles of a trigonal bipyramid need them
  const auto bipyramid = embed("Cl[Nb](Cl)(Cl)(Cl)Cl");
  const auto rdBipyramid = toRDMol(*bipyramid);
  CHECK_THROWS_AS(UFF::constructForceField(*bipyramid), Invar::Invariant);
  CHECK_THROWS_AS(UFF::constructForceField(rdBipyramid, positions),
                  Invar::Invariant);
}

TEST_CASE(
    "The steps of building a UFF force field for an RDMol match ROMol's") {
  for (const auto &smiles : smilesToTest) {
    CAPTURE(smiles);
    const auto mol = embed(smiles);
    const auto rdmol = toRDMol(*mol);
    const auto params = UFF::getAtomTypes(*mol).first;
    const auto numAtoms = mol->getNumAtoms();

    auto expectedMatrix = UFF::Tools::buildNeighborMatrix(*mol);
    auto actualMatrix = UFF::Tools::buildNeighborMatrix(rdmol);
    for (unsigned int i = 0; i < numAtoms; ++i) {
      for (unsigned int j = i; j < numAtoms; ++j) {
        const auto pos = UFF::Tools::twoBitCellPos(numAtoms, i, j);
        CHECK(UFF::Tools::getTwoBitCell(actualMatrix, pos) ==
              UFF::Tools::getTwoBitCell(expectedMatrix, pos));
      }
    }

    // what each step alone adds
    const auto check = [&](const auto &add) {
      const auto expected =
          ForceFieldsHelper::createEmptyForceFieldForMol(*mol);
      RDGeom::POINT3D_VECT positions;
      const auto actual =
          ForceFieldsHelper::createEmptyForceFieldForMol(rdmol, positions);
      add(static_cast<const ROMol &>(*mol), expected.get());
      add(rdmol, actual.get());
      checkSameForceField(*actual, *expected);
      return actual->contribs().size();
    };
    CHECK(check([&](const auto &m, auto *field) {
            UFF::Tools::addBonds(m, params, field);
          }) <= mol->getNumBonds());
    check([&](const auto &m, auto *field) {
      UFF::Tools::addAngles(m, params, field);
    });
    check([&](const auto &m, auto *field) {
      UFF::Tools::addNonbonded(m, 4, params, field, expectedMatrix, 5.0, false);
    });
    check([&](const auto &m, auto *field) {
      UFF::Tools::addInversions(m, params, field);
    });
    const auto numTorsions = check([&](const auto &m, auto *field) {
      UFF::Tools::addTorsions(m, params, field);
    });
    // only the torsions of the bonds that match
    const auto numOfCarbons = check([&](const auto &m, auto *field) {
      UFF::Tools::addTorsions(m, params, field, "[#6]-[#6]");
    });
    CHECK(numOfCarbons <= numTorsions);
  }
}

TEST_CASE("Optimizing an RDMol with UFF matches ROMol") {
  for (const auto &smiles : smilesToTest) {
    CAPTURE(smiles);
    const auto mol = embed(smiles);
    const auto rdmol = toRDMol(*mol);
    for (const int maxIters : {2, 1000}) {
      CAPTURE(maxIters);
      // small differences grow with the number of steps
      const double tolerance = maxIters == 2 ? 1e-9 : 1e-3;
      for (const int confId : {-1, 4}) {
        RWMol expected(*mol);
        auto actual = RDMol(rdmol);
        const auto expectedResult =
            UFF::UFFOptimizeMolecule(expected, maxIters, 5.0, confId);
        const auto actualResult =
            UFF::UFFOptimizeMolecule(actual, maxIters, 5.0, confId);
        checkClose(flatten({actualResult}), flatten({expectedResult}),
                   tolerance);
        checkClose(conformersOf(actual), conformersOf(expected), tolerance);
        // no other conformer moved
        for (const int other : {7, 2, 4}) {
          const bool moved =
              coordinatesOf(RDMolConformer(actual, other).copyPositions()) !=
              coordinatesOf(RDMolConformer(rdmol, other).copyPositions());
          CHECK(moved == (other == (confId == -1 ? 7 : confId)));
        }
      }
      RWMol expected(*mol);
      auto actual = RDMol(rdmol);
      std::vector<std::pair<int, double>> expectedResults;
      std::vector<std::pair<int, double>> actualResults(7);
      UFF::UFFOptimizeMoleculeConfs(expected, expectedResults, 1, maxIters, 5.0,
                                    false);
      UFF::UFFOptimizeMoleculeConfs(actual, actualResults, 1, maxIters, 5.0,
                                    false);
      checkClose(flatten(actualResults), flatten(expectedResults), tolerance);
      checkClose(conformersOf(actual), conformersOf(expected), tolerance);
    }
  }
}

TEST_CASE("A force field with constraints optimizes the conformers of an RDMol",
          "[threads]") {
  const auto mol = embed("OCCCC");
  const auto rdmol = toRDMol(*mol);
  // pulls the ends of the chain together, and the oxygen to a fixed point
  const auto constrain = [&](ForceFields::ForceField &field,
                             RDGeom::Point3D &extra) {
    field.positions().push_back(&extra);
    field.fixedPoints().push_back(field.positions().size() - 1);
    field.initialize();
    field.contribs().emplace_back(new ForceFields::DistanceConstraintContrib(
        &field, 0, 4, 2.0, 2.5, 100.0));
    field.contribs().emplace_back(new ForceFields::DistanceConstraintContrib(
        &field, 0, field.positions().size() - 1, 0.0, 0.5, 100.0));
  };

  for (const int numThreads : {1, 3}) {
    CAPTURE(numThreads);
    RWMol expected(*mol);
    RDGeom::Point3D expectedExtra(1.0, 2.0, 3.0);
    const std::unique_ptr<ForceFields::ForceField> expectedField(
        UFF::constructForceField(expected));
    constrain(*expectedField, expectedExtra);
    std::vector<std::pair<int, double>> expectedResults;
    ForceFieldsHelper::OptimizeMoleculeConfs(expected, *expectedField,
                                             expectedResults, numThreads, 2000);

    auto actual = RDMol(rdmol);
    RDGeom::Point3D actualExtra(1.0, 2.0, 3.0);
    RDGeom::POINT3D_VECT positions;
    const auto actualField = UFF::constructForceField(rdmol, positions);
    constrain(*actualField, actualExtra);
    std::vector<std::pair<int, double>> actualResults;
    ForceFieldsHelper::OptimizeMoleculeConfs(actual, *actualField,
                                             actualResults, numThreads, 2000);
    checkClose(flatten(actualResults), flatten(expectedResults), 1e-3);
    checkClose(conformersOf(actual), conformersOf(expected), 1e-3);
    CHECK((actualExtra - expectedExtra).length() == 0.0);
    for (const int confId : {7, 2, 4}) {
      const RDMolConformer conf(std::as_const(actual), confId);
      CHECK((conf.getAtomPos(0) - conf.getAtomPos(4)).length() < 3.0);
      CHECK((conf.getAtomPos(0) - actualExtra).length() < 0.6);
    }
  }

  // a field with fewer points than the molecule has atoms
  RDGeom::POINT3D_VECT onePosition(1);
  ForceFields::ForceField tooSmall;
  tooSmall.positions().push_back(&onePosition[0]);
  auto unchanged = RDMol(rdmol);
  std::vector<std::pair<int, double>> results;
  for (const int numThreads : {1, 3}) {
    CHECK_THROWS_AS(ForceFieldsHelper::OptimizeMoleculeConfs(
                        unchanged, tooSmall, results, numThreads, 10),
                    Invar::Invariant);
  }
  CHECK(conformersOf(unchanged) == conformersOf(rdmol));
}

TEST_CASE("Threads optimize the conformers of an RDMol", "[threads]") {
  for (const std::string smiles : {"CCOC(=O)c1ccccc1", "CCO"}) {
    CAPTURE(smiles);
    const auto mol = embed(smiles);
    const auto rdmol = toRDMol(*mol);
    const auto optimize = [&](int numThreads) {
      auto res = RDMol(rdmol);
      std::vector<std::pair<int, double>> results;
      UFF::UFFOptimizeMoleculeConfs(res, results, numThreads);
      auto values = conformersOf(res);
      const auto flat = flatten(results);
      values.insert(values.end(), flat.begin(), flat.end());
      return values;
    };
    const auto expected = optimize(1);
    // more threads than conformers, and all that there are
    for (const int numThreads : {2, 5, 0}) {
      CAPTURE(numThreads);
      CHECK(optimize(numThreads) == expected);
    }

    RWMol romol(*mol);
    std::vector<std::pair<int, double>> results;
    UFF::UFFOptimizeMoleculeConfs(romol, results, 2);
    RWMol romol1(*mol);
    std::vector<std::pair<int, double>> results1;
    UFF::UFFOptimizeMoleculeConfs(romol1, results1, 1);
    CHECK(results == results1);
    CHECK(conformersOf(romol) == conformersOf(romol1));
  }
}

TEST_CASE("Threads build UFF force fields of one const RDMol", "[threads]") {
  const auto mol = embed("CC(=O)Nc1ccccc1");
  const auto rdmol = toRDMol(*mol);
  const auto energies = [&rdmol] {
    std::vector<double> res;
    for (const int confId : {7, 2, 4}) {
      RDGeom::POINT3D_VECT positions;
      const auto field =
          UFF::constructForceField(rdmol, positions, 100.0, confId);
      field->initialize();
      res.push_back(field->calcEnergy());
    }
    return res;
  };
  std::vector<std::vector<double>> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&result, &energies] { result = energies(); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == energies());
  }
}

TEST_CASE("RDMols without conformers or atoms have no UFF force field") {
  auto mol = toRDMol(*v2::SmilesParse::MolFromSmiles("CC"));
  RDGeom::POINT3D_VECT positions;
  std::vector<std::pair<int, double>> results;
  CHECK_THROWS_AS(UFF::constructForceField(mol, positions), ConformerException);
  CHECK_THROWS_AS(UFF::UFFOptimizeMolecule(mol), ConformerException);
  CHECK_THROWS_AS(UFF::UFFOptimizeMoleculeConfs(mol, results),
                  ConformerException);
  CHECK_THROWS_AS(
      ForceFieldsHelper::createEmptyForceFieldForMol(mol, positions),
      ConformerException);

  // as for an ROMol, a field for other coordinates may be for no conformers
  ForceFields::ForceField field;
  ForceFieldsHelper::OptimizeMoleculeConfs(mol, field, results);
  CHECK(results.empty());
}

TEST_CASE("The positions of an RDMol's conformer are set together") {
  const auto mol = embed("CO");
  auto rdmol = toRDMol(*mol);
  const RDMolConformer conf(rdmol, 2);
  auto positions = conf.copyPositions();
  for (auto &position : positions) {
    position += RDGeom::Point3D(1.0, 2.0, 3.0);
  }
  conf.setPositions(positions);
  CHECK(coordinatesOf(conf.copyPositions()) == coordinatesOf(positions));
  CHECK(coordinatesOf(RDMolConformer(rdmol, 4).copyPositions()) ==
        coordinatesOf(mol->getConformer(4).getPositions()));
  positions.pop_back();
  CHECK_THROWS_AS(conf.setPositions(positions), Invar::Invariant);
}
