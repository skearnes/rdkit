//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>

#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/CIPLabeler/TooManyNodesException.h>
#include <GraphMol/CIPLabeler/V2/CIPLabeler.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/V2/PropToken.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>

#include <cstdlib>
#include <future>
#include <memory>
#include <string>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using RDKit::v2::RDMol;
using RDKit::v2::toRDMol;
namespace v1CIP = RDKit::CIPLabeler;
namespace v2CIP = RDKit::v2::CIPLabeler;

namespace {

// Enough for every test molecule, and a bound on pathological ones.
constexpr unsigned int maxIterations = 1000000;

//! What labeling leaves on a molecule.
struct Labels {
  std::vector<std::string> atomCodes;
  std::vector<std::vector<unsigned int>> atomOrders;
  std::vector<std::string> bondCodes;
  std::vector<std::vector<unsigned int>> bondOrders;
  std::vector<int> bondStereos;
  std::vector<std::vector<int>> stereoAtoms;
  bool computed = false;
};

Labels readLabels(const ROMol &mol) {
  Labels labels;
  for (const auto atom : mol.atoms()) {
    auto &code = labels.atomCodes.emplace_back();
    atom->getPropIfPresent(common_properties::_CIPCode, code);
    auto &order = labels.atomOrders.emplace_back();
    atom->getPropIfPresent(common_properties::_CIPNeighborOrder, order);
  }
  for (const auto bond : mol.bonds()) {
    auto &code = labels.bondCodes.emplace_back();
    bond->getPropIfPresent(common_properties::_CIPCode, code);
    auto &order = labels.bondOrders.emplace_back();
    bond->getPropIfPresent(common_properties::_CIPNeighborOrder, order);
    labels.bondStereos.push_back(bond->getStereo());
    labels.stereoAtoms.push_back(bond->getStereoAtoms());
  }
  labels.computed = mol.hasProp(common_properties::_CIPComputed);
  return labels;
}

Labels readLabels(const RDMol &mol) {
  Labels labels;
  const v2::PropToken orderToken(common_properties::_CIPNeighborOrder);
  for (atomindex_t atom = 0; atom < mol.getNumAtoms(); ++atom) {
    auto &code = labels.atomCodes.emplace_back();
    mol.getAtomPropIfPresent(v2::common_properties::_CIPCodeToken, atom, code);
    auto &order = labels.atomOrders.emplace_back();
    mol.getAtomPropIfPresent(orderToken, atom, order);
  }
  for (std::uint32_t bond = 0; bond < mol.getNumBonds(); ++bond) {
    auto &code = labels.bondCodes.emplace_back();
    mol.getBondPropIfPresent(v2::common_properties::_CIPCodeToken, bond, code);
    auto &order = labels.bondOrders.emplace_back();
    mol.getBondPropIfPresent(orderToken, bond, order);
    labels.bondStereos.push_back(
        static_cast<int>(mol.getBond(bond).getStereo()));
    auto &stereoAtoms = labels.stereoAtoms.emplace_back();
    if (mol.hasBondStereoAtoms(bond)) {
      const auto *atoms = mol.getBondStereoAtoms(bond);
      stereoAtoms = {static_cast<int>(atoms[0]), static_cast<int>(atoms[1])};
    }
  }
  labels.computed = mol.hasProp(v2::common_properties::_CIPComputedToken);
  return labels;
}

//! Labels the molecule, and returns how labeling ended.
template <class Mol, class Label>
std::string label(Mol &mol, Label assign) {
  try {
    assign(mol);
    return "labeled";
  } catch (const v1CIP::MaxIterationsExceeded &) {
    return "max iterations";
  } catch (const v1CIP::TooManyNodesException &) {
    return "too many nodes";
  }
}

std::string v1Label(ROMol &mol) {
  return label(mol, [](ROMol &m) { v1CIP::assignCIPLabels(m, maxIterations); });
}

std::string v2Label(RDMol &mol) {
  return label(mol, [](RDMol &m) { v2CIP::assignCIPLabels(m, maxIterations); });
}

void checkSame(const Labels &v1, const Labels &v2) {
  CHECK(v2.atomCodes == v1.atomCodes);
  CHECK(v2.atomOrders == v1.atomOrders);
  CHECK(v2.bondCodes == v1.bondCodes);
  CHECK(v2.bondOrders == v1.bondOrders);
  CHECK(v2.bondStereos == v1.bondStereos);
  CHECK(v2.stereoAtoms == v1.stereoAtoms);
  CHECK(v2.computed == v1.computed);
}

//! Stereo cases from CIPLabeler's own tests: pseudoasymmetric centers,
//! stereo double bonds, Rule 6, and stereo on phosphorus and arsenic.
const std::vector<std::string> &cipSmiles() {
  static const std::vector<std::string> smiles = {
      "C/C=C(C)/N",
      "C1C[C@H](C)C(=O)C[C@H]1O",
      "CC1(OC2=C(C=3NC[C@@]4(C3C=C2)C([C@@H]5C[C@@]67C(N([C@]5(C4)CN6CC[C@@]"
      "7(C)O)C)=O)(C)C)OC=C1)C",
      "CC\\C(\\C(\\C)=N\\O)=N\\O",
      "[2H]/C(=C(/[1H])\\[H])/[H]",
      "*C1C[C@H](CCC)[C@@H](C)[C@H](C)C1",
      "*[C@](F)(Cl)Br",
      "Br[C@H](Cl)F",
      "C1/C(=C2\\C[C@H]3CCCC[C@H]3C2)C[C@H]2CCCC[C@@H]12",
      "C1CC[C@H]2C/C(=C3\\C[C@H]4CCCC[C@H]4C3)C[C@H]2C1",
      "CC[C@H](C)CCCCC[C@H]1CC[C@@H](C)CC1",
      "C[C@H](Cl)CC[C@H](Cl)C",
      "C\\C=C/[C@@H](\\C=C\\C)[C@H](C)[C@H](\\C=C/C)\\C=C\\C",
      "C\\C=C/[C@@H](\\C=C\\O)[C@H](C)[C@H](\\C=C/C)\\C=C\\O",
      "OC(=O)[C@H]1CC[C@@H](CC1)O[C@@H](F)Cl",
      "OC(=O)[C@H]1CC[C@@H](CC1)O[CH](Cl)Cl",
      "C\\C=C\\C=C/C",
      "C[P@](C1CCCC1)C1=CC=CC=C1",
      "C[As@@](C1CCCC1)C1=CC=CC=C1",
      "C[P@H]C1CCCCC1",
      "[CH-]1C=CC=C1",
      "C[C@H]1CC[C@@H](C)CC1",
      "C[C@@H]1C[C@H](C)C[C@@H](C)C1"};
  return smiles;
}

//! The test molecules, as SMILES or CXSMILES with a label for messages.
std::vector<v2::test::LabeledSmiles> testSmiles() {
  std::vector<v2::test::LabeledSmiles> result;
  for (const auto &smiles : cipSmiles()) {
    result.push_back({smiles, "CIPLabeler: " + smiles});
  }
  for (const auto &smiles : v2::test::corpus()) {
    result.push_back({smiles, "corpus: " + smiles});
  }
  const auto &bench = v2::test::benchSmiles();
  result.insert(result.end(), bench.begin(), bench.end());
  return result;
}

//! The test molecules parsed by v1, with v1's stereo perception.
std::vector<std::unique_ptr<RWMol>> testMolecules() {
  UseLegacyStereoPerceptionFixture newStereo(false);
  std::vector<std::unique_ptr<RWMol>> mols;
  for (const auto &[smiles, label] : testSmiles()) {
    std::unique_ptr<RWMol> mol;
    try {
      mol.reset(SmilesToMol(smiles));
    } catch (const std::exception &) {
    }
    if (mol) {
      mols.push_back(std::move(mol));
    }
  }
  return mols;
}

}  // namespace

TEST_CASE("v2 assigns the labels v1 does", "[accurateCIP][v2]") {
  unsigned int labeledAtoms = 0;
  unsigned int labeledBonds = 0;
  for (const auto &mol : testMolecules()) {
    INFO(MolToCXSmiles(*mol));
    RDMol rdmol = toRDMol(*mol);
    CHECK(v2Label(rdmol) == v1Label(*mol));
    const auto v2 = readLabels(rdmol);
    checkSame(readLabels(*mol), v2);
    for (const auto &code : v2.atomCodes) {
      labeledAtoms += !code.empty();
    }
    for (const auto &code : v2.bondCodes) {
      labeledBonds += !code.empty();
    }
  }
  // The comparison covers labeled stereocenters and double bonds, not only
  // their absence.
  CHECK(labeledAtoms >= 1000);
  CHECK(labeledBonds >= 100);
}

TEST_CASE("v2 labels atropisomers as v1 does", "[accurateCIP][v2]") {
  UseLegacyStereoPerceptionFixture newStereo(false);
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase);
  const std::vector<std::string> files = {
      "BMS-986142_atrop5.sdf", "BMS-986142_atrop1.sdf", "BMS-986142_atrop2.sdf",
      "JDQ443_atrop1.sdf",     "JDQ443_atrop2.sdf",     "Mrtx1719_atrop1.sdf",
      "Mrtx1719_atrop2.sdf",   "RP-6306_atrop1.sdf",    "RP-6306_atrop2.sdf",
      "Sotorasib_atrop1.sdf",  "Sotorasib_atrop2.sdf",  "ZM374979_atrop1.sdf",
      "ZM374979_atrop2.sdf"};
  unsigned int labeledBonds = 0;
  for (const auto &file : files) {
    INFO(file);
    const std::string path = std::string(rdbase) +
                             "/Code/GraphMol/FileParsers/test_data/"
                             "atropisomers/" +
                             file;
    std::unique_ptr<RWMol> mol(MolFileToMol(path, true, true, true));
    REQUIRE(mol);
    RDMol rdmol = toRDMol(*mol);
    CHECK(v2Label(rdmol) == v1Label(*mol));
    const auto v2 = readLabels(rdmol);
    checkSame(readLabels(*mol), v2);
    for (const auto &code : v2.bondCodes) {
      labeledBonds += code == "M" || code == "P";
    }
  }
  // The comparison covers atropisomer bonds, not only their absence.
  CHECK(labeledBonds >= files.size());
}

TEST_CASE("v2 labels a selection as v1 does", "[accurateCIP][v2]") {
  UseLegacyStereoPerceptionFixture newStereo(false);
  // Atom 3 and bond 5 are the second stereocenter and the double bond.
  std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)[C@@H](Cl)/C=C/C"));
  REQUIRE(mol);
  // A stale label on a selected atom goes; one on an unselected atom stays.
  mol->getAtomWithIdx(0)->setProp(common_properties::_CIPCode, "S");
  mol->getAtomWithIdx(3)->setProp(common_properties::_CIPCode, "X");
  boost::dynamic_bitset<> atoms(mol->getNumAtoms());
  boost::dynamic_bitset<> bonds(mol->getNumBonds());
  atoms.set(3);
  bonds.set(5);

  RDMol rdmol = toRDMol(*mol);
  v1CIP::assignCIPLabels(*mol, atoms, bonds);
  v2CIP::assignCIPLabels(rdmol, atoms, bonds);
  const auto v2 = readLabels(rdmol);
  checkSame(readLabels(*mol), v2);
  CHECK(v2.atomCodes[0] == "S");
  CHECK(v2.atomCodes[1].empty());
  CHECK(v2.atomCodes[3] == "S");
  CHECK(v2.bondCodes[5] == "E");
  CHECK_FALSE(v2.computed);

  SECTION("labeling everything clears stale labels") {
    v1CIP::assignCIPLabels(*mol);
    v2CIP::assignCIPLabels(rdmol);
    const auto all = readLabels(rdmol);
    checkSame(readLabels(*mol), all);
    CHECK(all.atomCodes[0].empty());
    CHECK(all.atomCodes[1] == "S");
    CHECK(all.computed);
  }
}

TEST_CASE("v2 sets the stereo atoms a double bond lacks", "[accurateCIP][v2]") {
  // Legacy perception leaves Z and _CIPRank on bond 2. Without its stereo
  // atoms, the labeler takes each end's highest ranked neighbor, F and Cl,
  // and stores them with cis stereo.
  UseLegacyStereoPerceptionFixture legacyStereo(true);
  std::unique_ptr<RWMol> mol(SmilesToMol("C/C(F)=C(/Cl)C"));
  REQUIRE(mol);
  REQUIRE(mol->getBondWithIdx(2)->getStereo() == Bond::STEREOZ);
  mol->getBondWithIdx(2)->getStereoAtoms().clear();
  RDMol rdmol = toRDMol(*mol);
  REQUIRE_FALSE(rdmol.hasBondStereoAtoms(2));

  v1CIP::assignCIPLabels(*mol);
  v2CIP::assignCIPLabels(rdmol);
  const auto v2 = readLabels(rdmol);
  checkSame(readLabels(*mol), v2);
  CHECK(v2.bondCodes[2] == "Z");
  CHECK(v2.stereoAtoms[2] == std::vector<int>{2, 4});
  CHECK(v2.bondStereos[2] == Bond::STEREOCIS);
}

TEST_CASE("v2 raises past the iteration limit", "[accurateCIP][v2]") {
  std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)Cl"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  CHECK_THROWS_MATCHES(v2CIP::assignCIPLabels(rdmol, 1),
                       v1CIP::MaxIterationsExceeded,
                       Catch::Matchers::Message(
                           "Max Iterations Exceeded in CIP label calculation"));
  CHECK_FALSE(rdmol.hasProp(v2::common_properties::_CIPComputedToken));
  // The limit applies to that call alone.
  v2CIP::assignCIPLabels(rdmol);
  v1CIP::assignCIPLabels(*mol);
  const auto labels = readLabels(rdmol);
  checkSame(readLabels(*mol), labels);
  CHECK(labels.atomCodes[1] == "R");
}

TEST_CASE("v2 labels molecules on several threads",
          "[accurateCIP][v2][threads]") {
  std::vector<RDMol> serial;
  for (const auto &mol : testMolecules()) {
    serial.push_back(toRDMol(*mol));
  }
  const std::vector<RDMol> inputs = serial;
  for (auto &rdmol : serial) {
    v2Label(rdmol);
  }

  constexpr unsigned int numThreads = 4;
  std::vector<std::future<std::vector<RDMol>>> futures;
  for (unsigned int thread = 0; thread < numThreads; ++thread) {
    futures.push_back(std::async(std::launch::async, [&inputs] {
      std::vector<RDMol> labeled = inputs;
      for (auto &rdmol : labeled) {
        v2Label(rdmol);
      }
      return labeled;
    }));
  }
  for (auto &future : futures) {
    const auto labeled = future.get();
    REQUIRE(labeled.size() == serial.size());
    for (size_t i = 0; i < labeled.size(); ++i) {
      checkSame(readLabels(serial[i]), readLabels(labeled[i]));
    }
  }
}
