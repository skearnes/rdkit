//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Each test computes descriptors of an ROMol and of toRDMol of the same
// molecule, and compares the results.

#include <catch2/catch_all.hpp>

#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <vector>

using namespace RDKit;
using namespace RDKit::Descriptors;

namespace {

//! SMILES for what the corpus has little of: isotopes, charges, dummy atoms,
//! hydrogens in the graph, spiro and bridged rings, and atoms that the surface
//! areas and Crippen's types treat apart.
const std::vector<std::string> featureSmiles{
    "",
    "[H][H]",
    "[2H]C([3H])O[13CH3]",
    "[2H][2H]",
    "[Na+].[Cl-]",
    "[O-]S(=O)(=O)[O-].[Ca+2]",
    "*c1ccccc1*",
    "[18OH2]",
    "C[N+](C)(C)CC(=O)[O-]",
    "N#Cc1ccncc1",
    "CN=[N+]=[N-]",
    "C1NC1.C1OC1.CN1CC1",
    "O=c1cc[nH]cc1",
    "c1cc[nH+]cc1",
    "C[n+]1ccccc1",
    "[O-][n+]1ccccc1",
    "C[S](=O)C",
    "CS(=O)(=O)NC",
    "CP(=O)(O)OC",
    "CP(C)C",
    "CPC",
    "SC",
    "c1ccsc1",
    "O=s1cccc1",
    "CSSC",
    "FC(F)(F)CCl",
    "BrC(I)=C",
    "C[Si](C)(C)C",
    "C[Se]C",
    "[Fe+2]",
    "C1CCC2(CC1)CCCC2",
    "C1CC2CCC1CC2",
    "C12C3C4C1C5C2C3C45",
    "CC(=O)NC(C)C(=O)O",
    "C[C@H](F)[C@@H](Cl)Br",
    "CC(F)C(Cl)Br",
    "C1CC1C1CCCCC1-c1ccccc1",
    "Cc1cccc(C)c1-c1c(C)cccc1",
    "C#CC#CCC",
    "CC(C)(C)CC(Cl)(Cl)Cl",
    "CC(=O)OC(N)=O",
    "O=C1CCCN1",
    "CNC(=O)c1ccc(-c2ccccn2)cc1",
    "[CH3]",
    "[CH2]C",
    "O=O",
    "[H]C([H])([H])[H]",
    "OO",
    "ON",
    "CC(=O)O[H]",
};

//! Each molecule once as parsed and once with its hydrogens in the graph.
std::vector<std::unique_ptr<RWMol>> testMolecules() {
  std::vector<std::string> smiles = featureSmiles;
  for (const auto &text : test::corpus()) {
    smiles.push_back(text);
  }
  const auto bench = test::benchSmiles();
  for (std::size_t idx = 0; idx < bench.size(); idx += 10) {
    smiles.push_back(bench[idx].smiles);
  }
  std::vector<std::unique_ptr<RWMol>> res;
  for (const auto &text : smiles) {
    std::unique_ptr<RWMol> mol;
    try {
      mol = v2::SmilesParse::MolFromSmiles(text);
    } catch (const MolSanitizeException &) {
      continue;
    }
    if (mol) {
      auto withHs = std::make_unique<RWMol>(*mol);
      MolOps::addHs(*withHs);
      res.push_back(std::move(mol));
      res.push_back(std::move(withHs));
    }
  }
  return res;
}

//! Everything the descriptor functions compute for a molecule.
struct Results {
  std::map<std::string, double> values;
  std::map<std::string, std::vector<double>> contributions;
  std::vector<std::string> formulas;
  std::vector<unsigned int> crippenTypes;
  std::vector<std::string> crippenLabels;
  std::vector<unsigned int> spiroAtoms;
  std::vector<unsigned int> bridgeheadAtoms;
  bool operator==(const Results &) const = default;
};

//! Computes everything from scratch, as \c force does for an ROMol.
template <class Mol>
Results compute(const Mol &mol) {
  Results res;
  auto &values = res.values;
  for (const bool onlyHeavy : {false, true}) {
    const std::string suffix = onlyHeavy ? " heavy" : "";
    values["AMW" + suffix] = calcAMW(mol, onlyHeavy);
    values["ExactMW" + suffix] = calcExactMW(mol, onlyHeavy);
  }
  for (const bool separateIsotopes : {false, true}) {
    for (const bool abbreviateHIsotopes : {false, true}) {
      res.formulas.push_back(
          calcMolFormula(mol, separateIsotopes, abbreviateHIsotopes));
    }
  }
  values["NumHeavyAtoms"] = calcNumHeavyAtoms(mol);
  values["NumAtoms"] = calcNumAtoms(mol);
  values["LipinskiHBA"] = calcLipinskiHBA(mol);
  values["LipinskiHBD"] = calcLipinskiHBD(mol);
  values["NumHBA"] = calcNumHBA(mol);
  values["NumHBD"] = calcNumHBD(mol);
  values["NumHeteroatoms"] = calcNumHeteroatoms(mol);
  values["NumAmideBonds"] = calcNumAmideBonds(mol);
  values["FractionCSP3"] = calcFractionCSP3(mol);
  for (const auto option : {Default, NonStrict, Strict, StrictLinkages}) {
    values["NumRotatableBonds " + std::to_string(option)] =
        calcNumRotatableBonds(mol, option);
  }
  values["NumRotatableBonds true"] = calcNumRotatableBonds(mol, true);
  values["NumRotatableBonds false"] = calcNumRotatableBonds(mol, false);
  values["NumRings"] = calcNumRings(mol);
  values["NumAromaticRings"] = calcNumAromaticRings(mol);
  values["NumAliphaticRings"] = calcNumAliphaticRings(mol);
  values["NumSaturatedRings"] = calcNumSaturatedRings(mol);
  values["NumHeterocycles"] = calcNumHeterocycles(mol);
  values["NumAromaticHeterocycles"] = calcNumAromaticHeterocycles(mol);
  values["NumAromaticCarbocycles"] = calcNumAromaticCarbocycles(mol);
  values["NumAliphaticHeterocycles"] = calcNumAliphaticHeterocycles(mol);
  values["NumAliphaticCarbocycles"] = calcNumAliphaticCarbocycles(mol);
  values["NumSaturatedHeterocycles"] = calcNumSaturatedHeterocycles(mol);
  values["NumSaturatedCarbocycles"] = calcNumSaturatedCarbocycles(mol);
  values["NumSpiroAtoms"] = calcNumSpiroAtoms(mol, &res.spiroAtoms);
  values["NumBridgeheadAtoms"] =
      calcNumBridgeheadAtoms(mol, &res.bridgeheadAtoms);
  values["NumAtomStereoCenters"] = numAtomStereoCenters(mol);
  values["NumUnspecifiedAtomStereoCenters"] =
      numUnspecifiedAtomStereoCenters(mol);

  constexpr bool force = true;
  for (const bool flag : {true, false}) {
    const std::string suffix = flag ? " true" : " false";
    calcCrippenDescriptors(mol, values["LogP" + suffix], values["MR" + suffix],
                           flag, force);
    values["LabuteASA" + suffix] = calcLabuteASA(mol, flag, force);
    auto &areas = res.contributions["LabuteASA" + suffix];
    areas.resize(mol.getNumAtoms());
    values["LabuteASA sum" + suffix] = getLabuteAtomContribs(
        mol, areas, values["LabuteASA H" + suffix], flag, force);
    values["TPSA" + suffix] = calcTPSA(mol, force, flag);
    auto &polarAreas = res.contributions["TPSA" + suffix];
    polarAreas.resize(mol.getNumAtoms());
    values["TPSA sum" + suffix] =
        getTPSAAtomContribs(mol, polarAreas, force, flag);
  }
  auto &logp = res.contributions["LogP"];
  auto &mr = res.contributions["MR"];
  logp.resize(mol.getNumAtoms());
  mr.resize(mol.getNumAtoms());
  res.crippenTypes.resize(mol.getNumAtoms());
  res.crippenLabels.resize(mol.getNumAtoms());
  getCrippenAtomContribs(mol, logp, mr, force, &res.crippenTypes,
                         &res.crippenLabels);
  return res;
}

//! Whether the values are equal, or both are not a number, which is the surface
//! area of dummy atoms that are bonded to each other.
bool sameValue(double value1, double value2) {
  return value1 == value2 || (std::isnan(value1) && std::isnan(value2));
}

void checkEqual(const Results &results, const Results &expected) {
  for (const auto &[name, value] : expected.values) {
    CAPTURE(name, value, results.values.at(name));
    CHECK(sameValue(results.values.at(name), value));
  }
  for (const auto &[name, values] : expected.contributions) {
    CAPTURE(name, values, results.contributions.at(name));
    CHECK(
        std::ranges::equal(results.contributions.at(name), values, sameValue));
  }
  CHECK(results.formulas == expected.formulas);
  CHECK(results.crippenTypes == expected.crippenTypes);
  CHECK(results.crippenLabels == expected.crippenLabels);
  CHECK(results.spiroAtoms == expected.spiroAtoms);
  CHECK(results.bridgeheadAtoms == expected.bridgeheadAtoms);
}

//! The molecule with all of its properties, to compare with.
std::string pickled(const RDMol &mol) {
  std::string res;
  MolPickler::pickleMol(mol, res, PicklerOps::AllProps);
  return res;
}

}  // namespace

TEST_CASE("Descriptors match ROMol's, and leave an RDMol as it was") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const auto &mol : testMolecules()) {
    CAPTURE(MolToSmiles(*mol));
    const RDMol rdmol = toRDMol(*mol);
    const auto before = pickled(rdmol);
    checkEqual(compute(rdmol), compute(*mol));
    CHECK(pickled(rdmol) == before);
  }
}

TEST_CASE("Descriptors of molecules from SMARTS match ROMol's") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const std::string smarts :
       {"[#6]-[#7;H1]-C(=O)c1ccccc1", "[C,N]1CC[O,S]CC1", "*~*", "[!#1]=O"}) {
    CAPTURE(smarts);
    const auto mol = v2::SmilesParse::MolFromSmarts(smarts);
    REQUIRE(mol);
    mol->updatePropertyCache(false);
    MolOps::symmetrizeSSSR(*mol);
    checkEqual(compute(toRDMol(*mol)), compute(*mol));
  }
}

TEST_CASE("Descriptors of an RDMol find what it has not stored") {
  UseLegacyStereoPerceptionFixture stereo(false);
  SECTION("rings") {
    for (const std::string smiles : {"C1CCC2(CC1)CCCC2", "C1CC2CCC1CC2"}) {
      CAPTURE(smiles);
      const auto mol = v2::SmilesParse::MolFromSmiles(smiles);
      REQUIRE(mol);
      RDMol rdmol = toRDMol(*mol);
      rdmol.getRingInfo().reset();
      const auto before = pickled(rdmol);
      std::vector<unsigned int> atoms;
      std::vector<unsigned int> expected;
      CHECK(calcNumSpiroAtoms(rdmol, &atoms) ==
            calcNumSpiroAtoms(*mol, &expected));
      CHECK(atoms == expected);
      CHECK(calcNumBridgeheadAtoms(rdmol, &atoms) ==
            calcNumBridgeheadAtoms(*mol, &expected));
      CHECK(atoms == expected);
      CHECK(pickled(rdmol) == before);
    }
  }
  SECTION("stereocenters") {
    v2::SmilesParse::SmilesParserParams params;
    params.sanitize = false;
    const auto mol = v2::SmilesParse::MolFromSmiles("C[C@H](F)C(Cl)Br", params);
    REQUIRE(mol);
    MolOps::sanitizeMol(*mol);
    for (auto atom : mol->atoms()) {
      atom->clearProp(common_properties::_ChiralityPossible);
    }
    const RDMol rdmol = toRDMol(*mol);
    REQUIRE(!rdmol.getIsStereochemDone());
    CHECK(numAtomStereoCenters(rdmol) == 2);
    CHECK(numUnspecifiedAtomStereoCenters(rdmol) == 1);
    CHECK(!rdmol.getIsStereochemDone());
  }
}

TEST_CASE("Descriptors of an RDMol do not use results that ROMol stored") {
  const auto mol = v2::SmilesParse::MolFromSmiles("CC(=O)Nc1ccc(O)cc1");
  REQUIRE(mol);
  for (const std::string_view name :
       {common_properties::_crippenLogP, common_properties::_crippenMR,
        common_properties::_labuteASA, common_properties::_labuteAtomHContrib,
        std::string_view("_tpsa-0")}) {
    mol->setProp(name, -1.0, true);
  }
  const std::vector<double> wrong(mol->getNumAtoms(), -1.0);
  for (const std::string_view name :
       {common_properties::_crippenLogPContribs,
        common_properties::_crippenMRContribs,
        common_properties::_labuteAtomContribs,
        std::string_view("_tpsaAtomContribs-0")}) {
    mol->setProp(name, wrong, true);
  }
  REQUIRE(calcTPSA(*mol) == -1.0);
  REQUIRE(calcClogP(*mol) == -1.0);
  REQUIRE(calcLabuteASA(*mol) == -1.0);
  const RDMol rdmol = toRDMol(*mol);
  REQUIRE(rdmol.hasProp("_tpsa-0"));

  constexpr bool force = true;
  double logp, mr, rdmolLogp, rdmolMR;
  calcCrippenDescriptors(*mol, logp, mr, true, force);
  calcCrippenDescriptors(rdmol, rdmolLogp, rdmolMR);
  CHECK(rdmolLogp == logp);
  CHECK(rdmolMR == mr);
  CHECK(calcClogP(rdmol) == logp);
  CHECK(calcMR(rdmol) == mr);
  CHECK(calcLabuteASA(rdmol) == calcLabuteASA(*mol, true, force));
  CHECK(calcLabuteASA(rdmol, false) == calcLabuteASA(*mol, false, force));
  CHECK(calcTPSA(rdmol) == calcTPSA(*mol, force));
  std::vector<double> contribs(mol->getNumAtoms());
  std::vector<double> mrContribs(mol->getNumAtoms());
  double hContrib;
  getCrippenAtomContribs(rdmol, contribs, mrContribs);
  CHECK(contribs != wrong);
  CHECK(mrContribs != wrong);
  getLabuteAtomContribs(rdmol, contribs, hContrib);
  CHECK(contribs != wrong);
  CHECK(hContrib != -1.0);
  getTPSAAtomContribs(rdmol, contribs);
  CHECK(contribs != wrong);
}

TEST_CASE("Threads compute one const RDMol's descriptors", "[threads]") {
  const auto mol = v2::SmilesParse::RDMolFromSmiles(
      "CC(C)C[C@H](NC(=O)c1ccc2[nH]ccc2c1)C(=O)N1CCC2(CC1)OCCO2");
  REQUIRE(mol);
  const RDMol &constMol = *mol;
  std::vector<Results> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&constMol, &result] { result = compute(constMol); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  const auto expected = compute(constMol);
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}
