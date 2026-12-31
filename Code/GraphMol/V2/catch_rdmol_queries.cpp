//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Runs each of v1's query functions on the atoms and bonds of an ROMol, and its
// shared body on those of toRDMol of the same molecule, and compares the
// results.

#include <catch2/catch_all.hpp>

#include <GraphMol/MolOps.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/Shared/QueryFunctions.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/rdmol_test_molecules.h>

#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace RDKit;
using RDKit::v2::ConstAtomHandle;
using RDKit::v2::ConstBondHandle;
using RDKit::v2::toRDMol;
using RDKit::v2::test::benchSmiles;
using RDKit::v2::test::chemistryBenchSets;
using RDKit::v2::test::corpus;
using RDKit::v2::test::ringBenchSets;
using RDKit::v2::test::sizeBenchSets;

namespace {

template <class V1, class V2>
struct QueryFunction {
  std::string name;
  std::function<int(const V1 *)> v1;
  std::function<int(const V2 &)> v2;
};

#define ATOM_FUNCTION(name)                        \
  {#name, [](const Atom *at) { return name(at); }, \
   [](const ConstAtomHandle &at) { return Shared::QueryFunctions::name(at); }}
#define BOND_FUNCTION(name)                            \
  {#name, [](const Bond *bond) { return name(bond); }, \
   [](const ConstBondHandle &bond) {                   \
     return Shared::QueryFunctions::name(bond);        \
   }}

const std::vector<QueryFunction<Atom, ConstAtomHandle>> &atomFunctions() {
  static const std::vector<QueryFunction<Atom, ConstAtomHandle>> res = {
      ATOM_FUNCTION(queryAtomAromatic),
      ATOM_FUNCTION(queryAtomAliphatic),
      ATOM_FUNCTION(queryAtomExplicitDegree),
      ATOM_FUNCTION(queryAtomTotalDegree),
      ATOM_FUNCTION(queryAtomNonHydrogenDegree),
      ATOM_FUNCTION(queryAtomHeavyAtomDegree),
      ATOM_FUNCTION(queryAtomHCount),
      ATOM_FUNCTION(queryAtomImplicitHCount),
      ATOM_FUNCTION(queryAtomHasImplicitH),
      ATOM_FUNCTION(queryAtomImplicitValence),
      ATOM_FUNCTION(queryAtomExplicitValence),
      ATOM_FUNCTION(queryAtomTotalValence),
      ATOM_FUNCTION(queryAtomUnsaturated),
      ATOM_FUNCTION(queryAtomNum),
      ATOM_FUNCTION(queryAtomType),
      ATOM_FUNCTION(queryAtomMass),
      ATOM_FUNCTION(queryAtomIsotope),
      ATOM_FUNCTION(queryAtomFormalCharge),
      ATOM_FUNCTION(queryAtomNegativeFormalCharge),
      ATOM_FUNCTION(queryAtomHybridization),
      ATOM_FUNCTION(queryAtomNumRadicalElectrons),
      ATOM_FUNCTION(queryAtomHasChiralTag),
      ATOM_FUNCTION(queryAtomMissingChiralTag),
      ATOM_FUNCTION(queryAtomHasHeteroatomNbrs),
      ATOM_FUNCTION(queryAtomNumHeteroatomNbrs),
      ATOM_FUNCTION(queryAtomHasAliphaticHeteroatomNbrs),
      ATOM_FUNCTION(queryAtomNumAliphaticHeteroatomNbrs),
      ATOM_FUNCTION(queryIsAtomInNRings),
      ATOM_FUNCTION(queryIsAtomInRing),
      ATOM_FUNCTION(queryAtomHasRingBond),
      ATOM_FUNCTION(queryAtomRingBondCount),
      ATOM_FUNCTION(queryAtomMinRingSize),
      {"queryAtomIsInRingOfSize",
       [](const Atom *at) { return queryAtomIsInRingOfSize(at, 6); },
       [](const ConstAtomHandle &at) {
         return Shared::QueryFunctions::queryAtomIsInRingOfSize(at, 6);
       }},
      {"queryAtomIsInRingOfSize, range",
       [](const Atom *at) {
         return queryAtomIsInRingOfSize(at, 4, 6, true, false);
       },
       [](const ConstAtomHandle &at) {
         return Shared::QueryFunctions::queryAtomIsInRingOfSize(at, 4, 6, true,
                                                                false);
       }},
      {"queryIsAtomBridgehead",
       [](const Atom *at) { return queryIsAtomBridgehead(at); },
       [](const ConstAtomHandle &at) {
         return static_cast<int>(
             at.queryIsAtomBridgehead(at.mol().getRingInfo()));
       }},
  };
  return res;
}

const std::vector<QueryFunction<Bond, ConstBondHandle>> &bondFunctions() {
  static const std::vector<QueryFunction<Bond, ConstBondHandle>> res = {
      BOND_FUNCTION(queryBondOrder),
      BOND_FUNCTION(queryBondIsSingleOrAromatic),
      BOND_FUNCTION(queryBondIsDoubleOrAromatic),
      BOND_FUNCTION(queryBondIsSingleOrDouble),
      BOND_FUNCTION(queryBondIsSingleOrDoubleOrAromatic),
      BOND_FUNCTION(queryBondDir),
      BOND_FUNCTION(queryBondHasStereo),
      BOND_FUNCTION(queryIsBondInNRings),
      BOND_FUNCTION(queryIsBondInRing),
      BOND_FUNCTION(queryBondMinRingSize),
      {"queryBondIsInRingOfSize",
       [](const Bond *bond) { return queryBondIsInRingOfSize(bond, 6); },
       [](const ConstBondHandle &bond) {
         return Shared::QueryFunctions::queryBondIsInRingOfSize(bond, 6);
       }},
  };
  return res;
}

void checkMol(const ROMol &mol) {
  const auto rdmol = toRDMol(mol);
  for (const auto atom : mol.atoms()) {
    const ConstAtomHandle handle(rdmol, atom->getIdx());
    for (const auto &[name, v1, v2] : atomFunctions()) {
      INFO(name << " on atom " << atom->getIdx());
      CHECK(v2(handle) == v1(atom));
    }
  }
  for (const auto bond : mol.bonds()) {
    const ConstBondHandle handle(rdmol, bond->getIdx());
    for (const auto &[name, v1, v2] : bondFunctions()) {
      INFO(name << " on bond " << bond->getIdx());
      CHECK(v2(handle) == v1(bond));
    }
  }
}

//! Parses the SMILES, skipping those that fail to sanitize, and marks the
//! atoms that could be stereocenters.
void checkSmiles(const std::string &smiles) {
  INFO(smiles);
  std::unique_ptr<RWMol> mol;
  try {
    mol.reset(SmilesToMol(smiles));
  } catch (const MolSanitizeException &) {
    return;
  }
  REQUIRE(mol);
  MolOps::symmetrizeSSSR(*mol);
  MolOps::assignStereochemistry(*mol, true, true, true);
  checkMol(*mol);
}

void checkBenchSets(const std::vector<std::string> &sets) {
  for (const auto &[smiles, label] : benchSmiles(sets)) {
    INFO(label);
    checkSmiles(smiles);
  }
}

}  // namespace

TEST_CASE("Query functions match v1") {
  SECTION("corpus") {
    for (const auto &smiles : corpus()) {
      checkSmiles(smiles);
    }
  }
  SECTION("bridgeheads, isotopes, and possible stereocenters") {
    for (const auto smiles :
         {"C1CC2CCC1CC2", "CC12CCN(CC1)C2", "[2H]C([2H])([3H])O", "CC(F)Cl",
          "CC(O)C=CC", "[NH4+]", "[OH-]", "[CH2]", "c1ccc2[nH]ccc2c1"}) {
      checkSmiles(smiles);
    }
  }
  SECTION("ring benchmark sets") { checkBenchSets(ringBenchSets()); }
  SECTION("size benchmark sets") { checkBenchSets(sizeBenchSets()); }
  SECTION("chemistry benchmark sets") { checkBenchSets(chemistryBenchSets()); }
}

TEST_CASE("The implicit valence query counts one kind of hydrogen") {
  // v1 stores one of the carbon's hydrogens and computes the others. v2 holds
  // one fixed count, which v1's implicit valence leaves out.
  std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  auto *carbon = mol->getAtomWithIdx(0);
  carbon->setNumExplicitHs(1);
  carbon->updatePropertyCache();
  const auto rdmol = toRDMol(*mol);
  const ConstAtomHandle handle(rdmol, 0);
  CHECK(queryAtomImplicitValence(carbon) == 2);
  CHECK(Shared::QueryFunctions::queryAtomImplicitValence(handle) == 0);
  CHECK(queryAtomExplicitValence(carbon) == 1);
  CHECK(Shared::QueryFunctions::queryAtomExplicitValence(handle) == 1);
  CHECK(queryAtomHCount(carbon) == 3);
  CHECK(Shared::QueryFunctions::queryAtomHCount(handle) == 3);
}
