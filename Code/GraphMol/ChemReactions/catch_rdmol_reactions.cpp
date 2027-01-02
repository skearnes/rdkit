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

#include <GraphMol/ChemReactions/Reaction.h>
#include <GraphMol/ChemReactions/ReactionParser.h>
#include <GraphMol/ChemReactions/ReactionRunner.h>
#include <GraphMol/ChemReactions/ReactionUtils.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_checks.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <memory>
#include <span>
#include <string>
#include <thread>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using RDKit::test::checkSame;

namespace {
//! A reaction and the SMILES of its reactants.
struct Example {
  const char *reaction;
  std::vector<const char *> reactants;
};

const std::vector<Example> &examples() {
  static const std::vector<Example> res = {
      // bonds made and broken, several matches and products
      {"[C:1](=[O:2])O.[N:3][C:4]>>[C:1](=[O:2])[N:3][C:4]",
       {"CC(=O)OCC(=O)O", "NCCNC"}},
      {"[C:1]=[C:2].[C:3]=[*:4][*:5]=[C:6]>>[C:1]1[C:2][C:3][*:4]=[*:5][C:6]1",
       {"ClC=C", "BrC=CC=C"}},
      {"[C:1][O:2]>>[C:1].[O:2]", {"CCOC1CC1"}},
      {"[C:1][O:2]>>[C:1][O:2]N[O:2][C:1]", {"CCO"}},
      {"[C:1]1[O:2][N:3]1>>[C:1][O:2].[N:3]", {"C1ON1"}},
      {"[#6:1]-[Br].[#6:2]-[B]>>[#6:1]-[#6:2]", {"c1ccccc1Br", "CCB(O)O"}},
      {"[C:1]1[C:2][C:3]1>>[C:1][C:2][C:3]", {"C1CC1CC1CC1"}},
      // no match
      {"[C:1][Pb]>>[C:1]", {"CCO"}},
      // atoms and bonds that take after the reactant's
      {"[*:1][C:2]>>[*:1]~[C:2]", {"[15NH2]C=CO"}},
      {"[*:1]:[*:2][Cl:3]>>[*:1]:[*:2][*:3]", {"c1cnccc1Cl"}},
      {"[C:1]=[O:2].[N:3]>>[O:2]=[C:1]~[N:3]", {"CC=O", "CN"}},
      {"[C:2][N+0:1]>>[C:2][N+1:1]", {"CCN"}},
      {"[C:2][N:1]>>[15N:1][C:2]", {"CC[14NH2]"}},
      {"[N;!H0:1]>>[N:1]C", {"C1CCNC1"}},
      {"[C:1][OH:2]>>[C:1][OH0:2]C", {"CCO"}},
      // tetrahedral stereo kept, inverted, made, and removed
      {"[C:1][C:2]([N:3])[O:4]>>[C:1][C:2]([N:3])[O:4]C",
       {"CC[C@H](N)O |o1:2|"}},
      {"[C:1][C@:2]([N:3])[O:4]>>[C:1][C@@:2]([N:3])[O:4]",
       {"CC[C@H](N)O |&2:2|"}},
      {"[C:1][C:2]([N:3])[O:4]>>[C:1][C@@:2]([N:3])[O:4]",
       {"CC[C@H](N)O |a:2|"}},
      {"[C:1][C@:2]([N:3])[O:4]>>[C:1][C:2]([N:3])[O:4]", {"CC[C@H](N)O"}},
      {"[F:1][C:2]([C:3])[I:4]>>[F:1][C:2]([C:3][Cl:5])[I:4]", {"F[C@H](C)I"}},
      {"[F:1][C:2]([C:3])[I:4]>>[F:1][C:2]([C:3])", {"F[C@](C)(Cl)I"}},
      {"[O:1]>>[O:1]C", {"C[C@H](F)[C@@H](O)[C@H](Cl)Br |&1:1,o3:3,6|"}},
      {"[C:1][C:2]([N:3])[O:4]>>[C:1][C@@:2]([N:3])[O:4] |&1:1|",
       {"CC[C@H](N)O[C@H](F)Cl |o1:2,5|"}},
      // double-bond stereo
      {"[C:1]=[C:2]>>[Si:1]=[C:2]", {"C/C=C/Br"}},
      {"[C:1]=[C:2][Br:3]>>[C:1]=[C:2].[Br:3]", {"Cl/C(C)=C(/Br)F"}},
      {"[Cl:4][C:1]=[C:2][Br:3]>>[C:1]=[C:2].[Br:3].[Cl:4]",
       {"Cl/C(C)=C(/Br)F"}},
      {"[C:1]/[C:2](-[Br:3])=[C:4](\\[Cl:5])-[F:6]>>"
       "[C:1]/[C:2](-[Br:3])=[C:4](/[Cl:5])-[F:6]",
       {"C/C(Br)=C(\\Cl)F"}},
      {"[C:1]-[C:2]>>[C:1]=[C:2]", {"FCCCl"}},
      {"[O:1]>>[O:1]C", {"OCC=CF |w:3.2|"}},
      // metals, charges, radicals, and monomer information
      {"[C:1]-[C:2].[NH3:3]->[Fe:4]-[NH2:5]>>"
       "[C:1]=[C:2].[NH3:3]->[Fe:4]-[NH2:5]",
       {"CC", "N->[Fe]N"}},
      {"[O-:1]>>[O:1]C", {"[CH2]C[O-].[Na+]"}},
      // coordinates
      {"[C:1][O:2].[N:3]>>[C:1][N:3].[O:2]",
       {"CCO |(0,0,0;1.5,0,0;2,1.2,0.5)|", "CN |(5,0,0;6.5,0,0)|"}},
      {"[C:1][O:2].[N:3]>>[C:1][N:3].[O:2]",
       {"CCO |(0,0,;1.5,0,;2,1.2,)|", "CN"}},
      // reactants that are queries
      {"[C:1][O:2]>>[C:1][N:2]", {"*CO |$Q_e;;$|"}},
  };
  return res;
}

//! An example as v1's reaction and reactants, and as RDMol's.
struct Setup {
  std::unique_ptr<ChemicalReaction> v1;
  MOL_SPTR_VECT v1Reactants;
  RDMolReaction rxn;
  std::vector<RDMol> reactants;

  std::vector<const RDMol *> pointers() const {
    std::vector<const RDMol *> res;
    for (const auto &mol : reactants) {
      res.push_back(&mol);
    }
    return res;
  }
};

RWMol *parseSmiles(const char *smiles) { return SmilesToMol(smiles); }
RWMol *parseSmarts(const char *smarts) { return SmartsToMol(smarts); }

//! Parses a SMILES, and gives each atom and bond a query.
RWMol *parseToQueries(const char *smiles) {
  RWMol *res = SmilesToMol(smiles);
  for (unsigned int i = 0; i < res->getNumAtoms(); ++i) {
    QueryOps::replaceAtomWithQueryAtom(res, res->getAtomWithIdx(i));
  }
  for (unsigned int i = 0; i < res->getNumBonds(); ++i) {
    QueryBond bond(*res->getBondWithIdx(i));
    res->replaceBond(i, &bond);
  }
  return res;
}

Setup setUp(const Example &example, bool implicitProperties = false,
            RWMol *(*parse)(const char *) = parseSmiles) {
  Setup res;
  res.v1.reset(RxnSmartsToChemicalReaction(example.reaction));
  REQUIRE(res.v1);
  res.v1->setImplicitPropertiesFlag(implicitProperties);
  const bool silent = true;
  res.v1->initReactantMatchers(silent);
  res.rxn = toRDMolReaction(*res.v1);
  for (const char *smiles : example.reactants) {
    ROMOL_SPTR mol(parse(smiles));
    REQUIRE(mol);
    res.v1Reactants.push_back(mol);
    res.reactants.push_back(toRDMol(*mol));
  }
  return res;
}

std::string pickleOf(const RDMol &mol) {
  std::string res;
  MolPickler::pickleMol(mol, res, PicklerOps::AllProps);
  return res;
}

//! Checks that a product is the same as ROMol's.
void checkSameProduct(ROMol &expected, const RDMol &actual) {
  for (auto atom : expected.atoms()) {
    // Where an atom with stored hydrogens loses bonds, ROMol adds computed
    // ones. RDMol keeps a fixed count.
    if (atom->getNumExplicitHs() && !atom->needsUpdatePropertyCache() &&
        atom->getNumImplicitHs()) {
      atom->setNoImplicit(true);
      atom->updatePropertyCache(false);
    }
  }
  checkSame(expected, actual);
}

void checkSameProducts(
    const std::vector<MOL_SPTR_VECT> &expected,
    const std::vector<std::vector<std::shared_ptr<RDMol>>> &actual) {
  REQUIRE(actual.size() == expected.size());
  for (size_t i = 0; i < expected.size(); ++i) {
    REQUIRE(actual[i].size() == expected[i].size());
    for (size_t j = 0; j < expected[i].size(); ++j) {
      INFO("product " << j << " of set " << i);
      REQUIRE(actual[i][j]);
      checkSameProduct(*expected[i][j], *actual[i][j]);
    }
  }
}
}  // namespace

TEST_CASE("Reactions of RDMols give ROMol's products") {
  // Legacy perception labels double bonds Z or E, and the other one cis or
  // trans.
  const bool legacy = GENERATE(true, false);
  UseLegacyStereoPerceptionFixture useLegacy(legacy);
  const bool implicitProperties = GENERATE(false, true);
  unsigned int numProducts = 0;
  for (const auto &example : examples()) {
    INFO(example.reaction << ", reactant " << example.reactants[0]);
    const auto setup = setUp(example, implicitProperties);
    std::vector<std::string> before;
    for (const auto &mol : setup.reactants) {
      before.push_back(pickleOf(mol));
    }

    const auto expected = setup.v1->runReactants(setup.v1Reactants);
    const auto actual = setup.rxn.runReactants(setup.pointers());
    numProducts += actual.size();
    for (size_t i = 0; i < expected.size() && i < actual.size(); ++i) {
      for (size_t j = 0; j < expected[i].size() && j < actual[i].size(); ++j) {
        for (const bool addDummies : {true, false}) {
          INFO("side chains of product " << j << " of set " << i);
          const std::unique_ptr<ROMol> sideChains(
              reduceProductToSideChains(expected[i][j], addDummies));
          checkSameProduct(*sideChains, *reduceProductToSideChains(
                                            *actual[i][j], addDummies));
        }
      }
    }
    checkSameProducts(expected, actual);

    for (unsigned int i = 0; i < setup.reactants.size(); ++i) {
      INFO("only reactant " << i);
      checkSameProducts(setup.v1->runReactant(setup.v1Reactants[i], i),
                        setup.rxn.runReactant(&setup.reactants[i], i));
      CHECK(pickleOf(setup.reactants[i]) == before[i]);
    }
  }
  CHECK(numProducts > examples().size());
}

TEST_CASE("The number of products of RDMols can be limited") {
  const auto setup = setUp({"[C:1].[C:2]>>[C:1][C:2]", {"CCCCC", "CCCCC"}});
  CHECK(setup.rxn.runReactants(setup.pointers()).size() == 25);
  CHECK(setup.rxn.runReactants(setup.pointers(), 7).size() == 7);
}

TEST_CASE("Protected atoms of RDMols do not react") {
  auto setup = setUp({"[O:1]>>[N:1]", {"OCO"}});
  CHECK(setup.rxn.runReactants(setup.pointers()).size() == 2);
  setup.reactants[0].setSingleAtomProp(common_properties::_protected, 0, 1);
  CHECK(setup.rxn.runReactants(setup.pointers()).size() == 1);
}

TEST_CASE("Products keep the residues of RDMols") {
  auto setup = setUp({"[C:1][O:2]>>[C:1][N:2]", {"CCO"}});
  setup.reactants[0].setAtomMonomerInfo(
      1, std::make_unique<AtomPDBResidueInfo>(" CA ", 7, "", "SER", 3, "A"));
  const auto products = setup.rxn.runReactants(setup.pointers());
  REQUIRE(products.size() == 1);
  const auto &product = *products[0][0];
  REQUIRE(product.getNumAtoms() == 3);
  const auto *info =
      dynamic_cast<const AtomPDBResidueInfo *>(product.getAtomMonomerInfo(0));
  REQUIRE(info);
  CHECK(info->getResidueName() == "SER");
  CHECK(info->getResidueNumber() == 3);
  CHECK(!product.getAtomMonomerInfo(1));
}

TEST_CASE("Products keep the queries of RDMols") {
  const auto check = [](const Example &example, RWMol *(*parse)(const char *)) {
    INFO(example.reaction << ", reactant " << example.reactants[0]);
    const auto setup = setUp(example, false, parse);
    const auto products = setup.rxn.runReactants(setup.pointers());
    CHECK(!products.empty());
    checkSameProducts(setup.v1->runReactants(setup.v1Reactants), products);
  };
  UseLegacyStereoPerceptionFixture useLegacy(GENERATE(true, false));
  // Bonds that the products take from their reactants lose the stereo,
  // direction, and conjugation.
  check({"[C:1][O:2]>>[C:1][N:2]", {"CCOC"}}, parseToQueries);
  check({"[C:1]=[C:2]>>[C:1]~[C:2]", {"C/C=C/C"}}, parseToQueries);
  check({"[C:1]=[C:2][C:3]>>[C:1]~[C:2]", {"C/C=C/C"}}, parseToQueries);
  check({"[C:1]-[O:2]>>[C:1]~[O:2]", {"CO"}}, [](const char *smiles) {
    RWMol *res = parseToQueries(smiles);
    res->getBondWithIdx(0)->setBondDir(Bond::BondDir::BEGINWEDGE);
    return res;
  });
  check({"[C:1]=[C:2]-[C:3]=[C:4]>>[C:1]=[C:2]~[C:3]=[C:4]", {"C=CC=C"}},
        parseToQueries);
  // an aromatic bond between atoms that are not aromatic
  check({"[C:1]-[Br:2]>>[C:1]-[Cl:2]", {"[Br]-C-C:C-C"}}, parseSmarts);
}

TEST_CASE("Side chains of RDMols take the lowest bookmark") {
  const auto setup = setUp({"[C:5][O:6]>>[C:5][N:6]", {"CCOC"}});
  const auto expected = setup.v1->runReactants(setup.v1Reactants);
  const auto actual = setup.rxn.runReactants(setup.pointers());
  REQUIRE(!expected.empty());
  REQUIRE(actual.size() == expected.size());
  for (const int mark : {9, 3}) {
    for (const auto atom : expected[0][0]->atoms()) {
      expected[0][0]->setAtomBookmark(atom, mark);
      actual[0][0]->setAtomBookmark(atom->getIdx(), mark);
    }
  }
  const std::unique_ptr<ROMol> sideChains(
      reduceProductToSideChains(expected[0][0]));
  const auto rdmolSideChains = reduceProductToSideChains(*actual[0][0]);
  checkSameProduct(*sideChains, *rdmolSideChains);
  CHECK(MolToSmiles(*rdmolSideChains).find("[*:3]") != std::string::npos);
}

TEST_CASE("RDMols react in place as ROMols do") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const bool removeUnmatchedAtoms = GENERATE(true, false);
  const std::vector<Example> inPlace = {
      {"[C:1](=[O:2])O>>[C:1](=[O:2])", {"CC(=O)OCC.[Na+]", "CCN"}},
      {"[C:1]-[C:2]>>[C:1]=[C:2]", {"FCCCl", "C[C@H](F)C"}},
      {"[C:1]=[C:2]>>[C:1]-[C:2]", {"CC=CC", "C1=CC1"}},
      {"[C:2][N+0:1]>>[C:2][N+1:1]", {"CCN"}},
      {"[C:1][OH:2]>>[C:1][OH0:2]", {"CCO"}},
      {"[C:1][O:2]>>[C:1][S:2]", {"CCO", "CC[18OH]"}},
      {"[C:1][O:2]>>([C:1].[O:2])", {"CCOC"}},
      {"([C:1].[O:2])>>[C:1][O:2]", {"CCCO", "C1CC1O"}},
      {"([c:1][Br].[c:2][F])>>[c:1]:[c:2]", {"c1ccc(Br)cc1.c1ccc(F)cc1"}},
      {"[C:1][C@:2]([N:3])[O:4]>>[C:1][C@@:2]([N:3])[O:4]",
       {"CC[C@H](N)O", "CC[C@@H](N)O", "CCC(N)O"}},
      {"[C:1][C:2]([N:3])[O:4]>>[C:1][C@@:2]([N:3])[O:4]",
       {"CC[C@H](N)O", "CCC(O)N"}},
      {"[C:1][C@:2]([N:3])[O:4]>>[C:1][C:2]([N:3])[O:4]", {"CC[C@H](N)O"}},
      {"[C:1][O:2]>>[C:1][O:2]", {"CCO", "CCC"}},
  };
  for (const auto &example : inPlace) {
    for (const char *smiles : example.reactants) {
      INFO(example.reaction << ", reactant " << smiles);
      auto setup = setUp({example.reaction, {smiles}});
      RWMol expected(*setup.v1Reactants[0]);
      RDMol &actual = setup.reactants[0];
      const bool changed =
          setup.v1->runReactant(expected, removeUnmatchedAtoms);
      CHECK(setup.rxn.runReactant(actual, removeUnmatchedAtoms) == changed);
      if (changed) {
        // RDMol resets its ring information when it removes an atom or bond.
        expected.getRingInfo()->reset();
        const_cast<RingInfo &>(actual.getRingInfo()).reset();
      }
      // Setting an atom's hydrogens leaves its valence to be computed again in
      // RDMol alone.
      expected.updatePropertyCache(false);
      actual.updatePropertyCache(false);
      checkSameProduct(expected, actual);
    }
  }
}

TEST_CASE("Atoms of RDMols that gain a bond in place lose their valences") {
  auto setup = setUp({"([C:1].[O:2])>>[C:1][O:2]", {"CC.O"}});
  RDMol &mol = setup.reactants[0];
  REQUIRE(!mol.needsUpdatePropertyCache());
  REQUIRE(setup.rxn.runReactant(mol));
  CHECK(mol.getAtom(0).needsUpdatePropertyCache());
  CHECK(!mol.getAtom(1).needsUpdatePropertyCache());
  CHECK(mol.getAtom(2).needsUpdatePropertyCache());
}

TEST_CASE("RDMolReaction rejects what ChemicalReaction does") {
  auto setup =
      setUp({"[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]", {"CC(=O)O", "CN"}});
  const auto reactants = setup.pointers();
  CHECK_THROWS_WITH(setup.rxn.runReactants({reactants[0]}),
                    ContainsSubstring("Number of reactants"));
  CHECK_THROWS_WITH(setup.rxn.runReactants({reactants[0], nullptr}),
                    ContainsSubstring("bad molecule"));
  CHECK_THROWS_WITH(setup.rxn.runReactant(nullptr, 0),
                    ContainsSubstring("bad molecule"));
  CHECK_THROWS_WITH(setup.rxn.runReactant(reactants[0], 2),
                    ContainsSubstring("out of bounds"));
  CHECK_THROWS_WITH(setup.rxn.runReactant(setup.reactants[0]),
                    ContainsSubstring("single reactant - single product"));
  CHECK_THROWS_WITH(setup.rxn.addReactantTemplate(nullptr),
                    ContainsSubstring("bad molecule"));

  const RDMolReaction empty;
  CHECK(!empty.isInitialized());
  CHECK_THROWS_WITH(empty.runReactants({}),
                    ContainsSubstring("must be called before"));
  unsigned int which = 0;
  CHECK_THROWS_WITH(isMoleculeReactantOfReaction(empty, *reactants[0], which),
                    ContainsSubstring("must be called first"));
  CHECK_THROWS_WITH(getReactingAtoms(empty),
                    ContainsSubstring("must be called first"));

  auto adds = setUp({"[C:1]>>[C:1]O", {"C"}});
  CHECK_THROWS_WITH(adds.rxn.runReactant(adds.reactants[0]),
                    ContainsSubstring("add atoms in the product"));
}

TEST_CASE("Validating a reaction of RDMols finds what ROMol's does") {
  for (const char *smarts :
       {"[C:1][O:2]>>[C:1][O:2]", "[C:1][O:1]>>[C:1]", "CO>>[C:1]N",
        "[C:1][O:2]>>[C:1][N:3]", "[C:1]>>[C;H2&H3:1]", "[C:1]>>[C;+1&+2:1]",
        "[C:1]>>[C;12*&13*:1]", "[C:1][O:2]>>[C:1]([O:2])[O:2]", ">>[C:1]",
        "[C:1]>>", "[C:1]>>[C;-1&-2:1]"}) {
    INFO(smarts);
    const std::unique_ptr<ChemicalReaction> v1(
        RxnSmartsToChemicalReaction(smarts));
    REQUIRE(v1);
    auto rxn = toRDMolReaction(*v1);
    std::vector<std::string> before;
    for (const auto &mol : rxn.getProducts()) {
      before.push_back(pickleOf(*mol));
    }
    unsigned int expectedWarnings, expectedErrors, warnings, errors;
    const bool silent = true;
    const bool valid = v1->validate(expectedWarnings, expectedErrors, silent);
    CHECK(rxn.validate(warnings, errors, silent) == valid);
    CHECK(warnings == expectedWarnings);
    CHECK(errors == expectedErrors);
    for (size_t i = 0; i < before.size(); ++i) {
      CHECK(pickleOf(*rxn.getProducts()[i]) == before[i]);
    }

    rxn.initReactantMatchers(silent);
    CHECK(rxn.isInitialized() == valid);
    for (size_t i = 0; i < before.size(); ++i) {
      checkSame(*v1->getProducts()[i], *rxn.getProducts()[i]);
    }
  }
}

TEST_CASE("RDMols match a reaction's templates as ROMols do") {
  for (const auto &example : examples()) {
    INFO(example.reaction);
    const auto setup = setUp(example);
    for (const bool mappedOnly : {true, false}) {
      CHECK(getReactingAtoms(setup.rxn, mappedOnly) ==
            getReactingAtoms(*setup.v1, mappedOnly));
    }
    CHECK(hasReactionAtomMapping(setup.rxn) ==
          hasReactionAtomMapping(*setup.v1));
    for (const char *smiles : {"CC(=O)O", "CN", "C/C=C/Br", "c1ccccc1Br"}) {
      INFO(smiles);
      const std::unique_ptr<ROMol> mol(SmilesToMol(smiles));
      const RDMol rdmol = toRDMol(*mol);
      std::vector<unsigned int> expected, actual;
      CHECK(isMoleculeReactantOfReaction(setup.rxn, rdmol, actual) ==
            isMoleculeReactantOfReaction(*setup.v1, *mol, expected));
      CHECK(actual == expected);
      CHECK(isMoleculeProductOfReaction(setup.rxn, rdmol, actual) ==
            isMoleculeProductOfReaction(*setup.v1, *mol, expected));
      CHECK(actual == expected);
      unsigned int expectedWhich, which;
      CHECK(isMoleculeReactantOfReaction(setup.rxn, rdmol, which) ==
            isMoleculeReactantOfReaction(*setup.v1, *mol, expectedWhich));
      CHECK(which == expectedWhich);
      CHECK(isMoleculeProductOfReaction(setup.rxn, rdmol, which) ==
            isMoleculeProductOfReaction(*setup.v1, *mol, expectedWhich));
      CHECK(which == expectedWhich);
    }
  }
}

TEST_CASE("RDMols match a reaction's agents as ROMols do") {
  const std::unique_ptr<ChemicalReaction> v1(
      RxnSmartsToChemicalReaction("CCO>[OH2].[Na]>CCN", nullptr, true));
  REQUIRE(v1);
  v1->addAgentTemplate(ROMOL_SPTR(SmilesToMol("CC(=O)O")));
  v1->initReactantMatchers(true);
  const auto rxn = toRDMolReaction(*v1);
  REQUIRE(rxn.getNumAgentTemplates() == 3);
  for (const auto &[smiles, expected] :
       std::vector<std::pair<const char *, unsigned int>>{
           {"O", 0}, {"[Na]", 1}, {"CC(=O)O", 2}, {"CCO", 3}, {"CCCN", 3}}) {
    INFO(smiles);
    const std::unique_ptr<ROMol> mol(SmilesToMol(smiles));
    unsigned int which = 7;
    CHECK(isMoleculeAgentOfReaction(*v1, *mol, which) == (expected < 3));
    CHECK(which == expected);
    which = 7;
    CHECK(isMoleculeAgentOfReaction(rxn, toRDMol(*mol), which) ==
          (expected < 3));
    CHECK(which == expected);
  }
}

TEST_CASE("Reactions of RDMols match queries as ROMol's do") {
  const std::vector<const char *> smarts = {
      "CCO.CN>CC(=O)O>CCNC", "CCO>>CCN",  "CO>CC>CN", ">>CN", "[Pb]>>CN",
      "CCO.CN.C>>CCNC",      "CO>[Pb]>CN"};
  for (const char *smarts1 : smarts) {
    for (const char *smarts2 : smarts) {
      INFO(smarts1 << " and " << smarts2);
      const std::unique_ptr<ChemicalReaction> v1(
          RxnSmartsToChemicalReaction(smarts1));
      const std::unique_ptr<ChemicalReaction> v1Query(
          RxnSmartsToChemicalReaction(smarts2));
      const auto rxn = toRDMolReaction(*v1);
      const auto query = toRDMolReaction(*v1Query);
      CHECK(hasReactantTemplateSubstructMatch(rxn, query) ==
            hasReactantTemplateSubstructMatch(*v1, *v1Query));
      CHECK(hasProductTemplateSubstructMatch(rxn, query) ==
            hasProductTemplateSubstructMatch(*v1, *v1Query));
      CHECK(hasAgentTemplateSubstructMatch(rxn, query) ==
            hasAgentTemplateSubstructMatch(*v1, *v1Query));
      for (const bool includeAgents : {true, false}) {
        CHECK(hasReactionSubstructMatch(rxn, query, includeAgents) ==
              hasReactionSubstructMatch(*v1, *v1Query, includeAgents));
      }
    }
  }
}

TEST_CASE("Removing the unmapped templates of a reaction of RDMols") {
  const bool moveToAgents = GENERATE(true, false);
  const bool keep = GENERATE(true, false);
  const std::unique_ptr<ChemicalReaction> v1(RxnSmartsToChemicalReaction(
      "[CH3:1][OH:2].CCCCCO.[NH2:3]C.[CH3:4]CCCCCCC>CC>[CH3:1][NH:3]C.O.[OH2:2]"));
  REQUIRE(v1);
  auto rxn = toRDMolReaction(*v1);
  MOL_SPTR_VECT expected;
  RDMolReaction::Templates actual;
  v1->removeUnmappedReactantTemplates(0.2, moveToAgents,
                                      keep ? &expected : nullptr);
  rxn.removeUnmappedReactantTemplates(0.2, moveToAgents,
                                      keep ? &actual : nullptr);
  v1->removeUnmappedProductTemplates(0.2, moveToAgents,
                                     keep ? &expected : nullptr);
  rxn.removeUnmappedProductTemplates(0.2, moveToAgents,
                                     keep ? &actual : nullptr);
  CHECK(rxn.getNumReactantTemplates() == 2);
  CHECK(rxn.getNumProductTemplates() == 2);
  CHECK(actual.size() == (keep ? 3 : 0));
  const auto check = [](const MOL_SPTR_VECT &v1Mols,
                        const RDMolReaction::Templates &mols) {
    REQUIRE(mols.size() == v1Mols.size());
    for (size_t i = 0; i < mols.size(); ++i) {
      checkSame(*v1Mols[i], *mols[i]);
    }
  };
  check(expected, actual);
  check(v1->getReactants(), rxn.getReactants());
  check(v1->getProducts(), rxn.getProducts());
  check(v1->getAgents(), rxn.getAgents());

  expected.clear();
  actual.clear();
  v1->removeAgentTemplates(keep ? &expected : nullptr);
  rxn.removeAgentTemplates(keep ? &actual : nullptr);
  CHECK(rxn.getNumAgentTemplates() == 0);
  check(expected, actual);
}

TEST_CASE("Converting a reaction keeps its substructure parameters") {
  const std::unique_ptr<ChemicalReaction> v1(
      RxnSmartsToChemicalReaction("[C:1][O:2]>>[C:1][N:2]"));
  REQUIRE(v1);
  CHECK(!toRDMolReaction(*v1).getSubstructParams().useChirality);
  v1->getSubstructParams().useChirality = true;
  CHECK(toRDMolReaction(*v1).getSubstructParams().useChirality);

  v1->getSubstructParams().extraFinalCheck =
      [](const ROMol &, std::span<const unsigned int>) { return true; };
  CHECK_THROWS_AS(toRDMolReaction(*v1), ValueErrorException);
}

TEST_CASE("Copies of a reaction of RDMols have their own templates") {
  auto setup = setUp({"[C:1][O:2]>CC>[C:1][N:2]", {"CCO"}}, true);
  auto &rxn = setup.rxn;
  rxn.setProp("name", "value");
  rxn.getSubstructParams().useChirality = true;
  const RDMolReaction copy(rxn);
  RDMolReaction assigned;
  assigned = rxn;

  CHECK(hasReactionAtomMapping(rxn));
  removeMappingNumbersFromReactions(rxn);
  CHECK(!hasReactionAtomMapping(rxn));
  rxn.getAgents()[0]->getAtom(0).setAtomicNum(7);
  for (const RDMolReaction *other :
       std::vector<const RDMolReaction *>{&copy, &assigned}) {
    CHECK(other->isInitialized());
    CHECK(other->getImplicitPropertiesFlag());
    CHECK(other->getSubstructParams().useChirality);
    CHECK(other->getProp<std::string>("name") == "value");
    CHECK(hasReactionAtomMapping(*other));
    CHECK(other->getAgents()[0]->getAtom(0).getAtomicNum() == 6);
    CHECK(other->runReactants(setup.pointers()).size() == 1);
  }

  const RDMolReaction moved(std::move(assigned));
  CHECK(moved.runReactants(setup.pointers()).size() == 1);
}

TEST_CASE("A copy of a reaction of RDMols can share its templates") {
  auto setup = setUp({"[C:1][O:2]>CC>[C:1][N:2]", {"CCO"}}, true);
  auto &rxn = setup.rxn;
  rxn.setProp("name", "value");
  rxn.getSubstructParams().useChirality = true;
  std::vector<std::shared_ptr<RDMol>> seen;
  const auto shared = rxn.withTemplates(
      [&seen](const auto &mol) { return seen.emplace_back(mol); });
  CHECK(seen == std::vector<std::shared_ptr<RDMol>>{rxn.getReactants()[0],
                                                    rxn.getProducts()[0],
                                                    rxn.getAgents()[0]});
  CHECK(shared.getReactants() == rxn.getReactants());
  CHECK(shared.getProducts() == rxn.getProducts());
  CHECK(shared.getAgents() == rxn.getAgents());
  CHECK(shared.isInitialized());
  CHECK(shared.getImplicitPropertiesFlag());
  CHECK(shared.getSubstructParams().useChirality);
  CHECK(shared.getProp<std::string>("name") == "value");
  CHECK(!RDMolReaction()
             .withTemplates([](const auto &mol) { return mol; })
             .isInitialized());
  CHECK_THROWS_WITH(rxn.withTemplates([](const auto &) { return nullptr; }),
                    ContainsSubstring("bad molecule"));
}

TEST_CASE("Reactions of RDMols are drawn as ROMols' are") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  for (const auto &example : examples()) {
    INFO(example.reaction);
    for (const bool updateProps : {true, false}) {
      const std::unique_ptr<ChemicalReaction> v1(
          RxnSmartsToChemicalReaction(example.reaction));
      REQUIRE(v1);
      auto rxn = toRDMolReaction(*v1);
      const double spacing = 2.5;
      RDDepict::compute2DCoordsForReaction(*v1, spacing, updateProps, true);
      RDDepict::compute2DCoordsForReaction(rxn, spacing, updateProps, true);
      const auto compare = [](const MOL_SPTR_VECT &expected,
                              const RDMolReaction::Templates &actual) {
        REQUIRE(actual.size() == expected.size());
        for (size_t i = 0; i < expected.size(); ++i) {
          checkSame(*expected[i], *actual[i]);
        }
      };
      compare(v1->getReactants(), rxn.getReactants());
      compare(v1->getProducts(), rxn.getProducts());

      // the templates are side by side
      double right = -spacing;
      for (const auto *templates : {&rxn.getReactants(), &rxn.getProducts()}) {
        for (const auto &mol : *templates) {
          const std::span positions(mol->getConformerPositions(),
                                    3 * mol->getNumAtoms());
          double minX = positions[0];
          double maxX = positions[0];
          for (size_t i = 0; i < positions.size(); i += 3) {
            minX = std::min(minX, positions[i]);
            maxX = std::max(maxX, positions[i]);
          }
          CHECK((minX + maxX) / 2 > right);
          right = maxX;
        }
      }
    }
  }
}

TEST_CASE("Threads share one const reaction and its reactants", "[threads]") {
  const auto setup =
      setUp({"[C:1](=[O:2])O.[N:3][C:4]>>[C:1](=[O:2])[N:3][C:4]",
             {"CC(C)C[C@H](N)C(=O)O", "N[C@@H](C)c1ccccc1"}});
  const auto reactants = setup.pointers();
  const auto run = [&setup, &reactants] {
    std::vector<std::string> res;
    unsigned int numWarnings, numErrors;
    const bool silent = true;
    res.push_back(
        std::to_string(setup.rxn.validate(numWarnings, numErrors, silent)));
    res.push_back(
        std::to_string(isMoleculeReactantOfReaction(setup.rxn, *reactants[1])));
    for (const auto &products : setup.rxn.runReactants(reactants)) {
      for (const auto &product : products) {
        res.push_back(pickleOf(*product));
      }
    }
    return res;
  };
  std::vector<std::vector<std::string>> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&run, &result] { result = run(); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  const auto expected = run();
  CHECK(expected.size() > 2);
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}
