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
#include <GraphMol/ChemReactions/ReactionUtils.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_checks.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <cstdlib>
#include <exception>
#include <functional>
#include <memory>
#include <ranges>
#include <string>
#include <thread>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using RDKit::test::checkSame;
using v2::FileParsers::MolFileParserParams;
using v2::ReactionParser::ReactionSmartsParserParams;

namespace {
const std::vector<const char *> &smartsExamples() {
  static const std::vector<const char *> res = {
      "[C:1](=[O:2])O.[N:3][C:4]>>[C:1](=[O:2])[N:3][C:4]",
      "[C:1][C@:2]([N:3])[O:4]>[Pd].CC(=O)O>[C:1][C@@:2]([N:3])[O:4]",
      "([C:1].[O:2]).[N,S;H1:3]>>([C:1][O:2].[*:3])",
      "[F:1]/[C:2]=[C:3]/[F:4]>>[F:1]/[C:2]=[C:3]\\[F:4]",
      "[C:1]>>",
      ">>[C:1]",
      ">[O:1]>",
      "[C:1]Br.[C:2]O>>[C:2][C:1] |$Aryl;;;;;Aryl$|",
      "[CH3:1][CH:2]([CH3:3])[*:4].[OH:5][CH2:6][*:7]>>"
      "[CH3:1][CH:2]([CH3:3])[CH2:6][OH:5] |$;;;_AP1;;;_AP1;;;;;$|",
      "[#6:1]-[#6:2](-[#6:3])-[#0:4].[Fe:8]<-[#8:5]-[#6:6]-[#0:7]>>"
      "[Fe:8]<-[#8:5]-[#6:6]-[#6:1]-[#6:2](-[#6:3])-[#0:4] "
      "|$;;;_AP1;;;;_AP1;;;;;;;_AP1$,C:5.3,9.6,SgD:6:foo:bar::::,"
      "SgD:10:bar:baz::::|",
      "[#6:6]-[#8:5]-[#6:3](-*)-[#8:2]-*>>[#6:6]-[#7:5]-[#6:3](-*)-[#8:2]-* "
      "|$;;;star_e;;star_e;;;;star_e;;star_e$,SgD:1,0:foo:bar::::,"
      "SgD:7,6:foo:baz::::,Sg:n:4,2,1,0::ht:::,Sg:n:10,8,7,6::ht:::,"
      "SgH:3:1.1|",
      "CO.OC1CCC(F)C1>>COC1CC(O)CC1F |LN:3:1.3.4.8,13:2.5.12.15|",
      "CN.(CO*.CC1=CN=CC=C1)>>(CNC1=C(C)C=CC=N1.CO*) "
      "|m:4:11.9.10,23:17.19.18|",
      "[#6]-[#6](-[#8])(-[#9])-[#17]>>[#6]-[#6](-[#7])(-[#9])-[#17] "
      "|w:1.0,6.5|",
  };
  return res;
}

const std::vector<const char *> &smilesExamples() {
  static const std::vector<const char *> res = {
      "CC(=O)OCC.CN>[Pd]>CC(=O)NC.OCC",
      "C[C@H](F)Cl.Br>>C[C@@H](F)Br.Cl",
      "F/C=C/F>>F/C=C\\F",
      "c1ccccc1Br.[OH-]>>c1ccccc1O.[Br-]",
      "[CH3:7][OH:3]>>[CH3:7][NH2:3]",
      "C1C=CC=CCC=CC=C1>>C1C=CC=CNC=CC=C1 |c:1,3,6,8,11,13,16,18|",
      "CC(O)(F)Cl>>CC(N)(F)Cl |w:1.0,6.5|",
      "C[C@H](F)Cl>>C[C@H](F)Br |o1:1,&1:5|",
      "CO>>CN |(0,0,;1.5,0,;5,0,;6.5,0,)|",
  };
  return res;
}

std::string testData() {
  return std::string(getenv("RDBASE")) +
         "/Code/GraphMol/ChemReactions/testData/";
}

const std::vector<const char *> &files() {
  static const std::vector<const char *> res = {
      "AmideBond.rxn",
      "SN2_FlagProd.retain.rxn",
      "SN2_FlagProd.rxn",
      "SN2_FlagReact.rxn",
      "atomflags.rxn",
      "bogus_github290.rxn",
      "cyclization1.rxn",
      "cyclization2.rxn",
      "github1950_1.rxn",
      "github1950_2.rxn",
      "github243.rxn",
      "github7669_1.rxn",
      "kekule_reaction.rxn",
      "testRXNChirality.rxn",
      "testRXNChiralityAgentV2000.rxn",
      "testRXNChiralityAgentV3000.rxn",
      "v3k.AmideBond.rxn",
      "v3k.cyclization1.rxn",
      "v3k.cyclization2.rxn",
      "v3k.radicals.rxn",
      "v3k_with_agents.rxn",
  };
  return res;
}

//! A reader's result: the reaction, or what it raised.
template <class Reaction>
struct Read {
  std::unique_ptr<Reaction> rxn;
  std::string error;
};

template <class Reader>
auto read(const Reader &reader) {
  Read<typename decltype(reader())::element_type> res;
  try {
    res.rxn = reader();
  } catch (const std::exception &e) {
    res.error = e.what();
  }
  return res;
}

template <class Writer>
std::string write(const Writer &writer) {
  try {
    return writer();
  } catch (const std::exception &e) {
    return std::string("raised ") + e.what();
  }
}

void checkSameTemplates(const MOL_SPTR_VECT &expected,
                        const RDMolReaction::Templates &actual) {
  REQUIRE(actual.size() == expected.size());
  for (size_t i = 0; i < expected.size(); ++i) {
    INFO("template " << i);
    // ROMol's stereo perception stores _potentialStereo, which RDMol's does not
    // and converting a template keeps.
    expected[i]->clearProp("_potentialStereo");
    actual[i]->clearMolPropIfPresent("_potentialStereo");
    checkSame(*expected[i], *actual[i]);
  }
}

void checkSameReaction(const ChemicalReaction &expected,
                       const RDMolReaction &actual) {
  checkSameTemplates(expected.getReactants(), actual.getReactants());
  checkSameTemplates(expected.getProducts(), actual.getProducts());
  checkSameTemplates(expected.getAgents(), actual.getAgents());
  CHECK(actual.isInitialized() == expected.isInitialized());
  CHECK(actual.getImplicitPropertiesFlag() ==
        expected.getImplicitPropertiesFlag());
}

void checkSameRead(const Read<ChemicalReaction> &expected,
                   const Read<RDMolReaction> &actual) {
  CHECK(actual.error == expected.error);
  REQUIRE(static_cast<bool>(actual.rxn) == static_cast<bool>(expected.rxn));
  if (expected.rxn) {
    checkSameReaction(*expected.rxn, *actual.rxn);
  }
}

//! The reaction's templates as text that shows any change to them.
std::vector<std::string> picklesOf(const RDMolReaction &rxn) {
  std::vector<std::string> res;
  for (const auto *templates :
       {&rxn.getReactants(), &rxn.getAgents(), &rxn.getProducts()}) {
    for (const auto &mol : *templates) {
      MolPickler::pickleMol(*mol, res.emplace_back(), PicklerOps::AllProps);
    }
  }
  return res;
}

//! Checks the writers' results. The writers of a ChemicalReaction can change
//! it, so each takes a copy.
void checkSameText(const ChemicalReaction &v1, const RDMolReaction &rxn) {
  const auto before = picklesOf(rxn);
  for (const bool canonical : {true, false}) {
    for (const bool isomeric : {true, false}) {
      INFO("canonical " << canonical << ", isomeric " << isomeric);
      SmilesWriteParams params;
      params.canonical = canonical;
      params.doIsomericSmiles = isomeric;
      const auto check = [&](auto writer) {
        CHECK(write([&] { return writer(rxn); }) ==
              write([&] { return writer(ChemicalReaction(v1)); }));
      };
      check([&](const auto &reaction) {
        return ChemicalReactionToRxnSmarts(reaction, params);
      });
      check([&](const auto &reaction) {
        return ChemicalReactionToRxnSmiles(reaction, params);
      });
      for (const std::uint32_t flags :
           {SmilesWrite::CXSmilesFields::CX_ALL,
            SmilesWrite::CXSmilesFields::CX_ATOM_LABELS}) {
        check([&](const auto &reaction) {
          return ChemicalReactionToCXRxnSmarts(reaction, params, flags);
        });
        check([&](const auto &reaction) {
          return ChemicalReactionToCXRxnSmiles(reaction, params, flags);
        });
      }
    }
  }
  bool haveCoordinates = true;
  for (const auto *templates :
       {&rxn.getReactants(), &rxn.getAgents(), &rxn.getProducts()}) {
    for (const auto &mol : *templates) {
      haveCoordinates &= mol->getNumConformers() > 0;
    }
  }
  for (const bool separateAgents : {true, false}) {
    INFO("separate agents " << separateAgents);
    const auto v3000 = write([&] {
      return ChemicalReactionToV3KRxnBlock(ChemicalReaction(v1),
                                           separateAgents);
    });
    CHECK(write([&] {
            return ChemicalReactionToV3KRxnBlock(rxn, separateAgents);
          }) == v3000);
    CHECK(write([&] {
            return ChemicalReactionToRxnBlock(rxn, separateAgents, true);
          }) == v3000);
    if (haveCoordinates) {
      CHECK(write([&] {
              return ChemicalReactionToRxnBlock(rxn, separateAgents);
            }) == write([&] {
              return ChemicalReactionToRxnBlock(ChemicalReaction(v1),
                                                separateAgents);
            }));
    } else {
      CHECK_THROWS_WITH(ChemicalReactionToRxnBlock(rxn, separateAgents),
                        ContainsSubstring("conformer"));
    }
  }

  const auto mol = ChemicalReactionToRxnMol(rxn);
  CHECK(picklesOf(rxn) == before);
  // v1 leaves variable attachment points naming the wrong atoms when it
  // combines molecules (skearnes/rdkit#218).
  const bool hasAttachmentPoints = std::ranges::any_of(
      std::views::iota(0u, mol->getNumBonds()), [&mol](const auto bond) {
        return mol->hasBondProp(common_properties::_MolFileBondEndPts, bond);
      });
  if (!hasAttachmentPoints) {
    const ChemicalReaction copy(v1);
    const std::unique_ptr<ROMol> expectedMol(ChemicalReactionToRxnMol(copy));
    checkSame(*expectedMol, *mol);
    const std::unique_ptr<ChemicalReaction> expectedRxn(
        RxnMolToChemicalReaction(*expectedMol));
    checkSameReaction(*expectedRxn, *RxnMolToChemicalReaction(*mol));
  }
}
}  // namespace

TEST_CASE("Reaction SMARTS and SMILES give RDMolReactions") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  ReactionSmartsParserParams params;
  params.sanitize = GENERATE(false, true);
  const auto check = [&params](const std::string &text) {
    INFO(text);
    checkSameRead(read([&] {
                    return v2::ReactionParser::ReactionFromSmarts(text, params);
                  }),
                  read([&] { return RDMolReactionFromSmarts(text, params); }));
    checkSameRead(read([&] {
                    return v2::ReactionParser::ReactionFromSmiles(text, params);
                  }),
                  read([&] { return RDMolReactionFromSmiles(text, params); }));
  };
  for (const auto &examples : {smartsExamples(), smilesExamples()}) {
    for (const char *text : examples) {
      check(text);
    }
  }
  for (const char *text : {"", "CC", "C>C", "C>>C>>C", "C(>>C", "C>>C |bad|"}) {
    check(text);
  }
  params.allowCXSMILES = false;
  check("CO>>CN |$a;b;c;d$|");
  params.replacements["{amine}"] = "[N:1]";
  check("{amine}C>>{amine}");
}

TEST_CASE("RXN files give RDMolReactions") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  MolFileParserParams params;
  params.sanitize = GENERATE(false, true);
  params.removeHs = GENERATE(false, true);
  params.strictParsing = GENERATE(false, true);
  unsigned int numRead = 0;
  for (const char *name : files()) {
    INFO(name);
    const auto path = testData() + name;
    const auto expected = read(
        [&] { return v2::ReactionParser::ReactionFromRxnFile(path, params); });
    checkSameRead(expected,
                  read([&] { return RDMolReactionFromRxnFile(path, params); }));
    numRead += static_cast<bool>(expected.rxn);
  }
  CHECK(numRead > files().size() / 2);

  for (const std::string block :
       {"", "$RXN\n", "$RXN\n\n\n\n  1  1\n$MOL\n", "not a reaction"}) {
    INFO(block);
    checkSameRead(
        read([&] {
          return v2::ReactionParser::ReactionFromRxnBlock(block, params);
        }),
        read([&] { return RDMolReactionFromRxnBlock(block, params); }));
  }
  CHECK(!RDMolReactionFromRxnFile(testData() + "missing.rxn"));
}

TEST_CASE("RDMolReactions are written as ChemicalReactions are") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  SECTION("from SMARTS") {
    for (const char *smarts : smartsExamples()) {
      INFO(smarts);
      const auto v1 = v2::ReactionParser::ReactionFromSmarts(smarts);
      checkSameText(*v1, *RDMolReactionFromSmarts(smarts));
    }
  }
  SECTION("from SMILES") {
    for (const char *smiles : smilesExamples()) {
      INFO(smiles);
      const auto v1 = v2::ReactionParser::ReactionFromSmiles(smiles);
      checkSameText(*v1, *RDMolReactionFromSmiles(smiles));
    }
  }
  SECTION("from files") {
    MolFileParserParams params;
    params.sanitize = false;
    params.removeHs = false;
    for (const char *name : files()) {
      INFO(name);
      const auto path = testData() + name;
      const auto v1 = read([&] {
        return v2::ReactionParser::ReactionFromRxnFile(path, params);
      });
      if (v1.rxn) {
        checkSameText(*v1.rxn, *RDMolReactionFromRxnFile(path, params));
      }
    }
  }
}

TEST_CASE("Threads write one const RDMolReaction", "[threads]") {
  const std::unique_ptr<const RDMolReaction> rxn =
      RDMolReactionFromRxnFile(testData() + "v3k_with_agents.rxn");
  const auto run = [&rxn] {
    const bool separateAgents = true;
    return std::vector<std::string>{
        ChemicalReactionToCXRxnSmiles(*rxn, {}),
        ChemicalReactionToCXRxnSmarts(*rxn, {}),
        ChemicalReactionToV3KRxnBlock(*rxn, separateAgents),
        MolToSmiles(*ChemicalReactionToRxnMol(*rxn))};
  };
  // The first call is made alone, since libstdc++'s std::ctype, which
  // boost::format uses, fills a cache of characters without a lock.
  const auto expected = run();
  std::vector<std::vector<std::string>> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&run, &result] { result = run(); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}
