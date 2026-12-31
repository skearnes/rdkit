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

#include <GraphMol/MolOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/V2/SmilesWrite.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/utils.h>

#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace RDKit;

namespace {

// Inputs that the corpus and the benchmark sets may not reach.
const std::vector<std::string> &extraSmiles() {
  static const std::vector<std::string> smiles = {
      "C/C=C/1CCCCC/1",
      "C/C=C/C=C/C",
      "F/C=C/C=C(/F)C=C/F",
      "C/C=C\\1CC/C1=C/C",
      "C/C(F)=C(/F)\\C",
      "C1CCC/C=C/CCCCC1",
      "F/C=C/F.F/C=C\\F",
      "C(\\F)=C/F",
      "C[C@H]1CC[C@@H](C)CC1",
      "C[C@H]1CC[C@H]2CC[C@@H](C)C[C@H]2C1",
      "[C@@H](C)(F)Cl",
      "F[C@@]1(Cl)CC1",
      "C[Pt@SP1](F)(Cl)Br",
      "C[Pt@SP3](F)(Cl)Br",
      "S[As@TB1](F)(Cl)(Br)N",
      "S[Co@OH1](F)(Cl)(Br)(I)N",
      "[CH3:3][CH2:1][OH:2]",
      "[*:1]CC[*:2]",
      "[13CH3]C[2H]",
      "[CH2]C[CH2]",
      "*C",
      "[1*]CC[2*]",
      "C->[Fe]<-N",
      "N->[Pt](Cl)Cl",
      "[NaH]",
      "[H][Fe]",
      "C[C@H](N)C(=O)O.C[C@@H](N)C(=O)O.CC.O.O",
      "O.O.O.O.[Na+].[Cl-].CCO",
      "F/C=C/F.C[C@H](N)O.C[C@@H](F)Cl.O.CC",
      "C[C@H](F)Cl.C[C@@H](F)Br.CC.O |&1:1,o1:5|",
      "Cc1cccc(Cl)c1-c1c(C)cccc1Br",
      "C[S@](=O)c1ccccc1",
      "C/C=C/[C@H](Cl)/C=C\\C",
      "C=C=C",
      "C[N+]([O-])=O",
      "[NH2:4][CH2:3][C:2](=[O:1])O.[NH2:8][CH2:7][C:6](=[O:5])O",
  };
  return smiles;
}

//! The molecules the comparisons with v1 write: the corpus, the benchmark
//! sets, and the extra inputs, with hydrogens added to some, and wavy and
//! STEREOANY bonds on others.
const std::vector<std::unique_ptr<RWMol>> &inputs() {
  static const std::vector<std::unique_ptr<RWMol>> result = [] {
    std::vector<std::string> smiles = v2::test::corpus();
    for (const auto &labeled : v2::test::benchSmiles()) {
      smiles.push_back(labeled.smiles);
    }
    smiles.insert(smiles.end(), extraSmiles().begin(), extraSmiles().end());
    std::vector<std::unique_ptr<RWMol>> mols;
    for (size_t idx = 0; idx < smiles.size(); ++idx) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smiles[idx]));
      if (!mol) {
        continue;
      }
      if (idx % 5 == 0) {
        auto withHs = std::make_unique<RWMol>(*mol);
        MolOps::addHs(*withHs);
        mols.push_back(std::move(withHs));
      }
      if (idx % 7 == 0) {
        auto wavy = std::make_unique<RWMol>(*mol);
        for (auto bond : wavy->bonds()) {
          if (bond->getBondType() == Bond::DOUBLE && bond->getIdx() % 2 == 0) {
            bond->setStereo(Bond::STEREOANY);
          }
          if (bond->getBondType() == Bond::SINGLE && bond->getIdx() % 3 == 0) {
            bond->setBondDir(Bond::UNKNOWN);
          }
        }
        mols.push_back(std::move(wavy));
      }
      mols.push_back(std::move(mol));
    }
    return mols;
  }();
  return result;
}

std::string join(const std::vector<unsigned int> &values) {
  std::ostringstream out;
  for (auto value : values) {
    out << value << ",";
  }
  return out.str();
}

//! v1's output order, which the writers store on the molecule.
std::string v1Order(const ROMol &mol) {
  std::vector<unsigned int> atoms;
  std::vector<unsigned int> bonds;
  mol.getPropIfPresent(common_properties::_smilesAtomOutputOrder, atoms);
  mol.getPropIfPresent(common_properties::_smilesBondOutputOrder, bonds);
  return "|" + join(atoms) + "|" + join(bonds);
}

std::string v2Order(const v2::SmilesOutputOrder &order) {
  return "|" + join(order.atoms) + "|" + join(order.bonds);
}

//! The function's result, or the text of the exception it throws. A failed
//! check gives only its kind, since its text can name the variable checked.
template <class F>
std::string resultOrError(F &&f) {
  try {
    return f();
  } catch (const Invar::Invariant &e) {
    return "invariant violation";
  } catch (const std::exception &e) {
    return std::string("exception: ") + e.what();
  }
}

//! SmilesWriteParams with one field per bit of \c mask flipped from its
//! default.
SmilesWriteParams paramsFor(unsigned int mask, int rootedAtAtom) {
  SmilesWriteParams params;
  params.doIsomericSmiles = !(mask & 1);
  params.doKekule = mask & 2;
  params.canonical = !(mask & 4);
  params.cleanStereo = !(mask & 8);
  params.allBondsExplicit = mask & 16;
  params.allHsExplicit = mask & 32;
  params.doRandom = mask & 64;
  params.includeDativeBonds = !(mask & 128);
  params.ignoreAtomMapNumbers = mask & 256;
  params.rootedAtAtom = rootedAtAtom;
  return params;
}

//! Each field alone, and a few combinations that vary with the molecule.
std::vector<unsigned int> masksFor(size_t molIdx) {
  std::vector<unsigned int> masks{0};
  for (unsigned int bit = 0; bit < 9; ++bit) {
    masks.push_back(1u << bit);
  }
  for (unsigned int k = 0; k < 4; ++k) {
    masks.push_back((molIdx * 37 + k * 101) % 512);
  }
  return masks;
}

}  // namespace

TEST_CASE("MolToSmiles matches v1") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (size_t molIdx = 0; molIdx < inputs().size(); ++molIdx) {
    const auto &input = *inputs()[molIdx];
    const v2::RDMol rdmol = v2::toRDMol(input);
    std::vector<int> roots{-1};
    if (input.getNumAtoms()) {
      roots.push_back(0);
      roots.push_back(static_cast<int>(input.getNumAtoms()) - 1);
    }
    CAPTURE(MolToCXSmiles(input));
    for (auto mask : masksFor(molIdx)) {
      for (auto rootedAtAtom : roots) {
        const auto params = paramsFor(mask, rootedAtAtom);
        CAPTURE(mask, rootedAtAtom);
        RWMol mol(input);
        getRandomGenerator(42);
        const auto expected = resultOrError(
            [&] { return MolToSmiles(mol, params) + v1Order(mol); });
        v2::SmilesOutputOrder order;
        getRandomGenerator(42);
        const auto actual = resultOrError([&] {
          return v2::MolToSmiles(rdmol, params, &order) + v2Order(order);
        });
        CHECK(actual == expected);
      }
    }
  }
}

TEST_CASE("MolFragmentToSmiles matches v1") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (size_t molIdx = 0; molIdx < inputs().size(); ++molIdx) {
    const auto &input = *inputs()[molIdx];
    const auto numAtoms = input.getNumAtoms();
    if (!numAtoms) {
      continue;
    }
    const v2::RDMol rdmol = v2::toRDMol(input);
    std::vector<std::string> atomSymbols;
    std::vector<std::string> bondSymbols;
    for (const auto atom : input.atoms()) {
      atomSymbols.push_back("[" + atom->getSymbol() + "]");
    }
    for (const auto bond : input.bonds()) {
      bondSymbols.push_back(bond->getBondType() == Bond::DOUBLE ? "=" : "~");
    }
    std::vector<int> evenBonds;
    for (const auto bond : input.bonds()) {
      if (bond->getIdx() % 2 == 0) {
        evenBonds.push_back(bond->getIdx());
      }
    }
    CAPTURE(MolToCXSmiles(input));
    // every atom, the even atoms, and all but the first atom
    for (unsigned int subset = 0; subset < 3; ++subset) {
      std::vector<int> atoms;
      for (unsigned int i = 0; i < numAtoms; ++i) {
        if (subset == 0 || (subset == 1 && i % 2 == 0) || (subset == 2 && i)) {
          atoms.push_back(i);
        }
      }
      if (atoms.empty()) {
        continue;
      }
      // A quarter of the 16 combinations of four options, which has each option
      // on and off for every molecule. The molecules together have them all.
      for (unsigned int high = 0; high < 4; ++high) {
        const unsigned int variant = (high << 2) | (high ^ (molIdx % 4));
        CAPTURE(subset, variant);
        const auto params =
            paramsFor((variant & 4 ? 1 : 0) | (variant & 8 ? 4 | 2 : 0), -1);
        const auto *bonds = (variant & 1) ? &evenBonds : nullptr;
        const auto *atomSyms = (variant & 2) ? &atomSymbols : nullptr;
        const auto *bondSyms = (variant & 2) ? &bondSymbols : nullptr;
        RWMol mol(input);
        const auto expected = resultOrError([&] {
          return MolFragmentToSmiles(mol, params, atoms, bonds, atomSyms,
                                     bondSyms) +
                 v1Order(mol);
        });
        v2::SmilesOutputOrder order;
        const auto actual = resultOrError([&] {
          return v2::MolFragmentToSmiles(rdmol, params, atoms, bonds, atomSyms,
                                         bondSyms, &order) +
                 v2Order(order);
        });
        CHECK(actual == expected);
      }
    }
  }
}

TEST_CASE("The SMILES writers take v1's free arguments") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (size_t molIdx = 0; molIdx < inputs().size(); molIdx += 20) {
    const auto &input = *inputs()[molIdx];
    if (!input.getNumAtoms()) {
      continue;
    }
    const v2::RDMol rdmol = v2::toRDMol(input);
    CHECK(v2::MolToSmiles(rdmol) == MolToSmiles(RWMol(input)));
    CHECK(v2::MolToCXSmiles(rdmol) == MolToCXSmiles(RWMol(input)));
    std::vector<int> evenAtoms;
    for (unsigned int idx = 0; idx < input.getNumAtoms(); idx += 2) {
      evenAtoms.push_back(idx);
    }
    CAPTURE(MolToCXSmiles(input));
    for (unsigned int mask = 0; mask < 128; ++mask) {
      const bool isomeric = !(mask & 1);
      const bool kekule = mask & 2;
      const int root = (mask & 4) ? evenAtoms.back() : -1;
      const bool canonical = !(mask & 8);
      const bool allBonds = mask & 16;
      const bool allHs = mask & 32;
      const bool ignoreMaps = mask & 64;
      CAPTURE(mask);
      CHECK(resultOrError([&] {
              return v2::MolToSmiles(rdmol, isomeric, kekule, root, canonical,
                                     allBonds, allHs, false, ignoreMaps);
            }) == resultOrError([&] {
              return MolToSmiles(RWMol(input), isomeric, kekule, root,
                                 canonical, allBonds, allHs, false, ignoreMaps);
            }));
      CHECK(resultOrError([&] {
              return v2::MolToCXSmiles(rdmol, isomeric, kekule, root, canonical,
                                       allBonds, allHs);
            }) == resultOrError([&] {
              return MolToCXSmiles(RWMol(input), isomeric, kekule, root,
                                   canonical, allBonds, allHs);
            }));
      CHECK(resultOrError([&] {
              return v2::MolFragmentToSmiles(rdmol, evenAtoms, nullptr, nullptr,
                                             nullptr, isomeric, kekule, root,
                                             canonical, allBonds, allHs);
            }) == resultOrError([&] {
              return MolFragmentToSmiles(RWMol(input), evenAtoms, nullptr,
                                         nullptr, nullptr, isomeric, kekule,
                                         root, canonical, allBonds, allHs);
            }));
      CHECK(resultOrError([&] {
              return v2::MolFragmentToCXSmiles(
                  rdmol, evenAtoms, nullptr, nullptr, nullptr, isomeric, kekule,
                  root, canonical, allBonds, allHs);
            }) == resultOrError([&] {
              return MolFragmentToCXSmiles(RWMol(input), evenAtoms, nullptr,
                                           nullptr, nullptr, isomeric, kekule,
                                           root, canonical, allBonds, allHs);
            }));
    }
  }
}

TEST_CASE("MolToRandomSmilesVect matches v1") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (size_t molIdx = 0; molIdx < inputs().size(); ++molIdx) {
    const auto &input = *inputs()[molIdx];
    const v2::RDMol rdmol = v2::toRDMol(input);
    const bool flag = molIdx % 2;
    CAPTURE(MolToCXSmiles(input));
    RWMol mol(input);
    const auto join = [](const std::vector<std::string> &smiles) {
      std::string res;
      for (const auto &smi : smiles) {
        res += smi + ";";
      }
      return res;
    };
    const auto expected = resultOrError([&] {
      return join(MolToRandomSmilesVect(mol, 5, 42, !flag, flag, flag, !flag));
    });
    const auto actual = resultOrError([&] {
      return join(
          v2::MolToRandomSmilesVect(rdmol, 5, 42, !flag, flag, flag, !flag));
    });
    CHECK(actual == expected);
  }
}

TEST_CASE("rootedAtAtom in each fragment") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const char *smiles :
       {"OCC.N[C@@H](C)F.c1ccccc1", "O.O.O.O.[Na+].[Cl-].CCO",
        "C[C@H](F)Cl.C[C@@H](F)Br.CC.O |&1:1,o1:5|"}) {
    std::unique_ptr<RWMol> input(SmilesToMol(smiles));
    REQUIRE(input);
    const v2::RDMol rdmol = v2::toRDMol(*input);
    for (unsigned int atomIdx = 0; atomIdx < input->getNumAtoms(); ++atomIdx) {
      for (const bool canonical : {true, false}) {
        CAPTURE(smiles, atomIdx, canonical);
        SmilesWriteParams params;
        params.rootedAtAtom = atomIdx;
        params.canonical = canonical;
        RWMol mol(*input);
        const auto expected = MolToSmiles(mol, params) + v1Order(mol);
        v2::SmilesOutputOrder order;
        CHECK(v2::MolToSmiles(rdmol, params, &order) + v2Order(order) ==
              expected);
      }
    }
  }
}

TEST_CASE("MolFragmentToSmiles preconditions") {
  using Catch::Matchers::Message;
  std::unique_ptr<RWMol> input(SmilesToMol("CCO.N"));
  REQUIRE(input);
  const v2::RDMol rdmol = v2::toRDMol(*input);
  const SmilesWriteParams defaults;
  const std::vector<int> allAtoms{0, 1, 2, 3};
  SECTION("no atoms") {
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, defaults, {}),
                         Invar::Invariant, Message("no atoms provided"));
  }
  SECTION("an atom index out of range") {
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, defaults, {0, 4}),
                         Invar::Invariant, Message("atom index out of range"));
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, defaults, {-1, 0}),
                         Invar::Invariant, Message("atom index out of range"));
  }
  SECTION("a bond index out of range") {
    for (const auto &bonds : {std::vector<int>{0, 2}, std::vector<int>{-1}}) {
      CHECK_THROWS_MATCHES(
          v2::MolFragmentToSmiles(rdmol, defaults, allAtoms, &bonds),
          Invar::Invariant, Message("bond index out of range"));
    }
  }
  SECTION("too few symbols") {
    const std::vector<std::string> atomSymbols{"C", "C"};
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, defaults, allAtoms,
                                                 nullptr, &atomSymbols),
                         Invar::Invariant, Message("bad atomSymbols vector"));
    const std::vector<std::string> bondSymbols{"-"};
    CHECK_THROWS_MATCHES(
        v2::MolFragmentToSmiles(rdmol, defaults, allAtoms, nullptr, nullptr,
                                &bondSymbols),
        Invar::Invariant, Message("bad bondSymbols vector"));
  }
  SECTION("rootedAtAtom on a molecule with more than one fragment") {
    const auto message = Message(
        "rootedAtAtom can only be used with molecules that have a single "
        "fragment");
    SmilesWriteParams params;
    params.rootedAtAtom = 0;
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, params, allAtoms),
                         Invar::Invariant, message);
    // The check counts the molecule's fragments, not the written atoms'.
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, params, {0, 1, 2}),
                         Invar::Invariant, message);
    params.rootedAtAtom = 2;
    const v2::RDMol oneFragment =
        v2::toRDMol(*std::unique_ptr<RWMol>(SmilesToMol("CCO")));
    CHECK(v2::MolFragmentToSmiles(oneFragment, params, {0, 1, 2}) == "OCC");
  }
  SECTION("rootedAtAtom out of range") {
    SmilesWriteParams params;
    params.rootedAtAtom = 4;
    CHECK_THROWS_MATCHES(
        v2::MolToSmiles(rdmol, params), Invar::Invariant,
        Message("rootedAtAtom must be less than the number of atoms"));
  }
}

TEST_CASE("Writing leaves the input unchanged") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(
      SmilesToMol("C[C@H](F)Cl.C[C@@H](F)Br.CC.O.[CH3:3]/C=C/F |&1:1,o1:5|"));
  REQUIRE(input);
  v2::RDMol rdmol = v2::toRDMol(*input);
  rdmol.setIsStereochemDone(false);
  const auto before = MolToCXSmiles(v2::toRWMol(rdmol));
  const auto propsBefore = rdmol.getPropList(true, true);
  SmilesWriteParams params;
  params.doKekule = true;
  params.ignoreAtomMapNumbers = true;
  v2::MolToSmiles(rdmol, params);
  v2::MolFragmentToSmiles(rdmol, params, {0, 1, 2, 3, 13, 14});
  v2::MolToRandomSmilesVect(rdmol, 3, 42);
  CHECK(MolToCXSmiles(v2::toRWMol(rdmol)) == before);
  CHECK(rdmol.getPropList(true, true) == propsBefore);
  CHECK_FALSE(rdmol.getIsStereochemDone());
}

TEST_CASE("Query atoms and bonds raise") {
  using Catch::Matchers::Message;
  std::unique_ptr<RWMol> input(SmilesToMol("CCO"));
  REQUIRE(input);
  SECTION("atom") {
    v2::RDMol rdmol = v2::toRDMol(*input);
    auto query = std::make_unique<v2::RDMol::QUERYATOM_QUERY>();
    query->setDescription("AtomAtomicNum");
    rdmol.setAtomQuery(1, std::move(query));
    const auto message =
        Message("v2's SMILES writer does not support query atoms");
    CHECK_THROWS_MATCHES(v2::MolToSmiles(rdmol), ValueErrorException, message);
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, {}, {0, 1}),
                         ValueErrorException, message);
    CHECK_THROWS_MATCHES(v2::MolToRandomSmilesVect(rdmol, 2),
                         ValueErrorException, message);
  }
  SECTION("bond") {
    v2::RDMol rdmol = v2::toRDMol(*input);
    auto query = std::make_unique<v2::RDMol::QUERYBOND_QUERY>();
    query->setDescription("BondOrder");
    rdmol.setBondQuery(0, std::move(query));
    const auto message =
        Message("v2's SMILES writer does not support query bonds");
    CHECK_THROWS_MATCHES(v2::MolToSmiles(rdmol), ValueErrorException, message);
    CHECK_THROWS_MATCHES(v2::MolFragmentToSmiles(rdmol, {}, {1, 2}),
                         ValueErrorException, message);
    CHECK_THROWS_MATCHES(v2::MolToRandomSmilesVect(rdmol, 2),
                         ValueErrorException, message);
  }
}

TEST_CASE("Legacy stereo perception changes v1's output but not v2's") {
  bool v1Changed = false;
  for (const char *smiles :
       {"C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F",
        "C[C@H]1CC[C@H]2CC[C@@H](C)C[C@H]2C1", "CC=S=O", "C/C=C1/C[C@H](O)C1",
        "OC1CCC(/C=C/C)CC1", "C[C@H]1CC(C)(C)C[C@@H](C)C1",
        "C1C[C@H]2CC[C@@H]1CC2", "CC1=CC(=O)C=CC1=O"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> input;
    {
      UseLegacyStereoPerceptionFixture stereo(false);
      input.reset(SmilesToMol(smiles));
    }
    REQUIRE(input);
    input->clearProp(common_properties::_StereochemDone);
    v2::RDMol rdmol = v2::toRDMol(*input);
    rdmol.setIsStereochemDone(false);
    std::string v1Default;
    {
      UseLegacyStereoPerceptionFixture stereo(false);
      RWMol mol(*input);
      v1Default = MolToSmiles(mol);
    }
    UseLegacyStereoPerceptionFixture stereo(true);
    RWMol mol(*input);
    v1Changed |= MolToSmiles(mol) != v1Default;
    CHECK(v2::MolToSmiles(rdmol) == v1Default);
  }
  CHECK(v1Changed);
}

TEST_CASE("Writing one const RDMol on several threads", "[threads]") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(SmilesToMol(
      "C[C@H](F)Cl.C[C@@H](F)Br.CC.O.[CH3:3]/C=C/F.c1ccccc1 |&1:1,o1:5|"));
  REQUIRE(input);
  v2::RDMol rdmol = v2::toRDMol(*input);
  rdmol.setIsStereochemDone(false);
  const v2::RDMol &constMol = rdmol;
  SmilesWriteParams params;
  params.doKekule = true;
  const std::vector<int> atoms{0, 1, 2, 3, 13, 14, 15};
  const auto expected = v2::MolToSmiles(constMol, params) + "/" +
                        v2::MolFragmentToSmiles(constMol, params, atoms);
  std::vector<std::string> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&constMol, &params, &atoms, &result] {
      for (unsigned int rep = 0; rep < 10; ++rep) {
        result = v2::MolToSmiles(constMol, params) + "/" +
                 v2::MolFragmentToSmiles(constMol, params, atoms);
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}

TEST_CASE("Writing CXSMILES of one const RDMol on several threads",
          "[threads]") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(SmilesToMol(
      "C[C@H](F)Cl.C[C@@H](F)Br.CC.O.[CH3:3]/C=C/F.c1ccccc1 "
      "|(0,0,;1,0,;2,0,;1,1,;3,0,;4,0,;5,0,;4,1,;6,0,;7,0,;8,0,;9,0,;10,0,;"
      "11,0,;12,0,;13,0,;14,0,;15,0,;16,0,;17,0,;18,0,;19,0,),&1:1,o1:5,"
      "atomProp:0.p.v,SgD:2:data:x::::|"));
  REQUIRE(input);
  v2::RDMol rdmol = v2::toRDMol(*input);
  rdmol.setIsStereochemDone(false);
  const v2::RDMol &constMol = rdmol;
  SmilesWriteParams params;
  params.doKekule = true;
  const std::vector<int> atoms{0, 1, 2, 3, 13, 14, 15};
  const auto write = [&constMol, &params, &atoms] {
    return v2::MolToCXSmiles(constMol, params) + "/" +
           v2::MolToCXSmiles(constMol, params,
                             SmilesWrite::CXSmilesFields::CX_ALL,
                             RestoreBondDirOptionTrue) +
           "/" + v2::MolFragmentToCXSmiles(constMol, params, atoms);
  };
  const auto expected = write();
  std::vector<std::string> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&write, &result] {
      for (unsigned int rep = 0; rep < 10; ++rep) {
        result = write();
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}

TEST_CASE("The writer replaces properties of other types") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("C[Pt@SP1](F)(Cl)[C@H](F)Br"));
  REQUIRE(mol);
  mol->getAtomWithIdx(1)->setProp(common_properties::_chiralPermutation, 2);
  CHECK(v2::MolToSmiles(v2::toRDMol(*mol)) == MolToSmiles(*mol));
}

TEST_CASE("Molecules of many fragments") {
  // Counts around powers of two, since the writer halves the fragments, and
  // atoms of different fragments next to each other.
  for (const unsigned int count : {2u, 3u, 5u, 8u, 9u}) {
    CAPTURE(count);
    std::string smiles;
    for (unsigned int i = 0; i < count; ++i) {
      smiles += (i ? "." : "") + std::string(i % 3 + 1, 'C') + "[C@H](F)" +
                (i % 2 ? "/C=C/Cl" : "c1ccccc1");
    }
    const std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    std::vector<unsigned int> order(mol->getNumAtoms());
    const unsigned int stride = order.size() % 7 ? 7 : 11;
    REQUIRE(std::gcd(stride, order.size()) == 1);
    for (unsigned int i = 0; i < order.size(); ++i) {
      order[i] = i * stride % order.size();
    }
    const std::unique_ptr<ROMol> mixed(MolOps::renumberAtoms(*mol, order));
    CHECK(v2::MolToSmiles(v2::toRDMol(*mixed)) == MolToSmiles(*mixed));
  }
}
