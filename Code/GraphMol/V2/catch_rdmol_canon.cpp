//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Each test ranks an ROMol with v1's Canon functions and toRDMol of the same
// molecule with v2's, and compares the ranks.

#include <catch2/catch_all.hpp>

#include <GraphMol/RWMol.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/new_canon.h>
#include <GraphMol/V2/rdmol_test_molecules.h>
#include <GraphMol/new_canon.h>
#include <RDGeneral/Invariant.h>

#include <boost/dynamic_bitset.hpp>

#include <memory>
#include <string>
#include <thread>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;

namespace {
//! Inputs beyond the corpus: cages, ring stereo, atom maps, double-bond
//! stereo, isotopes, and charges.
const std::vector<std::string> &extraSmiles() {
  static const std::vector<std::string> smiles{
      "C12C3C4C1C5C2C3C45",
      "C1C2CC3CC1CC(C2)C3",
      "C[C@H]1CC[C@@H](C)CC1",
      "C[C@H]1CC[C@H](C)CC1",
      "C[C@H]1C[C@@H](C)C[C@H](C)C1",
      "[*:1]CC[*:2]",
      "[CH3:2]C[CH3:1]",
      "C/C(F)=C/Cl",
      "C/C=C/C",
      "[13CH3]CC",
      "CC[13CH3]",
      "[CH2-]CC[CH2+]",
  };
  return smiles;
}

//! Every molecule the comparisons rank, parsed and sanitized.
const std::vector<std::unique_ptr<RWMol>> &molecules() {
  static const auto mols = [] {
    std::vector<std::unique_ptr<RWMol>> res;
    std::vector<std::string> smiles = v2::test::corpus();
    for (const auto &labeled : v2::test::benchSmiles()) {
      smiles.push_back(labeled.smiles);
    }
    smiles.insert(smiles.end(), extraSmiles().begin(), extraSmiles().end());
    for (const auto &text : smiles) {
      std::unique_ptr<RWMol> mol(SmilesToMol(text));
      if (mol) {
        res.push_back(std::move(mol));
      }
    }
    return res;
  }();
  return mols;
}

bool bit(unsigned int mask, unsigned int which) { return (mask >> which) & 1; }

//! The atoms with even indices and the bonds between them.
std::pair<boost::dynamic_bitset<>, boost::dynamic_bitset<>> evenFragment(
    const ROMol &mol) {
  boost::dynamic_bitset<> atoms(mol.getNumAtoms());
  boost::dynamic_bitset<> bonds(mol.getNumBonds());
  for (const auto atom : mol.atoms()) {
    atoms[atom->getIdx()] = atom->getIdx() % 2 == 0;
  }
  for (const auto bond : mol.bonds()) {
    bonds[bond->getIdx()] =
        atoms[bond->getBeginAtomIdx()] && atoms[bond->getEndAtomIdx()];
  }
  return {atoms, bonds};
}
}  // namespace

TEST_CASE("rankMolAtoms matches v1") {
  for (const auto &mol : molecules()) {
    // Ranks without chirality or isotopes, for useNonStereoRanks to read.
    std::vector<unsigned int> nonStereoRanks;
    Canon::rankMolAtoms(*mol, nonStereoRanks, true, false, false);
    RWMol v1(*mol);
    for (const auto atom : v1.atoms()) {
      atom->setProp(common_properties::_CanonicalRankingNumber,
                    nonStereoRanks[atom->getIdx()]);
    }
    const auto v2 = v2::toRDMol(v1);
    INFO(MolToSmiles(*mol));
    for (unsigned int mask = 0; mask < 256; ++mask) {
      INFO("flags " << mask);
      std::vector<unsigned int> expected, actual;
      Canon::rankMolAtoms(v1, expected, bit(mask, 0), bit(mask, 1),
                          bit(mask, 2), bit(mask, 3), bit(mask, 4),
                          bit(mask, 5), bit(mask, 6), bit(mask, 7));
      v2::Canon::rankMolAtoms(v2, actual, bit(mask, 0), bit(mask, 1),
                              bit(mask, 2), bit(mask, 3), bit(mask, 4),
                              bit(mask, 5), bit(mask, 6), bit(mask, 7));
      CHECK(actual == expected);
    }
  }
}

TEST_CASE("rankFragmentAtoms matches v1") {
  for (const auto &mol : molecules()) {
    const auto v2 = v2::toRDMol(*mol);
    INFO(MolToSmiles(*mol));
    boost::dynamic_bitset<> allAtoms(mol->getNumAtoms());
    boost::dynamic_bitset<> allBonds(mol->getNumBonds());
    allAtoms.set();
    allBonds.set();
    const auto [evenAtoms, evenBonds] = evenFragment(*mol);
    std::vector<std::string> atomSymbols;
    for (const auto atom : mol->atoms()) {
      atomSymbols.push_back(atom->getSymbol());
    }
    std::vector<std::string> bondSymbols;
    for (const auto bond : mol->bonds()) {
      bondSymbols.push_back(std::to_string(bond->getBondType()));
    }
    for (const auto &[atoms, bonds] :
         {std::pair{allAtoms, allBonds}, std::pair{evenAtoms, evenBonds}}) {
      for (unsigned int symbols = 0; symbols < 4; ++symbols) {
        const auto *atomSyms = bit(symbols, 0) ? &atomSymbols : nullptr;
        const auto *bondSyms = bit(symbols, 1) ? &bondSymbols : nullptr;
        for (unsigned int mask = 0; mask < 64; ++mask) {
          INFO("atoms " << atoms << " symbols " << symbols << " flags "
                        << mask);
          std::vector<unsigned int> expected, actual;
          Canon::rankFragmentAtoms(*mol, expected, atoms, bonds, atomSyms,
                                   bondSyms, bit(mask, 0), bit(mask, 1),
                                   bit(mask, 2), bit(mask, 3), bit(mask, 4),
                                   bit(mask, 5));
          v2::Canon::rankFragmentAtoms(v2, actual, atoms, bonds, atomSyms,
                                       bondSyms, bit(mask, 0), bit(mask, 1),
                                       bit(mask, 2), bit(mask, 3), bit(mask, 4),
                                       bit(mask, 5));
          CHECK(actual == expected);
        }
      }
    }
  }
}

TEST_CASE("Ranking finds missing rings locally") {
  for (const auto &smiles : extraSmiles()) {
    INFO(smiles);
    std::unique_ptr<RWMol> v1(SmilesToMol(smiles));
    REQUIRE(v1);
    auto v2 = v2::toRDMol(*v1);
    v1->getRingInfo()->reset();
    v2.getRingInfo().reset();

    std::vector<unsigned int> expected, actual;
    Canon::rankMolAtoms(*v1, expected);
    v2::Canon::rankMolAtoms(v2, actual);
    CHECK(actual == expected);

    boost::dynamic_bitset<> atoms(v1->getNumAtoms());
    boost::dynamic_bitset<> bonds(v1->getNumBonds());
    atoms.set();
    bonds.set();
    Canon::rankFragmentAtoms(*v1, expected, atoms, bonds);
    v2::Canon::rankFragmentAtoms(v2, actual, atoms, bonds);
    CHECK(actual == expected);

    CHECK_FALSE(v2.getRingInfo().isInitialized());
  }
}

TEST_CASE("Ranking one const RDMol on several threads", "[threads]") {
  std::unique_ptr<RWMol> v1(SmilesToMol("C[C@H]1C[C@@H](C)C[C@H](C)C1"));
  REQUIRE(v1);
  auto ringless = v2::toRDMol(*v1);
  ringless.getRingInfo().reset();
  const v2::RDMol &mol = ringless;

  std::vector<unsigned int> expected;
  v2::Canon::rankMolAtoms(mol, expected);

  constexpr unsigned int numThreads = 4;
  std::vector<std::vector<unsigned int>> results(numThreads);
  std::vector<std::thread> threads;
  for (unsigned int i = 0; i < numThreads; ++i) {
    threads.emplace_back(
        [&mol, &results, i] { v2::Canon::rankMolAtoms(mol, results[i]); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}

TEST_CASE("Ranking edge cases") {
  SECTION("an empty molecule leaves the result as given") {
    const v2::RDMol empty;
    std::vector<unsigned int> res{7, 7};
    v2::Canon::rankMolAtoms(empty, res);
    CHECK(res == std::vector<unsigned int>{7, 7});
    v2::Canon::rankFragmentAtoms(empty, res, boost::dynamic_bitset<>(),
                                 boost::dynamic_bitset<>());
    CHECK(res == std::vector<unsigned int>{7, 7});
  }
  SECTION("bitsets of the wrong size raise") {
    std::unique_ptr<RWMol> v1(SmilesToMol("CCO"));
    REQUIRE(v1);
    const auto v2 = v2::toRDMol(*v1);
    std::vector<unsigned int> res;
    boost::dynamic_bitset<> atoms(3), bonds(2);
    atoms.set();
    bonds.set();
    CHECK_THROWS_MATCHES(v2::Canon::rankFragmentAtoms(
                             v2, res, boost::dynamic_bitset<>(2), bonds),
                         Invar::Invariant,
                         Catch::Matchers::MessageMatches(
                             ContainsSubstring("bad atomsInPlay size")));
    CHECK_THROWS_MATCHES(v2::Canon::rankFragmentAtoms(
                             v2, res, atoms, boost::dynamic_bitset<>(3)),
                         Invar::Invariant,
                         Catch::Matchers::MessageMatches(
                             ContainsSubstring("bad bondsInPlay size")));
  }
}
