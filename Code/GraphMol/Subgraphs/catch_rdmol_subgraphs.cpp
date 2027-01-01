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
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Subgraphs/Subgraphs.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/rdmol_test_molecules.h>

#include <boost/dynamic_bitset.hpp>

#include <future>
#include <memory>
#include <string>
#include <vector>

using namespace RDKit;
using RDKit::test::benchSmiles;
using RDKit::test::corpus;

namespace {

//! Parses with sanitization, or without it for SMILES that fail to sanitize.
std::unique_ptr<RWMol> parse(const std::string &smiles) {
  try {
    if (std::unique_ptr<RWMol> mol(SmilesToMol(smiles)); mol) {
      return mol;
    }
  } catch (const MolSanitizeException &) {
  }
  SmilesParserParams params;
  params.sanitize = false;
  return std::unique_ptr<RWMol>(SmilesToMol(smiles, params));
}

//! The atoms with an index divisible by three.
boost::dynamic_bitset<> everyThirdAtom(const ROMol &mol) {
  boost::dynamic_bitset<> atoms(mol.getNumAtoms());
  for (unsigned int i = 0; i < mol.getNumAtoms(); i += 3) {
    atoms.set(i);
  }
  return atoms;
}

//! Checks that RDMol finds the same subgraphs and paths as ROMol, in the same
//! order, with and without hydrogens and ignored atoms, rooted at no atom, at
//! the first and last atoms, and at an index past the last.
void checkSubgraphs(const ROMol &mol, unsigned int maxLen) {
  const RDMol rdmol = toRDMol(mol);
  const int numAtoms = mol.getNumAtoms();
  for (const bool useHs : {false, true}) {
    for (const int root : {-1, 0, numAtoms - 1, numAtoms}) {
      for (const bool ignore : {false, true}) {
        INFO("useHs " << useHs << ", rootedAtAtom " << root << ", ignoreAtoms "
                      << ignore);
        auto ignored = everyThirdAtom(mol);
        auto *ignoreAtoms = ignore ? &ignored : nullptr;
        CHECK(findAllSubgraphsOfLengthsMtoN(rdmol, 1, maxLen, useHs, root,
                                            ignoreAtoms) ==
              findAllSubgraphsOfLengthsMtoN(mol, 1, maxLen, useHs, root,
                                            ignoreAtoms));
        CHECK(findAllSubgraphsOfLengthN(rdmol, maxLen, useHs, root,
                                        ignoreAtoms) ==
              findAllSubgraphsOfLengthN(mol, maxLen, useHs, root, ignoreAtoms));
        for (const bool useBonds : {false, true}) {
          for (const bool shortest : {false, true}) {
            INFO("useBonds " << useBonds << ", onlyShortestPaths "
                             << shortest);
            CHECK(findAllPathsOfLengthsMtoN(rdmol, 1, maxLen + 2, useBonds,
                                            useHs, root, shortest,
                                            ignoreAtoms) ==
                  findAllPathsOfLengthsMtoN(mol, 1, maxLen + 2, useBonds, useHs,
                                            root, shortest, ignoreAtoms));
            CHECK(findAllPathsOfLengthN(rdmol, maxLen, useBonds, useHs, root,
                                        shortest, ignoreAtoms) ==
                  findAllPathsOfLengthN(mol, maxLen, useBonds, useHs, root,
                                        shortest, ignoreAtoms));
          }
        }
      }
    }
  }
}

}  // namespace

TEST_CASE("Subgraphs and paths match ROMol on the corpus") {
  for (const auto &smiles : corpus()) {
    INFO(smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    checkSubgraphs(*mol, 4);
    RWMol withHs(*mol);
    MolOps::addHs(withHs);
    checkSubgraphs(withHs, 3);
  }
}

TEST_CASE("Subgraphs and paths match ROMol on the benchmark sets") {
  for (const auto &[smiles, label] : benchSmiles()) {
    INFO(label << ": " << smiles);
    const auto mol = parse(smiles);
    REQUIRE(mol);
    checkSubgraphs(*mol, 3);
  }
}

TEST_CASE("Subgraphs and paths match ROMol on an empty molecule") {
  checkSubgraphs(RWMol(), 2);
}

#ifdef RDK_BUILD_THREADSAFE_SSS
TEST_CASE("Paths on one const RDMol can be found on several threads at once",
          "[threads]") {
  const auto source = parse("c1ccc2c(c1)ccc1ccccc12");
  REQUIRE(source);
  const RDMol mol = toRDMol(*source);
  const auto find = [&mol] {
    return findAllPathsOfLengthsMtoN(mol, 1, 6, true, false, -1, true);
  };
  const auto expected = find();
  constexpr int numThreads = 4;
  std::vector<std::future<INT_PATH_LIST_MAP>> results;
  for (int thread = 0; thread < numThreads; ++thread) {
    results.push_back(std::async(std::launch::async, find));
  }
  // Catch2 assertions are not thread-safe, so they run here.
  for (auto &result : results) {
    CHECK(result.get() == expected);
  }
}
#endif
