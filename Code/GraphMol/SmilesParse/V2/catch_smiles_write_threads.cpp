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

#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/V2/SmilesWrite.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/test_fixtures.h>

#include <memory>
#include <string>
#include <thread>
#include <vector>

using namespace RDKit;

// Kept apart from catch_smiles_write.cpp so that ThreadSanitizer runs only
// the test that starts threads.
TEST_CASE("Writing one const RDMol on several threads") {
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
