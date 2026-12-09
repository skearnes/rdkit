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

#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/SparseBitVect.h>
#include <DataStructs/SparseIntVect.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/V2/MorganGenerator.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/rdmol_test_molecules.h>
#include <RDGeneral/Exceptions.h>

#include <cstdint>
#include <future>
#include <memory>
#include <string>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using RDKit::v2::RDMol;
using RDKit::v2::toRDMol;
namespace v1Morgan = RDKit::MorganFingerprint;
namespace v2Morgan = RDKit::v2::MorganFingerprint;

namespace {

//! The corpus molecules that sanitize, some with hydrogens in the graph, and
//! molecules for the invariants the corpus does not reach.
std::vector<std::unique_ptr<ROMol>> molecules() {
  std::vector<std::string> smiles = v2::test::corpus();
  for (const char *extra :
       {"[13CH3]C(=O)[O-]", "[2H]C([2H])Cl", "C[NH3+].[Cl-]", "C/C=C/C",
        "C1CC1.C", "[Na+].[O-]c1ccccc1", "CC(C)(C)C(C)(C)C"}) {
    smiles.emplace_back(extra);
  }
  std::vector<std::unique_ptr<ROMol>> result;
  for (const auto &s : smiles) {
    std::unique_ptr<RWMol> mol;
    try {
      mol.reset(SmilesToMol(s));
    } catch (const MolSanitizeException &) {
      continue;
    }
    if (!mol) {
      continue;
    }
    if (result.size() % 4 == 0) {
      RWMol withHs(*mol);
      MolOps::addHs(withHs);
      result.emplace_back(new ROMol(withHs));
    }
    result.emplace_back(new ROMol(*mol));
  }
  return result;
}

const std::vector<std::unique_ptr<ROMol>> &testMolecules() {
  static const auto mols = molecules();
  return mols;
}

template <typename OutputType>
using V1Generator = RDKit::FingerprintGenerator<OutputType>;
template <typename OutputType>
using V2Generator = RDKit::v2::FingerprintGenerator<OutputType>;

void allocateAll(AdditionalOutput &output) {
  output.allocateAtomToBits();
  output.allocateBitInfoMap();
  output.allocateBitPaths();
  output.allocateAtomCounts();
  output.allocateAtomsPerBit();
}

void checkSameOutput(const AdditionalOutput &v1, const AdditionalOutput &v2) {
  CHECK(*v1.atomToBits == *v2.atomToBits);
  CHECK(*v1.bitInfoMap == *v2.bitInfoMap);
  CHECK(*v1.bitPaths == *v2.bitPaths);
  CHECK(*v1.atomCounts == *v2.atomCounts);
  CHECK(*v1.atomsPerBit == *v2.atomsPerBit);
}

std::vector<int> onBits(const SparseBitVect &fp) {
  std::vector<int> bits;
  fp.getOnBits(bits);
  return bits;
}

//! Checks that v2's generator returns v1's four kinds of fingerprint for
//! each test molecule, with and without the additional output.
template <typename OutputType>
void checkFingerprints(const V1Generator<OutputType> &v1,
                       const V2Generator<OutputType> &v2) {
  for (const auto &mol : testMolecules()) {
    INFO(MolToSmiles(*mol));
    const RDMol rdmol = toRDMol(*mol);
    std::unique_ptr<ExplicitBitVect> v1Bits(v1.getFingerprint(*mol));
    CHECK(*v2.getFingerprint(rdmol) == *v1Bits);
    std::unique_ptr<SparseIntVect<std::uint32_t>> v1Counts(
        v1.getCountFingerprint(*mol));
    CHECK(*v2.getCountFingerprint(rdmol) == *v1Counts);
    std::unique_ptr<SparseBitVect> v1Sparse(v1.getSparseFingerprint(*mol));
    CHECK(onBits(*v2.getSparseFingerprint(rdmol)) == onBits(*v1Sparse));
    std::unique_ptr<SparseIntVect<OutputType>> v1SparseCounts(
        v1.getSparseCountFingerprint(*mol));
    CHECK(*v2.getSparseCountFingerprint(rdmol) == *v1SparseCounts);

    AdditionalOutput v1Output;
    AdditionalOutput v2Output;
    allocateAll(v1Output);
    allocateAll(v2Output);
    v1Bits.reset(v1.getFingerprint(*mol, nullptr, nullptr, -1, &v1Output));
    CHECK(*v2.getFingerprint(rdmol, nullptr, nullptr, -1, &v2Output) ==
          *v1Bits);
    checkSameOutput(v1Output, v2Output);
    v1SparseCounts.reset(
        v1.getSparseCountFingerprint(*mol, nullptr, nullptr, -1, &v1Output));
    CHECK(*v2.getSparseCountFingerprint(rdmol, nullptr, nullptr, -1,
                                        &v2Output) == *v1SparseCounts);
    checkSameOutput(v1Output, v2Output);
  }
}

//! Morgan's options, each set to something other than its default in at
//! least one of the sets below.
struct MorganOptions {
  unsigned int radius = 2;
  bool countSimulation = false;
  bool useBondTypes = true;
  bool onlyNonzeroInvariants = false;
  bool includeRedundantEnvironments = false;
  std::uint32_t fpSize = 2048;
  bool includeRingMembership = true;
  std::uint32_t numBitsPerFeature = 1;
};

std::vector<MorganOptions> optionSets() {
  std::vector<MorganOptions> sets(1);
  for (const unsigned int radius : {0u, 1u, 3u}) {
    sets.emplace_back().radius = radius;
  }
  sets.emplace_back().countSimulation = true;
  sets.emplace_back().useBondTypes = false;
  sets.emplace_back().onlyNonzeroInvariants = true;
  sets.emplace_back().includeRedundantEnvironments = true;
  sets.emplace_back().fpSize = 64;
  sets.emplace_back().includeRingMembership = false;
  sets.emplace_back().numBitsPerFeature = 3;
  auto &combined = sets.emplace_back();
  combined.radius = 3;
  combined.countSimulation = true;
  combined.includeRedundantEnvironments = true;
  combined.fpSize = 128;
  combined.numBitsPerFeature = 2;
  return sets;
}

template <typename OutputType>
void checkMorgan(const MorganOptions &options) {
  INFO("radius " << options.radius << ", countSimulation "
                 << options.countSimulation << ", useBondTypes "
                 << options.useBondTypes << ", onlyNonzeroInvariants "
                 << options.onlyNonzeroInvariants
                 << ", includeRedundantEnvironments "
                 << options.includeRedundantEnvironments << ", fpSize "
                 << options.fpSize << ", includeRingMembership "
                 << options.includeRingMembership << ", numBitsPerFeature "
                 << options.numBitsPerFeature);
  v1Morgan::MorganAtomInvGenerator v1Atoms(options.includeRingMembership);
  v2Morgan::MorganAtomInvGenerator v2Atoms(options.includeRingMembership);
  std::unique_ptr<V1Generator<OutputType>> v1(
      v1Morgan::getMorganGenerator<OutputType>(
          options.radius, options.countSimulation, false, options.useBondTypes,
          options.onlyNonzeroInvariants, options.includeRedundantEnvironments,
          &v1Atoms, nullptr, options.fpSize));
  auto v2 = v2Morgan::getMorganGenerator<OutputType>(
      options.radius, options.countSimulation, false, options.useBondTypes,
      options.onlyNonzeroInvariants, options.includeRedundantEnvironments,
      &v2Atoms, nullptr, options.fpSize);
  v1->getOptions()->d_numBitsPerFeature = options.numBitsPerFeature;
  v2->getOptions()->d_numBitsPerFeature = options.numBitsPerFeature;
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
}

}  // namespace

TEST_CASE("Morgan fingerprints match v1 for each option") {
  for (const auto &options : optionSets()) {
    checkMorgan<std::uint32_t>(options);
    checkMorgan<std::uint64_t>(options);
  }
}

TEST_CASE("Morgan fingerprints match v1 with custom inputs") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      v1Morgan::getMorganGenerator<std::uint64_t>(2));
  auto v2 = v2Morgan::getMorganGenerator<std::uint64_t>(2);
  for (const auto &mol : testMolecules()) {
    INFO(MolToSmiles(*mol));
    const RDMol rdmol = toRDMol(*mol);
    std::vector<std::uint32_t> fromAtoms;
    std::vector<std::uint32_t> atomInvariants;
    std::vector<std::uint32_t> bondInvariants;
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      if (i % 3 == 0) {
        fromAtoms.push_back(i);
      }
      atomInvariants.push_back(mol->getAtomWithIdx(i)->getAtomicNum() % 5);
    }
    for (unsigned int i = 0; i < mol->getNumBonds(); ++i) {
      bondInvariants.push_back(i % 2);
    }
    std::unique_ptr<SparseIntVect<std::uint64_t>> v1Counts(
        v1->getSparseCountFingerprint(*mol, &fromAtoms));
    CHECK(*v2->getSparseCountFingerprint(rdmol, &fromAtoms) == *v1Counts);
    v1Counts.reset(v1->getSparseCountFingerprint(
        *mol, nullptr, nullptr, -1, nullptr, &atomInvariants, &bondInvariants));
    CHECK(*v2->getSparseCountFingerprint(rdmol, nullptr, nullptr, -1, nullptr,
                                         &atomInvariants,
                                         &bondInvariants) == *v1Counts);
  }
}

TEST_CASE("Morgan's bond invariant generator matches v1") {
  v1Morgan::MorganBondInvGenerator v1Bonds(false);
  v2Morgan::MorganBondInvGenerator v2Bonds(false);
  std::unique_ptr<V1Generator<std::uint32_t>> v1(
      v1Morgan::getMorganGenerator<std::uint32_t>(2, false, false, true, false,
                                                  false, nullptr, &v1Bonds));
  auto v2 = v2Morgan::getMorganGenerator<std::uint32_t>(
      2, false, false, true, false, false, nullptr, &v2Bonds);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
}

TEST_CASE("Morgan fingerprints of an empty molecule") {
  const RDMol empty;
  auto generator = v2Morgan::getMorganGenerator<std::uint32_t>(2);
  CHECK(generator->getFingerprint(empty)->getNumOnBits() == 0);
  CHECK(generator->getSparseCountFingerprint(empty)->getNonzeroElements()
            .empty());
}

TEST_CASE("Morgan's chirality options raise") {
  CHECK_THROWS_WITH(v2Morgan::getMorganGenerator<std::uint32_t>(2, false, true),
                    ContainsSubstring("CIP labels"));
  CHECK_THROWS_WITH(v2Morgan::MorganBondInvGenerator(true, true),
                    ContainsSubstring("CIP labels"));
  v2Morgan::MorganBondInvGenerator bonds;
  CHECK_THROWS_WITH(v2Morgan::getMorganGenerator<std::uint32_t>(
                        2, false, true, true, false, false, nullptr, &bonds),
                    ContainsSubstring("CIP labels"));
  // getOptions() lets a caller turn chirality on after construction.
  auto generator = v2Morgan::getMorganGenerator<std::uint32_t>(2);
  generator->getOptions()->df_includeChirality = true;
  const RDMol rdmol = toRDMol(*testMolecules().front());
  CHECK_THROWS_WITH(generator->getFingerprint(rdmol),
                    ContainsSubstring("CIP labels"));
}

TEST_CASE("Morgan fingerprints of many molecules") {
  auto generator = v2Morgan::getMorganGenerator<std::uint64_t>(2);
  std::vector<RDMol> rdmols;
  for (const auto &mol : testMolecules()) {
    rdmols.push_back(toRDMol(*mol));
  }
  std::vector<const RDMol *> pointers;
  for (const auto &rdmol : rdmols) {
    pointers.push_back(&rdmol);
  }
  pointers.push_back(nullptr);
  for (const int numThreads : {1, 4}) {
    INFO("numThreads " << numThreads);
    const auto bits = generator->getFingerprints(pointers, numThreads);
    const auto sparse = generator->getSparseFingerprints(pointers, numThreads);
    const auto counts = generator->getCountFingerprints(pointers, numThreads);
    const auto sparseCounts =
        generator->getSparseCountFingerprints(pointers, numThreads);
    REQUIRE(bits.size() == pointers.size());
    REQUIRE(sparse.size() == pointers.size());
    REQUIRE(counts.size() == pointers.size());
    REQUIRE(sparseCounts.size() == pointers.size());
    for (size_t i = 0; i < rdmols.size(); ++i) {
      CHECK(*bits[i] == *generator->getFingerprint(rdmols[i]));
      CHECK(onBits(*sparse[i]) ==
            onBits(*generator->getSparseFingerprint(rdmols[i])));
      CHECK(*counts[i] == *generator->getCountFingerprint(rdmols[i]));
      CHECK(*sparseCounts[i] ==
            *generator->getSparseCountFingerprint(rdmols[i]));
    }
    CHECK(!bits.back());
    CHECK(!sparse.back());
    CHECK(!counts.back());
    CHECK(!sparseCounts.back());
  }
}

#ifdef RDK_BUILD_THREADSAFE_SSS
TEST_CASE("Threads fingerprint one molecule with one generator") {
  const auto generator =
      v2Morgan::getMorganGenerator<std::uint32_t>(3, true, false);
  // The largest test molecule gives the threads the most to overlap on.
  const ROMol *largest = nullptr;
  for (const auto &mol : testMolecules()) {
    if (!largest || mol->getNumAtoms() > largest->getNumAtoms()) {
      largest = mol.get();
    }
  }
  const RDMol rdmol = toRDMol(*largest);
  AdditionalOutput expectedOutput;
  allocateAll(expectedOutput);
  const auto expected = generator->getFingerprint(rdmol, nullptr, nullptr, -1,
                                                  &expectedOutput);
  std::vector<std::future<bool>> futures;
  for (int i = 0; i < 4; ++i) {
    futures.push_back(std::async(std::launch::async, [&]() {
      bool same = true;
      for (int round = 0; round < 20; ++round) {
        AdditionalOutput output;
        allocateAll(output);
        const auto fp =
            generator->getFingerprint(rdmol, nullptr, nullptr, -1, &output);
        same = same && *fp == *expected &&
               *output.atomsPerBit == *expectedOutput.atomsPerBit &&
               *output.bitInfoMap == *expectedOutput.bitInfoMap;
      }
      return same;
    }));
  }
  for (auto &future : futures) {
    CHECK(future.get());
  }
}
#endif
