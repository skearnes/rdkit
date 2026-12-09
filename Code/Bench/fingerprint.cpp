#include <catch2/catch_all.hpp>
#include <string>

#include "bench_common.hpp"

#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>
#include <GraphMol/Subgraphs/Subgraphs.h>

using namespace RDKit;

TEST_CASE("MorganFingerprints::getFingerprint", "[fingerprint]") {
  auto samples = bench_common::load_samples();
  const auto radius = 2;
  std::unique_ptr<FingerprintGenerator<uint64_t>> gen(
      MorganFingerprint::getMorganGenerator<uint64_t>(radius));

  BENCHMARK("MorganFingerprints::getFingerprint") {
    auto sum = 0;
    for (auto &mol : samples) {
      std::unique_ptr<ExplicitBitVect> fp(gen->getFingerprint(mol));
      sum += fp->getNumOnBits();
    }
    return sum;
  };
}

TEST_CASE("MorganGenerator::getSparseCountFingerprint", "[fingerprint]") {
  auto samples = bench_common::load_samples();
  std::unique_ptr<FingerprintGenerator<uint64_t>> gen(
      MorganFingerprint::getMorganGenerator<uint64_t>(2));

  BENCHMARK("MorganGenerator::getSparseCountFingerprint") {
    size_t total = 0;
    for (const auto &mol : samples) {
      std::unique_ptr<SparseIntVect<uint64_t>> fp(
          gen->getSparseCountFingerprint(mol));
      total += fp->getNonzeroElements().size();
    }
    return total;
  };
}

TEST_CASE("RDKitFPGenerator::getSparseCountFingerprint", "[fingerprint]") {
  auto samples = bench_common::load_samples();
  std::unique_ptr<FingerprintGenerator<uint64_t>> gen(
      RDKitFP::getRDKitFPGenerator<uint64_t>());

  BENCHMARK("RDKitFPGenerator::getSparseCountFingerprint") {
    size_t total = 0;
    for (const auto &mol : samples) {
      std::unique_ptr<SparseIntVect<uint64_t>> fp(
          gen->getSparseCountFingerprint(mol));
      total += fp->getNonzeroElements().size();
    }
    return total;
  };
}

TEST_CASE("AtomPairGenerator::getSparseCountFingerprint", "[fingerprint]") {
  auto samples = bench_common::load_samples();
  std::unique_ptr<FingerprintGenerator<uint64_t>> gen(
      AtomPair::getAtomPairGenerator<uint64_t>());

  BENCHMARK("AtomPairGenerator::getSparseCountFingerprint") {
    size_t total = 0;
    for (const auto &mol : samples) {
      std::unique_ptr<SparseIntVect<uint64_t>> fp(
          gen->getSparseCountFingerprint(mol));
      total += fp->getNonzeroElements().size();
    }
    return total;
  };
}

TEST_CASE("TopologicalTorsionGenerator::getSparseCountFingerprint",
          "[fingerprint]") {
  auto samples = bench_common::load_samples();
  std::unique_ptr<FingerprintGenerator<uint64_t>> gen(
      TopologicalTorsion::getTopologicalTorsionGenerator<uint64_t>());

  BENCHMARK("TopologicalTorsionGenerator::getSparseCountFingerprint") {
    size_t total = 0;
    for (const auto &mol : samples) {
      std::unique_ptr<SparseIntVect<uint64_t>> fp(
          gen->getSparseCountFingerprint(mol));
      total += fp->getNonzeroElements().size();
    }
    return total;
  };
}

TEST_CASE("findAllSubgraphsOfLengthsMtoN", "[fingerprint]") {
  auto samples = bench_common::load_samples();
  // The RDKit fingerprint's default lengths.
  BENCHMARK("findAllSubgraphsOfLengthsMtoN") {
    size_t total = 0;
    for (const auto &mol : samples) {
      for (const auto &[length, subgraphs] :
           findAllSubgraphsOfLengthsMtoN(mol, 1, 7)) {
        total += subgraphs.size();
      }
    }
    return total;
  };
}

TEST_CASE("findAllPathsOfLengthsMtoN", "[fingerprint]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("findAllPathsOfLengthsMtoN") {
    size_t total = 0;
    for (const auto &mol : samples) {
      for (const auto &[length, paths] : findAllPathsOfLengthsMtoN(mol, 1, 7)) {
        total += paths.size();
      }
    }
    return total;
  };
  BENCHMARK("findAllPathsOfLengthsMtoN shortest paths") {
    size_t total = 0;
    for (const auto &mol : samples) {
      for (const auto &[length, paths] :
           findAllPathsOfLengthsMtoN(mol, 1, 7, true, false, -1, true)) {
        total += paths.size();
      }
    }
    return total;
  };
}
