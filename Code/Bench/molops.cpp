#include <catch2/catch_all.hpp>
#include <string>
#include <utility>
#include <vector>

#include "bench_common.hpp"

#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/new_canon.h>

using namespace RDKit;

TEST_CASE("MolOps::addHs", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::addHs") {
    auto total_atoms = 0;
    for (auto &mol : samples) {
      RWMol mol_copy(mol);
      MolOps::addHs(mol_copy);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
}

TEST_CASE("MolOps::FindSSR", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::FindSSR") {
    auto total = 0;
    for (auto &mol : samples) {
      total += MolOps::findSSSR(mol);
    }
    return total;
  };
}

TEST_CASE("MolOps::fastFindRings", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::fastFindRings") {
    auto total = 0;
    for (auto &mol : samples) {
      MolOps::fastFindRings(mol);
      total += mol.getRingInfo()->numRings();
    }
    return total;
  };
}

TEST_CASE("Canon::rankMolAtoms", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("Canon::rankMolAtoms") {
    unsigned int total = 0;
    std::vector<unsigned int> ranks;
    for (const auto &mol : samples) {
      Canon::rankMolAtoms(mol, ranks);
      total += ranks.empty() ? 0 : ranks.back();
    }
    return total;
  };
}

TEST_CASE("MolOps::symmetrizeSSSR", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::symmetrizeSSSR") {
    auto total = 0;
    for (auto &mol : samples) {
      total += MolOps::symmetrizeSSSR(mol);
    }
    return total;
  };
  BENCHMARK("MolOps::symmetrizeSSSR legacy") {
    auto total = 0;
    for (auto &mol : samples) {
      total +=
          MolOps::symmetrizeSSSR(mol, MolOps::SymmetrizeSSSRAlgorithm::LEGACY);
    }
    return total;
  };
}

TEST_CASE("MolOps::getMolFrags", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::getMolFrags") {
    auto total = 0;
    for (auto &mol : samples) {
      std::vector<std::unique_ptr<ROMol>> frags;
      MolOps::getMolFrags(mol, frags);
      for (auto &frag : frags) {
        total += frag->getNumAtoms();
      }
    }
    return total;
  };
}

TEST_CASE("MolOps::setConjugation", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::setConjugation") {
    auto total = 0;
    for (auto &mol : samples) {
      MolOps::setConjugation(mol);
      total += mol.getNumBonds();
    }
    return total;
  };
}

TEST_CASE("MolOps::setHybridization", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::setHybridization") {
    auto total = 0;
    for (auto &mol : samples) {
      MolOps::setHybridization(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::removeHs", "[molops]") {
  auto samples = bench_common::load_samples();
  std::vector<RWMol> withHs;
  withHs.reserve(samples.size());
  for (const auto &mol : samples) {
    withHs.emplace_back(mol);
    MolOps::addHs(withHs.back());
  }
  // The copy alone, to subtract from removeHs's time.
  BENCHMARK("RWMol copy with hydrogens") {
    auto total_atoms = 0;
    for (const auto &mol : withHs) {
      RWMol mol_copy(mol);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
  BENCHMARK("MolOps::removeHs") {
    auto total_atoms = 0;
    for (const auto &mol : withHs) {
      RWMol mol_copy(mol);
      MolOps::removeHs(mol_copy);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
}

namespace {
//! Copies of the samples, which the sanitization steps edit in place. Each
//! step leaves a sanitized molecule as it was, so repeated runs do the same
//! work.
std::vector<RWMol> editableSamples() {
  auto samples = bench_common::load_samples();
  return {samples.begin(), samples.end()};
}
}  // namespace

TEST_CASE("MolOps::cleanUp", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::cleanUp") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::cleanUp(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::cleanUpOrganometallics", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::cleanUpOrganometallics") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::cleanUpOrganometallics(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::assignRadicals", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::assignRadicals") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::assignRadicals(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::adjustHs", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::adjustHs") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::adjustHs(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::sanitizeMol", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::sanitizeMol") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::sanitizeMol(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::Kekulize", "[molops]") {
  auto samples = bench_common::load_samples();
  // The copy alone, to subtract from the Kekulize times. Kekulize clears the
  // aromatic flags, so each run kekulizes a fresh copy.
  BENCHMARK("RWMol copy") {
    auto total_atoms = 0;
    for (const auto &mol : samples) {
      RWMol mol_copy(mol);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
  BENCHMARK("MolOps::Kekulize") {
    auto total_atoms = 0;
    for (const auto &mol : samples) {
      RWMol mol_copy(mol);
      MolOps::Kekulize(mol_copy);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
  BENCHMARK("MolOps::Kekulize in index order") {
    auto total_atoms = 0;
    for (const auto &mol : samples) {
      RWMol mol_copy(mol);
      MolOps::Kekulize(mol_copy, /*markAtomsBonds=*/true, /*canonical=*/false);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
  BENCHMARK("MolOps::KekulizeIfPossible") {
    auto total_atoms = 0;
    for (const auto &mol : samples) {
      RWMol mol_copy(mol);
      MolOps::KekulizeIfPossible(mol_copy);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
}

TEST_CASE("MolOps::setAromaticity", "[molops]") {
  auto samples = bench_common::load_samples();
  // Kekulized copies, so each run marks the aromatic rings again.
  std::vector<RWMol> kekulized;
  kekulized.reserve(samples.size());
  for (const auto &mol : samples) {
    auto &copy = kekulized.emplace_back(mol);
    MolOps::Kekulize(copy, /*markAtomsBonds=*/true);
  }
  // The copy alone, to subtract from the setAromaticity times.
  BENCHMARK("RWMol copy of kekulized") {
    auto total_atoms = 0;
    for (const auto &mol : kekulized) {
      RWMol mol_copy(mol);
      total_atoms += mol_copy.getNumAtoms();
    }
    return total_atoms;
  };
  for (const auto &[name, model] :
       {std::pair{"MolOps::setAromaticity", MolOps::AROMATICITY_DEFAULT},
        std::pair{"MolOps::setAromaticity simple", MolOps::AROMATICITY_SIMPLE},
        std::pair{"MolOps::setAromaticity MDL", MolOps::AROMATICITY_MDL},
        std::pair{"MolOps::setAromaticity MMFF94",
                  MolOps::AROMATICITY_MMFF94}}) {
    BENCHMARK(name) {
      auto total_aromatic_rings = 0;
      for (const auto &mol : kekulized) {
        RWMol mol_copy(mol);
        total_aromatic_rings += MolOps::setAromaticity(mol_copy, model);
      }
      return total_aromatic_rings;
    };
  }
}

TEST_CASE("MolOps::cleanupChirality", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::cleanupChirality") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::cleanupChirality(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::cleanupAtropisomers", "[molops]") {
  auto mols = editableSamples();
  BENCHMARK("MolOps::cleanupAtropisomers") {
    auto total = 0;
    for (auto &mol : mols) {
      MolOps::cleanupAtropisomers(mol);
      total += mol.getNumAtoms();
    }
    return total;
  };
}

TEST_CASE("MolOps::getDistanceMat", "[molops]") {
  auto samples = bench_common::load_samples();
  BENCHMARK("MolOps::getDistanceMat") {
    double total = 0;
    for (const auto &mol : samples) {
      // force recomputes the matrix that the previous run cached.
      const double *distances = MolOps::getDistanceMat(mol, true, false, true);
      total += mol.getNumAtoms() ? distances[mol.getNumAtoms() - 1] : 0;
    }
    return total;
  };
}
