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
#include <Geometry/point.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>

#include <boost/property_tree/json_parser.hpp>

#include <cstdint>
#include <functional>
#include <future>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;

namespace {

//! The corpus molecules that sanitize, some with hydrogens in the graph, and
//! molecules for the invariants the corpus does not reach.
std::vector<std::unique_ptr<ROMol>> molecules() {
  std::vector<std::string> smiles = test::corpus();
  for (const char *extra :
       {"[13CH3]C(=O)[O-]", "[2H]C([2H])Cl", "C[NH3+].[Cl-]", "C/C=C/C",
        "C1CC1.C", "[Na+].[O-]c1ccccc1", "CC(C)(C)C(C)(C)C",
        // a center whose label comes from its double bonds' stereo
        "C/C=C/[C@H](Cl)/C=C\\C"}) {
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

//! Copies of the test molecules with the stereochemistry and CIP labels
//! that ROMol's chirality options assign, without legacy stereo perception.
std::vector<std::unique_ptr<ROMol>> labeledTestMolecules() {
  UseLegacyStereoPerceptionFixture newStereo(false);
  std::vector<std::unique_ptr<ROMol>> result;
  for (const auto &mol : testMolecules()) {
    auto &labeled = result.emplace_back(new ROMol(*mol));
    MolOps::assignStereochemistry(*labeled);
    CIPLabeler::assignCIPLabels(*labeled);
  }
  return result;
}

//! A copy of \c mol whose stereochemistry is unassigned: no
//! _StereochemDone, and no stereo on its double bonds, whose neighbors keep
//! their directions. With \c keepBondStereo, the double bonds keep theirs.
std::unique_ptr<ROMol> unassigned(const ROMol &mol, bool keepBondStereo) {
  auto copy = std::make_unique<ROMol>(mol);
  copy->clearProp(common_properties::_StereochemDone);
  if (!keepBondStereo) {
    for (const auto bond : copy->bonds()) {
      if (bond->getBondType() == Bond::DOUBLE) {
        bond->setStereo(Bond::STEREONONE);
        bond->getStereoAtoms().clear();
      }
    }
  }
  return copy;
}

//! The test molecules, then copies of them with their stereochemistry
//! unassigned.
std::vector<std::unique_ptr<ROMol>> chiralityTestMolecules() {
  std::vector<std::unique_ptr<ROMol>> result;
  for (const auto &mol : testMolecules()) {
    result.emplace_back(new ROMol(*mol));
    result.push_back(unassigned(*mol, false));
  }
  return result;
}

template <typename OutputType>
using V1Generator = RDKit::FingerprintGenerator<OutputType>;
template <typename OutputType>
using V2Generator = RDKit::FingerprintGenerator<OutputType>;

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

//! Checks that RDMol's generator returns ROMol's four kinds of fingerprint for
//! each molecule, with and without the additional output.
template <typename OutputType>
void checkFingerprints(
    const V1Generator<OutputType> &v1, const V2Generator<OutputType> &v2,
    const std::vector<std::unique_ptr<ROMol>> &mols = testMolecules()) {
  for (const auto &mol : mols) {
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

//! Checks that RDMol writes ROMol's JSON for the generator, and that the
//! generator RDMol reads from it writes the same JSON. Returns the JSON.
template <typename OutputType>
std::string checkSameJSON(const V1Generator<OutputType> &v1,
                          const V2Generator<OutputType> &v2) {
  const auto json = RDKit::generatorToJSON(v1);
  CHECK(RDKit::generatorToJSON(v2) == json);
  CHECK(RDKit::generatorToJSON(*RDKit::generatorFromJSON(json)) == json);
  return json;
}

//! Checks the generator's JSON as checkSameJSON does, and that the
//! generators ROMol and RDMol read from it give the same bit and sparse count
//! fingerprints.
template <typename OutputType>
void checkJSON(const V1Generator<OutputType> &v1,
               const V2Generator<OutputType> &v2) {
  const auto json = checkSameJSON(v1, v2);
  const auto v1Read = RDKit::generatorFromJSON(json);
  const auto v2Read = RDKit::generatorFromJSON(json);
  for (const auto &mol : testMolecules()) {
    INFO(MolToSmiles(*mol));
    const RDMol rdmol = toRDMol(*mol);
    std::unique_ptr<ExplicitBitVect> v1Bits(v1Read->getFingerprint(*mol));
    CHECK(*v2Read->getFingerprint(rdmol) == *v1Bits);
    std::unique_ptr<SparseIntVect<std::uint64_t>> v1Counts(
        v1Read->getSparseCountFingerprint(*mol));
    CHECK(*v2Read->getSparseCountFingerprint(rdmol) == *v1Counts);
  }
}

//! Whether any atom has a chiral tag or any bond has stereo.
bool hasStereo(const ROMol &mol) {
  for (const auto atom : mol.atoms()) {
    if (atom->getChiralTag() != Atom::CHI_UNSPECIFIED) {
      return true;
    }
  }
  for (const auto bond : mol.bonds()) {
    if (bond->getStereo() != Bond::STEREONONE) {
      return true;
    }
  }
  return false;
}

//! Checks a generator with chirality options against ROMol's without legacy
//! stereo perception, which RDMol matches whatever that setting. For each test
//! molecule, as parsed and with its stereochemistry unassigned, RDMol leaves
//! the molecule as it was, and matches ROMol except where it reads a label that
//! ROMol assigns to the caller's molecule with CIPLabeler: there it raises.
//! With
//! \c readsEveryLabel, as for atom pairs and torsions, ROMol labels a molecule
//! only to read its labels, so RDMol raises wherever ROMol labels. Morgan's
//! ROMol labels every molecule, and RDMol reads labels only in one with stereo,
//! where it raises or matches ROMol. With the labels assigned, RDMol matches
//! ROMol, whether or not the stereochemistry is.
template <typename OutputType>
void checkChirality(const V1Generator<OutputType> &v1,
                    const V2Generator<OutputType> &v2,
                    bool readsEveryLabel = true) {
  CHECK(v2.infoString() == v1.infoString());
  checkSameJSON(v1, v2);
  for (const auto &mol : chiralityTestMolecules()) {
    INFO(MolToCXSmiles(*mol)
         << " stereochemistry assigned "
         << mol->hasProp(common_properties::_StereochemDone));
    ROMol copy(*mol);
    std::unique_ptr<SparseIntVect<OutputType>> v1Counts;
    {
      UseLegacyStereoPerceptionFixture newStereo(false);
      v1Counts.reset(v1.getSparseCountFingerprint(copy));
    }
    const bool v1Labeled = copy.hasProp(common_properties::_CIPComputed);
    const RDMol rdmol = toRDMol(*mol);
    const auto before = MolToCXSmiles(toRWMol(rdmol));
    for (const bool legacy : {false, true}) {
      INFO("legacy stereo perception " << legacy);
      UseLegacyStereoPerceptionFixture stereo(legacy);
      if (!v1Labeled || (!readsEveryLabel && !hasStereo(*mol))) {
        CHECK(*v2.getSparseCountFingerprint(rdmol) == *v1Counts);
      } else if (readsEveryLabel) {
        CHECK_THROWS_WITH(v2.getSparseCountFingerprint(rdmol),
                          ContainsSubstring("CIPLabeler's labels"));
      } else {
        // Morgan reads the label of a center whose environment looks chiral
        // or of a stereo double bond.
        std::unique_ptr<SparseIntVect<OutputType>> v2Counts;
        try {
          v2Counts = v2.getSparseCountFingerprint(rdmol);
        } catch (const ValueErrorException &error) {
          CHECK_THAT(error.what(), ContainsSubstring("CIPLabeler's labels"));
        }
        if (v2Counts) {
          CHECK(*v2Counts == *v1Counts);
        }
      }
    }
    CHECK(rdmol.getIsStereochemDone() ==
          mol->hasProp(common_properties::_StereochemDone));
    CHECK_FALSE(rdmol.hasProp(common_properties::_CIPComputed));
    CHECK(MolToCXSmiles(toRWMol(rdmol)) == before);
  }

  auto labeled = labeledTestMolecules();
  {
    UseLegacyStereoPerceptionFixture newStereo(false);
    checkFingerprints(v1, v2, labeled);
    std::vector<std::unique_ptr<ROMol>> labeledUnassigned;
    for (const auto &mol : labeled) {
      labeledUnassigned.push_back(unassigned(*mol, true));
    }
    checkFingerprints(v1, v2, labeledUnassigned);
  }
  // Legacy stereo perception can change ROMol's results, but not RDMol's.
  std::vector<std::unique_ptr<SparseIntVect<OutputType>>> v2Counts;
  for (const auto &mol : labeled) {
    v2Counts.emplace_back(v2.getSparseCountFingerprint(toRDMol(*mol)));
  }
  UseLegacyStereoPerceptionFixture legacyStereo(true);
  std::vector<RDMol> rdmols;
  for (const auto &mol : labeled) {
    rdmols.push_back(toRDMol(*mol));
  }
  std::vector<const RDMol *> pointers;
  for (const auto &rdmol : rdmols) {
    pointers.push_back(&rdmol);
  }
  const auto threaded = v2.getSparseCountFingerprints(pointers, 4);
  for (std::size_t i = 0; i < labeled.size(); ++i) {
    INFO("legacy stereo perception: " << MolToSmiles(*labeled[i]));
    CHECK(*v2.getSparseCountFingerprint(rdmols[i]) == *v2Counts[i]);
    CHECK(*threaded[i] == *v2Counts[i]);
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
  MorganFingerprint::MorganAtomInvGenerator v1Atoms(
      options.includeRingMembership);
  MorganFingerprint::MorganAtomInvGenerator v2Atoms(
      options.includeRingMembership);
  std::unique_ptr<V1Generator<OutputType>> v1(
      MorganFingerprint::getMorganGenerator<OutputType>(
          options.radius, options.countSimulation, false, options.useBondTypes,
          options.onlyNonzeroInvariants, options.includeRedundantEnvironments,
          &v1Atoms, nullptr, options.fpSize));
  auto v2 = MorganFingerprint::makeMorganGenerator<OutputType>(
      options.radius, options.countSimulation, false, options.useBondTypes,
      options.onlyNonzeroInvariants, options.includeRedundantEnvironments,
      &v2Atoms, nullptr, options.fpSize);
  v1->getOptions()->d_numBitsPerFeature = options.numBitsPerFeature;
  v2->getOptions()->d_numBitsPerFeature = options.numBitsPerFeature;
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

//! The RDKit fingerprint's options, each set to something other than its
//! default in at least one of the sets below.
struct RDKitFPOptions {
  unsigned int minPath = 1;
  unsigned int maxPath = 7;
  bool useHs = true;
  bool branchedPaths = true;
  bool useBondOrder = true;
  bool countSimulation = false;
  std::uint32_t fpSize = 2048;
  std::uint32_t numBitsPerFeature = 2;
};

std::vector<RDKitFPOptions> rdkitFPOptionSets() {
  std::vector<RDKitFPOptions> sets(1);
  sets.emplace_back().maxPath = 1;
  auto &range = sets.emplace_back();
  range.minPath = 3;
  range.maxPath = 4;
  sets.emplace_back().useHs = false;
  sets.emplace_back().branchedPaths = false;
  sets.emplace_back().useBondOrder = false;
  sets.emplace_back().countSimulation = true;
  sets.emplace_back().fpSize = 64;
  sets.emplace_back().numBitsPerFeature = 1;
  auto &combined = sets.emplace_back();
  combined.minPath = 2;
  combined.maxPath = 5;
  combined.useHs = false;
  combined.branchedPaths = false;
  combined.countSimulation = true;
  combined.fpSize = 128;
  combined.numBitsPerFeature = 3;
  return sets;
}

template <typename OutputType>
void checkRDKitFP(const RDKitFPOptions &options) {
  INFO("minPath " << options.minPath << ", maxPath " << options.maxPath
                  << ", useHs " << options.useHs << ", branchedPaths "
                  << options.branchedPaths << ", useBondOrder "
                  << options.useBondOrder << ", countSimulation "
                  << options.countSimulation << ", fpSize " << options.fpSize
                  << ", numBitsPerFeature " << options.numBitsPerFeature);
  std::unique_ptr<V1Generator<OutputType>> v1(
      RDKitFP::getRDKitFPGenerator<OutputType>(
          options.minPath, options.maxPath, options.useHs,
          options.branchedPaths, options.useBondOrder, nullptr,
          options.countSimulation, {1, 2, 4, 8}, options.fpSize,
          options.numBitsPerFeature));
  auto v2 = RDKitFP::makeRDKitFPGenerator<OutputType>(
      options.minPath, options.maxPath, options.useHs, options.branchedPaths,
      options.useBondOrder, nullptr, options.countSimulation, {1, 2, 4, 8},
      options.fpSize, options.numBitsPerFeature);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

//! The sparse count fingerprints of ROMol's and RDMol's default RDKit
//! fingerprint generators, for the molecule that \c addQueries gives queries.
std::pair<std::unique_ptr<SparseIntVect<std::uint64_t>>,
          std::unique_ptr<SparseIntVect<std::uint64_t>>>
rdkitFPsWithQueries(const std::string &smiles,
                    const std::function<void(RWMol &)> &addQueries) {
  std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
  REQUIRE(mol);
  addQueries(*mol);
  const RDMol rdmol = toRDMol(*mol);
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>());
  auto v2 = RDKitFP::makeRDKitFPGenerator<std::uint64_t>();
  return {std::unique_ptr<SparseIntVect<std::uint64_t>>(
              v1->getSparseCountFingerprint(*mol)),
          v2->getSparseCountFingerprint(rdmol)};
}

struct AtomPairOptions {
  unsigned int minDistance = 1;
  unsigned int maxDistance = AtomPairs::maxPathLen - 1;
  bool countSimulation = true;
  std::uint32_t fpSize = 2048;
};

std::vector<AtomPairOptions> atomPairOptionSets() {
  std::vector<AtomPairOptions> sets(1);
  sets.emplace_back().maxDistance = 1;
  auto &range = sets.emplace_back();
  range.minDistance = 2;
  range.maxDistance = 5;
  sets.emplace_back().countSimulation = false;
  sets.emplace_back().fpSize = 64;
  auto &combined = sets.emplace_back();
  combined.minDistance = 3;
  combined.maxDistance = 8;
  combined.countSimulation = false;
  combined.fpSize = 128;
  return sets;
}

template <typename OutputType>
void checkAtomPair(const AtomPairOptions &options) {
  INFO("minDistance " << options.minDistance << ", maxDistance "
                      << options.maxDistance << ", countSimulation "
                      << options.countSimulation << ", fpSize "
                      << options.fpSize);
  std::unique_ptr<V1Generator<OutputType>> v1(
      AtomPair::getAtomPairGenerator<OutputType>(
          options.minDistance, options.maxDistance, false, true, nullptr,
          options.countSimulation, options.fpSize));
  auto v2 = AtomPair::makeAtomPairGenerator<OutputType>(
      options.minDistance, options.maxDistance, false, true, nullptr,
      options.countSimulation, options.fpSize);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

struct TorsionOptions {
  std::uint32_t torsionAtomCount = 4;
  bool onlyShortestPaths = false;
  bool countSimulation = true;
  std::uint32_t fpSize = 2048;
};

std::vector<TorsionOptions> torsionOptionSets() {
  std::vector<TorsionOptions> sets(1);
  sets.emplace_back().torsionAtomCount = 3;
  sets.emplace_back().torsionAtomCount = 5;
  sets.emplace_back().onlyShortestPaths = true;
  sets.emplace_back().countSimulation = false;
  sets.emplace_back().fpSize = 64;
  auto &combined = sets.emplace_back();
  combined.torsionAtomCount = 5;
  combined.onlyShortestPaths = true;
  combined.countSimulation = false;
  combined.fpSize = 128;
  return sets;
}

void checkTorsion(const TorsionOptions &options) {
  INFO("torsionAtomCount " << options.torsionAtomCount << ", onlyShortestPaths "
                           << options.onlyShortestPaths << ", countSimulation "
                           << options.countSimulation << ", fpSize "
                           << options.fpSize);
  TopologicalTorsion::TopologicalTorsionArguments arguments(
      false, options.torsionAtomCount, options.countSimulation, {1, 2, 4, 8},
      options.fpSize);
  arguments.df_onlyShortestPaths = options.onlyShortestPaths;
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>(
          arguments));
  auto v2 = TopologicalTorsion::makeTopologicalTorsionGenerator<std::uint64_t>(
      arguments);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

//! Checks that RDMol's generator returns ROMol's sparse count fingerprints with
//! \c fromAtoms, \c ignoreAtoms, both, and custom atom invariants.
void checkCustomInputs(const V1Generator<std::uint64_t> &v1,
                       const V2Generator<std::uint64_t> &v2) {
  for (const auto &mol : testMolecules()) {
    INFO(MolToSmiles(*mol));
    const RDMol rdmol = toRDMol(*mol);
    std::vector<std::uint32_t> fromAtoms;
    std::vector<std::uint32_t> ignoreAtoms;
    std::vector<std::uint32_t> atomInvariants;
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      if (i % 3 == 0) {
        fromAtoms.push_back(i);
      } else if (i % 3 == 1) {
        ignoreAtoms.push_back(i);
      }
      atomInvariants.push_back(mol->getAtomWithIdx(i)->getAtomicNum() % 5);
    }
    std::unique_ptr<SparseIntVect<std::uint64_t>> v1Counts(
        v1.getSparseCountFingerprint(*mol, &fromAtoms));
    CHECK(*v2.getSparseCountFingerprint(rdmol, &fromAtoms) == *v1Counts);
    v1Counts.reset(v1.getSparseCountFingerprint(*mol, nullptr, &ignoreAtoms));
    CHECK(*v2.getSparseCountFingerprint(rdmol, nullptr, &ignoreAtoms) ==
          *v1Counts);
    v1Counts.reset(
        v1.getSparseCountFingerprint(*mol, &fromAtoms, &ignoreAtoms));
    CHECK(*v2.getSparseCountFingerprint(rdmol, &fromAtoms, &ignoreAtoms) ==
          *v1Counts);
    v1Counts.reset(v1.getSparseCountFingerprint(*mol, nullptr, nullptr, -1,
                                                nullptr, &atomInvariants));
    CHECK(*v2.getSparseCountFingerprint(rdmol, nullptr, nullptr, -1, nullptr,
                                        &atomInvariants) == *v1Counts);
  }
}

//! Takes ownership of the fingerprints an ROMol bulk function returns.
template <typename T>
std::vector<std::unique_ptr<T>> owned(std::vector<T *> *fingerprints) {
  const std::unique_ptr<std::vector<T *>> holder(fingerprints);
  std::vector<std::unique_ptr<T>> result;
  for (T *fp : *holder) {
    result.emplace_back(fp);
  }
  return result;
}

}  // namespace

TEST_CASE("Morgan fingerprints match ROMol for each option") {
  for (const auto &options : optionSets()) {
    checkMorgan<std::uint32_t>(options);
    checkMorgan<std::uint64_t>(options);
  }
}

TEST_CASE("Morgan fingerprints match ROMol with custom inputs") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
  auto v2 = MorganFingerprint::makeMorganGenerator<std::uint64_t>(2);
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

TEST_CASE("Morgan's bond invariant generator matches ROMol") {
  MorganFingerprint::MorganBondInvGenerator v1Bonds(false);
  MorganFingerprint::MorganBondInvGenerator v2Bonds(false);
  std::unique_ptr<V1Generator<std::uint32_t>> v1(
      MorganFingerprint::getMorganGenerator<std::uint32_t>(
          2, false, false, true, false, false, nullptr, &v1Bonds));
  auto v2 = MorganFingerprint::makeMorganGenerator<std::uint32_t>(
      2, false, false, true, false, false, nullptr, &v2Bonds);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

TEST_CASE("Morgan's generator takes ROMol's arguments without redundancy") {
  // ROMol's overload without includeRedundantEnvironments takes the atom
  // invariants generator in its place.
  MorganFingerprint::MorganAtomInvGenerator v1Atoms(false);
  MorganFingerprint::MorganAtomInvGenerator v2Atoms(false);
  std::unique_ptr<V1Generator<std::uint32_t>> v1(
      MorganFingerprint::getMorganGenerator<std::uint32_t>(
          2, false, false, true, false, &v1Atoms));
  auto v2 = MorganFingerprint::makeMorganGenerator<std::uint32_t>(
      2, false, false, true, false, &v2Atoms);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
}

TEST_CASE("Morgan fingerprints of an empty molecule") {
  const RDMol empty;
  auto generator = MorganFingerprint::makeMorganGenerator<std::uint32_t>(2);
  CHECK(generator->getFingerprint(empty)->getNumOnBits() == 0);
  CHECK(generator->getSparseCountFingerprint(empty)
            ->getNonzeroElements()
            .empty());
}

TEST_CASE("Morgan's chirality options match ROMol", "[threads]") {
  SECTION("includeChirality") {
    std::unique_ptr<V1Generator<std::uint32_t>> v1(
        MorganFingerprint::getMorganGenerator<std::uint32_t>(2, false, true));
    auto v2 =
        MorganFingerprint::makeMorganGenerator<std::uint32_t>(2, false, true);
    checkChirality(*v1, *v2, false);
  }
  SECTION("includeChirality, 64-bit") {
    std::unique_ptr<V1Generator<std::uint64_t>> v1(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(3, true, true));
    auto v2 =
        MorganFingerprint::makeMorganGenerator<std::uint64_t>(3, true, true);
    checkChirality(*v1, *v2, false);
  }
  SECTION("the bond invariants' useChirality") {
    MorganFingerprint::MorganBondInvGenerator v1Bonds(true, true);
    MorganFingerprint::MorganBondInvGenerator v2Bonds(true, true);
    std::unique_ptr<V1Generator<std::uint32_t>> v1(
        MorganFingerprint::getMorganGenerator<std::uint32_t>(
            2, false, false, true, false, false, nullptr, &v1Bonds));
    checkChirality(*v1,
                   *MorganFingerprint::makeMorganGenerator<std::uint32_t>(
                       2, false, false, true, false, false, nullptr, &v2Bonds),
                   false);
  }
  SECTION("includeChirality set through getOptions") {
    std::unique_ptr<V1Generator<std::uint32_t>> v1(
        MorganFingerprint::getMorganGenerator<std::uint32_t>(2));
    auto v2 = MorganFingerprint::makeMorganGenerator<std::uint32_t>(2);
    v1->getOptions()->df_includeChirality = true;
    v2->getOptions()->df_includeChirality = true;
    checkChirality(*v1, *v2, false);
  }
}

TEST_CASE("Morgan's chirality options raise only where they read a label") {
  // As parsed, the molecules have their stereochemistry and no labels, so the
  // environments read the caller's molecule.
  const auto atomChirality =
      MorganFingerprint::makeMorganGenerator<std::uint32_t>(
          MorganFingerprint::MorganArguments(2, false, true));
  MorganFingerprint::MorganBondInvGenerator v2Bonds(true, true);
  const auto bondChirality =
      MorganFingerprint::makeMorganGenerator<std::uint32_t>(
          MorganFingerprint::MorganArguments(2), nullptr, &v2Bonds);
  std::unique_ptr<V1Generator<std::uint32_t>> v1(
      MorganFingerprint::getMorganGenerator<std::uint32_t>(2, false, true));
  UseLegacyStereoPerceptionFixture newStereo(false);
  for (const auto smiles : {"CCO", "CC(F)Cl", "c1ccccc1O"}) {
    INFO(smiles);
    std::unique_ptr<ROMol> mol(SmilesToMol(smiles));
    const RDMol rdmol = toRDMol(*mol);
    std::unique_ptr<SparseIntVect<std::uint32_t>> expected(
        v1->getSparseCountFingerprint(*mol));
    CHECK(*atomChirality->getSparseCountFingerprint(rdmol) == *expected);
    CHECK_NOTHROW(bondChirality->getSparseCountFingerprint(rdmol));
  }
  std::unique_ptr<ROMol> center(SmilesToMol("C[C@H](F)Cl"));
  CHECK_THROWS_WITH(atomChirality->getSparseCountFingerprint(toRDMol(*center)),
                    ContainsSubstring("CIPLabeler's labels"));
  CHECK_NOTHROW(bondChirality->getSparseCountFingerprint(toRDMol(*center)));
  // includeChirality gives the bond invariants useChirality too.
  std::unique_ptr<ROMol> doubleBond(SmilesToMol("F/C=C/Cl"));
  for (const auto generator : {atomChirality.get(), bondChirality.get()}) {
    CHECK_THROWS_WITH(
        generator->getSparseCountFingerprint(toRDMol(*doubleBond)),
        ContainsSubstring("CIPLabeler's labels"));
  }
}

TEST_CASE("RDKit fingerprints match ROMol for each option") {
  for (const auto &options : rdkitFPOptionSets()) {
    checkRDKitFP<std::uint32_t>(options);
    checkRDKitFP<std::uint64_t>(options);
  }
}

TEST_CASE("RDKit fingerprints match ROMol with custom inputs") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>(1, 5));
  auto v2 = RDKitFP::makeRDKitFPGenerator<std::uint64_t>(1, 5);
  for (const auto &mol : testMolecules()) {
    INFO(MolToSmiles(*mol));
    const RDMol rdmol = toRDMol(*mol);
    std::vector<std::uint32_t> fromAtoms;
    std::vector<std::uint32_t> ignoreAtoms;
    std::vector<std::uint32_t> atomInvariants;
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
      if (i % 3 == 0) {
        fromAtoms.push_back(i);
      } else if (i % 3 == 1) {
        ignoreAtoms.push_back(i);
      }
      atomInvariants.push_back(mol->getAtomWithIdx(i)->getAtomicNum() % 5);
    }
    std::unique_ptr<SparseIntVect<std::uint64_t>> v1Counts(
        v1->getSparseCountFingerprint(*mol, &fromAtoms));
    CHECK(*v2->getSparseCountFingerprint(rdmol, &fromAtoms) == *v1Counts);
    v1Counts.reset(v1->getSparseCountFingerprint(*mol, nullptr, &ignoreAtoms));
    CHECK(*v2->getSparseCountFingerprint(rdmol, nullptr, &ignoreAtoms) ==
          *v1Counts);
    v1Counts.reset(
        v1->getSparseCountFingerprint(*mol, &fromAtoms, &ignoreAtoms));
    CHECK(*v2->getSparseCountFingerprint(rdmol, &fromAtoms, &ignoreAtoms) ==
          *v1Counts);
    v1Counts.reset(v1->getSparseCountFingerprint(*mol, nullptr, nullptr, -1,
                                                 nullptr, &atomInvariants));
    CHECK(*v2->getSparseCountFingerprint(rdmol, nullptr, nullptr, -1, nullptr,
                                         &atomInvariants) == *v1Counts);
  }
}

TEST_CASE("RDKit fingerprints match ROMol with an atom invariants generator") {
  MorganFingerprint::MorganAtomInvGenerator v1Atoms;
  MorganFingerprint::MorganAtomInvGenerator v2Atoms;
  std::unique_ptr<V1Generator<std::uint32_t>> v1(
      RDKitFP::getRDKitFPGenerator<std::uint32_t>(1, 5, true, true, true,
                                                  &v1Atoms));
  auto v2 = RDKitFP::makeRDKitFPGenerator<std::uint32_t>(1, 5, true, true, true,
                                                         &v2Atoms);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

TEST_CASE(
    "RDKit fingerprints skip paths through complex queries as ROMol does") {
  const std::string smiles = "c1ccccc1CCO";
  const auto [v1Plain, v2Plain] = rdkitFPsWithQueries(smiles, [](RWMol &) {});
  REQUIRE(*v2Plain == *v1Plain);
  SECTION("a complex bond query") {
    const auto [v1, v2] = rdkitFPsWithQueries(smiles, [](RWMol &mol) {
      QueryBond queryBond(*mol.getBondWithIdx(6));
      queryBond.setQuery(makeBondIsInRingQuery());
      mol.replaceBond(6, &queryBond);
    });
    CHECK(*v2 == *v1);
    CHECK(v1->getTotalVal() < v1Plain->getTotalVal());
  }
  SECTION("a complex atom query") {
    const auto [v1, v2] = rdkitFPsWithQueries(smiles, [](RWMol &mol) {
      QueryAtom queryAtom(*mol.getAtomWithIdx(8));
      queryAtom.setQuery(makeAtomInRingQuery());
      mol.replaceAtom(8, &queryAtom);
    });
    CHECK(*v2 == *v1);
    CHECK(v1->getTotalVal() < v1Plain->getTotalVal());
  }
  SECTION("simple queries") {
    const auto [v1, v2] = rdkitFPsWithQueries(smiles, [](RWMol &mol) {
      QueryBond queryBond(*mol.getBondWithIdx(6));
      queryBond.setQuery(makeBondOrderEqualsQuery(Bond::SINGLE));
      mol.replaceBond(6, &queryBond);
      QueryAtom queryAtom(*mol.getAtomWithIdx(8));
      queryAtom.setQuery(makeAtomNumQuery(8));
      mol.replaceAtom(8, &queryAtom);
    });
    CHECK(*v2 == *v1);
    CHECK(*v1 == *v1Plain);
  }
}

TEST_CASE("RDKit environments raise for another generator's arguments") {
  const FingerprintGenerator<std::uint32_t> generator(
      new RDKitFP::RDKitFPEnvGenerator<std::uint32_t>(),
      new MorganFingerprint::MorganArguments(2));
  const RDMol rdmol = toRDMol(*testMolecules().front());
  CHECK_THROWS_WITH(generator.getFingerprint(rdmol),
                    ContainsSubstring("bad arguments type"));
}

TEST_CASE("RDKit fingerprints of an empty molecule") {
  const RDMol empty;
  auto generator = RDKitFP::makeRDKitFPGenerator<std::uint32_t>();
  CHECK(generator->getFingerprint(empty)->getNumOnBits() == 0);
  CHECK(generator->getSparseCountFingerprint(empty)
            ->getNonzeroElements()
            .empty());
}

TEST_CASE("Atom-pair fingerprints match ROMol for each option") {
  for (const auto &options : atomPairOptionSets()) {
    checkAtomPair<std::uint32_t>(options);
    checkAtomPair<std::uint64_t>(options);
  }
}

TEST_CASE("Atom-pair fingerprints match ROMol with custom inputs") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      AtomPair::getAtomPairGenerator<std::uint64_t>());
  checkCustomInputs(*v1, *AtomPair::makeAtomPairGenerator<std::uint64_t>());
}

TEST_CASE("Atom-pair fingerprints match ROMol with 3D distances") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      AtomPair::getAtomPairGenerator<std::uint64_t>(1, 30, false, false));
  auto v2 = AtomPair::makeAtomPairGenerator<std::uint64_t>(1, 30, false, false);
  for (const auto &original : testMolecules()) {
    INFO(MolToSmiles(*original));
    ROMol mol(*original);
    // Two conformers at different positions, the second with ID 7.
    for (const int id : {0, 7}) {
      auto *conf = new Conformer(mol.getNumAtoms());
      conf->setId(id);
      for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        conf->setAtomPos(i, RDGeom::Point3D(1.1 * i, 0.4 * ((i * 7) % 5),
                                            0.3 * (id + 1) * (i % 4)));
      }
      mol.addConformer(conf, false);
    }
    const RDMol rdmol = toRDMol(mol);
    for (const int confId : {-1, 7}) {
      INFO("confId " << confId);
      std::unique_ptr<SparseIntVect<std::uint64_t>> v1Counts(
          v1->getSparseCountFingerprint(mol, nullptr, nullptr, confId));
      CHECK(*v2->getSparseCountFingerprint(rdmol, nullptr, nullptr, confId) ==
            *v1Counts);
    }
  }
  const RDMol noConformers = toRDMol(*testMolecules().front());
  CHECK_THROWS_WITH(v2->getFingerprint(noConformers),
                    "No conformations available on the molecule");
}

TEST_CASE(
    "Atom-pair fingerprints match ROMol with an atom invariants generator") {
  MorganFingerprint::MorganAtomInvGenerator v1Atoms;
  MorganFingerprint::MorganAtomInvGenerator v2Atoms;
  std::unique_ptr<V1Generator<std::uint32_t>> v1(
      AtomPair::getAtomPairGenerator<std::uint32_t>(1, 30, false, true,
                                                    &v1Atoms));
  auto v2 = AtomPair::makeAtomPairGenerator<std::uint32_t>(1, 30, false, true,
                                                           &v2Atoms);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
  checkJSON(*v1, *v2);
}

TEST_CASE("Atom-pair invariants match ROMol") {
  for (const bool correction : {false, true}) {
    INFO("topologicalTorsionCorrection " << correction);
    AtomPair::AtomPairAtomInvGenerator v1Atoms(false, correction);
    const AtomPair::AtomPairAtomInvGenerator v2Atoms(false, correction);
    CHECK(v2Atoms.infoString() == v1Atoms.infoString());
    const std::unique_ptr<AtomInvariantsGenerator> clone(v2Atoms.clone());
    CHECK(clone->infoString() == v2Atoms.infoString());
    for (const auto &mol : testMolecules()) {
      INFO(MolToSmiles(*mol));
      std::unique_ptr<std::vector<std::uint32_t>> expected(
          v1Atoms.getAtomInvariants(*mol));
      CHECK(*v2Atoms.getAtomInvariants(toRDMol(*mol)) == *expected);
    }
  }
}

TEST_CASE("Topological torsion fingerprints match ROMol for each option") {
  for (const auto &options : torsionOptionSets()) {
    checkTorsion(options);
  }
}

TEST_CASE("Topological torsion fingerprints match ROMol with custom inputs") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>());
  checkCustomInputs(
      *v1,
      *TopologicalTorsion::makeTopologicalTorsionGenerator<std::uint64_t>());
}

TEST_CASE(
    "Topological torsion fingerprints match ROMol with an atom invariants "
    "generator") {
  MorganFingerprint::MorganAtomInvGenerator v1Atoms;
  MorganFingerprint::MorganAtomInvGenerator v2Atoms;
  const TopologicalTorsion::TopologicalTorsionArguments arguments;
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>(
          arguments, &v1Atoms));
  auto v2 = TopologicalTorsion::makeTopologicalTorsionGenerator<std::uint64_t>(
      arguments, &v2Atoms);
  CHECK(v2->infoString() == v1->infoString());
  checkFingerprints(*v1, *v2);
}

TEST_CASE("Atom-pair and torsion chirality options match ROMol", "[threads]") {
  SECTION("atom pairs") {
    std::unique_ptr<V1Generator<std::uint32_t>> v1(
        AtomPair::getAtomPairGenerator<std::uint32_t>(1, 30, true));
    checkChirality(
        *v1, *AtomPair::makeAtomPairGenerator<std::uint32_t>(1, 30, true));
  }
  SECTION("atom pairs, 64-bit") {
    std::unique_ptr<V1Generator<std::uint64_t>> v1(
        AtomPair::getAtomPairGenerator<std::uint64_t>(2, 8, true, true, nullptr,
                                                      false));
    checkChirality(*v1, *AtomPair::makeAtomPairGenerator<std::uint64_t>(
                            2, 8, true, true, nullptr, false));
  }
  SECTION("topological torsions") {
    std::unique_ptr<V1Generator<std::uint64_t>> v1(
        TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>(
            true));
    checkChirality(
        *v1,
        *TopologicalTorsion::makeTopologicalTorsionGenerator<std::uint64_t>(
            true));
  }
}

TEST_CASE("Atom-pair invariants with chirality match ROMol") {
  const AtomPair::AtomPairAtomInvGenerator v1Atoms(true);
  const AtomPair::AtomPairAtomInvGenerator v2Atoms(true);
  UseLegacyStereoPerceptionFixture newStereo(false);
  for (const auto &mol : labeledTestMolecules()) {
    INFO(MolToSmiles(*mol));
    std::unique_ptr<std::vector<std::uint32_t>> expected(
        v1Atoms.getAtomInvariants(*mol));
    CHECK(*v2Atoms.getAtomInvariants(toRDMol(*mol)) == *expected);
  }
  std::unique_ptr<ROMol> chiral(SmilesToMol("C[C@H](F)Cl"));
  CHECK_THROWS_WITH(v2Atoms.getAtomInvariants(toRDMol(*chiral)),
                    ContainsSubstring("CIPLabeler's labels"));
  std::unique_ptr<ROMol> achiral(SmilesToMol("CC(F)Cl"));
  std::unique_ptr<std::vector<std::uint32_t>> expected(
      v1Atoms.getAtomInvariants(*achiral));
  CHECK(*v2Atoms.getAtomInvariants(toRDMol(*achiral)) == *expected);
}

TEST_CASE("Atom-pair and torsion environments raise for other arguments") {
  const RDMol rdmol = toRDMol(*testMolecules().front());
  const FingerprintGenerator<std::uint64_t> pairs(
      new AtomPair::AtomPairEnvGenerator<std::uint64_t>(),
      new MorganFingerprint::MorganArguments(2),
      new AtomPair::AtomPairAtomInvGenerator(), nullptr, true);
  CHECK_THROWS_WITH(pairs.getSparseCountFingerprint(rdmol),
                    ContainsSubstring("bad arguments type"));
  const FingerprintGenerator<std::uint64_t> torsions(
      new TopologicalTorsion::TopologicalTorsionEnvGenerator<std::uint64_t>(),
      new MorganFingerprint::MorganArguments(2),
      new AtomPair::AtomPairAtomInvGenerator(false, true), nullptr, true);
  CHECK_THROWS_WITH(torsions.getSparseCountFingerprint(rdmol),
                    ContainsSubstring("bad arguments type"));
  const MorganFingerprint::MorganArguments morganArguments(2);
  TopologicalTorsion::TopologicalTorsionEnvGenerator<std::uint64_t>
      environments;
  environments.dp_fingerprintArguments = &morganArguments;
  CHECK_THROWS_WITH(environments.getResultSize(),
                    ContainsSubstring("bad arguments type"));
}

TEST_CASE("Atom-pair and torsion fingerprints of an empty molecule") {
  const RDMol empty;
  auto pairs = AtomPair::makeAtomPairGenerator<std::uint32_t>();
  CHECK(pairs->getFingerprint(empty)->getNumOnBits() == 0);
  CHECK(pairs->getSparseCountFingerprint(empty)->getNonzeroElements().empty());
  auto torsions =
      TopologicalTorsion::makeTopologicalTorsionGenerator<std::uint64_t>();
  CHECK(torsions->getFingerprint(empty)->getNumOnBits() == 0);
  CHECK(
      torsions->getSparseCountFingerprint(empty)->getNonzeroElements().empty());
}

namespace {
//! Generators that take only an ROMol, as one written against ROMol does.
class ROMolEnvironments : public AtomEnvironmentGenerator<std::uint32_t> {
 public:
  using AtomEnvironmentGenerator<std::uint32_t>::getEnvironments;
  std::vector<AtomEnvironment<std::uint32_t> *> getEnvironments(
      const ROMol &, FingerprintArguments *, const std::vector<std::uint32_t> *,
      const std::vector<std::uint32_t> *, const int, const AdditionalOutput *,
      const std::vector<std::uint32_t> *, const std::vector<std::uint32_t> *,
      const bool) const override {
    return {};
  }
  std::string infoString() const override { return "ROMolEnvironments"; }
  std::uint32_t getResultSize() const override { return 1; }
};
class ROMolAtomInvariants : public AtomInvariantsGenerator {
 public:
  using AtomInvariantsGenerator::getAtomInvariants;
  std::vector<std::uint32_t> *getAtomInvariants(
      const ROMol &mol) const override {
    return new std::vector<std::uint32_t>(mol.getNumAtoms());
  }
  std::string infoString() const override { return "ROMolAtomInvariants"; }
  ROMolAtomInvariants *clone() const override {
    return new ROMolAtomInvariants;
  }
};
class ROMolBondInvariants : public BondInvariantsGenerator {
 public:
  using BondInvariantsGenerator::getBondInvariants;
  std::vector<std::uint32_t> *getBondInvariants(
      const ROMol &mol) const override {
    return new std::vector<std::uint32_t>(mol.getNumBonds());
  }
  std::string infoString() const override { return "ROMolBondInvariants"; }
  ROMolBondInvariants *clone() const override {
    return new ROMolBondInvariants;
  }
};
}  // namespace

TEST_CASE("Generators that do not take an RDMol raise for one") {
  const auto &mol = *testMolecules().front();
  const RDMol rdmol = toRDMol(mol);
  const ROMolAtomInvariants atoms;
  const ROMolBondInvariants bonds;
  const auto withAtoms = MorganFingerprint::makeMorganGenerator<std::uint32_t>(
      2, false, false, true, false, false, &atoms);
  CHECK(std::unique_ptr<ExplicitBitVect>(withAtoms->getFingerprint(mol)));
  CHECK_THROWS_WITH(
      withAtoms->getFingerprint(rdmol),
      ContainsSubstring("atom invariants generator does not take an RDMol"));
  const auto withBonds = MorganFingerprint::makeMorganGenerator<std::uint32_t>(
      2, false, false, true, false, false, nullptr, &bonds);
  CHECK_THROWS_WITH(
      withBonds->getFingerprint(rdmol),
      ContainsSubstring("bond invariants generator does not take an RDMol"));
  const FingerprintGenerator<std::uint32_t> environments(
      new ROMolEnvironments, new MorganFingerprint::MorganArguments(2));
  CHECK_THROWS_WITH(
      environments.getFingerprint(rdmol),
      ContainsSubstring("atom environment generator does not take an RDMol"));
}

TEST_CASE("RDMol reads generators' JSON as ROMol does") {
  std::unique_ptr<V1Generator<std::uint64_t>> v1(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
  const auto json = RDKit::generatorToJSON(*v1);
  // The message of ROMol's exception for the JSON.
  auto v1Message = [](const std::string &bad) -> std::string {
    try {
      RDKit::generatorFromJSON(bad);
    } catch (const ValueErrorException &e) {
      return e.what();
    }
    return "no exception";
  };
  // The generator's JSON with the first \c from replaced by \c to.
  auto edited = [&json](const std::string &from, const std::string &to) {
    auto bad = json;
    const auto pos = bad.find(from);
    REQUIRE(pos != std::string::npos);
    return bad.replace(pos, from.size(), to);
  };

  SECTION("a part with no type or an unknown one") {
    for (const std::string type :
         {"MorganArguments", "MorganEnvGenerator", "MorganAtomInvGenerator",
          "MorganBondInvGenerator"}) {
      const auto field = R"("type":")" + type + R"(")";
      const auto noType = json.find(field + ",") == std::string::npos
                              ? edited(field, "")
                              : edited(field + ",", "");
      const auto unknown = edited(field, R"("type":"No)" + type + R"(")");
      for (const auto &bad : {noType, unknown}) {
        INFO(bad);
        const auto expected = v1Message(bad);
        CHECK_THAT(expected, ContainsSubstring(" type"));
        CHECK_THROWS_WITH(RDKit::generatorFromJSON(bad), expected);
      }
    }
  }
  SECTION("Morgan's feature invariants") {
    MorganFingerprint::MorganFeatureAtomInvGenerator features;
    std::unique_ptr<V1Generator<std::uint64_t>> withFeatures(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(
            2, false, false, true, false, false, &features));
    const auto read =
        RDKit::generatorFromJSON(RDKit::generatorToJSON(*withFeatures));
    const RDMol rdmol = toRDMol(*testMolecules().front());
    CHECK_THROWS_WITH(
        read->getFingerprint(rdmol),
        ContainsSubstring("feature invariants need substructure matching"));
  }
  SECTION("JSON without arguments or an environment generator") {
    CHECK_THROWS_WITH(
        RDKit::generatorFromJSON(
            R"({"atomEnvironmentGenerator":{"type":"MorganEnvGenerator"}})"),
        "FingerprintGenerator JSON has no fingerprintArguments");
    CHECK_THROWS_WITH(
        RDKit::generatorFromJSON(
            R"({"fingerprintArguments":{"type":"MorganArguments"}})"),
        "FingerprintGenerator JSON has no atomEnvironmentGenerator");
  }
  SECTION("text that is not JSON") {
    CHECK_THROWS_AS(RDKit::generatorFromJSON("{"),
                    boost::property_tree::json_parser_error);
    CHECK_THROWS_AS(RDKit::generatorFromJSON("{"),
                    boost::property_tree::json_parser_error);
  }
}

TEST_CASE("Default generators' fingerprints match ROMol") {
  std::vector<const ROMol *> v1Mols;
  std::vector<RDMol> rdmols;
  for (const auto &mol : testMolecules()) {
    v1Mols.push_back(mol.get());
    rdmols.push_back(toRDMol(*mol));
  }
  std::vector<const RDMol *> mols;
  for (const auto &rdmol : rdmols) {
    mols.push_back(&rdmol);
  }
  for (const FPType fpType : {FPType::AtomPairFP, FPType::MorganFP,
                              FPType::RDKitFP, FPType::TopologicalTorsionFP}) {
    INFO("fpType " << static_cast<int>(fpType));
    const auto v1SparseCounts = owned(getSparseCountFPBulk(v1Mols, fpType));
    const auto v1Sparse = owned(getSparseFPBulk(v1Mols, fpType));
    const auto v1Counts = owned(getCountFPBulk(v1Mols, fpType));
    const auto v1Bits = owned(getFPBulk(v1Mols, fpType));
    const auto sparseCounts = getSparseCountFPBulk(mols, fpType);
    const auto sparse = getSparseFPBulk(mols, fpType);
    const auto counts = getCountFPBulk(mols, fpType);
    const auto bits = getFPBulk(mols, fpType);
    REQUIRE(sparseCounts.size() == mols.size());
    REQUIRE(sparse.size() == mols.size());
    REQUIRE(counts.size() == mols.size());
    REQUIRE(bits.size() == mols.size());
    for (size_t i = 0; i < mols.size(); ++i) {
      INFO(MolToSmiles(*v1Mols[i]));
      CHECK(*sparseCounts[i] == *v1SparseCounts[i]);
      CHECK(onBits(*sparse[i]) == onBits(*v1Sparse[i]));
      CHECK(*counts[i] == *v1Counts[i]);
      CHECK(*bits[i] == *v1Bits[i]);
    }
    CHECK(*getSparseCountFP(rdmols.front(), fpType) == *v1SparseCounts.front());
    CHECK(onBits(*getSparseFP(rdmols.front(), fpType)) ==
          onBits(*v1Sparse.front()));
    CHECK(*getCountFP(rdmols.front(), fpType) == *v1Counts.front());
    CHECK(*getFP(rdmols.front(), fpType) == *v1Bits.front());
  }
  const auto unknown = static_cast<FPType>(99);
  CHECK_THROWS_WITH(getFP(rdmols.front(), unknown),
                    "Fingerprint type not implemented");
  CHECK_THROWS_WITH(getSparseCountFPBulk(mols, unknown),
                    "Fingerprint type not implemented");
}

TEST_CASE("Morgan fingerprints of many molecules", "[threads]") {
  auto generator = MorganFingerprint::makeMorganGenerator<std::uint64_t>(2);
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
namespace {
bool sameOutput(const AdditionalOutput &a, const AdditionalOutput &b) {
  return *a.atomToBits == *b.atomToBits && *a.bitInfoMap == *b.bitInfoMap &&
         *a.bitPaths == *b.bitPaths && *a.atomCounts == *b.atomCounts &&
         *a.atomsPerBit == *b.atomsPerBit;
}

//! Checks that threads sharing the generator and the largest test molecule
//! each get the fingerprint and additional output one thread gets alone.
template <typename OutputType>
void checkThreads(const V2Generator<OutputType> &generator) {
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
  const auto expected =
      generator.getFingerprint(rdmol, nullptr, nullptr, -1, &expectedOutput);
  std::vector<std::future<bool>> futures;
  for (int i = 0; i < 4; ++i) {
    futures.push_back(std::async(std::launch::async, [&]() {
      bool same = true;
      for (int round = 0; round < 20; ++round) {
        AdditionalOutput output;
        allocateAll(output);
        const auto fp =
            generator.getFingerprint(rdmol, nullptr, nullptr, -1, &output);
        same = same && *fp == *expected && sameOutput(output, expectedOutput);
      }
      return same;
    }));
  }
  for (auto &future : futures) {
    CHECK(future.get());
  }
}
}  // namespace

TEST_CASE("Threads fingerprint one molecule with one generator", "[threads]") {
  SECTION("Morgan") {
    checkThreads(
        *MorganFingerprint::makeMorganGenerator<std::uint32_t>(3, true, false));
  }
  SECTION("RDKit") {
    checkThreads(*RDKitFP::makeRDKitFPGenerator<std::uint32_t>());
  }
  SECTION("atom pairs") {
    checkThreads(*AtomPair::makeAtomPairGenerator<std::uint32_t>());
  }
  SECTION("topological torsions") {
    checkThreads(
        *TopologicalTorsion::makeTopologicalTorsionGenerator<std::uint64_t>());
  }
}
#endif
