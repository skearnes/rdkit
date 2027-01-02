//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Tests of the alignment of RDMols, which gives what that of ROMols does.
#include <catch2/catch_all.hpp>

#include <Geometry/Transform3D.h>
#include <Geometry/point.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/MolAlign/AlignMolecules.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConformer.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/rdmol_test_checks.h>
#include <Numerics/Vector.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <typeinfo>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::WithinAbs;

namespace {
//! Adds a conformer with the ID and random positions.
void addRandomConformer(RWMol &mol, unsigned int confId,
                        std::mt19937 &generator) {
  std::uniform_real_distribution<double> coordinate(-3.0, 3.0);
  auto conf = std::make_unique<Conformer>(mol.getNumAtoms());
  conf->setId(confId);
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    const double x = coordinate(generator);
    const double y = coordinate(generator);
    const double z = coordinate(generator);
    conf->setAtomPos(i, RDGeom::Point3D(x, y, z));
  }
  mol.addConformer(conf.release());
}

//! A molecule with conformers whose IDs are 7, 2, and 4.
std::unique_ptr<RWMol> parse(const std::string &smiles, bool addHs = false) {
  std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
  REQUIRE(mol);
  if (addHs) {
    MolOps::addHs(*mol);
  }
  std::mt19937 generator(mol->getNumAtoms());
  for (const unsigned int confId : {7, 2, 4}) {
    addRandomConformer(*mol, confId, generator);
  }
  return mol;
}

struct ProbeAndReference {
  std::unique_ptr<RWMol> probe;
  std::unique_ptr<RWMol> reference;
};

//! Probes that are, or are part of, their references.
std::vector<ProbeAndReference> pairs() {
  std::vector<ProbeAndReference> res;
  const auto add = [&res](const std::string &probe,
                          const std::string &reference, bool addHs = false) {
    res.push_back({parse(probe, addHs), parse(reference, addHs)});
  };
  add("CCO", "OCC");
  add("CC(=O)[O-]", "[O-]C(=O)CCC");
  add("c1ccccc1[N+](=O)[O-]", "[O-][N+](=O)c1ccccc1C");
  add("NC(=N)c1ccccc1", "N=C(N)c1ccccc1");
  add("FC(F)(F)c1ccccc1", "c1cccc(Cl)c1C(F)(F)F");
  add("C1CC1", "C1CC1CC1CC1");
  add("CO", "CO", true);
  add("OC=O", "OC=O", true);
  return res;
}

//! What a call returns and writes, or the exception that it throws.
struct Outcome {
  std::string error;
  std::vector<double> values;
};

Outcome outcomeOf(const std::function<std::vector<double>()> &call) {
  try {
    return {"", call()};
  } catch (const std::exception &e) {
    return {std::string(typeid(e).name()) + ": " + e.what(), {}};
  }
}

//! The largest difference between the values of two lists of the same size.
//! NaNs match each other alone.
double largestDifference(const std::vector<double> &expected,
                         const std::vector<double> &actual) {
  REQUIRE(actual.size() == expected.size());
  double res = 0.0;
  for (std::size_t i = 0; i < expected.size(); ++i) {
    if (std::isnan(expected[i]) != std::isnan(actual[i])) {
      return std::numeric_limits<double>::infinity();
    }
    res = std::max(res, std::abs(expected[i] - actual[i]));
  }
  return res;
}

//! The IDs and positions of the conformers.
template <class Mol>
std::vector<double> conformersOf(const Mol &molecule) {
  const Shared::MolHandle mol(molecule);
  std::vector<double> res;
  for (auto conf = mol.beginConformers(); conf != mol.endConformers(); ++conf) {
    res.push_back((*conf)->getId());
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      const auto pos = (*conf)->getAtomPos(i);
      res.insert(res.end(), {pos.x, pos.y, pos.z});
    }
  }
  return res;
}

void append(std::vector<double> &res, const RDGeom::Transform3D &trans) {
  res.insert(res.end(), trans.getData(), trans.getData() + trans.getDataSize());
}

//! Checks that align returns the same, moves the conformers to the same places,
//! or throws the same, for both types.
/*!
  \param align gets the probe, which it may change, and the reference
  \returns the outcome
*/
template <class Align>
Outcome checkSameAlignment(const ROMol &probe, const ROMol &reference,
                           Align align) {
  RWMol probeCopy(probe);
  auto rdprobe = toRDMol(probe);
  const auto rdreference = toRDMol(reference);
  const auto expected = outcomeOf(
      [&] { return align(static_cast<ROMol &>(probeCopy), reference); });
  const auto actual = outcomeOf([&] { return align(rdprobe, rdreference); });
  CHECK(actual.error == expected.error);
  CHECK(largestDifference(expected.values, actual.values) < 1e-8);
  CHECK(largestDifference(conformersOf(probeCopy), conformersOf(rdprobe)) <
        1e-8);
  CHECK(conformersOf(rdreference) == conformersOf(reference));
  rdprobe.clearConformers();
  probeCopy.clearConformers();
  test::checkSame(probeCopy, rdprobe);
  return actual;
}

//! Calls check with parameters that differ in each of their values.
void forEachParameters(
    const ROMol &probe, const ROMol &reference,
    const std::function<void(const MolAlign::BestAlignmentParams &)> &check) {
  for (const bool ignoreHs : {false, true}) {
    for (const bool symmetrize : {false, true}) {
      for (const int numThreads : {1, 3}) {
        for (const int maxMatches : {1, 1000}) {
          INFO("ignore hydrogens: " << ignoreHs << ", symmetrize: "
                                    << symmetrize << ", threads: " << numThreads
                                    << ", matches: " << maxMatches);
          MolAlign::BestAlignmentParams params;
          params.ignoreHs = ignoreHs;
          params.symmetrizeConjugatedTerminalGroups = symmetrize;
          params.numThreads = numThreads;
          params.maxMatches = maxMatches;
          check(params);
        }
      }
    }
  }
  MolAlign::BestAlignmentParams params;
  params.map = SubstructMatch(reference, probe);
  REQUIRE(!params.map.empty());
  params.map.push_back(params.map.front());
  std::swap(params.map.back()[0].second, params.map.back()[1].second);
  RDNumeric::DoubleVector weights(probe.getNumAtoms());
  for (unsigned int i = 0; i < probe.getNumAtoms(); ++i) {
    weights.setVal(i, 1.0 + i % 3);
  }
  params.weights = &weights;
  check(params);
}
}  // namespace

TEST_CASE("Aligning an RDMol matches aligning an ROMol") {
  for (const auto &[probe, reference] : pairs()) {
    INFO(MolToSmiles(*probe) << " to " << MolToSmiles(*reference));
    MatchVectType map;
    REQUIRE(SubstructMatch(*reference, *probe, map));
    std::swap(map[0].second, map[1].second);
    RDNumeric::DoubleVector weights(map.size());
    for (unsigned int i = 0; i < map.size(); ++i) {
      weights.setVal(i, 1.0 + i % 3);
    }
    const auto check = [&](int prbCid, int refCid, const MatchVectType *atomMap,
                           const RDNumeric::DoubleVector *w, bool reflect,
                           unsigned int maxIters) {
      INFO("conformers " << prbCid << " and " << refCid
                         << ", reflect: " << reflect);
      checkSameAlignment(
          *probe, *reference, [&](auto &prbMol, const auto &refMol) {
            RDGeom::Transform3D trans;
            std::vector<double> res{MolAlign::getAlignmentTransform(
                prbMol, refMol, trans, prbCid, refCid, atomMap, w, reflect,
                maxIters)};
            append(res, trans);
            return res;
          });
      checkSameAlignment(
          *probe, *reference, [&](auto &prbMol, const auto &refMol) {
            return std::vector<double>{MolAlign::alignMol(
                prbMol, refMol, prbCid, refCid, atomMap, w, reflect, maxIters)};
          });
    };
    check(-1, -1, nullptr, nullptr, false, 50);
    check(2, 4, nullptr, nullptr, false, 50);
    check(4, 2, &map, nullptr, false, 50);
    check(4, 2, &map, &weights, false, 50);
    check(4, 2, &map, &weights, true, 50);
    check(4, 2, &map, &weights, false, 1);
    check(3, 2, nullptr, nullptr, false, 50);
    check(2, 3, nullptr, nullptr, false, 50);
    checkSameAlignment(
        *probe, *reference, [](auto &prbMol, const auto &refMol) {
          return std::vector<double>{MolAlign::alignMol(prbMol, refMol)};
        });
  }
}

TEST_CASE("The best alignment of an RDMol matches that of an ROMol",
          "[threads]") {
  for (const auto &[probe, reference] : pairs()) {
    INFO(MolToSmiles(*probe) << " to " << MolToSmiles(*reference));
    forEachParameters(
        *probe, *reference, [&](const MolAlign::BestAlignmentParams &params) {
          for (const auto &[prbCid, refCid] :
               {std::pair(-1, -1), {2, 4}, {3, 4}, {2, 3}}) {
            INFO("conformers " << prbCid << " and " << refCid);
            for (const bool reflect : {false, true}) {
              checkSameAlignment(
                  *probe, *reference, [&](auto &prbMol, const auto &refMol) {
                    RDGeom::Transform3D trans;
                    MatchVectType match;
                    const unsigned int maxIters = reflect ? 2 : 50;
                    std::vector<double> res{MolAlign::getBestAlignmentTransform(
                        prbMol, refMol, trans, match, params, prbCid, refCid,
                        reflect, maxIters)};
                    append(res, trans);
                    for (const auto &[i, j] : match) {
                      res.push_back(i);
                      res.push_back(j);
                    }
                    return res;
                  });
            }
            checkSameAlignment(
                *probe, *reference, [&](auto &prbMol, const auto &refMol) {
                  return std::vector<double>{MolAlign::getBestRMS(
                      prbMol, refMol, params, prbCid, refCid)};
                });
            checkSameAlignment(
                *probe, *reference, [&](auto &prbMol, const auto &refMol) {
                  return std::vector<double>{
                      MolAlign::CalcRMS(
                          prbMol, refMol, prbCid, refCid, params.map,
                          params.maxMatches,
                          params.symmetrizeConjugatedTerminalGroups,
                          params.weights),
                      MolAlign::CalcRMS(prbMol, refMol, prbCid, refCid,
                                        params.map, params.maxMatches,
                                        params.weights)};
                });
          }
          checkSameAlignment(*probe, *reference,
                             [&](auto &prbMol, const auto &refMol) {
                               return MolAlign::getAllConformerBestRMSToRef(
                                   prbMol, refMol, params);
                             });
        });
    forEachParameters(
        *probe, *probe, [&](const MolAlign::BestAlignmentParams &params) {
          checkSameAlignment(*probe, *probe, [&](auto &mol, const auto &) {
            return MolAlign::getAllConformerBestRMS(mol, params);
          });
        });
  }
}

TEST_CASE("RDMol alignments take ROMol's separate arguments", "[threads]") {
  const auto probe = parse("CC(=O)[O-]");
  const auto reference = parse("[O-]C(=O)CCC");
  const std::vector<MatchVectType> map{{{0, 3}, {1, 1}, {2, 0}}};
  RDNumeric::DoubleVector weights(3, 1.0);
  weights.setVal(0, 4.0);
  for (const bool symmetrize : {false, true}) {
    checkSameAlignment(
        *probe, *reference, [&](auto &prbMol, const auto &refMol) {
          RDGeom::Transform3D trans;
          MatchVectType match;
          std::vector<double> res{
              MolAlign::getBestAlignmentTransform(prbMol, refMol, trans, match),
              MolAlign::getBestAlignmentTransform(prbMol, refMol, trans, match,
                                                  2, 4, map, 10, symmetrize,
                                                  &weights, true, 20, 2)};
          append(res, trans);
          return res;
        });
    checkSameAlignment(*probe, *reference,
                       [&](auto &prbMol, const auto &refMol) {
                         return std::vector<double>{
                             MolAlign::getBestRMS(prbMol, refMol),
                             MolAlign::getBestRMS(prbMol, refMol, 2, 4, {}, 10,
                                                  symmetrize, nullptr, 2),
                             MolAlign::getBestRMS(prbMol, refMol, 4, 2, map, 10,
                                                  symmetrize, &weights),
                             MolAlign::CalcRMS(prbMol, refMol)};
                       });
    checkSameAlignment(*probe, *probe, [&](auto &mol, const auto &) {
      auto res = MolAlign::getAllConformerBestRMS(mol);
      const auto more =
          MolAlign::getAllConformerBestRMS(mol, 2, {}, 10, symmetrize);
      res.insert(res.end(), more.begin(), more.end());
      return res;
    });
  }
}

TEST_CASE("Symmetrizing an RDMol's terminal groups matches more atoms") {
  // The oxygens of the reference are swapped, which only the symmetrized probe
  // allows.
  const auto probe = parse("CC(=O)[O-]");
  auto reference = std::make_unique<RWMol>(*probe);
  for (auto conf = reference->beginConformers();
       conf != reference->endConformers(); ++conf) {
    std::swap((*conf)->getAtomPos(2), (*conf)->getAtomPos(3));
  }
  const auto rdprobe = toRDMol(*probe);
  const auto rdreference = toRDMol(*reference);
  const auto rms = [&](bool symmetrize) {
    return MolAlign::CalcRMS(rdprobe, rdreference, -1, -1, {}, 1000, symmetrize,
                             nullptr);
  };
  CHECK(rms(false) > 0.1);
  CHECK_THAT(rms(true), WithinAbs(0.0, 1e-8));
}

TEST_CASE("Aligning an RDMol's conformers matches aligning an ROMol's") {
  const auto mol = parse("CC(=O)c1ccccc1");
  std::vector<unsigned int> atomIds{1, 3, 4, 8};
  RDNumeric::DoubleVector allWeights(mol->getNumAtoms(), 1.0);
  allWeights.setVal(2, 3.0);
  RDNumeric::DoubleVector someWeights(atomIds.size(), 1.0);
  someWeights.setVal(1, 5.0);
  const std::vector<unsigned int> confIds{4, 7};
  const std::vector<unsigned int> noConfIds;
  const std::vector<unsigned int> missingConfIds{4, 3};
  for (const auto *atoms :
       {static_cast<const std::vector<unsigned int> *>(nullptr),
        static_cast<const std::vector<unsigned int> *>(&atomIds)}) {
    for (const auto *confs :
         {static_cast<const std::vector<unsigned int> *>(nullptr), &confIds,
          &noConfIds, &missingConfIds}) {
      for (const auto *weights :
           {static_cast<const RDNumeric::DoubleVector *>(nullptr),
            static_cast<const RDNumeric::DoubleVector *>(
                atoms ? &someWeights : &allWeights)}) {
        for (const bool reflect : {false, true}) {
          checkSameAlignment(*mol, *mol, [&](auto &prbMol, const auto &) {
            std::vector<double> rmsds;
            const unsigned int maxIters = reflect ? 2 : 50;
            MolAlign::alignMolConformers(prbMol, atoms, confs, weights, reflect,
                                         maxIters, &rmsds);
            return rmsds;
          });
        }
      }
    }
  }
  checkSameAlignment(*mol, *mol, [&](auto &prbMol, const auto &) {
    MolAlign::alignMolConformers(prbMol);
    return std::vector<double>();
  });
  atomIds.push_back(mol->getNumAtoms());
  const auto outcome =
      checkSameAlignment(*mol, *mol, [&](auto &prbMol, const auto &) {
        MolAlign::alignMolConformers(prbMol, &atomIds);
        return std::vector<double>();
      });
  CHECK(!outcome.error.empty());

  auto empty = toRDMol(*std::unique_ptr<RWMol>(SmilesToMol("CC")));
  std::vector<double> rmsds;
  MolAlign::alignMolConformers(empty, nullptr, nullptr, nullptr, false, 50,
                               &rmsds);
  CHECK(rmsds.empty());
}

TEST_CASE("Aligning an RDMol moves the conformers that are named") {
  auto probe = toRDMol(*parse("CCO"));
  const auto reference = toRDMol(*parse("OCC"));
  const RDMol original(probe);
  const auto position = [](const RDMol &mol, int confId, unsigned int atomIdx) {
    return RDMolConformer(mol, confId).getAtomPos(atomIdx);
  };
  const auto moved = [&](int confId) {
    return (position(probe, confId, 0) - position(original, confId, 0))
               .length() > 1e-3;
  };
  const auto distance = [&](const RDMol &mol, int prbCid, int refCid) {
    double sum = 0.0;
    for (unsigned int i = 0; i < 3; ++i) {
      sum += (position(mol, prbCid, i) - position(reference, refCid, 2 - i))
                 .lengthSq();
    }
    return std::sqrt(sum / 3);
  };
  CHECK_THAT(MolAlign::CalcRMS(probe, reference, 2, 4),
             WithinAbs(distance(probe, 2, 4), 1e-8));

  SECTION("getBestRMS") {
    const double rms = MolAlign::getBestRMS(probe, reference, 2, 4);
    CHECK(rms < distance(original, 2, 4));
    CHECK_THAT(distance(probe, 2, 4), WithinAbs(rms, 1e-8));
    CHECK(moved(2));
    CHECK_FALSE(moved(7));
    CHECK_FALSE(moved(4));
  }
  SECTION("alignMol") {
    const double rms = MolAlign::alignMol(probe, reference, 2, 4);
    CHECK_THAT(distance(probe, 2, 4), WithinAbs(rms, 1e-8));
    CHECK(moved(2));
    CHECK_FALSE(moved(7));
    CHECK_FALSE(moved(4));
  }
  SECTION("alignMolConformers") {
    const std::vector<unsigned int> confIds{4, 7};
    std::vector<double> rmsds;
    MolAlign::alignMolConformers(probe, nullptr, &confIds, nullptr, false, 50,
                                 &rmsds);
    REQUIRE(rmsds.size() == 1);
    CHECK_THAT(MolAlign::CalcRMS(probe, probe, 7, 4),
               WithinAbs(rmsds[0], 1e-8));
    CHECK(moved(7));
    CHECK_FALSE(moved(4));
    CHECK_FALSE(moved(2));
  }
}

TEST_CASE("Alignments of an RDMol throw as those of an ROMol do") {
  const auto probe = parse("CCN");
  const auto reference = parse("CCO");
  const auto rdprobe = toRDMol(*probe);
  const auto rdreference = toRDMol(*reference);
  const auto checkThrows = [&](auto align) {
    const auto outcome = checkSameAlignment(*probe, *reference, align);
    CHECK(outcome.error.find("No sub-structure match found") !=
          std::string::npos);
  };
  checkThrows([](auto &prbMol, const auto &refMol) {
    return std::vector<double>{MolAlign::alignMol(prbMol, refMol)};
  });
  checkThrows([](auto &prbMol, const auto &refMol) {
    return std::vector<double>{MolAlign::getBestRMS(prbMol, refMol)};
  });
  checkThrows([](auto &prbMol, const auto &refMol) {
    return std::vector<double>{MolAlign::CalcRMS(prbMol, refMol)};
  });
  checkThrows([](auto &prbMol, const auto &refMol) {
    return MolAlign::getAllConformerBestRMSToRef(prbMol, refMol, {});
  });
  RDGeom::Transform3D trans;
  const MatchVectType noProbeAtom{{0, 0}, {3, 1}};
  const MatchVectType noReferenceAtom{{0, 0}, {1, 3}};
  for (const auto *map : {&noProbeAtom, &noReferenceAtom}) {
    CHECK_THROWS_AS(MolAlign::getAlignmentTransform(rdprobe, rdreference, trans,
                                                    -1, -1, map),
                    Invar::Invariant);
  }
}

TEST_CASE("Conformers that share an ID are compared by position", "[threads]") {
  const auto mol = parse("CC(=O)CC");
  auto shared = std::make_unique<RWMol>(*mol);
  for (auto conf = shared->beginConformers(); conf != shared->endConformers();
       ++conf) {
    (*conf)->setId(0);
  }
  const auto rdmol = toRDMol(*mol);
  const auto rdshared = toRDMol(*shared);
  for (const int numThreads : {1, 3}) {
    MolAlign::BestAlignmentParams params;
    params.numThreads = numThreads;
    const auto between = MolAlign::getAllConformerBestRMS(*mol, params);
    REQUIRE(between.size() == 3);
    CHECK(between[0] > 0.1);
    CHECK(MolAlign::getAllConformerBestRMS(*shared, params) == between);
    CHECK(MolAlign::getAllConformerBestRMS(rdmol, params) == between);
    CHECK(MolAlign::getAllConformerBestRMS(rdshared, params) == between);
    const auto toRef =
        MolAlign::getAllConformerBestRMSToRef(*mol, *mol, params);
    REQUIRE(toRef.size() == 9);
    CHECK(MolAlign::getAllConformerBestRMSToRef(*shared, *shared, params) ==
          toRef);
    CHECK(MolAlign::getAllConformerBestRMSToRef(rdshared, rdshared, params) ==
          toRef);
  }

  // all of them are aligned to the first
  auto rdaligned = toRDMol(*shared);
  MolAlign::alignMolConformers(*shared);
  MolAlign::alignMolConformers(rdaligned);
  CHECK(conformersOf(rdaligned) == conformersOf(*shared));
  CHECK(conformersOf(rdaligned) != conformersOf(rdshared));
}

TEST_CASE("Threads align to one shared const RDMol", "[threads]") {
  const auto mol = parse("[O-]C(=O)c1ccccc1");
  const auto rdmol = toRDMol(*mol);
  const auto align = [&rdmol](int numThreads) {
    RDMol probe(rdmol);
    MolAlign::BestAlignmentParams params;
    params.numThreads = numThreads;
    std::vector<double> res{MolAlign::getBestRMS(probe, rdmol, params, 2, 4),
                            MolAlign::CalcRMS(rdmol, rdmol, 7, 4)};
    for (const auto rms : MolAlign::getAllConformerBestRMS(rdmol, params)) {
      res.push_back(rms);
    }
    for (const auto rms :
         MolAlign::getAllConformerBestRMSToRef(probe, rdmol, params)) {
      res.push_back(rms);
    }
    return res;
  };
  std::vector<std::vector<double>> results(4);
  std::vector<std::thread> threads;
  for (std::size_t i = 0; i < results.size(); ++i) {
    threads.emplace_back(
        [&align, &results, i] { results[i] = align(1 + i % 2); });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == align(1));
  }
}
