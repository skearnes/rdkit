//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Compares RDMol's stereo perception with ROMol's non-legacy perception.

#include <catch2/catch_all.hpp>

#include <GraphMol/Chirality.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

using namespace RDKit;
using RDKit::Chirality::StereoInfo;

namespace {
//! Stereo cases beside the corpus: ring stereo, cis and trans, stereo
//! groups, non-tetrahedral centers, bridgeheads, and double bonds to S and P.
const std::vector<std::string> &stereoExamples() {
  static const std::vector<std::string> examples{
      "C[C@H]1CC[C@@H](C)CC1",
      "C[C@H]1CC[C@H](C)CC1",
      "C[C@H]1CC[C@H]2CC[C@@H](C)C[C@H]2C1",
      "C1CC/C=C/CCC1",
      "C[C@H](C)C",
      "F/C=C(/F)F",
      "CC(F)Cl",
      "CC=CC",
      "CC(F)C(F)C",
      "C[C@H](O)[C@@H](O)[C@H](C)O",
      "CC(C)=NC",
      "F[Pt@SP1](Cl)(F)Cl",
      "F[S@TB1](F)(F)(F)F",
      "C[C@H](F)[C@@H](C)Cl |o1:1,&2:3|",
      "C[C@H](C)[C@@H](C)Cl |o1:1,3|",
      "[CH3:1][C@H](F)[CH3:2]",
      "C12C3C4C1C5C2C3C45",
      "C[C@H]1C[C@@H](C)C[C@H](C)C1",
      "C/C(F)=C/Cl",
      "C/C=C/C",
      "O[C@@H]1[C@@H](O)[C@H](O)[C@H]1O",
      "[C@H]1(O)[C@H](O)[C@@H](O)[C@H](O)1",
      "C[C@H]1CC[C@@H](C)C[C@H]1C",
      "C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F",
      "CC(C)=CC |c:2|",
      "CC=C(C)C |t:1|",
      "C/C(/C)=C/C",
      "F[Si@TH1](F)(Cl)Cl",
      "CC=S=O",
      "FC(Cl)=S(C)=O",
      "FC(Cl)=C=C(C)Br",
      "FC(Cl)=P(C)=O",
      "ClC(F)=P(=O)C",
      "CCC(O)=P(=O)C",
      "C1CN2CCC1CC2",
      "CC12CCN(CC1)C2",
      "C[C@]12CC[C@H](C1)C2(C)C",
      "CC1=CC2=C(C=C1)N1CN(C2)C2=C(C1)C=C(C)C=C2",
      "C[C@@H]1CC[C@@]2(C)CC[C@H]1C2",
  };
  return examples;
}

//! A molblock with a double bond drawn crossed.
const char *crossedDoubleBond = R"MOL(
  RDKit          2D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  3
  3  4  1  0
M  END
)MOL";

//! A molblock with a wavy bond to a hydrogen on a double bond.
const char *wavyHydrogen = R"MOL(
  RDKit          2D

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    2.2500    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  0
  3  4  1  0
  2  5  1  4
M  END
)MOL";

//! A stereocenter with a wavy bond, which clearSingleBondDirFlags records as
//! the bond's _UnknownStereo.
std::unique_ptr<RWMol> wavyStereocenter() {
  std::unique_ptr<RWMol> mol(SmilesToMol("C(C)(F)(Cl)Br"));
  mol->getBondWithIdx(0)->setBondDir(Bond::UNKNOWN);
  MolOps::clearSingleBondDirFlags(*mol);
  return mol;
}

//! A carbon between two dummy atoms that differ only in their labels.
std::unique_ptr<RWMol> labeledDummies() {
  std::unique_ptr<RWMol> mol(SmilesToMol("CC(C)(F)Cl"));
  for (const auto &[atomIdx, label] :
       {std::pair{0u, "R1"}, std::pair{2u, "R2"}}) {
    auto atom = mol->getAtomWithIdx(atomIdx);
    atom->setAtomicNum(0);
    atom->setNoImplicit(true);
    atom->setProp(common_properties::dummyLabel, std::string(label));
  }
  mol->updatePropertyCache(false);
  return mol;
}

std::string atropisomerDirectory() {
  return std::string(std::getenv("RDBASE")) +
         "/Code/GraphMol/FileParsers/test_data/atropisomers";
}

//! The atropisomer test molecules with their conformers, from the molfiles
//! and CXSMILES files, each also with its molfile wedges applied, and that
//! copy again with its conformer marked 3D if it was 2D and 2D if it was 3D.
std::vector<std::unique_ptr<RWMol>> atropisomerMolecules() {
  std::vector<std::filesystem::path> paths;
  for (const auto &entry :
       std::filesystem::directory_iterator(atropisomerDirectory())) {
    const auto name = entry.path().filename().string();
    if ((entry.path().extension() == ".sdf" &&
         name.find("expected") == std::string::npos) ||
        entry.path().extension() == ".cxsmi") {
      paths.push_back(entry.path());
    }
  }
  std::ranges::sort(paths);
  std::vector<std::unique_ptr<RWMol>> mols;
  for (const auto &path : paths) {
    // Some files hold molecules that do not kekulize; those are left out.
    std::unique_ptr<RWMol> mol;
    try {
      if (path.extension() == ".sdf") {
        SDMolSupplier supplier(path.string());
        std::unique_ptr<ROMol> read(supplier.next());
        if (read) {
          mol = std::make_unique<RWMol>(*read);
        }
      } else {
        std::ifstream in(path);
        std::string smiles;
        std::getline(in, smiles);
        mol.reset(SmilesToMol(smiles));
      }
    } catch (const MolSanitizeException &) {
    }
    if (!mol) {
      continue;
    }
    auto wedged = std::make_unique<RWMol>(*mol);
    Chirality::reapplyMolBlockWedging(*wedged);
    if (wedged->getNumConformers()) {
      auto flipped = std::make_unique<RWMol>(*wedged);
      auto &conf = flipped->getConformer();
      conf.set3D(!conf.is3D());
      mols.push_back(std::move(flipped));
    }
    mols.push_back(std::move(mol));
    mols.push_back(std::move(wedged));
  }
  return mols;
}

//! The corpus, the benchmark sets, and the stereo examples, each parsed with
//! and without sanitization, then the molblocks, the labeled dummies, the
//! wavy stereocenter, and the atropisomer test molecules.
const std::vector<std::unique_ptr<RWMol>> &testMolecules() {
  static const auto mols = [] {
    std::vector<std::string> smiles = test::corpus();
    for (const auto &labeled : test::benchSmiles()) {
      smiles.push_back(labeled.smiles);
    }
    std::ranges::copy(stereoExamples(), std::back_inserter(smiles));
    std::vector<std::unique_ptr<RWMol>> res;
    for (const auto &text : smiles) {
      for (const bool sanitize : {true, false}) {
        SmilesParserParams params;
        params.sanitize = sanitize;
        params.removeHs = sanitize;
        std::unique_ptr<RWMol> mol;
        try {
          mol.reset(SmilesToMol(text, params));
        } catch (const std::exception &) {
        }
        if (mol) {
          res.push_back(std::move(mol));
        }
      }
    }
    for (const char *molBlock : {crossedDoubleBond, wavyHydrogen}) {
      res.emplace_back(MolBlockToMol(molBlock));
    }
    res.push_back(labeledDummies());
    res.push_back(wavyStereocenter());
    for (auto &mol : atropisomerMolecules()) {
      res.push_back(std::move(mol));
    }
    return res;
  }();
  return mols;
}

//! The object's properties, computed and private ones included, sorted.
std::string describeProps(const RDProps &props) {
  auto keys = props.getPropList(true, true);
  std::ranges::sort(keys);
  std::ostringstream out;
  for (const auto &key : keys) {
    if (key == detail::computedPropName) {
      continue;
    }
    std::string value;
    try {
      props.getProp(key, value);
    } catch (const std::exception &) {
      value = "(not printable)";
    }
    out << " " << key << "=" << value;
  }
  return out.str();
}

//! Describes what stereo perception reads and sets: chiral tags, hydrogens,
//! bond types, directions, and stereo, the atom and bond properties, the stereo
//! groups, the ring type, and whether perception is done.
std::vector<std::string> describe(const ROMol &mol) {
  std::vector<std::string> res;
  for (const auto atom : mol.atoms()) {
    std::ostringstream out;
    out << "atom " << atom->getIdx() << ": chiral "
        << static_cast<int>(atom->getChiralTag()) << " hydrogens "
        << (atom->needsUpdatePropertyCache()
                ? std::string("not computed")
                : std::to_string(atom->getTotalNumHs()))
        << describeProps(*atom);
    res.push_back(out.str());
  }
  for (const auto bond : mol.bonds()) {
    std::ostringstream out;
    out << "bond " << bond->getIdx() << ": type "
        << static_cast<int>(bond->getBondType()) << " dir "
        << static_cast<int>(bond->getBondDir()) << " stereo "
        << static_cast<int>(bond->getStereo()) << " stereo atoms";
    for (const auto atomIdx : bond->getStereoAtoms()) {
      out << " " << atomIdx;
    }
    out << describeProps(*bond);
    res.push_back(out.str());
  }
  for (const auto &group : mol.getStereoGroups()) {
    std::ostringstream out;
    out << "stereo group: type " << static_cast<int>(group.getGroupType())
        << " read " << group.getReadId() << " write " << group.getWriteId()
        << " atoms";
    for (const auto atom : group.getAtoms()) {
      out << " " << atom->getIdx();
    }
    out << " bonds";
    for (const auto bond : group.getBonds()) {
      out << " " << bond->getIdx();
    }
    res.push_back(out.str());
  }
  const auto rings = mol.getRingInfo();
  res.push_back("rings: " + std::to_string(rings->isInitialized()) + " type " +
                std::to_string(static_cast<int>(rings->getRingType())));
  res.push_back("done: " + std::to_string(mol.hasProp(
                               common_properties::_StereochemDone)));
  return res;
}

std::vector<std::string> describe(const std::vector<StereoInfo> &infos) {
  std::vector<std::string> res;
  for (const auto &info : infos) {
    std::ostringstream out;
    out << info.type << " " << info.specified << " on " << info.centeredOn
        << " descriptor " << static_cast<int>(info.descriptor)
        << " permutation " << info.permutation << " controlling";
    for (const auto atomIdx : info.controllingAtoms) {
      out << " " << atomIdx;
    }
    res.push_back(out.str());
  }
  return res;
}

//! What an operation returned, the molecule it left, or what it raised.
struct Outcome {
  std::vector<std::string> result;
  std::vector<std::string> state;
  std::string error;
  bool operator==(const Outcome &) const = default;
};

void explainDifference(const Outcome &expected, const Outcome &actual) {
  UNSCOPED_INFO("ROMol error: " << expected.error);
  UNSCOPED_INFO("RDMol error: " << actual.error);
  for (const auto &[name, v1Lines, v2Lines] :
       {std::tuple{"result", &expected.result, &actual.result},
        std::tuple{"state", &expected.state, &actual.state}}) {
    const auto size = std::max(v1Lines->size(), v2Lines->size());
    for (size_t i = 0; i < size; ++i) {
      const std::string v1Line = i < v1Lines->size() ? (*v1Lines)[i] : "";
      const std::string v2Line = i < v2Lines->size() ? (*v2Lines)[i] : "";
      if (v1Line != v2Line) {
        UNSCOPED_INFO(name << " ROMol: " << v1Line);
        UNSCOPED_INFO(name << " RDMol: " << v2Line);
        break;
      }
    }
  }
}

//! Runs \c v1Op on an ROMol copy of \c mol and \c v2Op on an RDMol, both
//! converted from it, and checks that they return and leave the same.
/*!
  The v1 copy comes from the RDMol, so both start from what conversion keeps.
  \c prepare edits the RDMol first.
*/
template <class V1Op, class V2Op, class Prepare>
bool sameOutcome(const ROMol &mol, V1Op v1Op, V2Op v2Op, Prepare prepare) {
  RDMol rdmol = toRDMol(mol);
  prepare(rdmol);
  RWMol v1Mol = toRWMol(rdmol);
  Outcome expected;
  try {
    expected.result = describe(v1Op(v1Mol));
    expected.state = describe(v1Mol);
  } catch (const std::exception &e) {
    expected.error = e.what();
  }
  Outcome actual;
  try {
    actual.result = describe(v2Op(rdmol));
    actual.state = describe(toRWMol(rdmol));
  } catch (const std::exception &e) {
    actual.error = e.what();
  }
  if (actual == expected) {
    return true;
  }
  try {
    UNSCOPED_INFO("molecule: " << MolToCXSmiles(mol));
  } catch (const std::exception &) {
  }
  explainDifference(expected, actual);
  return false;
}

template <class V1Op, class V2Op>
bool sameOutcome(const ROMol &mol, V1Op v1Op, V2Op v2Op) {
  return sameOutcome(mol, v1Op, v2Op, [](RDMol &) {});
}

//! The ring information a comparison starts from: what toRDMol converted,
//! none, or the rings fastFindRings finds.
enum class Rings {
  AsConverted,
  None,
  Fast
};

void setRings(RDMol &mol, Rings rings) {
  if (rings == Rings::AsConverted) {
    return;
  }
  mol.getRingInfo().reset();
  if (rings == Rings::Fast) {
    MolOps::fastFindRings(mol);
  }
}

//! Clears the stereo on every double bond, keeping the bond directions.
void clearDoubleBondStereo(RDMol &mol) {
  RWMol v1Mol = toRWMol(mol);
  for (const auto bond : v1Mol.bonds()) {
    if (bond->getBondType() == Bond::DOUBLE) {
      bond->setStereo(Bond::STEREONONE);
      bond->getStereoAtoms().clear();
    }
  }
  mol = toRDMol(v1Mol);
}
}  // namespace

TEST_CASE("findPotentialStereo matches ROMol") {
  const bool cleanIt = GENERATE(false, true);
  const bool flagPossible = GENERATE(false, true);
  const auto rings = GENERATE(Rings::AsConverted, Rings::None, Rings::Fast);
  CAPTURE(cleanIt, flagPossible, static_cast<int>(rings));
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    CHECK(sameOutcome(
        *mol,
        [&](RWMol &m) {
          return Chirality::findPotentialStereo(m, cleanIt, flagPossible);
        },
        [&](RDMol &m) {
          return Chirality::findPotentialStereo(m, cleanIt, flagPossible);
        },
        [&](RDMol &m) { setRings(m, rings); }));
  }
}

TEST_CASE(
    "findPotentialStereo on a const RDMol matches ROMol and changes nothing") {
  const auto rings = GENERATE(Rings::AsConverted, Rings::None, Rings::Fast);
  const bool flagPossible = GENERATE(true, false);
  CAPTURE(static_cast<int>(rings), flagPossible);
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    RDMol rdmol = toRDMol(*mol);
    setRings(rdmol, rings);
    if (rdmol.needsUpdatePropertyCache()) {
      rdmol.updatePropertyCache(false);
    }
    RWMol v1Mol = toRWMol(rdmol);
    const auto before = describe(v1Mol);

    const RDMol &constMol = rdmol;
    const auto actual =
        Chirality::findPotentialStereo(constMol, false, flagPossible);
    const auto expected =
        Chirality::findPotentialStereo(v1Mol, false, flagPossible);
    CHECK(describe(actual) == describe(expected));
    CHECK(describe(toRWMol(rdmol)) == before);
  }
}

TEST_CASE(
    "findPotentialStereo on a const RDMol reads its rings if symmetrized") {
  std::unique_ptr<RWMol> mol(
      SmilesToMol("C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  MolOps::symmetrizeSSSR(rdmol);
  const auto before = describe(toRWMol(rdmol));
  const RDMol &constMol = rdmol;
  const auto actual = Chirality::findPotentialStereo(constMol);
  CHECK(describe(actual) == describe(Chirality::findPotentialStereo(
                                static_cast<const ROMol &>(toRWMol(rdmol)))));
  CHECK(describe(toRWMol(rdmol)) == before);
}

TEST_CASE("findPotentialStereo on a const RDMol needs its property cache") {
  std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)Cl"));
  REQUIRE(mol);
  RDMol stale = toRDMol(*mol);
  stale.getAtom(1).clearPropertyCache();
  const RDMol &rdmol = stale;
  REQUIRE(rdmol.needsUpdatePropertyCache());
  CHECK_THROWS_MATCHES(
      Chirality::findPotentialStereo(rdmol), ValueErrorException,
      Catch::Matchers::MessageMatches(
          Catch::Matchers::ContainsSubstring("call updatePropertyCache")));
}

TEST_CASE("findPotentialStereo on one const RDMol on several threads",
          "[threads]") {
  for (const char *smiles :
       {"C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F", "C[C@]12CC[C@H](C1)C2(C)C",
        "C[C@H]1C[C@@H](C)C[C@H](C)C1"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    auto ringless = toRDMol(*mol);
    ringless.getRingInfo().reset();
    const RDMol &constMol = ringless;
    const auto expected = Chirality::findPotentialStereo(constMol);

    constexpr unsigned int numThreads = 4;
    std::vector<std::vector<StereoInfo>> results(numThreads);
    std::vector<std::thread> threads;
    for (unsigned int i = 0; i < numThreads; ++i) {
      threads.emplace_back([&constMol, &results, i] {
        results[i] = Chirality::findPotentialStereo(constMol);
      });
    }
    for (auto &thread : threads) {
      thread.join();
    }
    for (const auto &result : results) {
      CHECK(result == expected);
    }
    CHECK_FALSE(constMol.getRingInfo().isInitialized());
  }
}

TEST_CASE("assignStereochemistry matches ROMol") {
  UseLegacyStereoPerceptionFixture legacy(false);
  const bool cleanIt = GENERATE(false, true);
  const bool flagPossible = GENERATE(false, true);
  const auto rings = GENERATE(Rings::AsConverted, Rings::None, Rings::Fast);
  CAPTURE(cleanIt, flagPossible, static_cast<int>(rings));
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    CHECK(sameOutcome(
        *mol,
        [&](RWMol &m) {
          MolOps::assignStereochemistry(m, cleanIt, true, flagPossible);
          return std::vector<StereoInfo>{};
        },
        [&](RDMol &m) {
          MolOps::assignStereochemistry(m, cleanIt, true, flagPossible);
          return std::vector<StereoInfo>{};
        },
        [&](RDMol &m) {
          setRings(m, rings);
          clearDoubleBondStereo(m);
        }));
  }
}

TEST_CASE("assignStereochemistry ignores the legacy switch") {
  // Legacy perception leaves each of these differently, so the last check
  // tells which perception RDMol ran.
  for (const char *smiles : {"C[C@H]1CC[C@@H](C)CC1",
                             "C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F", "CC=S=O"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    RDMol rdmol = toRDMol(*mol);
    RWMol nonLegacy = toRWMol(rdmol);
    RWMol legacyMol = toRWMol(rdmol);
    {
      UseLegacyStereoPerceptionFixture legacy(false);
      MolOps::assignStereochemistry(nonLegacy, true, true, true);
    }
    UseLegacyStereoPerceptionFixture legacy(true);
    MolOps::assignStereochemistry(legacyMol, true, true, true);
    MolOps::assignStereochemistry(rdmol, true, true, true);
    CHECK(describe(toRWMol(rdmol)) == describe(nonLegacy));
    CHECK(describe(legacyMol) != describe(nonLegacy));
  }
}

TEST_CASE("assignStereochemistry runs once unless forced") {
  UseLegacyStereoPerceptionFixture legacy(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("C/C=C/C"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  clearDoubleBondStereo(rdmol);
  auto stereo = [&rdmol] {
    return toRWMol(rdmol).getBondWithIdx(1)->getStereo();
  };
  REQUIRE(stereo() == Bond::STEREONONE);

  rdmol.setIsStereochemDone(true);
  MolOps::assignStereochemistry(rdmol);
  CHECK(stereo() == Bond::STEREONONE);

  MolOps::assignStereochemistry(rdmol, false, true);
  CHECK(stereo() != Bond::STEREONONE);
  CHECK(rdmol.getIsStereochemDone());

  clearDoubleBondStereo(rdmol);
  rdmol.setIsStereochemDone(false);
  MolOps::assignStereochemistry(rdmol);
  CHECK(stereo() != Bond::STEREONONE);
  CHECK(rdmol.getIsStereochemDone());
}

TEST_CASE("setBondStereoFromDirections matches ROMol") {
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    CHECK(sameOutcome(
        *mol,
        [](RWMol &m) {
          MolOps::setBondStereoFromDirections(m);
          return std::vector<StereoInfo>{};
        },
        [](RDMol &m) {
          MolOps::setBondStereoFromDirections(m);
          return std::vector<StereoInfo>{};
        },
        clearDoubleBondStereo));
  }
}

TEST_CASE("findPotentialStereo with cleanIt clears stereo a bond cannot have") {
  // ROMol and RDMol share the body, so comparing them cannot catch a change to
  // it. A double bond in a six-membered ring is no stereo bond.
  std::unique_ptr<RWMol> mol(SmilesToMol("C1=CCCCC1"));
  REQUIRE(mol);
  mol->getBondWithIdx(0)->setStereo(Bond::STEREOANY);
  const bool cleanIt = GENERATE(false, true);
  CAPTURE(cleanIt);
  const auto expected = cleanIt ? Bond::STEREONONE : Bond::STEREOANY;

  RWMol v1Mol(*mol);
  Chirality::findPotentialStereo(v1Mol, cleanIt);
  CHECK(v1Mol.getBondWithIdx(0)->getStereo() == expected);

  RDMol rdmol = toRDMol(*mol);
  Chirality::findPotentialStereo(rdmol, cleanIt);
  CHECK(toRWMol(rdmol).getBondWithIdx(0)->getStereo() == expected);
}

TEST_CASE("Bond handles read the stereo atoms ROMol's bonds hold") {
  for (const auto &smiles : {"F/C=C/Cl", "F/C=C(/Br)Cl", "CC=CC"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    const RDMol rdmol = toRDMol(*mol);
    for (const auto *bond : mol->bonds()) {
      const auto atoms = Shared::BondHandle<const RDMol>(rdmol, bond->getIdx())
                             .getStereoAtoms();
      const auto &expected = bond->getStereoAtoms();
      CHECK(atoms.size() == expected.size());
      CHECK(atoms.empty() == expected.empty());
      CHECK(std::ranges::equal(atoms, expected));
      CHECK(INT_VECT(atoms) == expected);
    }
  }
  std::unique_ptr<RWMol> mol(SmilesToMol("F/C=C/Cl"));
  REQUIRE(mol);
  REQUIRE(mol->getBondWithIdx(1)->getStereoAtoms() == INT_VECT{0, 3});
  const RDMol rdmol = toRDMol(*mol);
  const auto atoms =
      Shared::BondHandle<const RDMol>(rdmol, 1u).getStereoAtoms();
  CHECK(atoms[0] == 0);
  CHECK(atoms[1] == 3);
  CHECK_THROWS_AS(atoms[2], Invar::Invariant);
  CHECK(Shared::BondHandle<const RDMol>(rdmol, 0u).getStereoAtoms().empty());
}

TEST_CASE("findPotentialStereo's arguments mean the same for a const RDMol") {
  // C2 is a possible stereo center with no stereo specified, which only
  // flagPossible reports.
  std::unique_ptr<RWMol> mol(SmilesToMol("CC(F)Cl"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  MolOps::symmetrizeSSSR(rdmol);
  const RDMol &constMol = rdmol;
  RDMol editable = toRDMol(*mol);
  CHECK(Chirality::findPotentialStereo(constMol, false).size() == 1);
  CHECK(Chirality::findPotentialStereo(editable, false).size() == 1);
  for (const bool flagPossible : {true, false}) {
    CAPTURE(flagPossible);
    CHECK(Chirality::findPotentialStereo(constMol, false, flagPossible) ==
          Chirality::findPotentialStereo(editable, false, flagPossible));
  }
  CHECK_THROWS_MATCHES(
      Chirality::findPotentialStereo(constMol, true), ValueErrorException,
      Catch::Matchers::MessageMatches(
          Catch::Matchers::ContainsSubstring("pass a non-const one")));
}

namespace {
void clearBondStereo(ROMol &mol) {
  for (const auto bond : mol.bonds()) {
    bond->setStereo(Bond::STEREONONE);
  }
}
void clearBondStereo(RDMol &mol) {
  for (unsigned int idx = 0; idx < mol.getNumBonds(); ++idx) {
    mol.getBond(idx).setStereo(BondEnums::BondStereo::STEREONONE);
  }
}

//! Runs the same operation on an ROMol and an RDMol, as sameOutcome does, and
//! also checks that a failed PRECONDITION leaves both molecules the same.
template <class Op, class Prepare>
bool sameChange(const ROMol &mol, Op op, Prepare prepare) {
  auto recordError = [&op](std::string &error) {
    return [&op, &error](auto &m) {
      try {
        op(m);
      } catch (const Invar::Invariant &e) {
        error = e.what();
        // detectAtropisomerChirality goes through ROMol's bonds by address, so
        // which it reached before the error varies.
        clearBondStereo(m);
      }
      return std::vector<StereoInfo>{};
    };
  };
  std::string v1Error;
  std::string v2Error;
  return sameOutcome(mol, recordError(v1Error), recordError(v2Error),
                     prepare) &&
         v1Error == v2Error;
}

template <class Op>
bool sameChange(const ROMol &mol, Op op) {
  return sameChange(mol, op, [](RDMol &) {});
}

//! Where addRandomConformer puts atoms: on the points of a small lattice, where
//! bonds overlap and line up, or anywhere in a box.
enum class Placement {
  Lattice,
  Box
};

//! Adds a conformer with random positions, flat unless \c is3D.
void addRandomConformer(RWMol &mol, std::mt19937 &random, unsigned int id,
                        bool is3D, Placement placement) {
  auto coordinate = [&random, placement] {
    return placement == Placement::Lattice
               ? static_cast<double>(random() % 4)
               : static_cast<double>(random() % 4000) / 1000.0;
  };
  auto conf = std::make_unique<Conformer>(mol.getNumAtoms());
  conf->setId(id);
  conf->set3D(is3D);
  for (unsigned int idx = 0; idx < mol.getNumAtoms(); ++idx) {
    const double x = coordinate();
    const double y = coordinate();
    conf->setAtomPos(idx, RDGeom::Point3D(x, y, is3D ? coordinate() : 0.0));
  }
  mol.addConformer(conf.release());
}

//! Gives most single bonds a random wedge, a wavy direction, or none.
void directRandomly(RWMol &mol, std::mt19937 &random) {
  static const std::vector<Bond::BondDir> directions{
      Bond::BEGINWEDGE, Bond::BEGINDASH, Bond::UNKNOWN, Bond::NONE, Bond::NONE};
  for (const auto bond : mol.bonds()) {
    if (bond->getBondType() == Bond::SINGLE) {
      bond->setBondDir(directions[random() % directions.size()]);
    }
  }
}

//! The test molecules without their own conformers, each with random bond
//! directions and two conformers of random positions, with IDs 3 and 7.
std::vector<std::unique_ptr<RWMol>> placedMolecules(bool is3D,
                                                    Placement placement) {
  std::mt19937 random(0xf00d);
  std::vector<std::unique_ptr<RWMol>> res;
  for (const auto &mol : testMolecules()) {
    auto placed = std::make_unique<RWMol>(*mol);
    placed->clearConformers();
    directRandomly(*placed, random);
    for (const unsigned int id : {3u, 7u}) {
      addRandomConformer(*placed, random, id, is3D, placement);
    }
    res.push_back(std::move(placed));
  }
  return res;
}

//! A center with three to six different neighbors in random order, each at a
//! corner of an octahedron or a trigonal bipyramid or slightly off it.
std::unique_ptr<RWMol> randomCoordinationCenter(std::mt19937 &random) {
  using Corner = std::array<double, 3>;
  static const double side = std::sqrt(3.0) / 2;
  static const std::vector<Corner> octahedron{
      {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
  static const std::vector<Corner> bipyramid{
      {0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {-0.5, side, 0}, {-0.5, -side, 0}};
  static const std::vector<int> centers{6, 15, 16, 34, 45, 78};
  static const std::vector<int> neighbors{9, 17, 35, 53, 6, 7};

  auto corners = random() % 2 ? octahedron : bipyramid;
  for (size_t idx = corners.size() - 1; idx > 0; --idx) {
    std::swap(corners[idx], corners[random() % (idx + 1)]);
  }
  const size_t count = 3 + random() % (corners.size() - 2);
  auto mol = std::make_unique<RWMol>();
  auto addAtom = [&mol](int atomicNum) {
    Atom atom(atomicNum);
    atom.setNoImplicit(true);
    return mol->addAtom(&atom);
  };
  const unsigned int center = addAtom(centers[random() % centers.size()]);
  auto conf = std::make_unique<Conformer>(count + 1);
  conf->set3D(true);
  for (size_t idx = 0; idx < count; ++idx) {
    const auto neighbor = addAtom(neighbors[idx]);
    mol->addBond(center, neighbor, Bond::SINGLE);
    auto jitter = [&random] {
      return static_cast<double>(random() % 200) / 1000.0 - 0.1;
    };
    const auto &[x, y, z] = corners[idx];
    conf->setAtomPos(neighbor,
                     RDGeom::Point3D(x + jitter(), y + jitter(), z + jitter()));
  }
  mol->addConformer(conf.release());
  if (random() % 4 == 0) {
    directRandomly(*mol, random);
  }
  mol->updatePropertyCache(false);
  return mol;
}

bool isAtropisomer(const BondData &bond) {
  return bond.getStereo() == BondEnums::BondStereo::STEREOATROPCW ||
         bond.getStereo() == BondEnums::BondStereo::STEREOATROPCCW;
}

//! Adds the chiral tags of the atoms of \c mol to \c tags.
void addChiralTags(const RDMol &mol, std::set<Atom::ChiralType> &tags) {
  for (unsigned int idx = 0; idx < mol.getNumAtoms(); ++idx) {
    tags.insert(mol.getAtom(idx).getChiralTag());
  }
}
void addChiralTags(const ROMol &, std::set<Atom::ChiralType> &) {}
}  // namespace

TEST_CASE("assignChiralTypesFromBondDirs matches ROMol") {
  RDLog::LogStateSetter quiet;
  const auto placement = GENERATE(Placement::Lattice, Placement::Box);
  const bool replaceExistingTags = GENERATE(false, true);
  const int confId = GENERATE(-1, 7);
  CAPTURE(static_cast<int>(placement), replaceExistingTags, confId);
  std::set<Atom::ChiralType> tags;
  unsigned int idx = 0;
  for (const auto &mol : placedMolecules(false, placement)) {
    CAPTURE(idx++);
    CHECK(sameChange(*mol, [&](auto &m) {
      MolOps::assignChiralTypesFromBondDirs(m, confId, replaceExistingTags);
      addChiralTags(m, tags);
    }));
  }
  CHECK(tags.contains(Atom::CHI_TETRAHEDRAL_CW));
  CHECK(tags.contains(Atom::CHI_TETRAHEDRAL_CCW));
}

TEST_CASE("assignChiralTypesFrom3D matches ROMol") {
  RDLog::LogStateSetter quiet;
  const auto placement = GENERATE(Placement::Lattice, Placement::Box);
  const bool replaceExistingTags = GENERATE(false, true);
  const int confId = GENERATE(-1, 7);
  CAPTURE(static_cast<int>(placement), replaceExistingTags, confId);
  unsigned int idx = 0;
  for (const auto &mol : placedMolecules(true, placement)) {
    CAPTURE(idx++);
    CHECK(sameChange(*mol, [=](auto &m) {
      MolOps::assignChiralTypesFrom3D(m, confId, replaceExistingTags);
    }));
  }
}

TEST_CASE("assignStereochemistryFrom3D matches ROMol") {
  UseLegacyStereoPerceptionFixture legacy(false);
  RDLog::LogStateSetter quiet;
  const bool replaceExistingTags = GENERATE(false, true);
  CAPTURE(replaceExistingTags);
  unsigned int idx = 0;
  for (const auto &mol : placedMolecules(true, Placement::Box)) {
    CAPTURE(idx++);
    CHECK(sameChange(*mol, [=](auto &m) {
      MolOps::assignStereochemistryFrom3D(m, 7, replaceExistingTags);
    }));
  }
}

TEST_CASE("Stereo from 3D matches ROMol for every kind of center") {
  UseLegacyStereoPerceptionFixture legacy(false);
  const bool allowNontetrahedral = GENERATE(true, false);
  AllowNontetrahedralChiralityFixture nontetrahedral(allowNontetrahedral);
  CAPTURE(allowNontetrahedral);
  std::mt19937 random(0xf00d);
  std::set<Atom::ChiralType> tags;
  for (unsigned int idx = 0; idx < 2000; ++idx) {
    CAPTURE(idx);
    const auto mol = randomCoordinationCenter(random);
    CHECK(
        sameChange(*mol, [](auto &m) { MolOps::assignChiralTypesFrom3D(m); }));
    CHECK(sameChange(*mol, [&tags](auto &m) {
      MolOps::assignChiralTypesFrom3D(m);
      addChiralTags(m, tags);
    }));
    CHECK(sameChange(*mol,
                     [](auto &m) { MolOps::assignStereochemistryFrom3D(m); }));
  }
  CHECK(tags.contains(Atom::CHI_TETRAHEDRAL_CW));
  CHECK(tags.contains(Atom::CHI_TETRAHEDRAL_CCW));
  for (const auto tag : {Atom::CHI_SQUAREPLANAR, Atom::CHI_TRIGONALBIPYRAMIDAL,
                         Atom::CHI_OCTAHEDRAL}) {
    CHECK(tags.contains(tag) == allowNontetrahedral);
  }
}

TEST_CASE("Stereo from coordinates matches ROMol on the test molecules") {
  // The atropisomer molecules have conformers, and most others none.
  UseLegacyStereoPerceptionFixture legacy(false);
  RDLog::LogStateSetter quiet;
  const bool replaceExistingTags = GENERATE(false, true);
  CAPTURE(replaceExistingTags);
  unsigned int idx = 0;
  unsigned int numAtropisomers = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    CHECK(sameChange(*mol, [=](auto &m) {
      MolOps::assignChiralTypesFromBondDirs(m, -1, replaceExistingTags);
    }));
    CHECK(sameChange(*mol, [=](auto &m) {
      MolOps::assignChiralTypesFrom3D(m, -1, replaceExistingTags);
    }));
    CHECK(sameChange(*mol, [=](auto &m) {
      MolOps::assignStereochemistryFrom3D(m, -1, replaceExistingTags);
    }));
    RDMol rdmol = toRDMol(*mol);
    for (unsigned int bond = 0; bond < rdmol.getNumBonds(); ++bond) {
      if (isAtropisomer(rdmol.getBond(bond))) {
        rdmol.getBond(bond).setStereo(BondEnums::BondStereo::STEREONONE);
      }
    }
    MolOps::assignChiralTypesFromBondDirs(rdmol, -1, replaceExistingTags);
    for (unsigned int bond = 0; bond < rdmol.getNumBonds(); ++bond) {
      numAtropisomers += isAtropisomer(rdmol.getBond(bond));
    }
  }
  CHECK(numAtropisomers > 0);
}

TEST_CASE("setDoubleBondNeighborDirections from a conformer matches ROMol") {
  const auto placement = GENERATE(Placement::Lattice, Placement::Box);
  const int confId = GENERATE(-1, 7);
  CAPTURE(static_cast<int>(placement), confId);
  unsigned int idx = 0;
  for (const auto &mol : placedMolecules(false, placement)) {
    CAPTURE(idx++);
    CHECK(sameOutcome(
        *mol,
        [=](RWMol &m) {
          MolOps::setDoubleBondNeighborDirections(m, &m.getConformer(confId));
          return std::vector<StereoInfo>{};
        },
        [=](RDMol &m) {
          MolOps::setDoubleBondNeighborDirections(m, confId);
          return std::vector<StereoInfo>{};
        },
        clearDoubleBondStereo));
  }
}

TEST_CASE("assignChiralTypesFromMolParity matches ROMol") {
  const bool replaceExistingTags = GENERATE(false, true);
  CAPTURE(replaceExistingTags);
  std::mt19937 random(0xf00d);
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    RWMol marked(*mol);
    for (const auto atom : marked.atoms()) {
      if (const int parity = random() % 5; parity < 4) {
        atom->setProp(common_properties::molParity, parity);
      }
    }
    CHECK(sameChange(marked, [=](auto &m) {
      MolOps::assignChiralTypesFromMolParity(m, replaceExistingTags);
    }));
  }
}

TEST_CASE("removeStereochemistry matches ROMol") {
  std::mt19937 random(0xf00d);
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    RWMol wedged(*mol);
    directRandomly(wedged, random);
    MolOps::clearSingleBondDirFlags(wedged);
    directRandomly(wedged, random);
    CHECK(
        sameChange(wedged, [](auto &m) { MolOps::removeStereochemistry(m); }));
  }
}

TEST_CASE("Stereo from coordinates asks for a conformer that exists") {
  RDMol mol = toRDMol(*placedMolecules(true, Placement::Box).front());
  CHECK_THROWS_AS(MolOps::assignChiralTypesFromBondDirs(mol, 5),
                  ConformerException);
  CHECK_THROWS_AS(MolOps::assignChiralTypesFrom3D(mol, 5), ConformerException);
  CHECK_THROWS_AS(MolOps::assignStereochemistryFrom3D(mol, 5),
                  ConformerException);
  CHECK_THROWS_AS(MolOps::setDoubleBondNeighborDirections(mol, 5),
                  ConformerException);
}
