//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Compares v2's stereo perception with v1's non-legacy perception.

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
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

using namespace RDKit;
using RDKit::Chirality::StereoInfo;
using RDKit::v2::RDMol;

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
    std::vector<std::string> smiles = v2::test::corpus();
    for (const auto &labeled : v2::test::benchSmiles()) {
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

//! Describes what stereo perception reads and sets: chiral tags, bond types,
//! directions, and stereo, the atom and bond properties, the stereo groups,
//! the ring type, and whether perception is done.
std::vector<std::string> describe(const ROMol &mol) {
  std::vector<std::string> res;
  for (const auto atom : mol.atoms()) {
    std::ostringstream out;
    out << "atom " << atom->getIdx() << ": chiral "
        << static_cast<int>(atom->getChiralTag()) << describeProps(*atom);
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
  UNSCOPED_INFO("v1 error: " << expected.error);
  UNSCOPED_INFO("v2 error: " << actual.error);
  for (const auto &[name, v1Lines, v2Lines] :
       {std::tuple{"result", &expected.result, &actual.result},
        std::tuple{"state", &expected.state, &actual.state}}) {
    const auto size = std::max(v1Lines->size(), v2Lines->size());
    for (size_t i = 0; i < size; ++i) {
      const std::string v1Line = i < v1Lines->size() ? (*v1Lines)[i] : "";
      const std::string v2Line = i < v2Lines->size() ? (*v2Lines)[i] : "";
      if (v1Line != v2Line) {
        UNSCOPED_INFO(name << " v1: " << v1Line);
        UNSCOPED_INFO(name << " v2: " << v2Line);
        break;
      }
    }
  }
}

//! Runs \c v1Op on a v1 copy of \c mol and \c v2Op on an RDMol, both converted
//! from it, and checks that they return and leave the same.
/*!
  The v1 copy comes from the RDMol, so both start from what conversion keeps.
  \c prepare edits the RDMol first.
*/
template <class V1Op, class V2Op, class Prepare>
bool sameOutcome(const ROMol &mol, V1Op v1Op, V2Op v2Op, Prepare prepare) {
  RDMol rdmol = v2::toRDMol(mol);
  prepare(rdmol);
  RWMol v1Mol = v2::toRWMol(rdmol);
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
    actual.state = describe(v2::toRWMol(rdmol));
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
    v2::MolOps::fastFindRings(mol);
  }
}

//! Clears the stereo on every double bond, keeping the bond directions.
void clearDoubleBondStereo(RDMol &mol) {
  RWMol v1Mol = v2::toRWMol(mol);
  for (const auto bond : v1Mol.bonds()) {
    if (bond->getBondType() == Bond::DOUBLE) {
      bond->setStereo(Bond::STEREONONE);
      bond->getStereoAtoms().clear();
    }
  }
  mol = v2::toRDMol(v1Mol);
}
}  // namespace

TEST_CASE("findPotentialStereo matches v1") {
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
          return v2::Chirality::findPotentialStereo(m, cleanIt, flagPossible);
        },
        [&](RDMol &m) { setRings(m, rings); }));
  }
}

TEST_CASE(
    "findPotentialStereo on a const RDMol matches v1 and changes nothing") {
  const auto rings = GENERATE(Rings::AsConverted, Rings::None, Rings::Fast);
  const bool flagPossible = GENERATE(true, false);
  CAPTURE(static_cast<int>(rings), flagPossible);
  unsigned int idx = 0;
  for (const auto &mol : testMolecules()) {
    CAPTURE(idx++);
    RDMol rdmol = v2::toRDMol(*mol);
    setRings(rdmol, rings);
    if (rdmol.needsUpdatePropertyCache()) {
      rdmol.updatePropertyCache(false);
    }
    RWMol v1Mol = v2::toRWMol(rdmol);
    const auto before = describe(v1Mol);

    const RDMol &constMol = rdmol;
    const auto actual =
        v2::Chirality::findPotentialStereo(constMol, false, flagPossible);
    const auto expected =
        Chirality::findPotentialStereo(v1Mol, false, flagPossible);
    CHECK(describe(actual) == describe(expected));
    CHECK(describe(v2::toRWMol(rdmol)) == before);
  }
}

TEST_CASE(
    "findPotentialStereo on a const RDMol reads its rings if symmetrized") {
  std::unique_ptr<RWMol> mol(
      SmilesToMol("C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F"));
  REQUIRE(mol);
  RDMol rdmol = v2::toRDMol(*mol);
  v2::MolOps::symmetrizeSSSR(rdmol);
  const auto before = describe(v2::toRWMol(rdmol));
  const RDMol &constMol = rdmol;
  const auto actual = v2::Chirality::findPotentialStereo(constMol);
  CHECK(describe(actual) ==
        describe(Chirality::findPotentialStereo(
            static_cast<const ROMol &>(v2::toRWMol(rdmol)))));
  CHECK(describe(v2::toRWMol(rdmol)) == before);
}

TEST_CASE("findPotentialStereo on a const RDMol needs its property cache") {
  std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)Cl"));
  REQUIRE(mol);
  RDMol stale = v2::toRDMol(*mol);
  stale.getAtom(1).clearPropertyCache();
  const RDMol &rdmol = stale;
  REQUIRE(rdmol.needsUpdatePropertyCache());
  CHECK_THROWS_MATCHES(
      v2::Chirality::findPotentialStereo(rdmol), ValueErrorException,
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
    auto ringless = v2::toRDMol(*mol);
    ringless.getRingInfo().reset();
    const RDMol &constMol = ringless;
    const auto expected = v2::Chirality::findPotentialStereo(constMol);

    constexpr unsigned int numThreads = 4;
    std::vector<std::vector<StereoInfo>> results(numThreads);
    std::vector<std::thread> threads;
    for (unsigned int i = 0; i < numThreads; ++i) {
      threads.emplace_back([&constMol, &results, i] {
        results[i] = v2::Chirality::findPotentialStereo(constMol);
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

TEST_CASE("assignStereochemistry matches v1") {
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
          v2::MolOps::assignStereochemistry(m, cleanIt, true, flagPossible);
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
  // tells which perception v2 ran.
  for (const char *smiles : {"C[C@H]1CC[C@@H](C)CC1",
                             "C[C@H]1CC2(CC[C@@H](C)CC2)C[C@@H]1F", "CC=S=O"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    RDMol rdmol = v2::toRDMol(*mol);
    RWMol nonLegacy = v2::toRWMol(rdmol);
    RWMol legacyMol = v2::toRWMol(rdmol);
    {
      UseLegacyStereoPerceptionFixture legacy(false);
      MolOps::assignStereochemistry(nonLegacy, true, true, true);
    }
    UseLegacyStereoPerceptionFixture legacy(true);
    MolOps::assignStereochemistry(legacyMol, true, true, true);
    v2::MolOps::assignStereochemistry(rdmol, true, true, true);
    CHECK(describe(v2::toRWMol(rdmol)) == describe(nonLegacy));
    CHECK(describe(legacyMol) != describe(nonLegacy));
  }
}

TEST_CASE("assignStereochemistry runs once unless forced") {
  UseLegacyStereoPerceptionFixture legacy(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("C/C=C/C"));
  REQUIRE(mol);
  RDMol rdmol = v2::toRDMol(*mol);
  clearDoubleBondStereo(rdmol);
  auto stereo = [&rdmol] {
    return v2::toRWMol(rdmol).getBondWithIdx(1)->getStereo();
  };
  REQUIRE(stereo() == Bond::STEREONONE);

  rdmol.setIsStereochemDone(true);
  v2::MolOps::assignStereochemistry(rdmol);
  CHECK(stereo() == Bond::STEREONONE);

  v2::MolOps::assignStereochemistry(rdmol, false, true);
  CHECK(stereo() != Bond::STEREONONE);
  CHECK(rdmol.getIsStereochemDone());

  clearDoubleBondStereo(rdmol);
  rdmol.setIsStereochemDone(false);
  v2::MolOps::assignStereochemistry(rdmol);
  CHECK(stereo() != Bond::STEREONONE);
  CHECK(rdmol.getIsStereochemDone());
}

TEST_CASE("setBondStereoFromDirections matches v1") {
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
          v2::MolOps::setBondStereoFromDirections(m);
          return std::vector<StereoInfo>{};
        },
        clearDoubleBondStereo));
  }
}

TEST_CASE("findPotentialStereo with cleanIt clears stereo a bond cannot have") {
  // v1 and v2 share the body, so comparing them cannot catch a change to it.
  // A double bond in a six-membered ring is no stereo bond.
  std::unique_ptr<RWMol> mol(SmilesToMol("C1=CCCCC1"));
  REQUIRE(mol);
  mol->getBondWithIdx(0)->setStereo(Bond::STEREOANY);
  const bool cleanIt = GENERATE(false, true);
  CAPTURE(cleanIt);
  const auto expected = cleanIt ? Bond::STEREONONE : Bond::STEREOANY;

  RWMol v1Mol(*mol);
  Chirality::findPotentialStereo(v1Mol, cleanIt);
  CHECK(v1Mol.getBondWithIdx(0)->getStereo() == expected);

  RDMol rdmol = v2::toRDMol(*mol);
  v2::Chirality::findPotentialStereo(rdmol, cleanIt);
  CHECK(v2::toRWMol(rdmol).getBondWithIdx(0)->getStereo() == expected);
}

TEST_CASE("Bond handles read the stereo atoms v1's bonds hold") {
  for (const auto &smiles : {"F/C=C/Cl", "F/C=C(/Br)Cl", "CC=CC"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    const RDMol rdmol = v2::toRDMol(*mol);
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
  const RDMol rdmol = v2::toRDMol(*mol);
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
  RDMol rdmol = v2::toRDMol(*mol);
  v2::MolOps::symmetrizeSSSR(rdmol);
  const RDMol &constMol = rdmol;
  RDMol editable = v2::toRDMol(*mol);
  CHECK(v2::Chirality::findPotentialStereo(constMol, false).size() == 1);
  CHECK(v2::Chirality::findPotentialStereo(editable, false).size() == 1);
  for (const bool flagPossible : {true, false}) {
    CAPTURE(flagPossible);
    CHECK(v2::Chirality::findPotentialStereo(constMol, false, flagPossible) ==
          v2::Chirality::findPotentialStereo(editable, false, flagPossible));
  }
  CHECK_THROWS_MATCHES(
      v2::Chirality::findPotentialStereo(constMol, true), ValueErrorException,
      Catch::Matchers::MessageMatches(
          Catch::Matchers::ContainsSubstring("pass a non-const one")));
}
