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

#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/V2/SmilesWrite.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/utils.h>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace RDKit;

namespace {

using CX = SmilesWrite::CXSmilesFields;

//! CXSMILES that together hold every extension the writer writes but joint
//! ring atoms. CXSMILES with joint ring atoms, \c ~ bonds, or dummy atoms
//! labeled star_e and the like parse to query atoms or bonds, which the writer
//! rejects, so the inputs here have none.
const std::vector<std::string> &cxSmiles() {
  static const std::vector<std::string> smiles = {
      "C[C@H](F)Cl |a:1|",
      "C[C@H](F)Cl.C[C@@H](F)Br.CC.O |&1:1,o1:5|",
      "C[C@H](O)[C@H](F)[C@@H](C)F |o2:1,5,&1:3,SgD:4:atom_data:foo::::|",
      "C/C=C/C[C@H](O)[C@@H](C)F |a:6,o2:4,r,SgD:5:data_pt:4.5::::|",
      "OCC(C)O |Sg:n:1,2::ht:::|",
      "CNCCOC |Sg:n:1,2::ht,Sg:any:3,4::hh|",
      "CCCC* |$;;;;_AP1$,Sg:n:2:2&#44;6-7:ht|",
      "CCCC |atomProp:3.molAttchpt.1,Sg:n:2:2&#44;6-7:ht:::|",
      "[CH] |(-1.2375,2.1509,),^5:0|",
      "[Fe]N([O])[O] |^1:2,3,C:1.0|",
      "CN |$_AV:val1;val2$,atomProp:0.p2.v2:1.p1.v1|",
      "*O |$_R2;$,atomProp:1.pdbName. OXT|",
      "*C |$Pol_p;$|",
      "COC1=NNC(*)=C1 |$;;;;;;AEL_p;$,LN:1:1.3|",
      "CNCC |LN:1:1.3|",
      "CC(F)Cl |(-1.3,0,;0,0,;0.75,1.3,;0.75,-1.3,),wU:1.2|",
      "CC=CC |(0,0,;1,0,;2,0,;3,0,),w:1.0|",
      "Cc1cccc(Cl)c1-c1c(C)cccc1I |wU:7.6,&1:7|",
      "C1CC(C)C=1c1c(CC)cccc1[C@H](F)Cl |wU:4.3,&1:4,13|",
      "[Fe]OC |C:1.0|",
      "C->[Fe]<-N",
      "CC1O[H]O=C(C)C1 |H:4.3|",
      "C[Fe] |Z:0|",
      "C1=CCCCC1 |ctu:0|",
      "CC(C)=CC |c:2|",
      "CC=C(C)C |t:1|",
      "C([C@@H](C1CC1)C1CCC1)[C@@H](C1CCCCC1)C1=CC=CC=C1 "
      "|o1:1,&1:9,c:21,23,t:19|",
      "C1CCC/C=C/CCCCC1",
      "[CH3:3][CH2:1][OH:2]",
  };
  return smiles;
}

//! CXSMILES whose polymer groups have crossing bonds, which
//! skearnes/rdkit#107 reads past the output order for in a fragment.
const std::vector<std::string> &crossingBondSmiles() {
  static const std::vector<std::string> smiles = {
      "CC(C)CC(C)C |Sg:n:1,2,3,4::ht:0,4:5,2|",
  };
  return smiles;
}

std::string testDataPath(const std::string &relative) {
  return std::string(std::getenv("RDBASE")) + "/Code/GraphMol/" + relative;
}

//! The atropisomer molfiles, and molfiles that hold substance groups and their
//! hierarchy, enhanced stereo, atom values, and wavy, dative, and zero-order
//! bonds.
std::vector<std::string> molFilePaths() {
  std::vector<std::string> paths;
  const auto atropisomers = testDataPath("FileParsers/test_data/atropisomers");
  for (const auto &entry : std::filesystem::directory_iterator(atropisomers)) {
    const auto name = entry.path().filename().string();
    if (entry.path().extension() == ".sdf" &&
        name.find("expected") == std::string::npos) {
      paths.push_back(entry.path().string());
    }
  }
  std::ranges::sort(paths);
  for (const char *relative : {
           "test_data/sgroups_copolymer.mol",
           "FileParsers/test_data/testSubstanceGroupsSample_V2000.mol",
           "FileParsers/test_data/two_centers_and.mol",
           "FileParsers/test_data/github1034.1.mol",
           "FileParsers/test_data/H3BNH3.mol",
           "FileParsers/test_data/AtomProps2.mol",
           "FileParsers/test_data/bondorder9.mol",
       }) {
    paths.push_back(testDataPath(relative));
  }
  return paths;
}

struct Input {
  std::unique_ptr<RWMol> mol;
  //! Whether MolFragmentToCXSmiles may write it; see crossingBondSmiles.
  bool fragments = true;
};

//! The molecules the comparisons with v1 write: the corpus and benchmark sets,
//! a quarter of them with 2D coordinates and some with hydrogens added, and
//! the CXSMILES and molfiles above.
const std::vector<Input> &inputs() {
  static const std::vector<Input> result = [] {
    std::vector<std::string> smiles = v2::test::corpus();
    for (const auto &labeled : v2::test::benchSmiles()) {
      smiles.push_back(labeled.smiles);
    }
    std::vector<Input> res;
    for (size_t idx = 0; idx < smiles.size(); ++idx) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smiles[idx]));
      if (!mol) {
        continue;
      }
      if (idx % 5 == 0) {
        MolOps::addHs(*mol);
      }
      if (idx % 4 == 0) {
        RDDepict::compute2DCoords(*mol);
      }
      res.push_back({std::move(mol)});
    }
    for (const auto &smi : cxSmiles()) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smi));
      REQUIRE(mol);
      res.push_back({std::move(mol)});
    }
    for (const auto &smi : crossingBondSmiles()) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smi));
      REQUIRE(mol);
      res.push_back({std::move(mol), false});
    }
    for (const auto &path : molFilePaths()) {
      // some atropisomer files hold molecules that do not kekulize
      std::unique_ptr<RWMol> mol;
      try {
        mol.reset(MolFileToMol(path));
      } catch (const MolSanitizeException &) {
      }
      if (mol) {
        res.push_back({std::move(mol)});
      }
    }
    return res;
  }();
  return result;
}

std::string join(const std::vector<unsigned int> &values) {
  std::ostringstream out;
  for (auto value : values) {
    out << value << ",";
  }
  return out.str();
}

//! v1's output order, which MolFragmentToCXSmiles stores on the molecule.
std::string v1Order(const ROMol &mol) {
  std::vector<unsigned int> atoms;
  std::vector<unsigned int> bonds;
  mol.getPropIfPresent(common_properties::_smilesAtomOutputOrder, atoms);
  mol.getPropIfPresent(common_properties::_smilesBondOutputOrder, bonds);
  return "|" + join(atoms) + "|" + join(bonds);
}

std::string v2Order(const v2::SmilesOutputOrder &order) {
  return "|" + join(order.atoms) + "|" + join(order.bonds);
}

//! The function's result, or the text of the exception it throws. A failed
//! check gives only its kind, since its text can name the variable checked.
template <class F>
std::string resultOrError(F &&f) {
  try {
    return f();
  } catch (const Invar::Invariant &) {
    return "invariant violation";
  } catch (const std::exception &e) {
    return std::string("exception: ") + e.what();
  }
}

//! SmilesWriteParams with one field per bit of \c mask flipped from its
//! default.
SmilesWriteParams paramsFor(unsigned int mask, int rootedAtAtom) {
  SmilesWriteParams params;
  params.doIsomericSmiles = !(mask & 1);
  params.doKekule = mask & 2;
  params.canonical = !(mask & 4);
  params.cleanStereo = !(mask & 8);
  params.allBondsExplicit = mask & 16;
  params.allHsExplicit = mask & 32;
  params.doRandom = mask & 64;
  params.includeDativeBonds = !(mask & 128);
  params.ignoreAtomMapNumbers = mask & 256;
  params.rootedAtAtom = rootedAtAtom;
  return params;
}

const std::vector<std::uint32_t> &fieldFlags() {
  static const std::vector<std::uint32_t> flags = {
      CX::CX_NONE,
      CX::CX_ATOM_LABELS,
      CX::CX_MOLFILE_VALUES,
      CX::CX_COORDS,
      CX::CX_RADICALS,
      CX::CX_ATOM_PROPS,
      CX::CX_LINKNODES,
      CX::CX_ENHANCEDSTEREO,
      CX::CX_SGROUPS,
      CX::CX_POLYMER,
      CX::CX_BOND_CFG,
      CX::CX_BOND_ATROPISOMER,
      CX::CX_COORDINATE_BONDS,
      CX::CX_HYDROGEN_BONDS,
      CX::CX_ZERO_BONDS,
      CX::CX_JOINT_RING_ATOMS,
      CX::CX_ALL_BUT_COORDS,
      CX::CX_ALL,
  };
  return flags;
}

//! Compares v2's MolToCXSmiles with v1's on a copy of \c input.
void checkMolToCXSmiles(const ROMol &input, const v2::RDMol &rdmol,
                        const SmilesWriteParams &params, std::uint32_t flags,
                        RestoreBondDirOption restoreBondDirs) {
  RWMol mol(input);
  getRandomGenerator(42);
  const auto expected = resultOrError(
      [&] { return MolToCXSmiles(mol, params, flags, restoreBondDirs); });
  getRandomGenerator(42);
  const auto actual = resultOrError(
      [&] { return v2::MolToCXSmiles(rdmol, params, flags, restoreBondDirs); });
  CHECK(actual == expected);
}

}  // namespace

TEST_CASE("MolToCXSmiles matches v1 for each field") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const auto &input : inputs()) {
    const v2::RDMol rdmol = v2::toRDMol(*input.mol);
    CAPTURE(MolToCXSmiles(*input.mol));
    for (const auto flags : fieldFlags()) {
      for (const bool restore : {false, true}) {
        CAPTURE(flags, restore);
        checkMolToCXSmiles(
            *input.mol, rdmol, {}, flags,
            restore ? RestoreBondDirOptionTrue : RestoreBondDirOptionClear);
      }
    }
  }
}

TEST_CASE("MolToCXSmiles matches v1 for each write parameter") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (size_t molIdx = 0; molIdx < inputs().size(); ++molIdx) {
    const auto &input = *inputs()[molIdx].mol;
    const v2::RDMol rdmol = v2::toRDMol(input);
    std::vector<unsigned int> masks{0};
    for (unsigned int bit = 0; bit < 9; ++bit) {
      masks.push_back(1u << bit);
    }
    masks.push_back((molIdx * 37) % 512);
    masks.push_back((molIdx * 37 + 101) % 512);
    std::vector<int> roots{-1};
    if (input.getNumAtoms()) {
      roots.push_back(static_cast<int>(input.getNumAtoms()) - 1);
    }
    CAPTURE(MolToCXSmiles(input));
    for (const auto mask : masks) {
      for (const auto rootedAtAtom : roots) {
        CAPTURE(mask, rootedAtAtom);
        checkMolToCXSmiles(input, rdmol, paramsFor(mask, rootedAtAtom),
                           CX::CX_ALL, RestoreBondDirOptionClear);
      }
    }
  }
}

TEST_CASE("MolFragmentToCXSmiles matches v1") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const auto &inputEntry : inputs()) {
    if (!inputEntry.fragments) {
      continue;
    }
    const auto &input = *inputEntry.mol;
    const auto numAtoms = input.getNumAtoms();
    if (!numAtoms) {
      continue;
    }
    const v2::RDMol rdmol = v2::toRDMol(input);
    std::vector<std::string> atomSymbols;
    std::vector<std::string> bondSymbols;
    for (const auto atom : input.atoms()) {
      atomSymbols.push_back("[" + atom->getSymbol() + "]");
    }
    for (const auto bond : input.bonds()) {
      bondSymbols.push_back(bond->getBondType() == Bond::DOUBLE ? "=" : "~");
    }
    std::vector<int> evenBonds;
    for (const auto bond : input.bonds()) {
      if (bond->getIdx() % 2 == 0) {
        evenBonds.push_back(bond->getIdx());
      }
    }
    CAPTURE(MolToCXSmiles(input));
    // every atom, the even atoms, and all but the first atom
    for (unsigned int subset = 0; subset < 3; ++subset) {
      std::vector<int> atoms;
      for (unsigned int i = 0; i < numAtoms; ++i) {
        if (subset == 0 || (subset == 1 && i % 2 == 0) || (subset == 2 && i)) {
          atoms.push_back(i);
        }
      }
      if (atoms.empty()) {
        continue;
      }
      for (unsigned int variant = 0; variant < 8; ++variant) {
        CAPTURE(subset, variant);
        const auto params = paramsFor((variant & 4) ? 2 | 4 : 0, -1);
        const auto *bonds = (variant & 1) ? &evenBonds : nullptr;
        const auto *atomSyms = (variant & 2) ? &atomSymbols : nullptr;
        const auto *bondSyms = (variant & 2) ? &bondSymbols : nullptr;
        RWMol mol(input);
        const auto expected = resultOrError([&] {
          return MolFragmentToCXSmiles(mol, params, atoms, bonds, atomSyms,
                                       bondSyms) +
                 v1Order(mol);
        });
        v2::SmilesOutputOrder order;
        const auto actual = resultOrError([&] {
          return v2::MolFragmentToCXSmiles(rdmol, params, atoms, bonds,
                                           atomSyms, bondSyms, &order) +
                 v2Order(order);
        });
        CHECK(actual == expected);
      }
    }
  }
}

TEST_CASE("Atom properties of several types") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(SmilesToMol("CC(=O)N"));
  REQUIRE(input);
  input->getAtomWithIdx(0)->setProp("count", 7);
  input->getAtomWithIdx(0)->setProp("label", std::string("a;b:c"));
  input->getAtomWithIdx(1)->setProp("weight", 1.5);
  input->getAtomWithIdx(1)->setProp("flag", true);
  input->getAtomWithIdx(1)->setProp("size", 3u);
  input->getAtomWithIdx(2)->setProp("_private", 1);
  input->getAtomWithIdx(2)->setProp("computed", 2, true);
  input->getAtomWithIdx(3)->setProp("label", std::string("n"));
  const v2::RDMol rdmol = v2::toRDMol(*input);
  const auto expected = MolToCXSmiles(*input);
  CHECK(expected.find("atomProp:") != std::string::npos);
  CHECK(expected.find("_private") == std::string::npos);
  CHECK(expected.find("computed") == std::string::npos);
  CHECK(v2::MolToCXSmiles(rdmol) == expected);
  const auto flags = CX::CX_ATOM_PROPS;
  CHECK(v2::MolToCXSmiles(rdmol, SmilesWriteParams(), flags) ==
        MolToCXSmiles(*input, SmilesWriteParams(), flags));
}

TEST_CASE("Joint ring atoms") {
  UseLegacyStereoPerceptionFixture stereo(false);
  // the atoms' ring IDs, which the CXSMILES parser sets along with a ring
  // query
  std::unique_ptr<RWMol> input(SmilesToMol("CCCCC1CC1"));
  REQUIRE(input);
  JointRingIds first;
  first.joint = {0};
  JointRingIds second;
  second.joint = {0, 1};
  second.excluded = {2};
  input->getAtomWithIdx(0)->setProp(common_properties::_CXJointRingIDs, first);
  input->getAtomWithIdx(3)->setProp(common_properties::_CXJointRingIDs, second);
  const v2::RDMol rdmol = v2::toRDMol(*input);
  const auto flags = CX::CX_JOINT_RING_ATOMS;
  const auto expected = MolToCXSmiles(*input, SmilesWriteParams(), flags);
  CHECK(expected.find("jr:") != std::string::npos);
  CHECK(v2::MolToCXSmiles(rdmol, SmilesWriteParams(), flags) == expected);
  CHECK(v2::MolToCXSmiles(rdmol) == MolToCXSmiles(*input));
}

TEST_CASE("Unsanitized input and rings that are not SSSR") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const char *smiles :
       {"C1CC2CCC1C2", "c1ccc2ccccc2c1", "C[C@H]1CC[C@@H](C)CC1",
        "C1CC(C)C=1c1c(CC)cccc1[C@H](F)Cl |wU:4.3,&1:4,13|",
        "C12C3C4C1C5C2C3C45"}) {
    SmilesParserParams parserParams;
    parserParams.sanitize = false;
    std::unique_ptr<RWMol> unsanitized(SmilesToMol(smiles, parserParams));
    REQUIRE(unsanitized);
    std::unique_ptr<RWMol> fastRings(new RWMol(*unsanitized));
    MolOps::fastFindRings(*fastRings);
    for (const auto *input : {unsanitized.get(), fastRings.get()}) {
      CAPTURE(smiles, input == fastRings.get());
      const v2::RDMol rdmol = v2::toRDMol(*input);
      for (const auto flags : {CX::CX_ALL, CX::CX_BOND_ATROPISOMER}) {
        checkMolToCXSmiles(*input, rdmol, {}, flags, RestoreBondDirOptionClear);
      }
      RWMol mol(*input);
      const std::vector<int> atoms{0, 1, 2, 3};
      const auto expected =
          resultOrError([&] { return MolFragmentToCXSmiles(mol, {}, atoms); });
      CHECK(resultOrError([&] {
              return v2::MolFragmentToCXSmiles(rdmol, {}, atoms);
            }) == expected);
    }
  }
}

TEST_CASE("Writing CXSMILES leaves the input unchanged") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(
      SmilesToMol("C[C@H](F)Cl.C[C@@H](F)Br.CC.O.[CH3:3]/C=C/F "
                  "|&1:1,o1:5,atomProp:0.p.v,SgD:2:data:x::::|"));
  REQUIRE(input);
  RDDepict::compute2DCoords(*input);
  v2::RDMol rdmol = v2::toRDMol(*input);
  rdmol.setIsStereochemDone(false);
  const auto before = MolToCXSmiles(v2::toRWMol(rdmol));
  const auto propsBefore = rdmol.getPropList(true, true);
  std::vector<int> dirsBefore;
  for (std::uint32_t bondIdx = 0; bondIdx < rdmol.getNumBonds(); ++bondIdx) {
    dirsBefore.push_back(static_cast<int>(rdmol.getBond(bondIdx).getBondDir()));
  }
  SmilesWriteParams params;
  params.doKekule = true;
  v2::MolToCXSmiles(rdmol, params);
  v2::MolToCXSmiles(rdmol, params, CX::CX_ALL, RestoreBondDirOptionTrue);
  v2::MolFragmentToCXSmiles(rdmol, params, {0, 1, 2, 3, 13, 14});
  CHECK(MolToCXSmiles(v2::toRWMol(rdmol)) == before);
  CHECK(rdmol.getPropList(true, true) == propsBefore);
  CHECK_FALSE(rdmol.getIsStereochemDone());
  for (std::uint32_t bondIdx = 0; bondIdx < rdmol.getNumBonds(); ++bondIdx) {
    CHECK(static_cast<int>(rdmol.getBond(bondIdx).getBondDir()) ==
          dirsBefore[bondIdx]);
  }
}

TEST_CASE("Query atoms and bonds raise in the CXSMILES writer") {
  using Catch::Matchers::Message;
  std::unique_ptr<RWMol> input(SmilesToMol("CCO"));
  REQUIRE(input);
  SECTION("atom") {
    v2::RDMol rdmol = v2::toRDMol(*input);
    auto query = std::make_unique<v2::RDMol::QUERYATOM_QUERY>();
    query->setDescription("AtomAtomicNum");
    rdmol.setAtomQuery(1, std::move(query));
    const auto message =
        Message("v2's SMILES writer does not support query atoms");
    CHECK_THROWS_MATCHES(v2::MolToCXSmiles(rdmol), ValueErrorException,
                         message);
    CHECK_THROWS_MATCHES(v2::MolFragmentToCXSmiles(rdmol, {}, {0, 1}),
                         ValueErrorException, message);
  }
  SECTION("bond") {
    v2::RDMol rdmol = v2::toRDMol(*input);
    auto query = std::make_unique<v2::RDMol::QUERYBOND_QUERY>();
    query->setDescription("BondOrder");
    rdmol.setBondQuery(0, std::move(query));
    const auto message =
        Message("v2's SMILES writer does not support query bonds");
    CHECK_THROWS_MATCHES(v2::MolToCXSmiles(rdmol), ValueErrorException,
                         message);
    CHECK_THROWS_MATCHES(v2::MolFragmentToCXSmiles(rdmol, {}, {1, 2}),
                         ValueErrorException, message);
  }
}
