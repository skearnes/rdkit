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

#include <GraphMol/Conformer.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/FileParsers/MolWriters.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace RDKit;

namespace {

//! CXSMILES with the mol block features that the corpus lacks: enhanced
//! stereo, data and polymer groups, attachment points, link nodes, wavy,
//! dative, hydrogen, and zero-order bonds, radicals, isotopes, atom maps and
//! values, R groups, and double bonds in rings and at chain ends.
const std::vector<std::string> &cxSmiles() {
  static const std::vector<std::string> smiles = {
      "C[C@H](F)Cl.C[C@@H](F)Br.CC.O |&1:1,o1:5|",
      "C[C@H](O)[C@H](F)[C@@H](C)F |o2:1,5,&1:3,SgD:4:atom_data:foo::::|",
      "OCC(C)O |Sg:n:1,2::ht:::|",
      "CNCCOC |Sg:n:1,2::ht,Sg:any:3,4::hh|",
      "CCCC* |$;;;;_AP1$,Sg:n:2:2&#44;6-7:ht|",
      "COC1=NNC(*)=C1 |$;;;;;;AEL_p;$,LN:1:1.3|",
      "CNCC |LN:1:1.3|",
      "CC(F)Cl |(-1.3,0,;0,0,;0.75,1.3,;0.75,-1.3,),wU:1.2|",
      "CC=CC |(0,0,;1,0,;2,0,;3,0,),w:1.0|",
      "Cc1cccc(Cl)c1-c1c(C)cccc1I |wU:7.6,&1:7|",
      "[Fe]OC |C:1.0|",
      "C->[Fe]<-N",
      "CC1O[H]O=C(C)C1 |H:4.3|",
      "C[Fe] |Z:0|",
      "[CH] |^5:0|",
      "[Fe]N([O])[O] |^1:2,3|",
      "CN |$_AV:val1;val2$|",
      "*O |$_R2;$|",
      "[13CH3][2H]",
      "[1*]C[2*]",
      "[CH3:3][CH2:1][OH:2]",
      "C1CCC/C=C/CCCCC1",
      "C=CC/C=C/C",
      "[Na+].[Cl-]",
      "[CH2]",
      "[NH4+].[O-2]",
  };
  return smiles;
}

//! Queries that a mol block has fields for, such as atom lists and ring bonds,
//! and ones that only SMARTS can hold. CXSMARTS labels give the atoms that mol
//! files name A, AH, Q, QH, X, XH, M, and MH.
const std::vector<std::string> &querySmarts() {
  static const std::vector<std::string> smarts = {
      "[C,N]~[#6,#7,#8]",
      "[!C;!N]-[!#6]",
      "[!#1]-[!#6;!#1]-[*]",
      "[F,Cl,Br,I]-[!F;!Cl]",
      "[C,c]=[#16,#17;D2]",
      "[N;H2,H1]-[C&D2]-[CH3]",
      "[$(CO)]-[!$(C=O):3]",
      "[13C]-[13]-[#7+]-[+]",
      "[#6&+1]-[#8&-]-[#6&13]",
      "C-,=C-,:C=,:C-,=,:C-,#C",
      "C@C!@C-;@C=;!@C-,=;@C",
      "C@;-,=C!@;-,:C",
      "C!-C~C!~CC",
      "C#C$C:C->[Cu]",
      "c1ccccc1-[a]-[A]",
      "[C@H](F)(Cl)-[#6]",
      "C/C=C/[C,N]",
      "*-*-*-* |$Q_e;QH_p;AH_p;star_e$|",
      "*-*-*-*-* |$X_p;XH_p;M_p;MH_p;A_e$|",
      "[#6]-* |$;_AP1$|",
  };
  return smarts;
}

std::string testDataPath(const std::string &relative) {
  return std::string(std::getenv("RDBASE")) + "/Code/GraphMol/" + relative;
}

//! The mol files of FileParsers/test_data and sgroup_test_data, and the
//! atropisomer files.
std::vector<std::string> molFilePaths() {
  std::vector<std::string> paths;
  for (const char *relative :
       {"FileParsers/test_data", "FileParsers/sgroup_test_data",
        "FileParsers/test_data/atropisomers"}) {
    for (const auto &entry :
         std::filesystem::directory_iterator(testDataPath(relative))) {
      const auto extension = entry.path().extension();
      const auto name = entry.path().filename().string();
      if (extension == ".mol" ||
          (extension == ".sdf" && name.find("expected") == std::string::npos &&
           std::string(relative).ends_with("atropisomers"))) {
        paths.push_back(entry.path().string());
      }
    }
  }
  std::ranges::sort(paths);
  return paths;
}

//! Gives the molecule's conformer z coordinates and marks it 3D.
void make3D(ROMol &mol) {
  auto &conf = mol.getConformer();
  for (unsigned int atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    auto pos = conf.getAtomPos(atomIdx);
    pos.z = 0.5 * static_cast<double>(atomIdx % 3) - 0.5;
    conf.setAtomPos(atomIdx, pos);
  }
  conf.set3D(true);
}

//! The molecules the comparisons with ROMol write: the corpus and benchmark
//! sets, some with hydrogens added, a quarter with 2D coordinates and some with
//! 3D, and the CXSMILES, queries, and mol files above, each with an RDMol copy.
const std::vector<std::pair<std::unique_ptr<RWMol>, RDMol>> &inputs() {
  static const auto result = [] {
    std::vector<std::unique_ptr<RWMol>> mols;
    std::vector<std::string> smiles = test::corpus();
    for (const auto &labeled : test::benchSmiles()) {
      smiles.push_back(labeled.smiles);
    }
    for (size_t idx = 0; idx < smiles.size(); ++idx) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smiles[idx]));
      if (!mol) {
        continue;
      }
      if (idx % 5 == 0) {
        MolOps::addHs(*mol);
      }
      if (idx % 4 == 0 || idx % 7 == 3) {
        RDDepict::compute2DCoords(*mol);
      }
      if (idx % 7 == 3) {
        make3D(*mol);
      }
      mols.push_back(std::move(mol));
    }
    for (const auto &smi : cxSmiles()) {
      std::unique_ptr<RWMol> mol(SmilesToMol(smi));
      REQUIRE(mol);
      if (!mol->getNumConformers()) {
        RDDepict::compute2DCoords(*mol);
      }
      mols.push_back(std::move(mol));
    }
    for (const auto &smarts : querySmarts()) {
      std::unique_ptr<RWMol> mol(SmartsToMol(smarts));
      REQUIRE(mol);
      RDDepict::compute2DCoords(*mol);
      mols.push_back(std::move(mol));
    }
    for (const auto &path : molFilePaths()) {
      std::unique_ptr<RWMol> mol;
      try {
        mol.reset(MolFileToMol(path));
      } catch (const std::exception &) {
      }
      if (mol) {
        mols.push_back(std::move(mol));
      }
    }
    std::vector<std::pair<std::unique_ptr<RWMol>, RDMol>> res;
    for (auto &mol : mols) {
      auto rdmol = toRDMol(*mol);
      res.emplace_back(std::move(mol), std::move(rdmol));
    }
    return res;
  }();
  return result;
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

//! MolWriterParams with one field per bit of \c mask changed from its
//! default.
MolWriterParams paramsFor(unsigned int mask) {
  MolWriterParams params;
  params.includeStereo = !(mask & 1);
  params.kekulize = !(mask & 2);
  params.forceV3000 = mask & 4;
  params.precision = (mask & 8) ? 3 : 6;
  return params;
}

constexpr unsigned int numParamMasks = 16;

const std::string noCoordinates =
    "exception: RDMol's mol block writer cannot compute coordinates: the "
    "molecule needs a conformer, or includeStereo false";

//! Compares an RDMol writer with ROMol's over the inputs for each
//! MolWriterParams field. Where ROMol would compute coordinates, RDMol throws
//! instead.
template <class V1, class V2>
void checkWriter(V1 &&v1Writer, V2 &&v2Writer) {
  UseLegacyStereoPerceptionFixture stereo(false);
  unsigned int written = 0;
  for (const auto &[mol, rdmol] : inputs()) {
    for (unsigned int mask = 0; mask < numParamMasks; ++mask) {
      const auto params = paramsFor(mask);
      CAPTURE(MolToSmiles(*mol), mask);
      const auto actual =
          resultOrError([&] { return v2Writer(rdmol, params); });
      if (params.includeStereo && !mol->getNumConformers()) {
        CHECK(actual == noCoordinates);
        continue;
      }
      const auto expected =
          resultOrError([&] { return v1Writer(*mol, params); });
      CHECK(actual == expected);
      if (!expected.starts_with("exception: ")) {
        ++written;
      }
    }
  }
  CHECK(written > 5000);
}

}  // namespace

TEST_CASE("MolToMolBlock matches ROMol for each write parameter") {
  checkWriter(
      [](const ROMol &mol, const MolWriterParams &params) {
        return MolToMolBlock(mol, params);
      },
      [](const RDMol &mol, const MolWriterParams &params) {
        return MolToMolBlock(mol, params);
      });
}

TEST_CASE("MolToV2KMolBlock matches ROMol for each write parameter") {
  checkWriter(
      [](const ROMol &mol, const MolWriterParams &params) {
        return MolToV2KMolBlock(mol, params);
      },
      [](const RDMol &mol, const MolWriterParams &params) {
        return MolToV2KMolBlock(mol, params);
      });
}

TEST_CASE("MolToV3KMolBlock matches ROMol for each write parameter") {
  checkWriter(
      [](const ROMol &mol, const MolWriterParams &params) {
        return MolToV3KMolBlock(mol, params);
      },
      [](const RDMol &mol, const MolWriterParams &params) {
        return MolToV3KMolBlock(mol, params);
      });
}

TEST_CASE("The mol block writers take ROMol's free arguments") {
  UseLegacyStereoPerceptionFixture stereo(false);
  unsigned int written = 0;
  for (size_t idx = 0; idx < inputs().size(); idx += 10) {
    const auto &[mol, rdmol] = inputs()[idx];
    if (!mol->getNumConformers()) {
      continue;
    }
    CAPTURE(MolToSmiles(*mol));
    CHECK(MolToMolBlock(rdmol) == MolToMolBlock(*mol));
    CHECK(MolToV3KMolBlock(rdmol) == MolToV3KMolBlock(*mol));
    for (unsigned int mask = 0; mask < 8; ++mask) {
      const bool includeStereo = !(mask & 1);
      const bool kekulize = !(mask & 2);
      const bool forceV3000 = mask & 4;
      CAPTURE(mask);
      const auto expected = resultOrError([&] {
        return MolToMolBlock(*mol, includeStereo, -1, kekulize, forceV3000);
      });
      CHECK(resultOrError([&] {
              return MolToMolBlock(rdmol, includeStereo, -1, kekulize,
                                   forceV3000);
            }) == expected);
      CHECK(resultOrError([&] {
              return MolToV3KMolBlock(rdmol, includeStereo, -1, kekulize);
            }) == resultOrError([&] {
              return MolToV3KMolBlock(*mol, includeStereo, -1, kekulize);
            }));
      if (!expected.starts_with("exception: ")) {
        ++written;
      }
    }
  }
  CHECK(written > 100);
}

TEST_CASE("The mol block writers match ROMol for each conformer") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)C/C=C/[C@@H](Cl)O"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  auto *second = new Conformer(mol->getConformer());
  second->setId(5);
  for (unsigned int atomIdx = 0; atomIdx < mol->getNumAtoms(); ++atomIdx) {
    auto pos = second->getAtomPos(atomIdx);
    second->setAtomPos(atomIdx, {-pos.x, pos.y, 0.25 * atomIdx});
  }
  second->set3D(true);
  mol->addConformer(second, false);
  const RDMol rdmol = toRDMol(*mol);
  const MolWriterParams params;
  for (const int confId : {-1, 0, 5}) {
    CAPTURE(confId);
    CHECK(MolToMolBlock(rdmol, params, confId) ==
          MolToMolBlock(*mol, params, confId));
    CHECK(MolToV2KMolBlock(rdmol, params, confId) ==
          MolToV2KMolBlock(*mol, params, confId));
    CHECK(MolToV3KMolBlock(rdmol, params, confId) ==
          MolToV3KMolBlock(*mol, params, confId));
  }
  CHECK(MolToMolBlock(*mol, params, 5).find("3D") != std::string::npos);

  const auto message =
      Catch::Matchers::Message("Can't find conformation with ID: 7");
  CHECK_THROWS_MATCHES(MolToMolBlock(*mol, params, 7), ConformerException,
                       message);
  CHECK_THROWS_MATCHES(MolToMolBlock(rdmol, params, 7), ConformerException,
                       message);
  CHECK_THROWS_MATCHES(MolToV2KMolBlock(rdmol, params, 7), ConformerException,
                       message);
  CHECK_THROWS_MATCHES(MolToV3KMolBlock(rdmol, params, 7), ConformerException,
                       message);
}

TEST_CASE("Mol block properties stored as the other type") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("CC=CC(O)N"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  // Each value is stored as the other type from the one ROMol reads it as:
  // molAtomClass and a bond's molStereoCare are read as strings, the others
  // as integers. Dict converts between them.
  mol->getAtomWithIdx(0)->setProp(common_properties::molAtomMapNumber,
                                  std::string("3"));
  mol->getAtomWithIdx(1)->setProp(common_properties::molStereoCare,
                                  std::string("1"));
  mol->getAtomWithIdx(2)->setProp(common_properties::molAttachPoint,
                                  std::string("2"));
  mol->getAtomWithIdx(3)->setProp(common_properties::molAtomClass, 4);
  mol->getAtomWithIdx(4)->setProp(common_properties::molRxnRole,
                                  std::string("1"));
  mol->getBondWithIdx(1)->setProp(common_properties::molStereoCare, 1);
  mol->getBondWithIdx(2)->setProp(common_properties::molReactStatus,
                                  std::string("4"));
  const RDMol rdmol = toRDMol(*mol);
  for (unsigned int mask = 0; mask < numParamMasks; ++mask) {
    const auto params = paramsFor(mask);
    CAPTURE(mask);
    const auto expected =
        resultOrError([&] { return MolToMolBlock(*mol, params); });
    CHECK(resultOrError([&] { return MolToMolBlock(rdmol, params); }) ==
          expected);
  }
  const auto v3000 = MolToV3KMolBlock(rdmol);
  for (const char *field : {"STBOX=1", "ATTCHPT=2", "CLASS=4", "RXCTR=4"}) {
    CAPTURE(field);
    CHECK(v3000.find(field) != std::string::npos);
  }
}

TEST_CASE("Mol block atom, bond, and substance group properties") {
  // The mol block parser's properties and substance groups that the inputs
  // above lack.
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("*CC(=O)NC1CC1C[13CH3]"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  auto *rgroup = mol->getAtomWithIdx(0);
  rgroup->setProp(common_properties::_MolFileRLabel, 2u);
  rgroup->setProp(common_properties::dummyLabel, std::string("R2"));
  mol->getAtomWithIdx(1)->setProp(common_properties::molFileAlias,
                                  std::string("CH2"));
  mol->getAtomWithIdx(2)->setProp(common_properties::molFileValue,
                                  std::string("carbonyl"));
  mol->getAtomWithIdx(3)->setProp("_MolFile_PXA", std::string("pxa"));
  auto *nitrogen = mol->getAtomWithIdx(4);
  nitrogen->setProp(common_properties::molAttachPoint, 1);
  nitrogen->setProp(common_properties::molAttachOrder, 2);
  nitrogen->setProp(common_properties::molAtomSeqId, 3);
  nitrogen->setProp(common_properties::molAtomSeqName, std::string("ALA"));
  nitrogen->setProp(common_properties::molAtomClass, std::string("AA"));
  auto *ring = mol->getAtomWithIdx(5);
  ring->setProp(common_properties::molRxnExactChange, 1);
  ring->setProp(common_properties::molInversionFlag, 2);
  ring->setProp(common_properties::molStereoCare, 1);
  ring->setProp(common_properties::molSubstCount, 2);
  ring->setProp(common_properties::molRingBondCount, 2);
  ring->setProp(common_properties::molRxnRole, 1);
  ring->setProp(common_properties::molRxnComponent, 2);
  auto *bond = mol->getBondWithIdx(4);
  bond->setProp(common_properties::molReactStatus, 4);
  bond->setProp(common_properties::molStereoCare, std::string("1"));
  bond->setProp(common_properties::_MolFileBondEndPts, std::string("(2 6 7)"));
  bond->setProp(common_properties::_MolFileBondAttach, std::string("ANY"));

  SubstanceGroup sup(mol.get(), "SUP");
  for (const unsigned int atomIdx : {8u, 9u}) {
    sup.addAtomWithIdx(atomIdx);
  }
  sup.addBondWithIdx(mol->getBondBetweenAtoms(7, 8)->getIdx());
  sup.setProp("LABEL", std::string("Et"));
  sup.setProp("CLASS", std::string("AA"));
  sup.setProp("ESTATE", std::string("E"));
  sup.addAttachPoint(8, 7, "1");
  sup.addCState(mol->getBondBetweenAtoms(7, 8)->getIdx(), {0.5, 0.5, 0.0});
  addSubstanceGroup(*mol, sup);
  SubstanceGroup sru(mol.get(), "SRU");
  for (const unsigned int atomIdx : {1u, 2u}) {
    sru.addAtomWithIdx(atomIdx);
  }
  for (const auto &[begin, end] : {std::pair{0u, 1u}, std::pair{2u, 4u}}) {
    sru.addBondWithIdx(mol->getBondBetweenAtoms(begin, end)->getIdx());
  }
  sru.setProp("CONNECT", std::string("HT"));
  sru.setProp("LABEL", std::string("n"));
  sru.setProp("BRKTYP", std::string("PAREN"));
  sru.setProp("COMPNO", 1u);
  sru.addBracket({RDGeom::Point3D(0, 0, 0), RDGeom::Point3D(0, 1, 0),
                  RDGeom::Point3D(0, 0, 0)});
  sru.addBracket({RDGeom::Point3D(2, 0, 0), RDGeom::Point3D(2, 1, 0),
                  RDGeom::Point3D(0, 0, 0)});
  addSubstanceGroup(*mol, sru);
  SubstanceGroup data(mol.get(), "DAT");
  data.addAtomWithIdx(3);
  data.setProp("FIELDNAME", std::string("pKa"));
  data.setProp("FIELDTYPE", std::string("N"));
  data.setProp("FIELDINFO", std::string("units"));
  data.setProp("FIELDDISP",
               std::string("    1.0000    2.0000    DAU   ALL  0       0"));
  data.setProp("DATAFIELDS", std::vector<std::string>{"4.5"});
  data.setProp("PARENT", 0u);
  addSubstanceGroup(*mol, data);

  const RDMol rdmol = toRDMol(*mol);
  for (unsigned int mask = 0; mask < numParamMasks; ++mask) {
    const auto params = paramsFor(mask);
    CAPTURE(mask);
    CHECK(resultOrError([&] { return MolToMolBlock(rdmol, params); }) ==
          resultOrError([&] { return MolToMolBlock(*mol, params); }));
    CHECK(resultOrError([&] { return MolToV2KMolBlock(rdmol, params); }) ==
          resultOrError([&] { return MolToV2KMolBlock(*mol, params); }));
    CHECK(resultOrError([&] { return MolToV3KMolBlock(rdmol, params); }) ==
          resultOrError([&] { return MolToV3KMolBlock(*mol, params); }));
  }
  const auto v2000 = MolToV2KMolBlock(rdmol);
  for (const char *field : {"M  RGP", "\nA    2", "\nV    3", "M  PXA",
                            "M  SAP", "M  SBT", "M  SBV", "M  SCL", "M  SDS",
                            "M  SPL", "M  SNC", "M  SDT", "M  SDD", "M  SED"}) {
    CAPTURE(field);
    CHECK(v2000.find(field) != std::string::npos);
  }
  const auto v3000 = MolToV3KMolBlock(rdmol);
  for (const char *field :
       {"ATTCHPT=1", "ATTCHORD=2", "SEQID=3", "SEQNAME=ALA", "CLASS=AA",
        "EXACHG=1", "INVRET=2", "STBOX=1", "SUBST=2", "RBCNT=2", "RXCTR=4",
        "ENDPTS=(2 6 7)", "ATTACH=ANY", "RGROUPS="}) {
    CAPTURE(field);
    CHECK(v3000.find(field) != std::string::npos);
  }
}

TEST_CASE("Mol blocks of unsanitized input") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const char *smiles :
       {"C1CC2CCC1C2", "c1ccc2ccccc2c1", "C[C@H]1CC[C@@H](C)CC1",
        "C/C=C/C1CC/C=C\\CC1", "C12C3C4C1C5C2C3C45"}) {
    SmilesParserParams parserParams;
    parserParams.sanitize = false;
    std::unique_ptr<RWMol> unsanitized(SmilesToMol(smiles, parserParams));
    REQUIRE(unsanitized);
    RDDepict::compute2DCoords(*unsanitized);
    std::unique_ptr<RWMol> fastRings(new RWMol(*unsanitized));
    MolOps::fastFindRings(*fastRings);
    for (const auto *input : {unsanitized.get(), fastRings.get()}) {
      CAPTURE(smiles, input == fastRings.get());
      const RDMol rdmol = toRDMol(*input);
      for (unsigned int mask = 0; mask < numParamMasks; ++mask) {
        const auto params = paramsFor(mask);
        CAPTURE(mask);
        CHECK(resultOrError([&] { return MolToMolBlock(rdmol, params); }) ==
              resultOrError([&] { return MolToMolBlock(*input, params); }));
      }
    }
  }
}

TEST_CASE("More than 999 atoms") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(SmilesToMol(std::string(1200, 'C')));
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  MolWriterParams params;
  params.includeStereo = false;
  const auto block = MolToMolBlock(rdmol, params);
  CHECK(block.find("V3000") != std::string::npos);
  CHECK(block == MolToMolBlock(*mol, params));
  CHECK_THROWS_MATCHES(
      MolToV2KMolBlock(rdmol, params), ValueErrorException,
      Catch::Matchers::Message("V2000 format does not support more than 999 "
                               "atoms, bonds or SGroups."));
}

TEST_CASE("Atom map numbers and isotopes above 999") {
  UseLegacyStereoPerceptionFixture stereo(false);
  const MolWriterParams params;
  for (const auto *smiles : {"C[CH2:1000]O", "C[1000CH2]O"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
    REQUIRE(mol);
    RDDepict::compute2DCoords(*mol);
    const RDMol rdmol = toRDMol(*mol);
    const auto block = MolToMolBlock(rdmol, params);
    CHECK(block.find("V3000") != std::string::npos);
    CHECK(block == MolToMolBlock(*mol, params));
    CHECK_THROWS_MATCHES(
        MolToV2KMolBlock(rdmol, params), ValueErrorException,
        Catch::Matchers::Message("V2000 format does not support atom map "
                                 "numbers or isotopes above 999."));
  }
}

TEST_CASE("Coordinates outside V2000's range") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("CCO"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  mol->getConformer().setAtomPos(1, {200000.0, 0.0, 0.0});
  const RDMol rdmol = toRDMol(*mol);
  const MolWriterParams params;
  const auto block = MolToMolBlock(rdmol, params);
  CHECK(block.find("V3000") != std::string::npos);
  CHECK(block == MolToMolBlock(*mol, params));
  CHECK_THROWS_AS(MolToV2KMolBlock(rdmol, params), ValueErrorException);
}

TEST_CASE("A molecule without a conformer needs includeStereo false") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)Cl"));
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  const auto message = Catch::Matchers::Message(noCoordinates.substr(11));
  CHECK_THROWS_MATCHES(MolToMolBlock(rdmol), ValueErrorException, message);
  CHECK_THROWS_MATCHES(MolToV2KMolBlock(rdmol), ValueErrorException, message);
  CHECK_THROWS_MATCHES(MolToV3KMolBlock(rdmol), ValueErrorException, message);
  MolWriterParams params;
  params.includeStereo = false;
  CHECK(MolToMolBlock(rdmol, params) == MolToMolBlock(*mol, params));
}

TEST_CASE("Mol blocks ignore legacy stereo perception") {
  // ROMol writes the last two double bonds crossed; the first has two neighbors
  // of equal rank at one end, so it does not.
  for (const char *smiles : {"CC(C)=CC", "CC=CC", "CC(F)=C(Cl)C"}) {
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol;
    {
      UseLegacyStereoPerceptionFixture stereo(false);
      mol.reset(SmilesToMol(smiles));
    }
    REQUIRE(mol);
    RDDepict::compute2DCoords(*mol);
    const RDMol rdmol = toRDMol(*mol);
    std::string expected;
    {
      UseLegacyStereoPerceptionFixture stereo(false);
      expected = MolToMolBlock(*mol);
    }
    UseLegacyStereoPerceptionFixture stereo(true);
    CHECK(MolToMolBlock(rdmol) == expected);
  }
}

TEST_CASE("Queries use the mol block's fields where it has them") {
  const auto blocksOf = [](const std::string &smarts) {
    CAPTURE(smarts);
    std::unique_ptr<RWMol> mol(SmartsToMol(smarts));
    REQUIRE(mol);
    RDDepict::compute2DCoords(*mol);
    const RDMol rdmol = toRDMol(*mol);
    auto res = std::pair(MolToV2KMolBlock(rdmol), MolToV3KMolBlock(rdmol));
    CHECK(res.first == MolToV2KMolBlock(*mol));
    CHECK(res.second == MolToV3KMolBlock(*mol));
    return res;
  };
  using Catch::Matchers::ContainsSubstring;
  SECTION("atom lists") {
    const auto [v2000, v3000] = blocksOf("[C,N]-[!O;!S]");
    CHECK_THAT(v2000, ContainsSubstring("M  ALS   1  2 F C   N   \n"));
    CHECK_THAT(v3000, ContainsSubstring("M  V30 1 [C,N] "));
  }
  SECTION("atoms that mol files name") {
    const auto [v2000, v3000] = blocksOf("*-*-*-* |$Q_e;QH_p;X_p;MH_p$|");
    for (const char *symbol : {"1 Q ", "2 QH ", "3 X ", "4 MH "}) {
      CHECK_THAT(v3000, ContainsSubstring(std::string("M  V30 ") + symbol));
    }
    CHECK_THAT(v2000, !ContainsSubstring("\nV  "));
  }
  SECTION("other atoms") {
    const auto [v2000, v3000] = blocksOf("[C;D2,D3]-[#6]");
    CHECK_THAT(v2000, ContainsSubstring("\nV    1 [C;D2,D3]\n"));
    CHECK_THAT(v3000,
               ContainsSubstring(
                   "QUERYTYPE=SMARTSQ QUERYOP== FIELDDATA=\"[C;D2,D3]\""));
  }
  SECTION("bonds") {
    const auto [v2000, v3000] = blocksOf("C-,=C-,:C=,:C~C@C!@C");
    // The types of bonds 1 to 4, and the topologies of bonds 5 and 6.
    for (const char *bond :
         {"1 5 1 2", "2 6 2 3", "3 7 3 4", "4 8 4 5", "TOPO=1", "TOPO=2"}) {
      CHECK_THAT(v3000, ContainsSubstring(bond));
    }
    CHECK_THAT(v2000, ContainsSubstring("  1  2  5  0\n"));
  }
}

TEST_CASE("Mol files match ROMol's") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> mol(
      SmilesToMol("C[C@H](F)Cl.C[C@@H](F)Br |&1:1,o1:5|"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  const RDMol rdmol = toRDMol(*mol);
  const auto directory =
      std::filesystem::temp_directory_path() /
      ("v2MolFileWriteCatch-" + std::to_string(std::random_device()()));
  std::filesystem::create_directories(directory);
  const auto read = [](const std::filesystem::path &path) {
    std::ifstream in(path);
    std::stringstream contents;
    contents << in.rdbuf();
    return contents.str();
  };
  MolWriterParams params;
  params.precision = 4;
  const auto v1Path = (directory / "v1.mol").string();
  const auto v2Path = (directory / "v2.mol").string();
  MolToMolFile(*mol, v1Path, params);
  MolToMolFile(rdmol, v2Path, params);
  CHECK(read(v2Path) == read(v1Path));
  CHECK(read(v2Path) == MolToMolBlock(rdmol, params));
  MolToV3KMolFile(*mol, v1Path, params);
  MolToV3KMolFile(rdmol, v2Path, params);
  CHECK(read(v2Path) == read(v1Path));
  CHECK(read(v2Path).find("V3000") != std::string::npos);
  MolToMolFile(*mol, v1Path, true, -1, false, true);
  MolToMolFile(rdmol, v2Path, true, -1, false, true);
  CHECK(read(v2Path) == read(v1Path));
  MolToV3KMolFile(*mol, v1Path, false, -1, false);
  MolToV3KMolFile(rdmol, v2Path, false, -1, false);
  CHECK(read(v2Path) == read(v1Path));

  const auto missing = (directory / "missing" / "v2.mol").string();
  CHECK_THROWS_MATCHES(MolToMolFile(rdmol, missing), BadFileException,
                       Catch::Matchers::Message("Bad output file " + missing));
  CHECK_THROWS_AS(MolToV3KMolFile(rdmol, missing), BadFileException);

  // the block is written first, so a molecule that cannot be written leaves
  // no file
  const auto unwritten = (directory / "unwritten.mol").string();
  const RDMol noConformer =
      toRDMol(*std::unique_ptr<RWMol>(SmilesToMol("CCO")));
  CHECK_THROWS_AS(MolToMolFile(noConformer, unwritten), ValueErrorException);
  CHECK_FALSE(std::filesystem::exists(unwritten));
  std::filesystem::remove_all(directory);
}

TEST_CASE("Writing mol blocks leaves the input unchanged") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(
      SmilesToMol("C[C@H](F)Cl.C[C@@H](F)Br.CC.O.[CH3:3]/C=C/F.c1ccccc1 "
                  "|&1:1,o1:5,SgD:2:data:x::::,LN:13:1.3|"));
  REQUIRE(input);
  RDDepict::compute2DCoords(*input);
  RDMol rdmol = toRDMol(*input);
  rdmol.setIsStereochemDone(false);
  const auto before = MolToMolBlock(toRWMol(rdmol));
  const auto propsBefore = rdmol.getPropList(true, true);
  const auto sgroupsBefore = rdmol.getSubstanceGroups().size();
  std::vector<int> dirsBefore;
  std::vector<bool> aromaticBefore;
  for (std::uint32_t bondIdx = 0; bondIdx < rdmol.getNumBonds(); ++bondIdx) {
    dirsBefore.push_back(static_cast<int>(rdmol.getBond(bondIdx).getBondDir()));
    aromaticBefore.push_back(rdmol.getBond(bondIdx).getIsAromatic());
  }
  for (unsigned int mask = 0; mask < numParamMasks; ++mask) {
    MolToMolBlock(rdmol, paramsFor(mask));
  }
  MolToV3KMolBlock(rdmol);
  CHECK(MolToMolBlock(toRWMol(rdmol)) == before);
  CHECK(rdmol.getPropList(true, true) == propsBefore);
  CHECK(rdmol.getSubstanceGroups().size() == sgroupsBefore);
  CHECK_FALSE(rdmol.getIsStereochemDone());
  for (std::uint32_t bondIdx = 0; bondIdx < rdmol.getNumBonds(); ++bondIdx) {
    CHECK(static_cast<int>(rdmol.getBond(bondIdx).getBondDir()) ==
          dirsBefore[bondIdx]);
    CHECK(rdmol.getBond(bondIdx).getIsAromatic() == aromaticBefore[bondIdx]);
  }
}

TEST_CASE("Writing mol blocks of one const RDMol on several threads",
          "[threads]") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::unique_ptr<RWMol> input(
      SmilesToMol("C[C@H](F)Cl.C[C@@H](F)Br.CC.O.[CH3:3]/C=C/F.c1ccccc1 "
                  "|&1:1,o1:5,SgD:2:data:x::::|"));
  REQUIRE(input);
  RDDepict::compute2DCoords(*input);
  RDMol rdmol = toRDMol(*input);
  rdmol.setIsStereochemDone(false);
  const RDMol &constMol = rdmol;
  const auto write = [&constMol] {
    MolWriterParams params;
    params.precision = 4;
    return MolToMolBlock(constMol, params) + "/" + MolToV2KMolBlock(constMol) +
           "/" + MolToV3KMolBlock(constMol, params);
  };
  const auto expected = write();
  std::vector<std::string> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&write, &result] {
      for (unsigned int rep = 0; rep < 10; ++rep) {
        result = write();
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

TEST_CASE("SD records match ROMol's") {
  UseLegacyStereoPerceptionFixture stereo(false);
  const std::unique_ptr<RWMol> mol(SmilesToMol("c1ccccc1O"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  mol->setProp("text", std::string("a b"));
  mol->setProp("two lines", std::string("a\nb"));
  mol->setProp("empty", std::string());
  mol->setProp("int", -3);
  mol->setProp("unsigned", 4u);
  mol->setProp("double", 0.1);
  mol->setProp("float", 2.5f);
  mol->setProp("bool", true);
  mol->setProp("ints", std::vector<int>{1, 2});
  mol->setProp("doubles", std::vector<double>{0.5, 1e-10});
  mol->setProp("strings", std::vector<std::string>{"a", "b"});
  mol->setProp("computed", 5, true);
  mol->setProp("_private", 6);
  // Left out, with a warning.
  mol->setProp("name on\ntwo lines", 7);
  mol->setProp("blank line", std::string("a\n\nb"));
  mol->setProp("blank DOS line", std::string("a\r\n\r\nb"));
  // Written in the mol block.
  mol->setProp(common_properties::_Name, std::string("phenol"));
  mol->setProp("_MolFileInfo", std::string("info"));
  mol->setProp("_MolFileComments", std::string("comments"));
  mol->setProp(common_properties::_MolFileChiralFlag, 1);
  const RDMol rdmol = toRDMol(*mol);

  CHECK(SDWriter::getText(rdmol) == SDWriter::getText(*mol));
  for (const int molid : {-1, 0, 7}) {
    for (const bool kekulize : {true, false}) {
      for (const bool forceV3000 : {true, false}) {
        for (STR_VECT names : {STR_VECT{}, STR_VECT{"int", "missing", "text"},
                               STR_VECT{"computed", "_Name", "blank line"}}) {
          CAPTURE(molid, kekulize, forceV3000, names);
          CHECK(
              SDWriter::getText(rdmol, -1, kekulize, forceV3000, molid,
                                &names) ==
              SDWriter::getText(*mol, -1, kekulize, forceV3000, molid, &names));
        }
      }
    }
  }
  const auto text = SDWriter::getText(rdmol);
  for (const char *field : {">  <text>  \na b\n\n", ">  <ints>  \n[1,2,]\n\n",
                            ">  <_private>  \n"}) {
    CAPTURE(field);
    CHECK(text.find(field) != std::string::npos);
  }
  CHECK(text.find("computed") == std::string::npos);

  for (size_t idx = 0; idx < inputs().size(); idx += 3) {
    const auto &[input, rdmolInput] = inputs()[idx];
    if (!input->getNumConformers()) {
      continue;
    }
    CAPTURE(MolToSmiles(*input));
    CHECK(resultOrError([&] { return SDWriter::getText(rdmolInput); }) ==
          resultOrError([&] { return SDWriter::getText(*input); }));
  }
}

TEST_CASE("An SDWriter writes either molecule type") {
  UseLegacyStereoPerceptionFixture stereo(false);
  const std::unique_ptr<RWMol> mol(SmilesToMol("c1ccccc1O"));
  REQUIRE(mol);
  RDDepict::compute2DCoords(*mol);
  auto *second = new Conformer(mol->getConformer());
  second->setId(4);
  second->getAtomPos(0).x = 9.5;
  mol->addConformer(second);
  mol->setProp("a", 1);
  mol->setProp("b", 2);
  const RDMol rdmol = toRDMol(*mol);

  std::ostringstream v1Out;
  std::ostringstream v2Out;
  SDWriter v1Writer(&v1Out);
  SDWriter v2Writer(&v2Out);
  const auto writeBoth = [&](int confId = -1) {
    v1Writer.write(*mol, confId);
    v2Writer.write(rdmol, confId);
  };
  writeBoth();
  writeBoth(4);
  for (auto *writer : {&v1Writer, &v2Writer}) {
    writer->setProps({"b"});
    writer->setForceV3000(true);
    writer->setKekulize(false);
  }
  writeBoth();
  CHECK(v2Writer.numMols() == 3);

  // A molecule that cannot be written leaves nothing in the file.
  RDMol noConformer(rdmol);
  noConformer.clearConformers();
  CHECK_THROWS_MATCHES(v2Writer.write(noConformer), ValueErrorException,
                       Catch::Matchers::Message(noCoordinates.substr(11)));
  CHECK_THROWS_AS(v2Writer.write(rdmol, 7), ConformerException);
  CHECK(v2Writer.numMols() == 3);

  // One file can hold both.
  v1Writer.write(*mol);
  v2Writer.write(*mol);
  v1Writer.close();
  v2Writer.close();
  CHECK(v2Out.str() == v1Out.str());
  CHECK(v2Out.str().find(">  <b>  (4) \n2\n") != std::string::npos);
}
