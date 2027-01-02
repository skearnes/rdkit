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

#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/MacroAtomInfo.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/ChemTransforms/MolFragmenter.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/SubstanceGroup.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/BadFileException.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <future>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <tuple>
#include <typeinfo>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using RDKit::AtomEnums::NeighborType;
using RDKit::test::corpus;

namespace {

using PropMap = std::map<std::string, std::tuple<int, std::string, bool>>;

//! Returns a property's type tag, value as a string, and computed flag.
std::tuple<int, std::string, bool> describe(const RDValue &value,
                                            bool computed) {
  std::string text;
  rdvalue_tostring(value, text);
  return {static_cast<int>(value.getTag()), text, computed};
}

// Props is ROMol's RDProps or RDMolSubstanceGroup, which has RDProps's readers.
template <typename Props>
PropMap propsOf(const Props &props, bool skipStereochemDone = false) {
  STR_VECT computedNames;
  props.getPropIfPresent(RDKit::detail::computedPropName, computedNames);
  PropMap result;
  for (const auto &pair : props.getDict()) {
    if (pair.key == RDKit::detail::computedPropName ||
        (skipStereochemDone &&
         pair.key == common_properties::_StereochemDone)) {
      continue;
    }
    const bool computed = std::find(computedNames.begin(), computedNames.end(),
                                    pair.key) != computedNames.end();
    result[pair.key] = describe(pair.val, computed);
  }
  return result;
}

PropMap propsOf(const RDMol &mol, RDProperties::Scope scope,
                uint32_t index = RDProperties::PropIterator::anyIndexMarker) {
  PropMap result;
  for (auto it = mol.beginProps(true, scope, index); it != mol.endProps();
       ++it) {
    result[it->name()] =
        describe(it->getValueAsRDValue(index).get(), it->isComputed(index));
  }
  return result;
}

std::tuple<double, double, double> coordinates(const RDGeom::Point3D &point) {
  return {point.x, point.y, point.z};
}

std::vector<int> asVector(std::span<const int> indices) {
  return {indices.begin(), indices.end()};
}

std::map<int, std::vector<int>> sorted(
    const std::unordered_map<int, std::vector<int>> &bookmarks) {
  return {bookmarks.begin(), bookmarks.end()};
}

//! Checks that an ROMol and an RDMol hold the same molecule.
void checkSame(const ROMol &expected, const RDMol &actual) {
  REQUIRE(actual.getNumAtoms() == expected.getNumAtoms());
  REQUIRE(actual.getNumBonds() == expected.getNumBonds());

  for (const Atom *atom : expected.atoms()) {
    const uint32_t index = atom->getIdx();
    INFO("atom " << index);
    const AtomData &data = actual.getAtom(index);
    CHECK(static_cast<int>(data.getAtomicNum()) == atom->getAtomicNum());
    CHECK(data.getImplicitHsFixed() ==
          (atom->getNoImplicit() || atom->getNumExplicitHs() > 0));
    CHECK(data.getFormalCharge() == atom->getFormalCharge());
    CHECK(data.getIsotope() == atom->getIsotope());
    CHECK(static_cast<int>(data.getChiralTag()) ==
          static_cast<int>(atom->getChiralTag()));
    CHECK(static_cast<int>(data.getHybridization()) ==
          static_cast<int>(atom->getHybridization()));
    CHECK(data.getIsAromatic() == atom->getIsAromatic());
    CHECK(data.getNumRadicalElectrons() == atom->getNumRadicalElectrons());
    CHECK(data.getFlags() == atom->getFlags());

    REQUIRE(data.needsUpdatePropertyCache() ==
            atom->needsUpdatePropertyCache());
    if (!atom->needsUpdatePropertyCache()) {
      // ROMol's hydrogens outside the graph, stored and computed, are RDMol's
      // implicit ones.
      const unsigned int implicitHs = atom->getTotalNumHs();
      CHECK(actual.getAtomNumHs(index, NeighborType::IMPLICIT) == implicitHs);
      CHECK(actual.getAtomNumHs(index, NeighborType::EXPLICIT) ==
            atom->getTotalNumHs(true) - implicitHs);
      CHECK(actual.getAtomNumHs(index, AtomEnums::NeighborType::ALL) ==
            atom->getTotalNumHs(true));
      CHECK(actual.getAtomDegree(index, NeighborType::EXPLICIT) ==
            atom->getDegree());
      CHECK(actual.getAtomDegree(index, NeighborType::IMPLICIT) == implicitHs);
      CHECK(actual.getAtomDegree(index, AtomEnums::NeighborType::ALL) ==
            atom->getTotalDegree());
      CHECK(actual.getAtomValence(index, NeighborType::EXPLICIT) ==
            atom->getTotalValence() - implicitHs);
      CHECK(actual.getAtomValence(index, NeighborType::IMPLICIT) ==
            implicitHs);
      CHECK(actual.getAtomValence(index, AtomEnums::NeighborType::ALL) ==
            atom->getTotalValence());
    } else if (atom->getNoImplicit()) {
      CHECK(data.getNumImplicitHs() == atom->getNumExplicitHs());
    }

    std::vector<uint32_t> expectedBonds;
    std::vector<uint32_t> expectedNeighbors;
    for (const Bond *bond : expected.atomBonds(atom)) {
      expectedBonds.push_back(bond->getIdx());
      expectedNeighbors.push_back(bond->getOtherAtomIdx(index));
    }
    const auto [bondsBegin, bondsEnd] = actual.getAtomBonds(index);
    const auto [neighborsBegin, neighborsEnd] = actual.getAtomNeighbors(index);
    CHECK(std::vector<uint32_t>(bondsBegin, bondsEnd) == expectedBonds);
    CHECK(std::vector<uint32_t>(neighborsBegin, neighborsEnd) ==
          expectedNeighbors);

    CHECK(propsOf(actual, RDProperties::Scope::ATOM, index) == propsOf(*atom));

    const AtomMonomerInfo *expectedInfo = atom->getMonomerInfo();
    const AtomMonomerInfo *actualInfo = actual.getAtomMonomerInfo(index);
    REQUIRE((actualInfo == nullptr) == (expectedInfo == nullptr));
    if (expectedInfo != nullptr) {
      CHECK(actualInfo->getMonomerType() == expectedInfo->getMonomerType());
      CHECK(actualInfo->getName() == expectedInfo->getName());
      const auto *expectedResidue =
          dynamic_cast<const AtomPDBResidueInfo *>(expectedInfo);
      const auto *actualResidue =
          dynamic_cast<const AtomPDBResidueInfo *>(actualInfo);
      REQUIRE((actualResidue == nullptr) == (expectedResidue == nullptr));
      if (expectedResidue != nullptr) {
        CHECK(actualResidue->getResidueName() ==
              expectedResidue->getResidueName());
        CHECK(actualResidue->getResidueNumber() ==
              expectedResidue->getResidueNumber());
        CHECK(actualResidue->getChainId() == expectedResidue->getChainId());
      }
    }
  }

  for (const Bond *bond : expected.bonds()) {
    const uint32_t index = bond->getIdx();
    INFO("bond " << index);
    const BondData &data = actual.getBond(index);
    CHECK(static_cast<int>(data.getBondType()) ==
          static_cast<int>(bond->getBondType()));
    CHECK(data.getBeginAtomIdx() == bond->getBeginAtomIdx());
    CHECK(data.getEndAtomIdx() == bond->getEndAtomIdx());
    CHECK(static_cast<int>(data.getBondDir()) ==
          static_cast<int>(bond->getBondDir()));
    CHECK(static_cast<int>(data.getStereo()) ==
          static_cast<int>(bond->getStereo()));
    CHECK(data.getIsAromatic() == bond->getIsAromatic());
    CHECK(data.getIsConjugated() == bond->getIsConjugated());
    CHECK(data.getFlags() == bond->getFlags());
    std::vector<int> stereoAtoms;
    if (data.hasStereoAtoms()) {
      stereoAtoms = {static_cast<int>(data.getStereoAtoms()[0]),
                     static_cast<int>(data.getStereoAtoms()[1])};
    }
    CHECK(stereoAtoms == bond->getStereoAtoms());
    CHECK(propsOf(actual, RDProperties::Scope::BOND, index) == propsOf(*bond));
  }

  REQUIRE(actual.getNumConformers() == expected.getNumConformers());
  uint32_t conformerIndex = 0;
  for (auto it = expected.beginConformers(); it != expected.endConformers();
       ++it, ++conformerIndex) {
    const Conformer &conformer = **it;
    CHECK(actual.getConformerId(conformerIndex) == conformer.getId());
    CHECK(actual.is3DConformerByIndex(conformerIndex) == conformer.is3D());
    const double *positions =
        actual.getConformerPositionsByIndex(conformerIndex);
    for (uint32_t atom = 0; atom < expected.getNumAtoms(); ++atom) {
      const RDGeom::Point3D &position = conformer.getAtomPos(atom);
      CHECK(positions[3 * atom] == position.x);
      CHECK(positions[3 * atom + 1] == position.y);
      CHECK(positions[3 * atom + 2] == position.z);
    }
  }

  CHECK(propsOf(actual, RDProperties::Scope::MOL) == propsOf(expected, true));
  CHECK(actual.getIsStereochemDone() ==
        expected.hasProp(common_properties::_StereochemDone));

  const auto &expectedGroups = expected.getStereoGroups();
  const StereoGroups *actualGroups = actual.getStereoGroups();
  REQUIRE((actualGroups == nullptr ? 0 : actualGroups->getNumGroups()) ==
          expectedGroups.size());
  for (uint32_t group = 0; group < expectedGroups.size(); ++group) {
    const StereoGroup &expectedGroup = expectedGroups[group];
    CHECK(actualGroups->getGroupType(group) == expectedGroup.getGroupType());
    CHECK(actualGroups->getReadID(group) == expectedGroup.getReadId());
    CHECK(actualGroups->getWriteID(group) == expectedGroup.getWriteId());
    std::vector<uint32_t> expectedAtoms;
    for (const Atom *atom : expectedGroup.getAtoms()) {
      expectedAtoms.push_back(atom->getIdx());
    }
    std::vector<uint32_t> expectedBonds;
    for (const Bond *bond : expectedGroup.getBonds()) {
      expectedBonds.push_back(bond->getIdx());
    }
    const auto [atomsBegin, atomsEnd] = actualGroups->getAtoms(group);
    const auto [bondsBegin, bondsEnd] = actualGroups->getBonds(group);
    CHECK(std::vector<uint32_t>(atomsBegin, atomsEnd) == expectedAtoms);
    CHECK(std::vector<uint32_t>(bondsBegin, bondsEnd) == expectedBonds);
  }

  const auto &expectedSGroups = getSubstanceGroups(expected);
  const auto &actualSGroups = actual.getSubstanceGroups();
  REQUIRE(actualSGroups.size() == expectedSGroups.size());
  for (size_t group = 0; group < expectedSGroups.size(); ++group) {
    const SubstanceGroup &expectedGroup = expectedSGroups[group];
    const RDMolSubstanceGroup &actualGroup = actualSGroups[group];
    CHECK(&actualGroup.getOwningMol() == &actual);
    CHECK(propsOf(actualGroup) == propsOf(expectedGroup));
    CHECK(actualGroup.getIsValid() == expectedGroup.getIsValid());
    CHECK(actualGroup.getAtoms() == expectedGroup.getAtoms());
    CHECK(actualGroup.getParentAtoms() == expectedGroup.getParentAtoms());
    CHECK(actualGroup.getBonds() == expectedGroup.getBonds());
    REQUIRE(actualGroup.getBrackets().size() ==
            expectedGroup.getBrackets().size());
    for (size_t i = 0; i < expectedGroup.getBrackets().size(); ++i) {
      for (size_t corner = 0; corner < 3; ++corner) {
        CHECK(coordinates(actualGroup.getBrackets()[i][corner]) ==
              coordinates(expectedGroup.getBrackets()[i][corner]));
      }
    }
    REQUIRE(actualGroup.getCStates().size() ==
            expectedGroup.getCStates().size());
    for (size_t i = 0; i < expectedGroup.getCStates().size(); ++i) {
      CHECK(actualGroup.getCStates()[i].bondIdx ==
            expectedGroup.getCStates()[i].bondIdx);
      CHECK(coordinates(actualGroup.getCStates()[i].vector) ==
            coordinates(expectedGroup.getCStates()[i].vector));
    }
    REQUIRE(actualGroup.getAttachPoints().size() ==
            expectedGroup.getAttachPoints().size());
    for (size_t i = 0; i < expectedGroup.getAttachPoints().size(); ++i) {
      const auto &expectedPoint = expectedGroup.getAttachPoints()[i];
      const auto &actualPoint = actualGroup.getAttachPoints()[i];
      CHECK(actualPoint.aIdx == expectedPoint.aIdx);
      CHECK(actualPoint.lvIdx == expectedPoint.lvIdx);
      CHECK(actualPoint.id == expectedPoint.id);
    }
  }

  // Copies, because the fused-ring accessors are not const.
  RingInfo expectedRings = *expected.getRingInfo();
  RingInfo actualRings = actual.getRingInfo();
  REQUIRE(actualRings.isInitialized() == expectedRings.isInitialized());
  if (expectedRings.isInitialized()) {
    CHECK(actualRings.getRingType() == expectedRings.getRingType());
    REQUIRE(actualRings.numRings() == expectedRings.numRings());
    for (uint32_t ring = 0; ring < actualRings.numRings(); ++ring) {
      CHECK(asVector(actualRings.atomRings()[ring]) ==
            asVector(expectedRings.atomRings()[ring]));
      CHECK(asVector(actualRings.bondRings()[ring]) ==
            asVector(expectedRings.bondRings()[ring]));
      CHECK(actualRings.numFusedBonds(ring) ==
            expectedRings.numFusedBonds(ring));
    }
    for (const Atom *atom : expected.atoms()) {
      CHECK(asVector(actualRings.atomMembers(atom->getIdx())) ==
            asVector(expectedRings.atomMembers(atom->getIdx())));
    }
    for (const Bond *bond : expected.bonds()) {
      CHECK(asVector(actualRings.bondMembers(bond->getIdx())) ==
            asVector(expectedRings.bondMembers(bond->getIdx())));
    }
  }
  REQUIRE(actualRings.areRingFamiliesInitialized() ==
          expectedRings.areRingFamiliesInitialized());
  if (expectedRings.areRingFamiliesInitialized()) {
    CHECK(actualRings.numRingFamilies() == expectedRings.numRingFamilies());
    CHECK(actualRings.numRelevantCycles() ==
          expectedRings.numRelevantCycles());
    CHECK(actualRings.atomRingFamilies() == expectedRings.atomRingFamilies());
    CHECK(actualRings.bondRingFamilies() == expectedRings.bondRingFamilies());
    CHECK(actualRings.atomRelevantCycles() ==
          expectedRings.atomRelevantCycles());
  }

  auto &source = const_cast<ROMol &>(expected);
  std::map<int, std::vector<int>> expectedAtomBookmarks;
  for (const auto &[mark, atoms] : *source.getAtomBookmarks()) {
    for (const Atom *atom : atoms) {
      expectedAtomBookmarks[mark].push_back(atom->getIdx());
    }
  }
  std::map<int, std::vector<int>> expectedBondBookmarks;
  for (const auto &[mark, bonds] : *source.getBondBookmarks()) {
    for (const Bond *bond : bonds) {
      expectedBondBookmarks[mark].push_back(bond->getIdx());
    }
  }
  CHECK(sorted(actual.getAtomBookmarks()) == expectedAtomBookmarks);
  CHECK(sorted(actual.getBondBookmarks()) == expectedBondBookmarks);

  const RWMol converted = toRWMol(actual);
  for (const Atom *atom : expected.atoms()) {
    INFO("atom " << atom->getIdx());
    CHECK(describeQuery(converted.getAtomWithIdx(atom->getIdx())) ==
          describeQuery(atom));
  }
  for (const Bond *bond : expected.bonds()) {
    INFO("bond " << bond->getIdx());
    CHECK(describeQuery(converted.getBondWithIdx(bond->getIdx())) ==
          describeQuery(bond));
  }
}

//! Converts \c mol to an RDMol and back, checking each step.
std::unique_ptr<RWMol> roundTrip(const ROMol &mol) {
  const RDMol converted = toRDMol(mol);
  checkSame(mol, converted);
  auto back = std::make_unique<RWMol>(toRWMol(converted));
  checkSame(*back, converted);
  return back;
}

}  // namespace

TEST_CASE("Round trips through RDMol keep the molecule") {
  const std::string smiles = GENERATE(from_range(corpus()));
  INFO(smiles);
  const std::unique_ptr<RWMol> mol(SmilesToMol(smiles));
  REQUIRE(mol);
  const auto back = roundTrip(*mol);
  CHECK(MolToCXSmiles(*back) == MolToCXSmiles(*mol));
  // Non-canonical SMILES follows atom and bond order.
  SmilesWriteParams params;
  params.canonical = false;
  CHECK(MolToSmiles(*back, params) == MolToSmiles(*mol, params));
}

TEST_CASE("Unset valence caches and ring information stay unset") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("c1ccccc1C(=O)[O-]"));
  REQUIRE(mol);
  mol->getAtomWithIdx(0)->clearPropertyCache();
  mol->getRingInfo()->reset();
  const RDMol converted = toRDMol(*mol);
  CHECK(converted.getAtom(0).needsUpdatePropertyCache());
  CHECK(!converted.getAtom(1).needsUpdatePropertyCache());
  CHECK(!converted.getRingInfo().isInitialized());
  roundTrip(*mol);
}

TEST_CASE("Explicit hydrogens on ROMol atoms become fixed counts") {
  // Removing the hydrogen from an aromatic nitrogen leaves it one explicit
  // hydrogen, without noImplicit.
  const std::unique_ptr<RWMol> mol(SmilesToMol("[H]n1cccc1"));
  REQUIRE(mol);
  Atom *center = mol->getAtomWithIdx(0);
  REQUIRE(center->getNumExplicitHs() == 1);
  REQUIRE(!center->getNoImplicit());

  auto check = [&mol]() {
    const RDMol converted = toRDMol(*mol);
    CHECK(converted.getAtom(0).getImplicitHsFixed());
    CHECK(converted.getAtom(0).getNumImplicitHs() == 1);
    const RWMol back = toRWMol(converted);
    CHECK(back.getAtomWithIdx(0)->getNoImplicit());
    CHECK(back.getAtomWithIdx(0)->getNumExplicitHs() == 1);
    CHECK(back.getAtomWithIdx(0)->getTotalNumHs() == 1);
    // Atoms without stored hydrogens stay computed.
    CHECK(!converted.getAtom(1).getImplicitHsFixed());
    CHECK(!back.getAtomWithIdx(1)->getNoImplicit());
  };

  SECTION("With a valence cache") { check(); }

  SECTION("Without one") {
    center->clearPropertyCache();
    REQUIRE(center->needsUpdatePropertyCache());
    check();
    CHECK(center->needsUpdatePropertyCache());
  }
}

TEST_CASE("Computed ROMol hydrogens join the fixed count") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CC"));
  REQUIRE(mol);
  Atom *atom = mol->getAtomWithIdx(0);
  atom->setNumExplicitHs(1);
  mol->updatePropertyCache(false);
  REQUIRE(atom->getTotalNumHs() == 3);

  const RDMol converted = toRDMol(*mol);
  CHECK(converted.getAtom(0).getImplicitHsFixed());
  CHECK(converted.getAtom(0).getNumImplicitHs() == 3);
  const RWMol back = toRWMol(converted);
  CHECK(back.getAtomWithIdx(0)->getNoImplicit());
  CHECK(back.getAtomWithIdx(0)->getNumExplicitHs() == 3);
}

TEST_CASE("Conversion copies cached hydrogen counts") {
  // setAromaticity leaves the valence caches as they were, so the nitrogen of
  // a Kekule pyrrole keeps its hydrogen once aromatic, where recomputing the
  // counts of an aromatic nitrogen gives it none.
  SmilesParserParams params;
  params.sanitize = false;
  const std::unique_ptr<RWMol> kekule(SmilesToMol("C1=CNC=C1", params));
  REQUIRE(kekule);
  kekule->updatePropertyCache(false);
  constexpr uint32_t nitrogen = 2;

  SECTION("ROMol to RDMol") {
    RWMol mol(*kekule);
    RDKit::MolOps::setAromaticity(mol);
    REQUIRE(mol.getAtomWithIdx(nitrogen)->getIsAromatic());
    REQUIRE(mol.getAtomWithIdx(nitrogen)->getTotalNumHs() == 1);
    const RDMol converted = toRDMol(mol);
    CHECK(converted.getAtomNumHs(nitrogen, AtomEnums::NeighborType::ALL) == 1);
    roundTrip(mol);
  }

  SECTION("RDMol to ROMol") {
    RDMol mol = toRDMol(*kekule);
    MolOps::setAromaticity(mol);
    REQUIRE(mol.getAtom(nitrogen).getIsAromatic());
    REQUIRE(mol.getAtomNumHs(nitrogen, AtomEnums::NeighborType::ALL) == 1);
    const RWMol back = toRWMol(mol);
    CHECK(back.getAtomWithIdx(nitrogen)->getTotalNumHs() == 1);
    checkSame(back, mol);
  }
}

TEST_CASE("Ring families are kept") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("C12C3C4C1C5C2C3C45"));
  REQUIRE(mol);
  MolOps::findRingFamilies(*mol);
  REQUIRE(mol->getRingInfo()->numRingFamilies() > 0);
  const RDMol converted = toRDMol(*mol);
  CHECK(converted.getRingInfo().areRingFamiliesInitialized());
  roundTrip(*mol);
}

TEST_CASE("Properties keep their types and computed flags") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CCO"));
  REQUIRE(mol);
  mol->setProp("int", 3);
  mol->setProp("unsigned", 4u);
  mol->setProp("double", 2.5);
  mol->setProp("bool", true);
  mol->setProp("string", std::string("text"));
  mol->setProp("vector", std::vector<int>{1, 2, 3});
  mol->setProp("computed", 7, true);
  mol->getAtomWithIdx(0)->setAtomMapNum(5);
  mol->getAtomWithIdx(2)->setAtomMapNum(6);
  mol->getAtomWithIdx(1)->setProp("label", std::string("middle"));
  mol->getAtomWithIdx(0)->setProp("rank", 1, true);
  mol->getAtomWithIdx(1)->setProp("rank", 2, true);
  mol->getAtomWithIdx(0)->setProp("partly", 1.5);
  mol->getAtomWithIdx(1)->setProp("partly", 2.5, true);
  mol->getBondWithIdx(1)->setProp("weight", 0.5);

  const RDMol converted = toRDMol(*mol);
  CHECK(converted.getAtomMapNum(0) == 5);
  CHECK(converted.getAtomMapNum(1) == 0);
  CHECK(converted.getAtomMapNum(2) == 6);
  auto atomProperty = [&converted](const char *name) {
    for (auto it = converted.beginProps(true, RDProperties::Scope::ATOM);
         it != converted.endProps(); ++it) {
      if (it->name() == name) {
        return *it;
      }
    }
    FAIL("no atom property " << name);
    return RDProperties::Property();
  };
  CHECK(atomProperty("partly").getRawType() ==
        RDProperties::PropertyType::DOUBLE);
  CHECK(atomProperty("rank").isComputed(0));
  CHECK(!atomProperty("partly").isComputed(0));
  CHECK(atomProperty("partly").isComputed(1));

  roundTrip(*mol);
}

TEST_CASE("Conformers keep their IDs and dimensionality") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  for (const auto &[id, is3D, offset] :
       {std::tuple{5u, true, 0.0}, std::tuple{9u, false, 1.0}}) {
    auto *conformer = new Conformer(2);
    conformer->setId(id);
    conformer->set3D(is3D);
    conformer->setAtomPos(0, RDGeom::Point3D(offset, 0.25, is3D ? 1.0 : 0.0));
    conformer->setAtomPos(1, RDGeom::Point3D(1.4 + offset, -0.5, 0.0));
    mol->addConformer(conformer, false);
  }
  const RDMol converted = toRDMol(*mol);
  CHECK(converted.getConformerId(0) == 5);
  CHECK(converted.getConformerId(1) == 9);
  CHECK(!converted.is3DConformer(9));
  roundTrip(*mol);
}

TEST_CASE("Conformers that share an ID stay separate") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  const bool firstIs3D = GENERATE(true, false);
  for (uint32_t i = 0; i < 3; ++i) {
    auto *conformer = new Conformer(2);
    conformer->set3D((i % 2 == 0) == firstIs3D);
    conformer->setAtomPos(0, RDGeom::Point3D(i, 1.0, 2.0));
    conformer->setAtomPos(1, RDGeom::Point3D(3.0, i, 4.0));
    mol->addConformer(conformer, false);
  }
  roundTrip(*mol);

  SECTION("when inserted into another molecule") {
    RWMol expected;
    expected.insertMol(*mol);
    RDMol actual;
    actual.insertMol(toRDMol(*mol));
    checkSame(expected, actual);
  }
  SECTION("when one is removed") {
    RDMol actual = toRDMol(*mol);
    mol->removeConformer(0);
    actual.removeConformer(0);
    checkSame(*mol, actual);
  }
}

TEST_CASE("Substance groups keep their contents") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CC(C)CO"));
  REQUIRE(mol);
  SubstanceGroup polymer(mol.get(), "SRU");
  polymer.setProp("LABEL", std::string("n"));
  polymer.setProp("CONNECT", std::string("HT"));
  polymer.addAtomWithIdx(1);
  polymer.addAtomWithIdx(2);
  polymer.addBondWithIdx(0);
  polymer.addBondWithIdx(2);
  polymer.addBracket({RDGeom::Point3D(0, 1, 0), RDGeom::Point3D(0, -1, 0),
                      RDGeom::Point3D(0, 0, 0)});
  polymer.addCState(0, RDGeom::Point3D(0.5, 0.5, 0));
  addSubstanceGroup(*mol, polymer);

  SubstanceGroup superatom(mol.get(), "SUP");
  superatom.setProp("LABEL", std::string("OH"));
  superatom.addAtomWithIdx(4);
  superatom.addBondWithIdx(3);
  superatom.addAttachPoint(4, 3, "1");
  superatom.setIsValid(false);
  addSubstanceGroup(*mol, superatom);

  const auto back = roundTrip(*mol);
  CHECK(MolToCXSmiles(*back) == MolToCXSmiles(*mol));
}

TEST_CASE("Stereo groups keep their read and write IDs") {
  const std::unique_ptr<RWMol> mol(
      SmilesToMol("C[C@@H](O)[C@H](C)F |o1:1,&2:3|"));
  REQUIRE(mol);
  std::vector<StereoGroup> groups = mol->getStereoGroups();
  REQUIRE(groups.size() == 2);
  groups[0].setWriteId(7);
  groups[1].setWriteId(8);
  mol->setStereoGroups(std::move(groups));
  const RDMol converted = toRDMol(*mol);
  REQUIRE(converted.getStereoGroups() != nullptr);
  CHECK(converted.getStereoGroups()->getWriteID(0) == 7);
  CHECK(converted.getStereoGroups()->getReadID(1) == 2);
  roundTrip(*mol);
}

TEST_CASE("Monomer information and bookmarks are kept") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("NCC(=O)O"));
  REQUIRE(mol);
  mol->getAtomWithIdx(0)->setMonomerInfo(
      new AtomPDBResidueInfo(" N  ", 1, "", "GLY", 7, "A"));
  mol->getAtomWithIdx(1)->setMonomerInfo(new AtomMonomerInfo(
      AtomMonomerInfo::AtomMonomerType::OTHER, "carbon"));
  mol->setAtomBookmark(mol->getAtomWithIdx(1), 3);
  mol->setAtomBookmark(mol->getAtomWithIdx(0), 3);
  mol->setAtomBookmark(mol->getAtomWithIdx(4), 11);
  mol->setBondBookmark(mol->getBondWithIdx(2), 2);
  roundTrip(*mol);
}

TEST_CASE("Atom and bond flags are kept") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CCO"));
  REQUIRE(mol);
  mol->getAtomWithIdx(1)->setFlags(0x8000000000000001ULL);
  mol->getBondWithIdx(0)->setFlags(42);
  roundTrip(*mol);
}

TEST_CASE("Converting a molecule RDMol cannot hold throws") {
  SECTION("macro atom information") {
    const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
    REQUIRE(mol);
    mol->getAtomWithIdx(0)->setMacroAtomInfo(new MacroAtomInfo());
    CHECK_THROWS_WITH(
        toRDMol(*mol),
        ContainsSubstring("does not support macro atom information"));
  }
  SECTION("a conformer ID too large for RDMol") {
    const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
    REQUIRE(mol);
    auto *conformer = new Conformer(2);
    conformer->setId(3000000000u);
    mol->addConformer(conformer, false);
    CHECK_THROWS_WITH(toRDMol(*mol),
                      ContainsSubstring("conformer ID 3000000000 does not fit"));
  }
  SECTION("bonds out of index order") {
    const std::unique_ptr<RWMol> mol(SmilesToMol("CC(C)C"));
    REQUIRE(mol);
    RDMol converted = toRDMol(*mol);
    // Swap the order of the central atom's first two bonds.
    const uint32_t start = converted.getAtomBondStartsVector()[1];
    auto &bonds = converted.getBondDataIndicesVector();
    auto &neighbors = converted.getOtherAtomIndicesVector();
    std::swap(bonds[start], bonds[start + 1]);
    std::swap(neighbors[start], neighbors[start + 1]);
    CHECK_THROWS_WITH(toRWMol(converted),
                      ContainsSubstring("bonds to be in index order"));
  }
}

namespace {

using Removal = std::pair<std::vector<uint32_t>, std::vector<uint32_t>>;

//! Removes \c atoms, their bonds, and \c bonds from \c mol one call at a time:
//! the bonds, then the atoms, each in decreasing index order. Removing an
//! atom clears computed properties if \c clearProps.
void removeOneAtATime(RDMol &mol, const Removal &removal,
                      bool clearProps = true) {
  const auto &[atoms, bonds] = removal;
  std::set<uint32_t> allBonds(bonds.begin(), bonds.end());
  for (uint32_t atom : atoms) {
    const auto [begin, end] = mol.getAtomBonds(atom);
    allBonds.insert(begin, end);
  }
  for (auto it = allBonds.rbegin(); it != allBonds.rend(); ++it) {
    mol.removeBond(*it);
  }
  const std::set<uint32_t> atomSet(atoms.begin(), atoms.end());
  for (auto it = atomSet.rbegin(); it != atomSet.rend(); ++it) {
    mol.removeAtom(*it, clearProps);
  }
}

//! Removes \c atoms, their bonds, and \c bonds from ROMol's \c mol one call at
//! a time, as removeOneAtATime does for an RDMol.
void removeOneAtATime(RWMol &mol, const Removal &removal,
                      bool clearProps = true) {
  const auto &[atoms, bonds] = removal;
  std::set<uint32_t> allBonds(bonds.begin(), bonds.end());
  for (uint32_t atom : atoms) {
    for (const Bond *bond : mol.atomBonds(mol.getAtomWithIdx(atom))) {
      allBonds.insert(bond->getIdx());
    }
  }
  for (auto it = allBonds.rbegin(); it != allBonds.rend(); ++it) {
    const Bond *bond = mol.getBondWithIdx(*it);
    mol.removeBond(bond->getBeginAtomIdx(), bond->getEndAtomIdx());
  }
  const std::set<uint32_t> atomSet(atoms.begin(), atoms.end());
  for (auto it = atomSet.rbegin(); it != atomSet.rend(); ++it) {
    mol.removeAtom(mol.getAtomWithIdx(*it), clearProps);
  }
}

//! Removes \c atoms and \c bonds from \c mol in one batch edit.
void removeInBatch(RDMol &mol, const Removal &removal) {
  mol.beginBatchEdit();
  for (uint32_t atom : removal.first) {
    mol.removeAtom(atom);
  }
  for (uint32_t bond : removal.second) {
    mol.removeBond(bond);
  }
  mol.commitBatchEdit();
}

//! Removes \c atoms and \c bonds from ROMol's \c mol in one batch edit.
void removeInBatch(RWMol &mol, const Removal &removal) {
  mol.beginBatchEdit();
  for (uint32_t atom : removal.first) {
    mol.removeAtom(atom);
  }
  for (uint32_t bond : removal.second) {
    const Bond *removed = mol.getBondWithIdx(bond);
    mol.removeBond(removed->getBeginAtomIdx(), removed->getEndAtomIdx());
  }
  mol.commitBatchEdit();
}

//! Clears E and Z from bonds without stereo atoms. When ROMol removes a stereo
//! atom, it clears only cis and trans.
void clearLabelsWithoutAtoms(ROMol &mol) {
  for (auto bond : mol.bonds()) {
    if ((bond->getStereo() == Bond::STEREOE ||
         bond->getStereo() == Bond::STEREOZ) &&
        bond->getStereoAtoms().empty()) {
      bond->setStereo(Bond::STEREONONE);
    }
  }
}

//! Every \c step'th index below \c count, from \c offset.
std::vector<uint32_t> every(uint32_t count, uint32_t step, uint32_t offset) {
  std::vector<uint32_t> result;
  for (uint32_t i = offset; i < count; i += step) {
    result.push_back(i);
  }
  return result;
}

//! Removals from \c mol: none, every atom, every bond, regular subsets, a
//! removal that marks atoms and bonds twice, and random subsets.
std::vector<Removal> removalsFor(const RDMol &mol, std::mt19937 &rng) {
  const uint32_t numAtoms = mol.getNumAtoms();
  const uint32_t numBonds = mol.getNumBonds();
  std::vector<Removal> result{
      {{}, {}},
      {every(numAtoms, 1, 0), {}},
      {{}, every(numBonds, 1, 0)},
      {every(numAtoms, 3, 0), {}},
      {{}, every(numBonds, 2, 1)},
      {every(numAtoms, 4, 1), every(numBonds, 3, 2)},
  };
  if (numAtoms > 1 && numBonds > 0) {
    result.push_back({{numAtoms - 1, 0, numAtoms - 1}, {0, 0}});
  }
  for (int trial = 0; trial < 6; ++trial) {
    Removal removal;
    for (uint32_t atom = 0; atom < numAtoms; ++atom) {
      if (rng() % 100 < 30) {
        removal.first.push_back(atom);
      }
    }
    for (uint32_t bond = 0; bond < numBonds; ++bond) {
      if (rng() % 100 < 25) {
        removal.second.push_back(bond);
      }
    }
    result.push_back(std::move(removal));
  }
  return result;
}

//! Molecules carrying the state that removing atoms and bonds updates.
std::vector<std::unique_ptr<RWMol>> batchEditInputs() {
  std::vector<std::string> smiles = corpus();
  smiles.insert(smiles.end(),
                {"CCC(C)C(C)CC |Sg:n:2,3::ht,Sg:n:4,5::hh|",
                 "CCOCC |SgD:2:PieceName:val::::,SgD:0,1:other:x::::|",
                 "CCO |atomProp:0.p1.5:2.p2.x|",
                 "C[C@H](F)C[C@@H](Cl)C[C@H](Br)C |o1:1,&1:4,&2:7|",
                 "C/C=C/C=C/C", "C1CC2CCC1CC2", "c1ccccc1.C[Fe]"});
  std::vector<std::unique_ptr<RWMol>> mols;
  for (const auto &text : smiles) {
    std::unique_ptr<RWMol> mol(SmilesToMol(text));
    REQUIRE(mol);
    mols.push_back(std::move(mol));
  }

  // Hydrogens, conformers, and computed properties.
  auto withHs = std::make_unique<RWMol>(*mols[5]);
  MolOps::addHs(*withHs);
  auto *conformer = new Conformer(withHs->getNumAtoms());
  for (uint32_t i = 0; i < withHs->getNumAtoms(); ++i) {
    conformer->setAtomPos(i, RDGeom::Point3D(i, 2.0 * i, -1.0 * i));
  }
  withHs->addConformer(conformer, true);
  auto *second = new Conformer(*conformer);
  second->setId(9);
  second->set3D(false);
  withHs->addConformer(second, false);
  withHs->getAtomWithIdx(1)->setProp("rank", 2, true);
  withHs->getAtomWithIdx(4)->setProp("rank", 5, true);
  withHs->getBondWithIdx(2)->setProp("weight", 0.5, true);
  withHs->getBondWithIdx(3)->setProp("label", std::string("kept"));
  mols.push_back(std::move(withHs));

  // Nested substance groups, a superatom, and a polymer's crossing state.
  std::unique_ptr<RWMol> grouped(SmilesToMol("CC(C)COCC"));
  REQUIRE(grouped);
  SubstanceGroup polymer(grouped.get(), "SRU");
  polymer.setProp("index", 1u);
  polymer.addAtomWithIdx(1);
  polymer.addAtomWithIdx(2);
  polymer.addBondWithIdx(0);
  polymer.addBondWithIdx(2);
  polymer.addCState(0, RDGeom::Point3D(0.5, 0.5, 0));
  addSubstanceGroup(*grouped, polymer);
  SubstanceGroup child(grouped.get(), "DAT");
  child.setProp("index", 2u);
  child.setProp("PARENT", 1u);
  child.addAtomWithIdx(5);
  addSubstanceGroup(*grouped, child);
  SubstanceGroup grandchild(grouped.get(), "DAT");
  grandchild.setProp("index", 3u);
  grandchild.setProp("PARENT", 2u);
  grandchild.addAtomWithIdx(6);
  addSubstanceGroup(*grouped, grandchild);
  SubstanceGroup superatom(grouped.get(), "SUP");
  superatom.addAtomWithIdx(4);
  superatom.addBondWithIdx(3);
  superatom.addAttachPoint(4, 3, "1");
  addSubstanceGroup(*grouped, superatom);
  mols.push_back(std::move(grouped));

  // Stereo groups with bonds, as atropisomers have.
  std::unique_ptr<RWMol> axial(SmilesToMol("C[C@H](F)CC(C)CC(Br)CC"));
  REQUIRE(axial);
  std::vector<StereoGroup> stereoGroups;
  stereoGroups.emplace_back(
      StereoGroupType::STEREO_OR, std::vector<Atom *>{axial->getAtomWithIdx(1)},
      std::vector<Bond *>{axial->getBondWithIdx(3), axial->getBondWithIdx(7)},
      1);
  stereoGroups.emplace_back(
      StereoGroupType::STEREO_AND, std::vector<Atom *>{},
      std::vector<Bond *>{axial->getBondWithIdx(5), axial->getBondWithIdx(8)},
      1);
  axial->setStereoGroups(std::move(stereoGroups));
  mols.push_back(std::move(axial));

  // Monomer information and bookmarks.
  std::unique_ptr<RWMol> residue(SmilesToMol("NCC(=O)OCC"));
  REQUIRE(residue);
  residue->getAtomWithIdx(0)->setMonomerInfo(
      new AtomPDBResidueInfo(" N  ", 1, "", "GLY", 7, "A"));
  residue->getAtomWithIdx(3)->setMonomerInfo(
      new AtomMonomerInfo(AtomMonomerInfo::AtomMonomerType::OTHER, "oxygen"));
  residue->getAtomWithIdx(6)->setMonomerInfo(
      new AtomPDBResidueInfo(" C  ", 7, "", "ETH", 8, "B"));
  residue->setAtomBookmark(residue->getAtomWithIdx(1), 3);
  residue->setAtomBookmark(residue->getAtomWithIdx(0), 3);
  residue->setAtomBookmark(residue->getAtomWithIdx(5), 3);
  residue->setAtomBookmark(residue->getAtomWithIdx(4), 11);
  residue->setBondBookmark(residue->getBondWithIdx(2), 2);
  residue->setBondBookmark(residue->getBondWithIdx(5), 2);
  residue->setBondBookmark(residue->getBondWithIdx(0), 4);
  mols.push_back(std::move(residue));

  // A mol file bond to several of a ring's atoms.
  auto &haptic = *mols[corpus().size() + 6];
  haptic.getBondWithIdx(6)->setProp(common_properties::_MolFileBondEndPts,
                                    std::string("(4 1 3 4 6)"));
  haptic.getBondWithIdx(6)->setProp(common_properties::_MolFileBondAttach,
                                    std::string("ALL"));
  return mols;
}

}  // namespace

TEST_CASE("Removing atoms and bonds matches ROMol") {
  std::mt19937 rng(42);
  for (const auto &mol : batchEditInputs()) {
    const RDMol original = toRDMol(*mol);
    for (const auto &removal : removalsFor(original, rng)) {
      CAPTURE(MolToCXSmiles(*mol), removal.first, removal.second);
      {
        INFO("in a batch edit");
        RWMol expected(*mol);
        removeInBatch(expected, removal);
        clearLabelsWithoutAtoms(expected);
        RDMol actual(original);
        removeInBatch(actual, removal);
        checkSame(expected, actual);
      }
      for (bool clearProps : {true, false}) {
        INFO("one call at a time, clearProps " << clearProps);
        RWMol expected(*mol);
        removeOneAtATime(expected, removal, clearProps);
        clearLabelsWithoutAtoms(expected);
        if (!removal.first.empty()) {
          // RDMol resets its ring information whenever it removes an atom;
          // ROMol keeps it, unrenumbered, after removing an atom with no bonds.
          expected.getRingInfo()->reset();
        }
        RDMol actual(original);
        removeOneAtATime(actual, removal, clearProps);
        checkSame(expected, actual);
      }
    }
  }
}

TEST_CASE("Removing a double bond's stereo atom clears its stereo") {
  // Legacy perception labels the bond Z or E, and the other one cis or trans.
  const bool legacy = GENERATE(true, false);
  UseLegacyStereoPerceptionFixture useLegacy(legacy);
  const std::unique_ptr<RWMol> mol(SmilesToMol("FC=CBr.F/C(Cl)=C/Br"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  const auto bondIdx = mol->getBondBetweenAtoms(5, 7)->getIdx();
  const auto stereo = rdmol.getBond(bondIdx).getStereo();
  CHECK(stereo > BondEnums::BondStereo::STEREOANY);
  CHECK((stereo < BondEnums::BondStereo::STEREOCIS) == legacy);
  rdmol.removeBond(mol->getBondBetweenAtoms(7, 8)->getIdx());
  CHECK(rdmol.getBond(bondIdx).getStereo() ==
        BondEnums::BondStereo::STEREONONE);
  CHECK(!rdmol.getBond(bondIdx).hasStereoAtoms());
}

TEST_CASE("Removing a conformer keeps the others in order, as ROMol does") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
  REQUIRE(mol);
  for (bool sequentialIds : {true, false}) {
    for (uint32_t removed = 0; removed < 3; ++removed) {
      CAPTURE(sequentialIds, removed);
      RWMol expected(*mol);
      for (uint32_t i = 0; i < 3; ++i) {
        auto *conformer = new Conformer(2);
        conformer->setAtomPos(0, RDGeom::Point3D(i, 0.0, 0.0));
        conformer->setAtomPos(1, RDGeom::Point3D(0.0, i, 1.0));
        conformer->setId(sequentialIds ? i : 5 + 2 * i);
        expected.addConformer(conformer, false);
      }
      RDMol actual = toRDMol(expected);
      const uint32_t id = sequentialIds ? removed : 5 + 2 * removed;
      expected.removeConformer(id);
      actual.removeConformer(id);
      checkSame(expected, actual);
    }
  }
}

TEST_CASE("Removing hydrogens clears the stereo-done state, as ROMol does") {
  std::unique_ptr<RWMol> expected(SmilesToMol("F[C@H](Cl)C"));
  REQUIRE(expected);
  MolOps::addHs(*expected);
  expected->setProp(common_properties::_StereochemDone, 1, true);
  RDMol actual = toRDMol(*expected);
  REQUIRE(actual.getIsStereochemDone());
  MolOps::removeHs(*expected, MolOps::RemoveHsParameters());
  MolOps::removeHs(actual);
  CHECK(!expected->hasProp(common_properties::_StereochemDone));
  CHECK(!actual.getIsStereochemDone());
}

TEST_CASE("A batch edit keeps the remaining atoms' and bonds' queries") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CCOCCN"));
  REQUIRE(mol);
  const auto describe = [](const RDMol &rdmol) {
    std::vector<std::string> result;
    for (uint32_t atom = 0; atom < rdmol.getNumAtoms(); ++atom) {
      const auto *query = rdmol.getAtomQuery(atom);
      result.push_back(query ? query->getDescription() : "");
    }
    for (uint32_t bond = 0; bond < rdmol.getNumBonds(); ++bond) {
      const auto *query = rdmol.getBondQuery(bond);
      result.push_back(query ? query->getDescription() : "");
    }
    return result;
  };
  RDMol original = toRDMol(*mol);
  for (uint32_t atom : {0u, 2u, 3u, 5u}) {
    auto query = std::make_unique<RDMol::QUERYATOM_QUERY>();
    query->setDescription("atom " + std::to_string(atom));
    original.setAtomQuery(atom, std::move(query));
  }
  for (uint32_t bond : {1u, 2u, 4u}) {
    auto query = std::make_unique<RDMol::QUERYBOND_QUERY>();
    query->setDescription("bond " + std::to_string(bond));
    original.setBondQuery(bond, std::move(query));
  }
  const Removal removal{{2}, {4}};
  RDMol expected(original);
  removeOneAtATime(expected, removal);
  RDMol actual(original);
  removeInBatch(actual, removal);
  CHECK(describe(actual) == describe(expected));
  CHECK(describe(actual) ==
        std::vector<std::string>{"atom 0", "", "atom 3", "", "atom 5", "", ""});
}

#ifdef RDK_BUILD_THREADSAFE_SSS
namespace {

//! Returns what const RDMol methods, and the functions that take a const
//! RDMol, report about \c mol, as text.
std::string describeConst(const RDMol &mol) {
  using RDProperties::Scope;
  std::ostringstream out;
  auto write = [&out](const PropMap &props) {
    for (const auto &[name, value] : props) {
      const auto &[tag, text, computed] = value;
      out << name << '=' << tag << ':' << text << ':' << computed << ' ';
    }
    out << '\n';
  };
  write(propsOf(mol, Scope::MOL));
  for (uint32_t atom = 0; atom < mol.getNumAtoms(); ++atom) {
    out << mol.hasAtomValenceViolation(atom);
    if (!mol.getAtom(atom).needsUpdatePropertyCache()) {
      out << ' ' << mol.getAtomNumHs(atom, AtomEnums::NeighborType::ALL) << ' '
          << mol.getAtomDegree(atom, AtomEnums::NeighborType::ALL) << ' '
          << mol.getAtomValence(atom, AtomEnums::NeighborType::ALL);
    }
    out << ' ';
    write(propsOf(mol, Scope::ATOM, atom));
  }
  for (uint32_t bond = 0; bond < mol.getNumBonds(); ++bond) {
    write(propsOf(mol, Scope::BOND, bond));
  }
  for (const auto &group : mol.getSubstanceGroups()) {
    write(propsOf(group));
  }
  for (const double distance : MolOps::getDistanceMat(mol, true, true)) {
    out << distance << ' ';
  }
  out << '\n';
  // The conversion reads atoms, bonds, conformers, rings, and groups.
  out << MolToCXSmiles(toRWMol(mol));
  return out.str();
}

}  // namespace

TEST_CASE("Const RDMol methods and functions can run on several threads",
          "[threads]") {
  std::vector<std::unique_ptr<RWMol>> sources;
  for (const auto &smiles : corpus()) {
    sources.emplace_back(SmilesToMol(smiles));
  }
  auto &withGroup = sources.emplace_back(SmilesToMol("CCO"));
  REQUIRE(withGroup);
  SubstanceGroup group(withGroup.get(), "DAT");
  group.setProp("FIELDNAME", std::string("label"));
  group.addAtomWithIdx(2);
  addSubstanceGroup(*withGroup, group);

  constexpr int numThreads = 4;
  for (const auto &source : sources) {
    REQUIRE(source);
    INFO(MolToCXSmiles(*source));
    const RDMol mol = toRDMol(*source);
    const std::string expected = describeConst(mol);
    std::vector<std::future<std::string>> results;
    for (int thread = 0; thread < numThreads; ++thread) {
      results.push_back(
          std::async(std::launch::async, describeConst, std::cref(mol)));
    }
    // Catch2 assertions are not thread-safe, so they run here.
    for (auto &result : results) {
      CHECK(result.get() == expected);
    }
  }
}
#endif

TEST_CASE("Empty molecules convert") {
  const RWMol empty;
  const RDMol converted = toRDMol(empty);
  CHECK(converted.getNumAtoms() == 0);
  roundTrip(empty);
}

TEST_CASE("Bond valence contributions match ROMol") {
  const int type = GENERATE(range(0, int(Bond::ZERO) + 1));
  const auto bondType = static_cast<Bond::BondType>(type);
  INFO(bondType);
  RWMol mol;
  mol.addAtom(new Atom(26), false, true);
  mol.addAtom(new Atom(6), false, true);
  mol.addBond(0, 1, bondType);
  const RDMol converted = toRDMol(mol);
  CHECK(getTwiceBondType(converted.getBond(0).getBondType()) ==
        2 * mol.getBondWithIdx(0)->getBondTypeAsDouble());
  for (const unsigned int atomIdx : {0u, 1u}) {
    CHECK(converted.getBond(0).getTwiceValenceContrib(atomIdx) ==
          2 * mol.getBondWithIdx(0)->getValenceContrib(
                  mol.getAtomWithIdx(atomIdx)));
  }
}

TEST_CASE("Aromatic atoms' valences match ROMol's") {
  // The first three have too many bonds however the aromatic ones are drawn.
  const std::string smiles =
      GENERATE("Oc1cc2=[c](=O)c(cccn2)n1", "c1ccc[cH3]c1", "Cc1(C)=NCCCc1",
               "c1ccc[cH2]c1", "c1cccn1C", "c1ccn2cncc2c1", "O=c1ccs(=O)cc1");
  INFO(smiles);
  const v2::SmilesParse::SmilesParserParams params{.sanitize = false,
                                                   .replacements = {}};
  const auto mol = v2::SmilesParse::MolFromSmiles(smiles, params);
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  const auto expected = MolOps::detectChemistryProblems(*mol);
  const auto actual = MolOps::detectChemistryProblems(rdmol);
  REQUIRE(actual.size() == expected.size());
  for (size_t i = 0; i < actual.size(); ++i) {
    CHECK(actual[i]->getType() == expected[i]->getType());
    CHECK(std::string(actual[i]->what()) == expected[i]->what());
  }
  mol->updatePropertyCache(false);
  rdmol.updatePropertyCache(false);
  checkSame(*mol, rdmol);
}

TEST_CASE("Molecules of queries sanitize as ROMol's do") {
  const std::string smarts =
      GENERATE("[#6][#7]", "C-,=N", "CC", "C-C", "[#6]~[#7]", "[#6]@[#7]",
               "[#6]-&@[#7]", "[#6]!-[#7]", "[#6](=O)-,:[#8]",
               "c1ccccc1-,=[#6]", "[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1",
               "C1=CC=CC=C1", "[C;R]~[#8,#7].[$(CO)]-,=[!#6]", "[NX3+]-,=C");
  INFO(smarts);
  const std::unique_ptr<RWMol> mol(SmartsToMol(smarts));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  for (const auto bond : mol->bonds()) {
    for (const auto atom : mol->atoms()) {
      CHECK(rdmol.getTwiceBondValenceContrib(bond->getIdx(), atom->getIdx()) ==
            2 * bond->getValenceContrib(atom));
    }
  }
  MolOps::sanitizeMol(*mol);
  MolOps::sanitizeMol(rdmol);
  checkSame(*mol, rdmol);
}

namespace {

//! SMILES for RDMolFromSmiles: the corpus, NVIDIA's sets, and CXSMILES with
//! wedged and wavy bonds, queries, radicals, coordinate bonds, enhanced stereo,
//! substance groups, and names.
const std::vector<std::string> &parseSmiles() {
  static const std::vector<std::string> smiles = [] {
    std::vector<std::string> res = corpus();
    for (const auto &[s, label] : RDKit::test::benchSmiles()) {
      res.push_back(s);
    }
    res.insert(
        res.end(),
        {"CC(F)Cl |(-1.3,0,;0,0,;0.75,1.3,;0.75,-1.3,),wU:1.2|",
         "CC=CC |(0,0,;1,0,;2,0,;3,0,),w:1.0|", "C[CH2]C |^1:1|",
         "[Pt]1(Cl)(Cl)NN1 |C:3.2,4.3|", "C[C@H](O)[C@@H](C)F |o1:1,&2:3|",
         "CCO |SgD:2:PieceName:Value::::|", "OCC(C)O |Sg:n:1,2::ht:::|",
         "CCO ethanol", "CCO |$;;O_x$| named", "[H]C([H])C", "C[C@H]([H])F",
         "C~C", "C~C/C=C/C", "CO* |$;;star_e$|", "*c1ccccc1 |m:0:1.2.3|",
         "C[C@H](F)* |$;;;Q_e$|",
         // Molecules for which legacy ring finding gives other rings, or the
         // same ones in another order.
         "C12C3C4C5C6C1C1C2C3C4C5C61",
         "C=CCc1ccc(OC(=O)C23CC4CC(CC(C4)C2)C3)c(OC)c1",
         // Wavy bonds and coordinates, whose bond directions are set once the
         // molecule is sanitized.
         "CC=CC |w:0.0|", "C/C=C/C |w:1.0|", "FC=CC=CCl |w:0.0|",
         "CC=CC |(0,0,;1,1,;2,1,;3,0,)|", "CC=CC |(0,0,;1,1,;2,1,;3,2,)|",
         "CC=CC=CC |(0,0,;1,1,;2,1,;3,0,;4,0,;5,1,),w:5.4|",
         "CC=C(C)[H] |(0,0,;1,1,;2,1,;3,0,;3,2,),w:1.0|",
         "FC(Cl)=CC |(0,0,0;1,1,0;0,2,0;2,1,0;3,0,0.5),w:0.0|",
         "CC=CC |(0,1,;1,1,;2,1,;3,0,),w:3.2|", "C1CCCCCCC=CC1 |w:6.6|",
         // Two conformers that differ in the double bond's stereo. The first 2D
         // one gives the directions, or else the first.
         "CC=CC(C)F |(0,0,0;1,1,0;2,1,0;3,0,1;4,0,0;3,-1,0),"
         "(0,0,;1,1,;2,1,;3,2,;4,2,;3,3,),w:3.4|",
         "CC=CC(C)F |(0,0,0;1,1,0;2,1,0;3,0,1;4,0,0;3,-1,0),"
         "(0,0,0;1,1,0;2,1,0;3,2,1;4,2,0;3,3,0),w:3.4|",
         // Queries for an atom's own count, which hydrogen removal changes.
         "[H]C([H])(C)C1CC1 |s:1:*|", "C1CC1CC([H])C |rb:2:*,s:4:*|",
         "*C1CCC2CCCCC2C1 |rb:4:*,1:*|"});
    return res;
  }();
  return smiles;
}

}  // namespace

//! RDMolFromSmiles finds rings and perceives stereo without legacy modes,
//! whatever ROMol's switches say, and otherwise matches ROMol's parser.
TEST_CASE("RDMolFromSmiles matches MolFromSmiles without legacy modes") {
  const auto [sanitize, removeHs, skipCleanup] =
      GENERATE(table<bool, bool, bool>({{true, true, false},
                                        {false, true, false},
                                        {true, false, false},
                                        {false, false, false},
                                        {true, true, true}}));
  CAPTURE(sanitize, removeHs, skipCleanup);
  v2::SmilesParse::SmilesParserParams params;
  params.sanitize = sanitize;
  params.removeHs = removeHs;
  params.skipCleanup = skipCleanup;
  for (const auto &smiles : parseSmiles()) {
    INFO(smiles);
    std::unique_ptr<RWMol> expected;
    try {
      UseLegacyStereoPerceptionFixture newStereo(false);
      UseLegacyRingFindingFixture newRings;
      MolOps::setUseLegacyRingFinding(false);
      expected = v2::SmilesParse::MolFromSmiles(smiles, params);
    } catch (const MolSanitizeException &) {
      CHECK_THROWS_AS(v2::SmilesParse::RDMolFromSmiles(smiles, params),
                      MolSanitizeException);
      continue;
    }
    REQUIRE(expected);
    // RDMol's stereo perception stores no _potentialStereo.
    expected->clearProp("_potentialStereo");
    for (const bool legacy : {false, true}) {
      INFO("legacy modes " << legacy);
      UseLegacyStereoPerceptionFixture stereo(legacy);
      UseLegacyRingFindingFixture rings;
      MolOps::setUseLegacyRingFinding(legacy);
      const auto actual = v2::SmilesParse::RDMolFromSmiles(smiles, params);
      REQUIRE(actual);
      checkSame(*expected, *actual);
    }
  }
}

TEST_CASE("RDMolFromSmiles takes MolFromSmiles's parameters") {
  v2::SmilesParse::SmilesParserParams params;
  SECTION("replacements") {
    // CC{Q}C becomes CCOCCOC.
    params.replacements = {{"{Q}", "OCCO"}};
    const auto mol = v2::SmilesParse::RDMolFromSmiles("CC{Q}C", params);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 7);
  }
  SECTION("parseName") {
    const std::string_view nameToken = common_properties::_Name;
    std::string name;
    const auto named = v2::SmilesParse::RDMolFromSmiles("CCO ethanol", params);
    REQUIRE(named);
    CHECK(named->getMolPropIfPresent(nameToken, name));
    CHECK(name == "ethanol");
    // With parseName off, text after the SMILES is a CXSMILES error.
    params.parseName = false;
    CHECK_THROWS_AS(v2::SmilesParse::RDMolFromSmiles("CCO ethanol", params),
                    SmilesParseException);
    params.strictCXSMILES = false;
    const auto unnamed =
        v2::SmilesParse::RDMolFromSmiles("CCO ethanol", params);
    REQUIRE(unnamed);
    CHECK_FALSE(unnamed->getMolPropIfPresent(nameToken, name));
  }
  SECTION("allowCXSMILES") {
    // Without CXSMILES, the extension is read as the name.
    params.allowCXSMILES = false;
    const auto mol =
        v2::SmilesParse::RDMolFromSmiles("CO |(0,0,0;1.4,0,0)|", params);
    REQUIRE(mol);
    CHECK(mol->getNumConformers() == 0);
  }
  SECTION("strictCXSMILES") {
    CHECK_THROWS_AS(v2::SmilesParse::RDMolFromSmiles("CC |foo|", params),
                    SmilesParseException);
    params.strictCXSMILES = false;
    const auto mol = v2::SmilesParse::RDMolFromSmiles("CC |foo|", params);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 2);
  }
}

TEST_CASE("RDMolFromSmiles fails as MolFromSmiles does") {
  SECTION("a syntax error gives null") {
    CHECK_FALSE(v2::SmilesParse::RDMolFromSmiles("C1CC"));
    CHECK_FALSE(v2::SmilesParse::RDMolFromSmiles("CC(C"));
  }
  SECTION("failed sanitization throws") {
    CHECK_THROWS_AS(v2::SmilesParse::RDMolFromSmiles("c1cccc1"),
                    KekulizeException);
    CHECK_THROWS_AS(v2::SmilesParse::RDMolFromSmiles("CN(C)(C)C"),
                    AtomValenceException);
  }
}

namespace {

//! The files with one of the extensions in a directory of FileParsers and the
//! directories in it.
std::vector<std::filesystem::path> testFiles(
    const std::string &relative, const std::set<std::string> &extensions) {
  const auto root = std::filesystem::path(std::getenv("RDBASE")) /
                    "Code/GraphMol/FileParsers" / relative;
  std::vector<std::filesystem::path> res;
  for (const auto &entry :
       std::filesystem::recursive_directory_iterator(root)) {
    if (extensions.contains(entry.path().extension().string())) {
      res.push_back(entry.path());
    }
  }
  std::ranges::sort(res);
  return res;
}

//! The text of every mol file and SD file record in a directory of test data
//! and the directories in it, with the file it is from.
std::vector<std::pair<std::string, std::string>> molBlocks(
    const std::string &relative) {
  std::vector<std::pair<std::string, std::string>> res;
  for (const auto &path : testFiles(relative, {".mol", ".sdf"})) {
    std::ifstream stream(path);
    std::string block;
    std::string line;
    const auto add = [&] {
      if (!block.empty()) {
        res.emplace_back(path.filename().string(), std::move(block));
      }
      block.clear();
    };
    while (std::getline(stream, line)) {
      if (line.starts_with("$$$$")) {
        add();
      } else {
        block += line + '\n';
      }
    }
    add();
  }
  return res;
}

//! Returns what \c read returns, or null and the error it throws.
template <class Read>
auto moleculeOrError(Read &&read) {
  std::pair<decltype(read()), std::string> res;
  try {
    res.first = read();
  } catch (const std::exception &error) {
    res.second = std::string(typeid(error).name()) + ": " + error.what();
  }
  return res;
}

//! moleculeOrError with v1's legacy modes on or off.
template <class Read>
auto readWithModes(bool legacy, Read &&read) {
  UseLegacyStereoPerceptionFixture stereo(legacy);
  UseLegacyRingFindingFixture rings;
  MolOps::setUseLegacyRingFinding(legacy);
  return moleculeOrError(std::forward<Read>(read));
}

//! Checks that an RDMol read with v2's functions is what v1 reads without
//! legacy modes.
void checkSameRead(RWMol &expected, const RDMol &actual) {
  // Without sanitization, v1's explicit valences omit the hydrogens that come
  // from the atoms' valence fields.
  for (auto atom : expected.atoms()) {
    if (atom->getNoImplicit() && !atom->needsUpdatePropertyCache()) {
      atom->calcExplicitValence(false);
    }
  }
  // RDMol's stereo perception stores no _potentialStereo.
  expected.clearProp("_potentialStereo");
  checkSame(expected, actual);
  const RWMol back = toRWMol(actual);
  for (const Atom *atom : expected.atoms()) {
    CHECK(describeQuery(back.getAtomWithIdx(atom->getIdx())) ==
          describeQuery(atom));
  }
  for (const Bond *bond : expected.bonds()) {
    CHECK(describeQuery(back.getBondWithIdx(bond->getIdx())) ==
          describeQuery(bond));
  }
}

}  // namespace

//! RDMolFromMolBlock finds rings and perceives stereo without legacy modes,
//! whatever ROMol's switches say, and otherwise matches ROMol's parser.
TEST_CASE("RDMolFromMolBlock matches MolFromMolBlock without legacy modes") {
  const RDLog::LogStateSetter quiet;
  const std::string directory = GENERATE("test_data", "sgroup_test_data");
  const auto [sanitize, removeHs, strictParsing, expandAttachmentPoints] =
      GENERATE(table<bool, bool, bool, bool>({{true, true, true, false},
                                              {true, false, false, false},
                                              {false, false, true, true},
                                              {true, true, false, true}}));
  CAPTURE(sanitize, removeHs, strictParsing, expandAttachmentPoints);
  v2::FileParsers::MolFileParserParams params;
  params.sanitize = sanitize;
  params.removeHs = removeHs;
  params.strictParsing = strictParsing;
  params.expandAttachmentPoints = expandAttachmentPoints;
  size_t read = 0;
  for (const auto &[name, block] : molBlocks(directory)) {
    INFO(name);
    const auto [expected, expectedError] = readWithModes(
        false, [&] { return v2::FileParsers::MolFromMolBlock(block, params); });
    for (const bool legacy : {false, true}) {
      INFO("legacy modes " << legacy);
      const auto [actual, actualError] = readWithModes(legacy, [&] {
        return v2::FileParsers::RDMolFromMolBlock(block, params);
      });
      CHECK(actualError == expectedError);
      REQUIRE((actual != nullptr) == (expected != nullptr));
      if (expected) {
        checkSameRead(*expected, *actual);
        ++read;
      }
    }
  }
  CHECK(read > 0);
}

TEST_CASE("RDMolFromMolDataStream leaves the stream as v1's does") {
  const std::string block = R"CTAB(first
     RDKit          2D

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
)CTAB";
  std::istringstream stream(block + block + block);
  unsigned int line = 0;
  const auto first = v2::FileParsers::RDMolFromMolDataStream(stream, line);
  REQUIRE(first);
  CHECK(first->getNumAtoms() == 2);
  CHECK(line == 8);
  const auto second = v2::FileParsers::MolFromMolDataStream(stream, line);
  REQUIRE(second);
  CHECK(second->getNumAtoms() == 2);
  CHECK(line == 16);
  REQUIRE(v2::FileParsers::RDMolFromMolDataStream(stream, line));
  CHECK_FALSE(v2::FileParsers::RDMolFromMolDataStream(stream, line));
}

TEST_CASE("RDMolFromMolFile matches MolFromMolFile") {
  const auto path = std::string(std::getenv("RDBASE")) +
                    "/Code/GraphMol/FileParsers/test_data/"
                    "ChiralityAndBondDir1a.mol";
  UseLegacyStereoPerceptionFixture newStereo(false);
  for (const bool sanitize : {true, false}) {
    CAPTURE(sanitize);
    v2::FileParsers::MolFileParserParams params;
    params.sanitize = sanitize;
    const auto expected = v2::FileParsers::MolFromMolFile(path, params);
    const auto actual = v2::FileParsers::RDMolFromMolFile(path, params);
    REQUIRE(expected);
    REQUIRE(actual);
    checkSameRead(*expected, *actual);
  }
  CHECK_THROWS_AS(v2::FileParsers::RDMolFromMolFile(path + ".missing"),
                  BadFileException);
}

namespace {

//! Checks that two suppliers at the same record, the second read as RDMols,
//! give the same molecules and errors and end together. Returns the number of
//! molecules.
template <class Supplier>
size_t checkSameRecords(Supplier &v1, Supplier &v2, bool legacy) {
  size_t res = 0;
  for (size_t record = 0; !v1.atEnd(); ++record) {
    INFO("record " << record);
    REQUIRE_FALSE(v2.atEnd());
    const auto [expected, expectedError] =
        readWithModes(false, [&] { return v1.next(); });
    const auto [actual, actualError] =
        readWithModes(legacy, [&] { return v2.nextRDMol(); });
    CHECK(actualError == expectedError);
    CHECK(v2.getEOFHitOnRead() == v1.getEOFHitOnRead());
    REQUIRE((actual != nullptr) == (expected != nullptr));
    if (expected) {
      checkSameRead(*expected, *actual);
      ++res;
    }
  }
  CHECK(v2.atEnd());
  return res;
}

std::vector<v2::FileParsers::MolFileParserParams> supplierParams() {
  std::vector<v2::FileParsers::MolFileParserParams> res(3);
  res[1].sanitize = false;
  res[1].removeHs = false;
  res[2].strictParsing = false;
  return res;
}

}  // namespace

TEST_CASE("SD file suppliers read the same records as RDMols") {
  const RDLog::LogStateSetter quiet;
  size_t read = 0;
  for (const auto &path : testFiles("test_data", {".sdf"})) {
    INFO(path.filename().string());
    // Read once, since other tests write SD files to this directory.
    std::stringstream contents;
    contents << std::ifstream(path, std::ios_base::binary).rdbuf();
    const std::string data = contents.str();
    for (const auto &params : supplierParams()) {
      CAPTURE(params.sanitize, params.strictParsing);
      const bool legacy = params.strictParsing;
      {
        std::istringstream v1Stream(data);
        std::istringstream v2Stream(data);
        v2::FileParsers::ForwardSDMolSupplier v1(&v1Stream, false, params);
        v2::FileParsers::ForwardSDMolSupplier v2(&v2Stream, false, params);
        read += checkSameRecords(v1, v2, legacy);
      }
      v2::FileParsers::SDMolSupplier v1;
      v1.setData(data, params);
      v2::FileParsers::SDMolSupplier v2;
      v2.setData(data, params);
      checkSameRecords(v1, v2, legacy);
      // The same records by index, last first.
      REQUIRE(v2.length() == v1.length());
      for (unsigned int idx = v1.length(); idx-- > 0;) {
        INFO("index " << idx);
        const auto [expected, expectedError] =
            readWithModes(false, [&] { return v1[idx]; });
        const auto [actual, actualError] =
            readWithModes(legacy, [&] { return v2.getRDMol(idx); });
        CHECK(actualError == expectedError);
        REQUIRE((actual != nullptr) == (expected != nullptr));
        if (expected) {
          checkSameRead(*expected, *actual);
        }
      }
      CHECK(v2.atEnd() == v1.atEnd());
      const auto pastTheEnd = v1.length();
      CHECK(moleculeOrError([&] { return v2.getRDMol(pastTheEnd); }).second ==
            moleculeOrError([&] { return v1[pastTheEnd]; }).second);
    }
  }
  CHECK(read > 0);
}

TEST_CASE("SD file suppliers recover from a bad record as RDMols do") {
  const std::string good =
      MolToMolBlock(*v2::SmilesParse::MolFromSmiles("CCO"));
  const auto unsanitized = v2::SmilesParse::MolFromSmiles(
      "CN(C)(C)C", {.sanitize = false, .removeHs = false});
  const std::string badValence =
      MolToMolBlock(*unsanitized, true, -1, /*kekulize=*/false);
  const std::string field = ">  <name>\nvalue\n\n";
  const std::string end = "$$$$\n";
  // A good record, two whose molecules cannot be read, and two with text
  // outside their data fields, where strict parsing loses only the fields after
  // the text.
  const std::vector<std::string> records{
      good + field,
      badValence + field,
      good.substr(0, good.size() / 2) + "\n" + field,
      good + "text\n" + field,
      good + field + "text\n\n" + field,
  };
  const RDLog::LogStateSetter quiet;
  for (const bool strictParsing : {true, false}) {
    for (size_t which = 0; which < records.size(); ++which) {
      const size_t expected = which == 1 || which == 2 ? 2 : 4;
      for (const std::string &tail :
           {end, std::string(), end + "\n", end + "\n\n\n\n\n"}) {
        CAPTURE(strictParsing, which, tail);
        const std::string data = records[0] + end + records[which] + end +
                                 records[0] + end + records[which] + tail;
        v2::FileParsers::MolFileParserParams params;
        params.strictParsing = strictParsing;
        std::istringstream v1Stream(data);
        std::istringstream v2Stream(data);
        v2::FileParsers::ForwardSDMolSupplier v1(&v1Stream, false, params);
        v2::FileParsers::ForwardSDMolSupplier v2(&v2Stream, false, params);
        CHECK(checkSameRecords(v1, v2, false) == expected);
        v2::FileParsers::SDMolSupplier v1ByIndex;
        v1ByIndex.setData(data, params);
        v2::FileParsers::SDMolSupplier v2ByIndex;
        v2ByIndex.setData(data, params);
        CHECK(checkSameRecords(v1ByIndex, v2ByIndex, false) == expected);
        CHECK(v2ByIndex.length() == v1ByIndex.length());
      }
    }
  }
}

TEST_CASE("An SD file supplier can give both molecule types") {
  const std::string record =
      MolToMolBlock(*v2::SmilesParse::MolFromSmiles("CCO")) + "$$$$\n";
  v2::FileParsers::SDMolSupplier supplier;
  supplier.setData(record + record + record);
  CHECK(supplier.nextRDMol()->getNumAtoms() == 3);
  CHECK(supplier.next()->getNumAtoms() == 3);
  CHECK_FALSE(supplier.atEnd());
  CHECK(supplier.nextRDMol()->getNumAtoms() == 3);
  CHECK(supplier.atEnd());
}

TEST_CASE("SD file suppliers give RDMols their property lists") {
  // Ethanol with one of its hydrogens. Lists with three values fit the atoms if
  // it is removed, and the list with four if it is not.
  const std::string data = R"CTAB(
     RDKit          2D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  3  4  1  0
M  END
>  <name>
ethanol
in water

>  <atom.prop.label>
first second third

>  <atom.iprop.rank>
[none] 3 none 1

>  <atom.dprop.charge>
0.5 n/a -0.25

>  <atom.bprop.flag>
1 0 n/a

>  <bond.iprop.order>
7 8

>  <bond.prop.label>
a b

>  <atom.iprop.tooMany>
1 2 3 4

>  <atom.iprop.notNumbers>
1 two 3

$$$$
)CTAB";
  const RDLog::LogStateSetter quiet;
  for (const bool removeHs : {true, false}) {
    for (const bool processLists : {true, false}) {
      CAPTURE(removeHs, processLists);
      v2::FileParsers::MolFileParserParams params;
      params.removeHs = removeHs;
      v2::FileParsers::SDMolSupplier v1;
      v1.setData(data, params);
      v1.setProcessPropertyLists(processLists);
      v2::FileParsers::SDMolSupplier v2;
      v2.setData(data, params);
      v2.setProcessPropertyLists(processLists);
      CHECK(checkSameRecords(v1, v2, false) == 1);
      v2.reset();
      const auto mol = v2.nextRDMol();
      REQUIRE(mol);
      int rank = 0;
      CHECK(mol->getAtomPropIfPresent("rank", 0, rank) ==
            (removeHs && processLists));
      CHECK(rank == (removeHs && processLists ? 3 : 0));
      CHECK(mol->getAtomPropIfPresent("tooMany", 0, rank) ==
            (!removeHs && processLists));
    }
  }
}

TEST_CASE("RDMolFromSmarts matches MolFromSmarts") {
  for (const std::string smarts :
       {"[#6]-[OH]", "[C@H](F)(Cl)[$(CC=O)]", "F/C=C/[!#1]", "C~C name",
        "[CH3][CH2] |$foo;bar$|", "[H]C[2H]"}) {
    for (const bool mergeHs : {false, true}) {
      INFO(smarts << ", mergeHs " << mergeHs);
      v2::SmilesParse::SmartsParserParams params;
      params.mergeHs = mergeHs;
      const auto expected = v2::SmilesParse::MolFromSmarts(smarts, params);
      REQUIRE(expected);
      const auto actual = v2::SmilesParse::RDMolFromSmarts(smarts, params);
      REQUIRE(actual);
      checkSame(*expected, *actual);
      CHECK(MolToCXSmarts(toRWMol(*actual)) == MolToCXSmarts(*expected));
    }
  }
}

TEST_CASE("RDMolFromSmarts fails as MolFromSmarts does") {
  CHECK_FALSE(v2::SmilesParse::RDMolFromSmarts("[#6"));
  CHECK_THROWS_AS(v2::SmilesParse::RDMolFromSmarts("CC |foo|"),
                  SmilesParseException);
}

namespace {

//! Adds a conformer of made-up positions, which start at \c start.
void addTestConformer(ROMol &mol, unsigned int id, bool is3D, double start) {
  auto *conformer = new Conformer(mol.getNumAtoms());
  conformer->setId(id);
  conformer->set3D(is3D);
  for (unsigned int atom = 0; atom < mol.getNumAtoms(); ++atom) {
    conformer->setAtomPos(atom, RDGeom::Point3D(start + atom, start * atom,
                                                is3D ? 0.5 * atom : 0.0));
  }
  mol.addConformer(conformer, false);
}

//! Molecules of several fragments with every kind of data that refers to atoms
//! or bonds by index.
std::vector<std::pair<std::string, std::unique_ptr<RWMol>>> indexedMolecules() {
  std::vector<std::pair<std::string, std::unique_ptr<RWMol>>> res;
  const auto add = [&res](const std::string &name, RWMol *mol) -> RWMol & {
    REQUIRE(mol);
    // RDMol's stereo perception stores no _potentialStereo.
    mol->clearProp("_potentialStereo");
    mol->setProp(common_properties::_Name, name);
    mol->setProp("number", 3);
    mol->setProp("cached", 4, true);
    res.emplace_back(name, mol);
    return *mol;
  };
  for (const std::string &smiles : corpus()) {
    add(smiles, SmilesToMol(smiles));
  }
  for (const char *smiles :
       {"CC(=O)O.[Na+].c1ccccc1O.C[C@H](F)Cl.F/C=C/F.O.[Cl-]",
        "O.[Na+].C.[Cl-].CC",
        "C[C@@H](O)[C@H](C)F.C[C@H](F)Cl.CO |a:1,o1:3,&2:7|",
        "C[C@H]1CC[C@@H](C)CC1.C[C@@H]1CC[C@@H](O)CC1",
        "CCO.CCN |SgD:0,1:field:value::::,SgD:4,5:other:text::::|",
        "*CC*.CO |$star_e;;;star_e;;$,Sg:n:1,2::ht:::|",
        "N->[Fe]<-N.C1CC1.C1CC2CCC1CC2", "CC.OCC |LN:3:1.2.2.4|",
        "CO.CN |(0,0,0;1.4,0,0;3,1,0;4.4,1,0)|"}) {
    add(smiles, SmilesToMol(smiles));
  }
  for (const char *smarts : {"[C;R]~[#8,#7].[$(CO)]-,=[!#6]", "[#6].[N,O]"}) {
    add(smarts, SmartsToMol(smarts));
  }

  auto &withConformers = add("conformers", SmilesToMol("CO.CCN.[Na+]"));
  addTestConformer(withConformers, 5, true, 1.0);
  addTestConformer(withConformers, 2, false, 2.0);

  auto &withResidues = add("residues", SmilesToMol("CN.CO"));
  for (auto atom : withResidues.atoms()) {
    if (atom->getIdx() != 1) {
      atom->setMonomerInfo(new AtomPDBResidueInfo(
          "X" + std::to_string(atom->getIdx()), atom->getIdx(), "", "RES",
          10 + atom->getIdx(), "A"));
    }
  }

  auto &withGroups = add("substance groups", SmilesToMol("CO.CC(C)CO"));
  SubstanceGroup superatom(&withGroups, "SUP");
  superatom.setAtoms({5, 6});
  superatom.setParentAtoms({6});
  superatom.setBonds({3});
  superatom.addCState(3, RDGeom::Point3D(0.5, 0.5, 0));
  superatom.addAttachPoint(5, 3, "1");
  superatom.addAttachPoint(6, -1, "2");
  addSubstanceGroup(withGroups, superatom);

  auto &withFamilies =
      add("ring families", SmilesToMol("C12C3C4C1C5C2C3C45.C1CC1"));
  MolOps::findRingFamilies(withFamilies);

  auto &withAtropisomer = add(
      "atropisomer",
      SmilesToMol("Cc1cccc(Cl)c1-c1c(C)cccc1Cl.C |(-2,1,;-1,1,;-0.5,2,;0.5,2,;"
                  "1,1,;0.5,0,;1,-1,;-0.5,0,;-1,-1,;-0.5,-2,;0.5,-2,;-1,-3,;"
                  "-2,-3,;-2.5,-2,;-2,-1,;-2.5,0,;5,5,),wU:7.6|"));
  CHECK(withAtropisomer.getNumAtoms() == 17);
  return res;
}

//! Gives \c mol, a result of v1's that lacks some or all of them, the
//! properties of \c source, computed ones left out.
void restoreProperties(ROMol &mol, const ROMol &source) {
  STR_VECT computed;
  source.getPropIfPresent(RDKit::detail::computedPropName, computed);
  for (const auto &pair : source.getDict()) {
    if (pair.key == RDKit::detail::computedPropName ||
        std::ranges::find(computed, pair.key) != computed.end()) {
      continue;
    }
    if (pair.val.getTag() == RDTypeTag::IntTag) {
      mol.setProp(pair.key, rdvalue_cast<int>(pair.val));
    } else {
      mol.setProp(pair.key, source.getProp<std::string>(pair.key));
    }
  }
}

//! Stores the atoms' _ringStereoOtherAtom as renumbering an RDMol does: an int,
//! as perception stores it, but computed.
void markOtherAtomsComputed(ROMol &mol) {
  for (auto atom : mol.atoms()) {
    int other;
    if (atom->getPropIfPresent(common_properties::_ringStereoOtherAtom,
                               other)) {
      atom->setProp(common_properties::_ringStereoOtherAtom, other, true);
    }
  }
}

std::vector<unsigned int> inverse(const std::vector<unsigned int> &order) {
  std::vector<unsigned int> res(order.size());
  for (unsigned int i = 0; i < order.size(); ++i) {
    res[order[i]] = i;
  }
  return res;
}

std::string pickleOf(const RDMol &mol) {
  std::string res;
  MolPickler::pickleMol(mol, res, PicklerOps::AllProps);
  return res;
}

}  // namespace

TEST_CASE("Fragments match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const bool sanitize = GENERATE(false, true);
  const bool copyConformers = GENERATE(true, false);
  for (const auto &[name, mol] : indexedMolecules()) {
    INFO(name << ", sanitize " << sanitize << ", conformers "
              << copyConformers);
    std::vector<int> expectedFrags;
    std::vector<std::vector<int>> expectedMapping;
    const auto expected = MolOps::getMolFrags(*mol, sanitize, &expectedFrags,
                                              &expectedMapping, copyConformers);
    const RDMol rdmol = toRDMol(*mol);
    const std::string before = pickleOf(rdmol);
    std::vector<int> frags;
    std::vector<std::vector<int>> mapping{{1, 2}};
    const auto actual =
        MolOps::getMolFrags(rdmol, sanitize, &frags, &mapping, copyConformers);
    CHECK(frags == expectedFrags);
    CHECK(mapping == expectedMapping);
    REQUIRE(actual.size() == expected.size());
    for (size_t i = 0; i < actual.size(); ++i) {
      INFO("fragment " << i);
      restoreProperties(*expected[i], *mol);
      // v1's link nodes keep the whole molecule's indices.
      expected[i]->clearProp(common_properties::molFileLinkNodes);
      actual[i]->clearMolPropIfPresent(common_properties::molFileLinkNodes);
      checkSame(*expected[i], *actual[i]);
    }
    CHECK(pickleOf(rdmol) == before);
  }
}

TEST_CASE("An empty molecule has no fragments") {
  std::vector<int> frags{1};
  std::vector<std::vector<int>> mapping{{1}};
  CHECK(MolOps::getMolFrags(RDMol(), true, &frags, &mapping).empty());
  CHECK(frags.empty());
  CHECK(mapping.empty());
}

TEST_CASE("Renumbered atoms match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  std::mt19937 rng(23);
  for (const auto &[name, mol] : indexedMolecules()) {
    // Neither type keeps the molecule's computed properties.
    const bool stereoDone = mol->hasProp(common_properties::_StereochemDone);
    mol->RDProps::clearComputedProps();
    if (stereoDone) {
      mol->setProp(common_properties::_StereochemDone, 1, true);
    }
    std::vector<unsigned int> order(mol->getNumAtoms());
    std::iota(order.rbegin(), order.rend(), 0u);
    for (const bool shuffled : {false, true}) {
      if (shuffled) {
        std::ranges::shuffle(order, rng);
      }
      INFO(name << ", shuffled " << shuffled);
      const std::unique_ptr<ROMol> expected(MolOps::renumberAtoms(*mol, order));
      const auto newIndices = inverse(order);
      restoreProperties(*expected, *mol);
      markOtherAtomsComputed(*expected);
      if (stereoDone) {
        expected->setProp(common_properties::_StereochemDone, 1, true);
      }
      // v1 has no link nodes here; a test below covers them.
      expected->clearProp(common_properties::molFileLinkNodes);
      for (const SubstanceGroup &group : getSubstanceGroups(*mol)) {
        SubstanceGroup renumbered(group);
        renumbered.setOwningMol(expected.get());
        const auto moved = [&newIndices](std::vector<unsigned int> atoms) {
          for (auto &atom : atoms) {
            atom = newIndices[atom];
          }
          return atoms;
        };
        renumbered.setAtoms(moved(group.getAtoms()));
        renumbered.setParentAtoms(moved(group.getParentAtoms()));
        for (auto &point : renumbered.getAttachPoints()) {
          point.aIdx = newIndices[point.aIdx];
          if (point.lvIdx != -1) {
            point.lvIdx = newIndices[point.lvIdx];
          }
        }
        addSubstanceGroup(*expected, renumbered);
      }

      const RDMol rdmol = toRDMol(*mol);
      auto actual = MolOps::renumberAtoms(rdmol, order);
      REQUIRE(actual);
      const auto back = MolOps::renumberAtoms(*actual, newIndices);
      ROMol original(*mol);
      markOtherAtomsComputed(original);
      checkSame(original, *back);
      actual->clearMolPropIfPresent(common_properties::molFileLinkNodes);
      checkSame(*expected, *actual);
    }
  }
}

TEST_CASE("Renumbering moves bookmarks and atoms held as text") {
  const std::unique_ptr<RWMol> mol(
      SmilesToMol("Cl*.C1=CC=CC=C1 |m:1:2.3.4.5.6.7,LN:0:1.2.1.2|"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  rdmol.setAtomBookmark(1, 10);
  rdmol.setAtomBookmark(7, 10);
  rdmol.setBondBookmark(2, 11);
  rdmol.setMolProp("cached", 4, true);
  std::string text;
  REQUIRE(rdmol.getBondPropIfPresent(common_properties::_MolFileBondEndPts, 0,
                                     text));
  REQUIRE(text == "(6 3 4 5 6 7 8)");
  rdmol.setMolProp(common_properties::molFileLinkNodes,
                   std::string("1 2 2 1 2 1 8|1 4 2 5 4 5 6"));

  rdmol.renumberAtoms({7, 6, 5, 4, 3, 2, 1, 0});
  CHECK(rdmol.getBondProp<std::string>(common_properties::_MolFileBondEndPts,
                                       0) == "(6 6 5 4 3 2 1)");
  CHECK(rdmol.getMolProp<std::string>(common_properties::molFileLinkNodes) ==
        "1 2 2 8 7 8 1|1 4 2 4 5 4 3");
  CHECK(rdmol.getAllAtomsWithBookmarks(10) == std::vector<int>{6, 0});
  CHECK(rdmol.getAllBondsWithBookmarks(11) == std::vector<int>{2});
  CHECK_FALSE(rdmol.hasProp("cached"));

  for (const char *other : {"", "()", "(x)", "(2 1 99)", "(1 0)", "(1 2"}) {
    INFO(other);
    rdmol.setSingleBondProp(common_properties::_MolFileBondEndPts, 0,
                            std::string(other));
    rdmol.setMolProp(common_properties::molFileLinkNodes, std::string(other));
    rdmol.renumberAtoms({7, 6, 5, 4, 3, 2, 1, 0});
    CHECK(rdmol.getBondProp<std::string>(common_properties::_MolFileBondEndPts,
                                         0) == other);
    CHECK(rdmol.getMolProp<std::string>(common_properties::molFileLinkNodes) ==
          other);
  }
}

TEST_CASE("Removing atoms updates link nodes") {
  const std::unique_ptr<RWMol> mol(
      SmilesToMol("CC.OCCC |LN:3:1.2.2.4,4:1.3.3.5|"));
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  const std::string_view name = common_properties::molFileLinkNodes;
  REQUIRE(rdmol.getMolProp<std::string>(name) == "1 2 2 4 3 4 5|1 3 2 5 4 5 6");

  RDMol shifted(rdmol);
  shifted.removeAtom(0);
  CHECK(shifted.getMolProp<std::string>(name) == "1 2 2 3 2 3 4|1 3 2 4 3 4 5");
  shifted.removeAtom(4);
  CHECK(shifted.getMolProp<std::string>(name) == "1 2 2 3 2 3 4");
  shifted.removeAtom(2);
  CHECK_FALSE(shifted.hasProp(name));

  const auto fragments = MolOps::getMolFrags(rdmol);
  REQUIRE(fragments.size() == 2);
  CHECK_FALSE(fragments[0]->hasProp(name));
  CHECK(fragments[1]->getMolProp<std::string>(name) ==
        "1 2 2 2 1 2 3|1 3 2 3 2 3 4");
}

TEST_CASE("Inserted bonds keep their attachment points") {
  const std::unique_ptr<RWMol> mol(
      SmilesToMol("Cl*.C1=CC=CC=C1 |m:1:2.3.4.5.6.7|"));
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  const auto combined = combineMols(rdmol, rdmol);
  const std::string_view name = common_properties::_MolFileBondEndPts;
  CHECK(combined->getBondProp<std::string>(name, 0) == "(6 3 4 5 6 7 8)");
  CHECK(combined->getBondProp<std::string>(name, rdmol.getNumBonds()) ==
        "(6 11 12 13 14 15 16)");
}

TEST_CASE("Renumbering rejects what is not an order of the atoms") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CCO"));
  REQUIRE(mol);
  RDMol rdmol = toRDMol(*mol);
  const std::string before = pickleOf(rdmol);
  CHECK_THROWS_AS(rdmol.renumberAtoms({0, 1}), Invar::Invariant);
  CHECK_THROWS_AS(rdmol.renumberAtoms({0, 1, 2, 3}), Invar::Invariant);
  CHECK_THROWS_AS(rdmol.renumberAtoms({0, 1, 3}), ValueErrorException);
  CHECK_THROWS_AS(rdmol.renumberAtoms({0, 1, 1}), ValueErrorException);
  CHECK(pickleOf(rdmol) == before);
  rdmol.beginBatchEdit();
  CHECK_THROWS_AS(rdmol.renumberAtoms({2, 1, 0}), Invar::Invariant);
  rdmol.rollbackBatchEdit();

  CHECK(MolOps::renumberAtoms(RDMol(), {})->getNumAtoms() == 0);
}

TEST_CASE("Combined molecules match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto molecules = indexedMolecules();
  const RDGeom::Point3D offset(10.0, -2.0, 0.5);
  for (size_t i = 0; i < molecules.size(); ++i) {
    for (const size_t step : {size_t(0), size_t(1), size_t(7)}) {
      const auto &[name1, mol1] = molecules[i];
      const auto &[name2, mol2] = molecules[(i + step) % molecules.size()];
      INFO(name1 << " and " << name2);
      const std::unique_ptr<ROMol> expected(combineMols(*mol1, *mol2, offset));
      const auto actual = combineMols(toRDMol(*mol1), toRDMol(*mol2), offset);
      checkSame(*expected, *actual);
    }
  }
}

TEST_CASE("Combining places conformers by ID") {
  const std::unique_ptr<RWMol> mol1(SmilesToMol("CO"));
  const std::unique_ptr<RWMol> mol2(SmilesToMol("CCN"));
  REQUIRE(mol1);
  REQUIRE(mol2);
  const RDGeom::Point3D offset(10.0, 20.0, 30.0);
  // The IDs of each molecule's conformers.
  for (const auto &[ids1, ids2] : std::vector<
           std::pair<std::vector<unsigned int>, std::vector<unsigned int>>>{
           {{0, 1}, {1, 0}},
           {{0, 1}, {1, 4}},
           {{3}, {3, 5}},
           {{2, 3}, {2}},
           {{}, {1, 2}},
           {{1, 2}, {}}}) {
    mol1->clearConformers();
    mol2->clearConformers();
    for (const unsigned int id : ids1) {
      addTestConformer(*mol1, id, true, 1.0 + id);
    }
    for (const unsigned int id : ids2) {
      addTestConformer(*mol2, id, true, 100.0 + id);
    }
    INFO(ids1.size() << " and " << ids2.size() << " conformers");
    const std::unique_ptr<ROMol> expected(combineMols(*mol1, *mol2, offset));
    const auto actual = combineMols(toRDMol(*mol1), toRDMol(*mol2), offset);
    checkSame(*expected, *actual);

    for (const unsigned int id : ids1) {
      if (std::ranges::find(ids2, id) == ids2.end()) {
        continue;
      }
      const double *positions = actual->getConformerPositions(id);
      for (unsigned int atom = 0; atom < mol2->getNumAtoms(); ++atom) {
        const auto position = mol2->getConformer(id).getAtomPos(atom) + offset;
        const size_t start = 3 * (mol1->getNumAtoms() + atom);
        CHECK(positions[start] == position.x);
        CHECK(positions[start + 1] == position.y);
        CHECK(positions[start + 2] == position.z);
      }
    }
  }
}

namespace {

//! The queries of the transformations' tests, as an ROMol and an RDMol.
std::vector<std::pair<std::unique_ptr<RWMol>, RDMol>> transformationQueries() {
  std::vector<std::pair<std::unique_ptr<RWMol>, RDMol>> res;
  for (const char *smarts :
       {"[#6]", "CO", "[OX2H]", "c1ccccc1", "*c1ccccc1", "[#6]~[#7]", "[Na+]",
        "[F,Cl]", "C[C@H](F)[Cl,Br]", "C1CC1", "*C(*)O", "[C;R]1[C;R][C;R]1",
        "[$(CO)]", "C/C=C/F", "C1CCCCC1", "[Pb]"}) {
    std::unique_ptr<RWMol> query(SmartsToMol(smarts));
    REQUIRE(query);
    RDMol rdquery = toRDMol(*query);
    res.emplace_back(std::move(query), std::move(rdquery));
  }
  return res;
}

//! indexedMolecules() without link nodes, which ROMol leaves stale when atoms
//! are removed.
std::vector<std::pair<std::string, std::unique_ptr<RWMol>>>
transformationInputs() {
  auto res = indexedMolecules();
  for (const auto &[name, mol] : res) {
    mol->clearProp(common_properties::molFileLinkNodes);
  }
  return res;
}

//! Checks that a transformation gives the same as ROMol's: a molecule, or none.
void checkSameResult(ROMol *expected, const RDMol *actual) {
  REQUIRE((actual == nullptr) == (expected == nullptr));
  if (!expected) {
    return;
  }
  for (auto atom : expected->atoms()) {
    // Where an atom with stored hydrogens loses bonds, ROMol adds computed
    // ones. RDMol keeps a fixed count.
    if (atom->getNumExplicitHs() && !atom->needsUpdatePropertyCache() &&
        atom->getNumImplicitHs()) {
      atom->setNoImplicit(true);
      atom->updatePropertyCache(false);
    }
    // The dummy atom that replaces an atom with stored hydrogens has none, a
    // count that stays fixed for RDMol.
    if (!atom->getAtomicNum() && atom->getIdx() < actual->getNumAtoms() &&
        actual->getAtom(atom->getIdx()).getImplicitHsFixed()) {
      atom->setNoImplicit(true);
    }
  }
  checkSame(*expected, *actual);
}

//! Removes the stereo atoms of bonds of unknown stereo to atoms that
//! replaceCore added. ROMol keeps those of the bond that it replaced.
void clearDummyBondStereoAtoms(ROMol *mol) {
  if (!mol) {
    return;
  }
  for (auto bond : mol->bonds()) {
    if (bond->getStereo() == Bond::STEREOANY &&
        (!bond->getBeginAtom()->getAtomicNum() ||
         !bond->getEndAtom()->getAtomicNum())) {
      bond->getStereoAtoms().clear();
    }
  }
}

}  // namespace

TEST_CASE("Molecules without a substructure match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto queries = transformationQueries();
  for (const auto &[name, mol] : transformationInputs()) {
    const RDMol rdmol = toRDMol(*mol);
    const std::string before = pickleOf(rdmol);
    for (const auto &[query, rdquery] : queries) {
      for (const bool useChirality : {false, true}) {
        INFO(name << ", without " << MolToSmarts(*query) << ", chirality "
                  << useChirality);
        for (const bool onlyFrags : {false, true}) {
          INFO("only fragments " << onlyFrags);
          const std::unique_ptr<ROMol> expected(
              deleteSubstructs(*mol, *query, onlyFrags, useChirality));
          checkSameResult(
              expected.get(),
              deleteSubstructs(rdmol, rdquery, onlyFrags, useChirality).get());
        }
        const std::unique_ptr<ROMol> expected(
            replaceSidechains(*mol, *query, useChirality));
        checkSameResult(expected.get(),
                        replaceSidechains(rdmol, rdquery, useChirality).get());
      }
    }
    CHECK(pickleOf(rdmol) == before);
  }
}

TEST_CASE("Molecules with replaced substructures match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto queries = transformationQueries();
  std::vector<std::unique_ptr<RWMol>> replacements;
  for (const char *smiles : {"N", "[CH3:1]OC", "C1CC1", "F/C=C/[C@H](F)Cl"}) {
    replacements.emplace_back(SmilesToMol(smiles));
  }
  for (const auto &[name, mol] : transformationInputs()) {
    const RDMol rdmol = toRDMol(*mol);
    const std::string before = pickleOf(rdmol);
    for (const auto &[query, rdquery] : queries) {
      for (const auto &replacement : replacements) {
        const RDMol rdreplacement = toRDMol(*replacement);
        for (const bool replaceAll : {false, true}) {
          const unsigned int connection = replacement->getNumAtoms() - 1;
          INFO(name << ", " << MolToSmarts(*query) << " to "
                    << MolToSmiles(*replacement) << ", all " << replaceAll);
          const auto expected = replaceSubstructs(*mol, *query, *replacement,
                                                  replaceAll, connection, true);
          const auto actual = replaceSubstructs(rdmol, rdquery, rdreplacement,
                                                replaceAll, connection, true);
          REQUIRE(actual.size() == expected.size());
          for (size_t i = 0; i < actual.size(); ++i) {
            checkSameResult(expected[i].get(), actual[i].get());
          }
        }
      }
    }
    CHECK(pickleOf(rdmol) == before);
  }
  CHECK_THROWS_AS(replaceSubstructs(RDMol(), RDMol(), RDMol()),
                  Invar::Invariant);
}

TEST_CASE("Molecules without a core match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const auto queries = transformationQueries();
  for (const auto &[name, mol] : transformationInputs()) {
    const RDMol rdmol = toRDMol(*mol);
    const std::string before = pickleOf(rdmol);
    for (const auto &[query, rdquery] : queries) {
      for (const bool replaceDummies : {false, true}) {
        for (const bool requireDummyMatch : {false, true}) {
          INFO(name << ", core " << MolToSmarts(*query) << ", replace dummies "
                    << replaceDummies << ", require dummy match "
                    << requireDummyMatch);
          const std::unique_ptr<ROMol> byIndex(replaceCore(
              *mol, *query, replaceDummies, true, requireDummyMatch, true));
          clearDummyBondStereoAtoms(byIndex.get());
          checkSameResult(byIndex.get(),
                          replaceCore(rdmol, rdquery, replaceDummies, true,
                                      requireDummyMatch, true)
                              .get());
          const std::unique_ptr<ROMol> expected(replaceCore(
              *mol, *query, replaceDummies, false, requireDummyMatch, true));
          clearDummyBondStereoAtoms(expected.get());
          if (expected) {
            // v1 orders the sidechains of one core atom by the addresses of
            // their dummy atoms, and RDMol by when they were added.
            std::vector<std::pair<unsigned int, unsigned int>> dummies;
            for (unsigned int i = 0; i < expected->getNumAtoms(); ++i) {
              if (expected->getAtomWithIdx(i)->getIsotope() &&
                  !expected->getAtomWithIdx(i)->getAtomicNum()) {
                dummies.emplace_back(byIndex->getAtomWithIdx(i)->getIsotope(),
                                     i);
              }
            }
            std::ranges::sort(dummies);
            for (size_t i = 0; i < dummies.size(); ++i) {
              expected->getAtomWithIdx(dummies[i].second)->setIsotope(i + 1);
            }
          }
          checkSameResult(expected.get(),
                          replaceCore(rdmol, rdquery, replaceDummies, false,
                                      requireDummyMatch, true)
                              .get());
        }
      }
    }
    CHECK(pickleOf(rdmol) == before);
  }
}

TEST_CASE("Replacing a core keeps the stereo groups of the sidechains") {
  const std::unique_ptr<ROMol> mol(
      SmilesToMol("c1ccccc1C[C@H](F)[C@@H](O)Cl |&1:7,o2:9|"));
  const std::unique_ptr<ROMol> core(SmartsToMol("c1ccccc1"));
  REQUIRE(mol);
  REQUIRE(core);
  const std::string expected =
      MolToCXSmiles(*"C([C@H](F)[C@@H](O)Cl)[1*] |&1:1,o2:3|"_smiles);
  const std::unique_ptr<ROMol> res(replaceCore(*mol, *core));
  REQUIRE(res);
  CHECK(MolToCXSmiles(*res) == expected);
  const auto rdres = replaceCore(toRDMol(*mol), toRDMol(*core));
  REQUIRE(rdres);
  CHECK(MolToCXSmiles(*rdres) == expected);
}

TEST_CASE("Murcko scaffolds match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  for (const auto &[name, mol] : transformationInputs()) {
    INFO(name);
    const RDMol rdmol = toRDMol(*mol);
    if (!mol->getRingInfo()->isInitialized()) {
      CHECK_THROWS_AS(MurckoDecompose(*mol), Invar::Invariant);
      CHECK_THROWS_AS(MurckoDecompose(rdmol), Invar::Invariant);
      continue;
    }
    const std::string before = pickleOf(rdmol);
    const std::unique_ptr<ROMol> expected(MurckoDecompose(*mol));
    const auto actual = MurckoDecompose(rdmol);
    REQUIRE(actual);
    // ROMol keeps the computed hydrogens of an atom whose stored ones it drops,
    // where RDMol needs to compute them.
    expected->updatePropertyCache(false);
    actual->updatePropertyCache(false);
    checkSameResult(expected.get(), actual.get());
    CHECK(pickleOf(rdmol) == before);
  }
  CHECK(MurckoDecompose(RDMol())->getNumAtoms() == 0);
}

TEST_CASE("Molecules with broken bonds match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  std::mt19937 rng(23);
  for (const auto &[name, mol] : transformationInputs()) {
    if (!mol->getNumBonds()) {
      continue;
    }
    const RDMol rdmol = toRDMol(*mol);
    const std::string before = pickleOf(rdmol);
    std::vector<unsigned int> bonds(mol->getNumBonds());
    std::iota(bonds.begin(), bonds.end(), 0u);
    std::vector<std::vector<unsigned int>> cuts{{}, bonds};
    for (const auto bond : bonds) {
      cuts.push_back({bond});
    }
    for (unsigned int repeat = 0; repeat < 4; ++repeat) {
      std::ranges::shuffle(bonds, rng);
      cuts.emplace_back(bonds.begin(),
                        bonds.begin() + std::min<size_t>(3, bonds.size()));
    }
    for (const auto &cut : cuts) {
      std::vector<std::pair<unsigned int, unsigned int>> labels;
      std::vector<Bond::BondType> types;
      for (unsigned int i = 0; i < cut.size(); ++i) {
        labels.emplace_back(10 + i, 20 + i);
        types.push_back(i % 2 ? Bond::DOUBLE : Bond::SINGLE);
      }
      for (const bool addDummies : {true, false}) {
        for (const bool options : {false, true}) {
          CAPTURE(name, cut, addDummies, options);
          std::vector<unsigned int> expectedCounts(mol->getNumAtoms());
          std::vector<unsigned int> counts(mol->getNumAtoms(), 7);
          const std::unique_ptr<ROMol> expected(MolFragmenter::fragmentOnBonds(
              *mol, cut, addDummies, options ? &labels : nullptr,
              options ? &types : nullptr, &expectedCounts));
          const auto actual = MolFragmenter::fragmentOnBonds(
              rdmol, cut, addDummies, options ? &labels : nullptr,
              options ? &types : nullptr, &counts);
          checkSameResult(expected.get(), actual.get());
          CHECK(counts == expectedCounts);
        }
      }
    }
    CHECK(pickleOf(rdmol) == before);
  }
}

TEST_CASE("Molecules with some broken bonds match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  const std::unique_ptr<RWMol> mol(SmilesToMol("C[C@H](F)CC(=O)Nc1ccccc1"));
  REQUIRE(mol);
  const RDMol rdmol = toRDMol(*mol);
  const std::vector<unsigned int> bonds{2, 0, 5, 1};
  const std::vector<std::pair<unsigned int, unsigned int>> labels{
      {1, 2}, {3, 4}, {5, 6}, {7, 8}};
  const std::vector<Bond::BondType> types{Bond::SINGLE, Bond::DOUBLE,
                                          Bond::SINGLE, Bond::TRIPLE};
  for (const unsigned int maxToCut : {0, 1, 2, 4, 5}) {
    CAPTURE(maxToCut);
    std::vector<ROMOL_SPTR> expected;
    std::vector<std::vector<unsigned int>> expectedCounts;
    MolFragmenter::fragmentOnSomeBonds(*mol, bonds, expected, maxToCut, true,
                                       &labels, &types, &expectedCounts);
    std::vector<std::unique_ptr<RDMol>> actual;
    std::vector<std::vector<unsigned int>> counts;
    MolFragmenter::fragmentOnSomeBonds(rdmol, bonds, actual, maxToCut, true,
                                       &labels, &types, &counts);
    CHECK(counts == expectedCounts);
    REQUIRE(actual.size() == expected.size());
    for (size_t i = 0; i < actual.size(); ++i) {
      checkSame(*expected[i], *actual[i]);
    }
  }
  std::vector<std::unique_ptr<RDMol>> unused;
  CHECK_THROWS_AS(MolFragmenter::fragmentOnSomeBonds(rdmol, {1, 1}, unused),
                  ValueErrorException);
  CHECK_THROWS_AS(MolFragmenter::fragmentOnBonds(rdmol, {1, 1}),
                  ValueErrorException);
}

TEST_CASE("Molecules with broken BRICS bonds match ROMol's") {
  UseLegacyStereoPerceptionFixture useLegacy(false);
  auto molecules = transformationInputs();
  for (const char *smiles :
       {"CC(=O)Nc1ccc(OCC2CCN(C)CC2)cc1", "CC(C)c1ncc(C=CC(=O)O)n1CC",
        "CS(=O)(=O)N1CCC(CC1)c1ccc2[nH]ccc2c1", "O=C(OCCSC)C1CC1/C=C/CC"}) {
    molecules.emplace_back(smiles, SmilesToMol(smiles));
  }
  unsigned int numBroken = 0;
  for (const auto &[name, mol] : molecules) {
    INFO(name);
    const RDMol rdmol = toRDMol(*mol);
    if (!mol->getRingInfo()->isInitialized()) {
      CHECK_THROWS_AS(MolFragmenter::fragmentOnBRICSBonds(*mol),
                      Invar::Invariant);
      CHECK_THROWS_AS(MolFragmenter::fragmentOnBRICSBonds(rdmol),
                      Invar::Invariant);
      continue;
    }
    const std::string before = pickleOf(rdmol);
    const std::unique_ptr<ROMol> expected(
        MolFragmenter::fragmentOnBRICSBonds(*mol));
    checkSameResult(expected.get(),
                    MolFragmenter::fragmentOnBRICSBonds(rdmol).get());
    numBroken += expected->getNumAtoms() > mol->getNumAtoms();
    CHECK(pickleOf(rdmol) == before);
  }
  CHECK(numBroken >= 4);
}
