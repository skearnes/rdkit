//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! Checks shared by the RDMol tests.
#ifndef RD_RDMOL_TEST_CHECKS_H
#define RD_RDMOL_TEST_CHECKS_H

#include <catch2/catch_all.hpp>

#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/SubstanceGroup.h>

#include <algorithm>
#include <map>
#include <span>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace RDKit::test {

using PropMap = std::map<std::string, std::tuple<int, std::string, bool>>;

//! Returns a property's type tag, value as a string, and computed flag.
inline std::tuple<int, std::string, bool> describe(const RDValue &value,
                                                   bool computed) {
  std::string text;
  try {
    rdvalue_tostring(value, text);
  } catch (const std::bad_any_cast &) {
    text = "a value without a string form";
  }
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

inline PropMap propsOf(
    const RDMol &mol, RDProperties::Scope scope,
    uint32_t index = RDProperties::PropIterator::anyIndexMarker) {
  PropMap result;
  for (auto it = mol.beginProps(true, scope, index); it != mol.endProps();
       ++it) {
    result[it->name()] =
        describe(it->getValueAsRDValue(index).get(), it->isComputed(index));
  }
  return result;
}

inline std::tuple<double, double, double> coordinates(
    const RDGeom::Point3D &point) {
  return {point.x, point.y, point.z};
}

inline std::vector<int> asVector(std::span<const int> indices) {
  return {indices.begin(), indices.end()};
}

inline std::map<int, std::vector<int>> sorted(
    const std::unordered_map<int, std::vector<int>> &bookmarks) {
  return {bookmarks.begin(), bookmarks.end()};
}

//! Checks that an ROMol and an RDMol hold the same molecule.
inline void checkSame(const ROMol &expected, const RDMol &actual) {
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
      CHECK(actual.getAtomNumHs(index, AtomEnums::NeighborType::IMPLICIT) ==
            implicitHs);
      CHECK(actual.getAtomNumHs(index, AtomEnums::NeighborType::EXPLICIT) ==
            atom->getTotalNumHs(true) - implicitHs);
      CHECK(actual.getAtomNumHs(index, AtomEnums::NeighborType::ALL) ==
            atom->getTotalNumHs(true));
      CHECK(actual.getAtomDegree(index, AtomEnums::NeighborType::EXPLICIT) ==
            atom->getDegree());
      CHECK(actual.getAtomDegree(index, AtomEnums::NeighborType::IMPLICIT) ==
            implicitHs);
      CHECK(actual.getAtomDegree(index, AtomEnums::NeighborType::ALL) ==
            atom->getTotalDegree());
      CHECK(actual.getAtomValence(index, AtomEnums::NeighborType::EXPLICIT) ==
            atom->getTotalValence() - implicitHs);
      CHECK(actual.getAtomValence(index, AtomEnums::NeighborType::IMPLICIT) ==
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
    CHECK(actualRings.numRelevantCycles() == expectedRings.numRelevantCycles());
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

}  // namespace RDKit::test

#endif
