//
//  Copyright (C) 2025 NVIDIA Corporation & Affiliates and other RDKit
//  contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <catch2/catch_session.hpp>

#include <GraphMol/JointRing.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMol.h>

#include <string>
#include <type_traits>

using namespace RDKit;

namespace {

using AtomEnums::NeighborType;
using BondEnums::BondType;

// Whether a substance group of type T accepts each property writer.
template <typename T>
concept SetsProp = requires(T &group) {
  group.setProp(std::string_view("x"), 1);
};
template <typename T>
concept ClearsProp = requires(T &group) {
  group.clearProp(std::string_view("x"));
};
template <typename T>
concept ClearsComputedProps = requires(T &group) {
  group.clearComputedProps();
};

// Whether T, a pointer or reference type, refers to a const object.
template <typename T>
constexpr bool refersToConst =
    std::is_const_v<std::remove_pointer_t<std::remove_reference_t<T>>>;

// Builds an unbranched chain in which bond i joins atoms i and i + 1.
std::unique_ptr<RDMol> makeChain(const std::vector<uint32_t> &atomicNums,
                                 const std::vector<BondType> &bondTypes) {
  REQUIRE(bondTypes.size() + 1 == atomicNums.size());
  auto mol = std::make_unique<RDMol>();
  for (uint32_t atomicNum : atomicNums) {
    mol->addAtom().setAtomicNum(atomicNum);
  }
  for (uint32_t i = 0; i < bondTypes.size(); ++i) {
    mol->addBond(i, i + 1, bondTypes[i]);
  }
  return mol;
}

// Butane, CCCC.
std::unique_ptr<RDMol> butane() {
  auto mol = makeChain({6, 6, 6, 6},
                       {BondType::SINGLE, BondType::SINGLE, BondType::SINGLE});
  REQUIRE(mol->getNumAtoms() == 4);
  REQUIRE(mol->getNumBonds() == 3);
  return mol;
}

// 1-Butene, CCC=C.
std::unique_ptr<RDMol> basicMol() {
  auto mol = makeChain({6, 6, 6, 6},
                       {BondType::SINGLE, BondType::SINGLE, BondType::DOUBLE});
  REQUIRE(mol->getNumAtoms() == 4);
  REQUIRE(mol->getNumBonds() == 3);
  REQUIRE(mol->getBond(2).getBondType() == BondEnums::BondType::DOUBLE);

  return mol;
}

constexpr std::string_view unusedToken = "unused";
constexpr std::string_view unsignedIntToken = "unsigned int";
constexpr std::string_view floatToken = "float";
constexpr std::string_view complexToken = "nonPOD";
constexpr std::string_view signedIntToken = "signed int";

}  // namespace

void checkPropsAndGroups(const RDMol &mol) {
  // Check mol props
  // These values are never used, but GCC can no longer deduce that they're
  // initialized, and maybe-uninitialized is currently treated as an error.
  float resf = 0.0f;
  unsigned int resu = 0;
  CHECK(mol.getMolPropIfPresent(floatToken, resf));
  CHECK(resf == 2.0f);

  const int *resi = mol.getAtomPropArrayIfPresent<int>(signedIntToken);
  REQUIRE(resi != nullptr);
  CHECK(resi[1] == 3);

  CHECK(mol.getBondPropIfPresent(unsignedIntToken, 1, resu));
  CHECK(resu == 4u);

  const auto *stereoGroups = mol.getStereoGroups();
  REQUIRE(stereoGroups != nullptr);
  CHECK(stereoGroups->getGroupType(0) == StereoGroupType::STEREO_ABSOLUTE);
  const auto &[begAtom, endAtom] = stereoGroups->getAtoms(0);
  CHECK(*begAtom == 1);
  CHECK(*(begAtom + 1) == 2);

  const auto &substanceGroups = mol.getSubstanceGroups();
  REQUIRE(substanceGroups.size() == 1);
  CHECK(substanceGroups[0].getProp<std::string>("TYPE") == "TEST");
  CHECK(&substanceGroups[0].getOwningMol() == &mol);
}

void checkConformers(const RDMol &mol) {
  REQUIRE(mol.getNumConformers() == 2);

  const auto *conf1 = mol.getConformerPositions(0);
  const auto *conf2 = mol.getConformerPositions(5);

  REQUIRE(conf1 != nullptr);
  REQUIRE(conf2 != nullptr);

  for (int i = 0; i < 12; ++i) {
    CHECK(conf1[i] == 1.0);
    CHECK(conf2[i] == 2.0);
  }

  CHECK(mol.is3DConformer(0));
  CHECK(!mol.is3DConformer(5));
}

TEST_CASE("RDMol Constructors") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  mol.setAtomBookmark(1, 0);

  AtomData &atom1 = mol.getAtom(1);
  atom1.setAtomicNum(4);

  mol.setMolProp(floatToken, 2.0f);
  mol.addAtomProp(signedIntToken, 3);
  mol.setSingleBondProp(unsignedIntToken, 1, 4u);

  // Substance groups
  std::vector<RDMolSubstanceGroup> &sgs = mol.getSubstanceGroups();
  sgs.emplace_back(&mol, "TEST");

  // Stereo groups
  auto stereoGroups = std::make_unique<StereoGroups>();
  stereoGroups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {1, 2}, {1});
  mol.setStereoGroups(std::move(stereoGroups));

  // Conformers
  auto [conf1Id, conf1Pos] = mol.addConformer();
  std::fill(conf1Pos, conf1Pos + 12, 1.0);
  auto [conf2Id, conf2Pos] = mol.addConformer(5, false);
  std::fill(conf2Pos, conf2Pos + 12, 2.0);

  SECTION("Default") {
    RDMol mol2;
    CHECK(mol2.getNumAtoms() == 0);
    CHECK(mol2.getNumBonds() == 0);
  }

  SECTION("Copy constructor, no params") {
    RDMol mol2(mol);
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);

    CHECK(mol2.hasAtomBookmark(0));
    mol.clearAllAtomBookmarks();
    CHECK(mol2.hasAtomBookmark(0));

    AtomData &mol2Atom1 = mol2.getAtom(1);
    // First check that the set before copy propagated.
    CHECK(mol2Atom1.getAtomicNum() == 4);
    atom1.setAtomicNum(8);
    // Now check that the copies aren't linked.
    CHECK(mol2Atom1.getAtomicNum() == 4);

    checkPropsAndGroups(mol2);
    checkConformers(mol2);
  }

  SECTION("Copy constructor, quick") {
    RDMol mol2(mol, true);
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);

    // Bookmarks and properties should not have been copied.
    CHECK(!mol2.hasAtomBookmark(0));
    CHECK(!mol2.hasProp(floatToken));
    CHECK(mol2.getAtomPropArrayIfPresent<int>(signedIntToken) == nullptr);
  }

  SECTION("Copy constructor, not quick with ID") {
    RDMol mol2(mol, false, 5);
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);

    CHECK(mol2.getNumConformers() == 1);
    const double *confPos = mol2.getConformerPositions(5);
    REQUIRE(confPos != nullptr);
    CHECK(confPos[0] == 2.0);
    CHECK(confPos[11] == 2.0);
  }

  SECTION("Copy constructor with ID, conformer IDs implicit") {
    // Conformers added without IDs are 3D and take their index as their ID.
    auto implicitPtr = basicMol();
    RDMol &implicit = *implicitPtr;
    std::vector<double> positions(3 * implicit.getNumAtoms());
    for (uint32_t i = 0; i < 3; ++i) {
      std::fill(positions.begin(), positions.end(), double(i));
      REQUIRE(implicit.addConformer(positions.data()) == i);
    }

    RDMol mol2(implicit, false, 2);
    REQUIRE(mol2.getNumConformers() == 1);
    const double *confPos = mol2.getConformerPositions(2);
    REQUIRE(confPos != nullptr);
    CHECK(confPos[0] == 2.0);
    CHECK(mol2.is3DConformer(2));
    CHECK_THROWS_AS(mol2.getConformerPositions(0), ConformerException);
  }

  SECTION("copy constructor, not quick with non-existent ID") {
    RDMol mol2(mol, false, 6);
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);

    CHECK(mol2.getNumConformers() == 0);
  }

  SECTION("Copy assignment operator") {
    RDMol mol2;
    mol2 = mol;
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);

    CHECK(mol2.hasAtomBookmark(0));
    mol.clearAllAtomBookmarks();
    CHECK(mol2.hasAtomBookmark(0));

    AtomData &mol2Atom1 = mol2.getAtom(1);
    // First check that the set before copy propagated.
    CHECK(mol2Atom1.getAtomicNum() == 4);
    atom1.setAtomicNum(8);
    // Now check that the copies aren't linked.
    CHECK(mol2Atom1.getAtomicNum() == 4);

    checkPropsAndGroups(mol2);
    checkConformers(mol2);
  }

  SECTION("Move constructor") {
    RDMol mol2(std::move(mol));

    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);
    CHECK(mol2.hasAtomBookmark(0));

    AtomData &mol2Atom = mol2.getAtom(1);
    CHECK(mol2Atom.getAtomicNum() == 4);

    checkPropsAndGroups(mol2);
    checkConformers(mol2);
  }

  SECTION("Move assignment operator") {
    RDMol mol2;
    mol2 = std::move(mol);

    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getNumBonds() == 3);
    CHECK(mol2.hasAtomBookmark(0));

    AtomData &mol2Atom = mol2.getAtom(1);
    CHECK(mol2Atom.getAtomicNum() == 4);

    checkPropsAndGroups(mol2);
    checkConformers(mol2);
  }

  SECTION("Copy constructor copies bond bookmarks and stereo atoms") {
    mol.setAtomBookmark(1, 5);
    mol.setBondBookmark(2, 6);
    mol.setBondStereoAtoms(2, 1, 2);

    RDMol mol2(mol);

    CHECK(mol2.getAtomWithBookmark(0) == 1);
    CHECK(mol2.getAtomWithBookmark(5) == 1);
    CHECK(mol2.getBondWithBookmark(6) == 2);

    const auto *stereoAtoms = mol2.getBondStereoAtoms(2);
    REQUIRE(stereoAtoms != nullptr);
    CHECK(stereoAtoms[0] == 1);
    CHECK(stereoAtoms[1] == 2);
  }

  SECTION("Copy and move carry queries") {
    auto atomQuery = std::make_unique<RDMol::QUERYATOM_QUERY>();
    atomQuery->setDescription("AtomQuery");
    mol.setAtomQuery(1, std::move(atomQuery));
    auto bondQuery = std::make_unique<RDMol::QUERYBOND_QUERY>();
    bondQuery->setDescription("BondQuery");
    mol.setBondQuery(2, std::move(bondQuery));

    auto checkQueries = [](const RDMol &m) {
      CHECK(!m.hasAtomQuery(0));
      REQUIRE(m.hasAtomQuery(1));
      CHECK(m.getAtomQuery(1)->getDescription() == "AtomQuery");
      CHECK(!m.hasBondQuery(0));
      REQUIRE(m.hasBondQuery(2));
      CHECK(m.getBondQuery(2)->getDescription() == "BondQuery");
    };

    RDMol copied(mol);
    checkQueries(copied);
    CHECK(copied.getAtomQuery(1) != mol.getAtomQuery(1));

    RDMol assigned;
    assigned = mol;
    checkQueries(assigned);
    CHECK(assigned.getAtomQuery(1) != mol.getAtomQuery(1));

    RDMol moved(std::move(copied));
    checkQueries(moved);

    RDMol moveAssigned;
    moveAssigned = std::move(assigned);
    checkQueries(moveAssigned);
  }

  SECTION("Copy assignment replaces monomer info") {
    mol.setAtomMonomerInfo(
        0, std::make_unique<AtomMonomerInfo>(AtomMonomerInfo::OTHER, "A"));

    RDMol copied(mol);
    REQUIRE(copied.getAtomMonomerInfo(0) != nullptr);
    CHECK(copied.getAtomMonomerInfo(0)->getName() == "A");
    CHECK(copied.getAtomMonomerInfo(0) != mol.getAtomMonomerInfo(0));

    auto otherPtr = basicMol();
    RDMol &other = *otherPtr;
    other.setAtomMonomerInfo(
        3, std::make_unique<AtomMonomerInfo>(AtomMonomerInfo::OTHER, "B"));
    other = mol;
    REQUIRE(other.getAtomMonomerInfo(0) != nullptr);
    CHECK(other.getAtomMonomerInfo(0)->getName() == "A");
    CHECK(other.getAtomMonomerInfo(3) == nullptr);
  }
}

TEST_CASE("RDMol Bookmarks") {
  auto molPtr = butane();
  RDMol &mol = *molPtr;

  SECTION("Basic bookmarking") {
    mol.setAtomBookmark(1, 0);
    mol.setAtomBookmark(3, -6);
    mol.setBondBookmark(1, 0);

    CHECK(mol.getAtomWithBookmark(0) == 1);
    CHECK(mol.getAtomWithBookmark(-6) == 3);
    CHECK(mol.getBondWithBookmark(0) == 1);
  }

  SECTION("Multiple atoms in bookmark") {
    mol.setAtomBookmark(1, 0);
    mol.setAtomBookmark(2, 0);
    mol.setAtomBookmark(3, 0);

    CHECK(mol.getAtomWithBookmark(0) == 1);

    std::vector<int> res = mol.getAllAtomsWithBookmarks(0);
    std::vector<int> want = {1, 2, 3};
    CHECK(res == want);
  }

  SECTION("Multiple bonds in bookmark") {
    mol.setBondBookmark(3, 0);
    mol.setBondBookmark(2, 0);
    mol.setBondBookmark(1, 0);

    CHECK(mol.getBondWithBookmark(0) == 3);

    std::vector<int> res = mol.getAllBondsWithBookmarks(0);
    std::vector<int> want = {3, 2, 1};
    CHECK(res == want);
  }

  SECTION("Replace atom bookmarks") {
    mol.setAtomBookmark(3, 1);
    mol.setAtomBookmark(0, 0);
    mol.setAtomBookmark(2, 0);

    mol.replaceAtomBookmark(1, 0);

    CHECK(mol.getAtomWithBookmark(0) == 1);

    std::vector<int> res = mol.getAllAtomsWithBookmarks(0);
    std::vector<int> want = {1};
    CHECK(res == want);
  }

  SECTION("Multiple bookmarks same atom is fine") {
    mol.setAtomBookmark(1, 0);
    mol.setAtomBookmark(1, 1);
    mol.setAtomBookmark(1, 2);

    CHECK(mol.getAtomWithBookmark(0) == 1);
    CHECK(mol.getAtomWithBookmark(1) == 1);
    CHECK(mol.getAtomWithBookmark(2) == 1);

    std::vector<int> res = mol.getAllAtomsWithBookmarks(0);
    std::vector<int> want = {1};
    CHECK(res == want);
  }

  SECTION("Missing bookmark throws") {
    mol.setAtomBookmark(1, 1);
    mol.setBondBookmark(1, 2);

    CHECK_THROWS_AS(mol.getAtomWithBookmark(0), Invar::Invariant);
    CHECK_THROWS_AS(mol.getBondWithBookmark(0), Invar::Invariant);

    CHECK_THROWS_AS(mol.getAllAtomsWithBookmarks(0), Invar::Invariant);
    CHECK_THROWS_AS(mol.getAllBondsWithBookmarks(0), Invar::Invariant);
  }

  SECTION("Clear atom bookmarks") {
    mol.setAtomBookmark(1, 0);
    mol.setAtomBookmark(1, 1);
    mol.setAtomBookmark(1, 2);

    mol.clearAtomBookmark(0);
    CHECK_THROWS_AS(mol.getAtomWithBookmark(0), Invar::Invariant);
    CHECK(mol.getAtomWithBookmark(1) == 1);
    CHECK(mol.getAtomWithBookmark(2) == 1);

    mol.clearAllAtomBookmarks();
    CHECK_THROWS_AS(mol.getAtomWithBookmark(0), Invar::Invariant);
    CHECK_THROWS_AS(mol.getAtomWithBookmark(1), Invar::Invariant);
    CHECK_THROWS_AS(mol.getAtomWithBookmark(2), Invar::Invariant);
  }

  SECTION("Clear bond bookmarks") {
    mol.setBondBookmark(1, 0);
    mol.setBondBookmark(1, 1);
    mol.setBondBookmark(1, 2);

    mol.clearBondBookmark(0);
    CHECK_THROWS_AS(mol.getBondWithBookmark(0), Invar::Invariant);
    CHECK(mol.getBondWithBookmark(1) == 1);
    CHECK(mol.getBondWithBookmark(2) == 1);

    mol.clearAllBondBookmarks();
    CHECK_THROWS_AS(mol.getBondWithBookmark(0), Invar::Invariant);
    CHECK_THROWS_AS(mol.getBondWithBookmark(1), Invar::Invariant);
    CHECK_THROWS_AS(mol.getBondWithBookmark(2), Invar::Invariant);
  }

  SECTION("Clear individual atom idx bookmark") {
    mol.setAtomBookmark(0, 1);
    mol.setAtomBookmark(1, 1);
    mol.setAtomBookmark(2, 1);

    mol.clearAtomBookmark(1, 1);
    std::vector<int> res = mol.getAllAtomsWithBookmarks(1);
    std::vector<int> want = {0, 2};
    CHECK(res == want);
  }

  SECTION("Clear individual bond idx bookmark") {
    mol.setBondBookmark(0, 1);
    mol.setBondBookmark(1, 1);
    mol.setBondBookmark(2, 1);

    mol.clearBondBookmark(1, 1);
    std::vector<int> res = mol.getAllBondsWithBookmarks(1);
    std::vector<int> want = {0, 2};
    CHECK(res == want);
  }

  SECTION("Has bookmark") {
    mol.setAtomBookmark(1, 0);
    mol.setAtomBookmark(1, 1);
    mol.setAtomBookmark(1, 2);

    CHECK(mol.hasAtomBookmark(0));
    CHECK(mol.hasAtomBookmark(1));
    CHECK(mol.hasAtomBookmark(2));
    CHECK(!mol.hasAtomBookmark(3));

    mol.setBondBookmark(1, 0);
    mol.setBondBookmark(1, 1);
    mol.setBondBookmark(1, 2);

    CHECK(mol.hasBondBookmark(0));
    CHECK(mol.hasBondBookmark(1));
    CHECK(mol.hasBondBookmark(2));
    CHECK(!mol.hasBondBookmark(3));

    mol.clearAtomBookmark(0);
    CHECK(!mol.hasAtomBookmark(0));
  }

  SECTION("A bookmark goes with its last atom or bond") {
    mol.setAtomBookmark(0, 5);
    mol.setBondBookmark(0, 6);
    const auto checkGone = [](const RDMol &marked) {
      CHECK(!marked.hasAtomBookmark(5));
      CHECK(marked.getAtomBookmarks().count(5) == 0);
      CHECK_THROWS_AS(marked.getAtomWithBookmark(5), Invar::Invariant);
      CHECK_THROWS_AS(marked.getAllAtomsWithBookmarks(5), Invar::Invariant);
      CHECK(!marked.hasBondBookmark(6));
      CHECK(marked.getBondBookmarks().count(6) == 0);
      CHECK_THROWS_AS(marked.getBondWithBookmark(6), Invar::Invariant);
      CHECK_THROWS_AS(marked.getAllBondsWithBookmarks(6), Invar::Invariant);
    };
    {
      INFO("removeAtom");
      RDMol edited(mol);
      edited.removeAtom(0);
      checkGone(edited);
    }
    {
      INFO("a batch edit");
      RDMol edited(mol);
      edited.beginBatchEdit();
      edited.removeAtom(0);
      edited.commitBatchEdit();
      checkGone(edited);
    }
    {
      INFO("removeBond and clearAtomBookmark");
      RDMol edited(mol);
      edited.removeBond(0);
      edited.clearAtomBookmark(0, 5);
      checkGone(edited);
    }
    {
      INFO("clearAtomBookmark and clearBondBookmark");
      RDMol edited(mol);
      edited.clearAtomBookmark(0, 5);
      edited.clearBondBookmark(0, 6);
      checkGone(edited);
    }
  }
}

TEST_CASE("Clearing computed properties clears the stereo-done state") {
  for (bool includeRings : {true, false}) {
    RDMol mol;
    mol.setIsStereochemDone(true);
    mol.clearComputedProps(includeRings);
    CHECK(!mol.getIsStereochemDone());
  }
}

TEST_CASE("RDMol Mol properties") {
  RDMol mol;

  SECTION("Self basic properties") {
    mol.addMolProp(signedIntToken, 3);
    mol.addMolProp(unsignedIntToken, 3u);
    mol.addMolProp(floatToken, 3.0f);

    // This value is never used, but GCC can no longer deduce that it's
    // initialized, and maybe-uninitialized is currently treated as an error.
    int res = 0;
    REQUIRE(mol.getMolPropIfPresent<int>(signedIntToken, res));
    CHECK(res == 3);

    REQUIRE(!mol.getMolPropIfPresent<int>(unusedToken, res));
  }

  SECTION("Prop handle updates in place") {
    mol.addMolProp(signedIntToken, 3);
    // This value is never used, but GCC can no longer deduce that it's
    // initialized, and maybe-uninitialized is currently treated as an error.
    int res = 0;
    REQUIRE(mol.getMolPropIfPresent<int>(signedIntToken, res));
    REQUIRE(res == 3);

    mol.setMolProp(signedIntToken, 4);
    REQUIRE(mol.getMolPropIfPresent<int>(signedIntToken, res));
    CHECK(res == 4);
  }

  SECTION("Clear Mol Props") {
    mol.addMolProp(floatToken, 3.0f);
    mol.addMolProp(unsignedIntToken, 3u);

    mol.clearMolPropIfPresent(unsignedIntToken);
    mol.clearMolPropIfPresent(floatToken);

    float resf;
    unsigned int resu;
    CHECK(!mol.getMolPropIfPresent<unsigned int>(unsignedIntToken, resu));
    CHECK(!mol.getMolPropIfPresent<float>(floatToken, resf));
  }

  SECTION("Computed props and clear") {
    mol.addMolProp(floatToken, 3.0f, true);
    mol.addMolProp(unsignedIntToken, 3u);

    mol.clearComputedProps();
    float resf;
    unsigned int resu;
    CHECK(mol.getMolPropIfPresent<unsigned int>(unsignedIntToken, resu));
    CHECK(!mol.getMolPropIfPresent<float>(floatToken, resf));
  }

  SECTION("Mol prop nonstandard data - nonPOD") {
    mol.addMolProp(signedIntToken,
                   boost::shared_array<int>(new int[3]{1, 2, 3}));

    boost::shared_array<int> res;
    REQUIRE(mol.getMolPropIfPresent(signedIntToken, res));

    CHECK(res[1] == 2);
  }

  SECTION("String to int conversion") {
    mol.addMolProp(signedIntToken, std::string("3"));
    // This value is never used, but GCC can no longer deduce that it's
    // initialized, and maybe-uninitialized is currently treated as an error.
    int res = 0;
    REQUIRE(mol.getMolPropIfPresent<int>(signedIntToken, res));
    CHECK(res == 3);
  }

  SECTION("char to int conversion") {
    mol.addMolProp(signedIntToken, "30");
    // This value is never used, but GCC can no longer deduce that it's
    // initialized, and maybe-uninitialized is currently treated as an error.
    int res = 0;
    REQUIRE(mol.getMolPropIfPresent<int>(signedIntToken, res));
    CHECK(res == 30);
  }
}

TEST_CASE("RDMol Atom/bond properties") {
  auto molPtr = butane();
  RDMol &mol = *molPtr;

  SECTION("Atom properties access and override") {
    int *atomProps = mol.addAtomProp(signedIntToken, 3);
    REQUIRE(atomProps != nullptr);
    CHECK(*atomProps == 3);
    CHECK(*(atomProps + 3) == 3);

    int *atomProps2 = mol.getAtomPropArrayIfPresent<int>(signedIntToken);
    CHECK(atomProps == atomProps2);
    REQUIRE(mol.addAtomProp(signedIntToken, 4));
    int *atomProps3 = mol.getAtomPropArrayIfPresent<int>(signedIntToken);
    CHECK(*atomProps3 == 3);
    CHECK(*(atomProps + 3) == 3);
  }

  SECTION("Atom single access/set from existing property") {
    REQUIRE(mol.addAtomProp(signedIntToken, 3) != nullptr);
    mol.setSingleAtomProp(signedIntToken, 1, 4);
    int res1, res2;
    REQUIRE(mol.getAtomPropIfPresent<int>(signedIntToken, 0, res1));
    REQUIRE(mol.getAtomPropIfPresent<int>(signedIntToken, 1, res2));
    CHECK(res1 == 3);
    CHECK(res2 == 4);
    CHECK(!mol.getAtomPropIfPresent<int>(unusedToken, 2, res1));
  }

  SECTION("Atom single access/set new property") {
    mol.setSingleAtomProp<int>(signedIntToken, 1, 4);
    // Not present, the above should only set the second atom present bit.
    int res1, res2;
    REQUIRE(!mol.getAtomPropIfPresent<int>(signedIntToken, 0, res1));
    REQUIRE(mol.getAtomPropIfPresent<int>(signedIntToken, 1, res2));
    CHECK(res2 == 4);
  }

  SECTION("Atom array props basic") {
    const std::vector<int> defaultVals = {1, 2, 3};
    mol.addAtomProp<std::vector<int>>(signedIntToken, defaultVals);

    std::vector<int> res;
    REQUIRE(mol.getAtomPropIfPresent<std::vector<int>>(signedIntToken, 1, res));
    REQUIRE(mol.getAtomPropArrayIfPresent<int>(unsignedIntToken) == nullptr);

    CHECK(res == defaultVals);
  }

  SECTION("Atom prop remove all atoms") {
    mol.setSingleAtomProp(signedIntToken, 1, 7);
    mol.setSingleAtomProp(signedIntToken, 2, 11);
    CHECK(mol.getAtomProp<int>(signedIntToken, 1) == 7);
    CHECK(mol.getAtomProp<int>(signedIntToken, 2) == 11);

    mol.clearSingleAtomProp(signedIntToken, 1);
    mol.clearSingleAtomProp(signedIntToken, 2);

    CHECK(mol.getPropList(true, true, RDProperties::Scope::ATOM).empty());
  }

  SECTION("Bond properties access and override") {
    int *BondProps = mol.addBondProp(signedIntToken, 3);
    REQUIRE(BondProps != nullptr);
    CHECK(*BondProps == 3);
    CHECK(*(BondProps + 1) == 3);

    int *BondProps2 = mol.getBondPropArrayIfPresent<int>(signedIntToken);
    CHECK(BondProps == BondProps2);
    REQUIRE(mol.addBondProp(signedIntToken, 4));
    int *BondProps3 = mol.getBondPropArrayIfPresent<int>(signedIntToken);
    CHECK(*BondProps3 == 3);
    CHECK(*(BondProps + 1) == 3);
  }

  SECTION("Bond single access/set from existing property") {
    REQUIRE(mol.addBondProp(signedIntToken, 3) != nullptr);
    mol.setSingleBondProp(signedIntToken, 1, 4);
    int res1, res2;
    REQUIRE(mol.getBondPropIfPresent<int>(signedIntToken, 0, res1));
    REQUIRE(mol.getBondPropIfPresent<int>(signedIntToken, 1, res2));
    CHECK(res1 == 3);
    CHECK(res2 == 4);
    CHECK(!mol.getBondPropIfPresent<int>(unusedToken, 2, res1));
  }

  SECTION("Bond single access/set new property") {
    mol.setSingleBondProp<int>(signedIntToken, 1, 4);
    // Not present, the above should only set the second Bond present bit.
    int res1, res2;
    REQUIRE(!mol.getBondPropIfPresent<int>(signedIntToken, 0, res1));
    REQUIRE(mol.getBondPropIfPresent<int>(signedIntToken, 1, res2));
    CHECK(res2 == 4);
  }

  SECTION("Bond array props basic") {
    const std::vector<int> defaultVals = {1, 2, 3};
    mol.addBondProp<std::vector<int>>(signedIntToken, defaultVals);

    std::vector<int> res;
    REQUIRE(mol.getBondPropIfPresent<std::vector<int>>(signedIntToken, 1, res));

    REQUIRE(mol.getBondPropArrayIfPresent<int>(unsignedIntToken) == nullptr);
    CHECK(res == defaultVals);
  }

  SECTION("Bond prop remove all bonds") {
    mol.setSingleBondProp(signedIntToken, 1, 7);
    mol.setSingleBondProp(signedIntToken, 2, 11);
    CHECK(mol.getBondProp<int>(signedIntToken, 1) == 7);
    CHECK(mol.getBondProp<int>(signedIntToken, 2) == 11);

    mol.clearSingleBondProp(signedIntToken, 1);
    mol.clearSingleBondProp(signedIntToken, 2);

    CHECK(mol.getPropList(true, true, RDProperties::Scope::BOND).empty());
  }

  SECTION("Get array prop of different type returns null") {
    mol.setSingleAtomProp<int>(signedIntToken, 1, 4);
    mol.setSingleBondProp<int>(signedIntToken, 1, 4);
    REQUIRE(mol.getBondPropArrayIfPresent<float>(signedIntToken) == nullptr);
    REQUIRE(mol.getAtomPropArrayIfPresent<float>(signedIntToken) == nullptr);
  }

  SECTION("Atom/bond/mol do not clash") {
    mol.addMolProp(floatToken, 3.0f);
    mol.addAtomProp(floatToken, 4.0f);
    mol.addBondProp(floatToken, 5.0f);

    // These values are never used, but GCC can no longer deduce that they're
    // initialized, and maybe-uninitialized is currently treated as an error.
    float molRes = 0.0f;
    float AtomRes = 0.0f;
    float bondRes = 0.0f;

    REQUIRE(mol.getMolPropIfPresent<float>(floatToken, molRes));
    REQUIRE(mol.getAtomPropIfPresent<float>(floatToken, 0, AtomRes));
    REQUIRE(mol.getBondPropIfPresent<float>(floatToken, 0, bondRes));

    CHECK(molRes == 3.0f);
    CHECK(AtomRes == 4.0f);
    CHECK(bondRes == 5.0f);
  }

  SECTION("Overrides existing prop of different type") {
    mol.addBondProp(floatToken, 3.0f);
    mol.addAtomProp(floatToken, 4.0f);

    mol.addBondProp(floatToken, 6u);
    mol.addAtomProp(floatToken, 6u);

    // These values are never used, but GCC can no longer deduce that they're
    // initialized, and maybe-uninitialized is currently treated as an error.
    unsigned int atomRes = 0;
    unsigned int bondRes = 0;
    REQUIRE(mol.getAtomPropIfPresent<unsigned int>(floatToken, 0, atomRes));
    REQUIRE(mol.getBondPropIfPresent<unsigned int>(floatToken, 0, bondRes));
    CHECK(atomRes == 6u);
    CHECK(bondRes == 6u);
  }

  SECTION("Clear Full properties") {
    REQUIRE(mol.addAtomProp(floatToken, 3.0f) != nullptr);
    REQUIRE(mol.addAtomProp(signedIntToken, 5) != nullptr);
    REQUIRE(mol.addBondProp(floatToken, 3.0f) != nullptr);

    mol.clearAtomPropIfPresent(floatToken);
    mol.clearBondPropIfPresent(floatToken);
    CHECK(!mol.getAtomPropArrayIfPresent<float>(floatToken));
    CHECK(!mol.getBondPropArrayIfPresent<int>(floatToken));

    int *res = mol.getAtomPropArrayIfPresent<int>(signedIntToken);
    REQUIRE(res != nullptr);
    CHECK(*res == 5);
  }

  SECTION("Clear atom properties") {
    REQUIRE(mol.addAtomProp(floatToken, 3.0f) != nullptr);
    mol.clearSingleAtomProp(floatToken, 1);
    float res;
    CHECK(mol.getAtomPropIfPresent<float>(floatToken, 0, res));
    CHECK(!mol.getAtomPropIfPresent<float>(floatToken, 1, res));
    CHECK(mol.getAtomPropIfPresent<float>(floatToken, 2, res));
  }

  SECTION("Clear bond properties") {
    REQUIRE(mol.addBondProp(floatToken, 3.0f) != nullptr);
    mol.clearSingleBondProp(floatToken, 1);
    float res;
    CHECK(mol.getBondPropIfPresent<float>(floatToken, 0, res));
    CHECK(!mol.getBondPropIfPresent<float>(floatToken, 1, res));
    CHECK(mol.getBondPropIfPresent<float>(floatToken, 2, res));
  }

  SECTION("Non scalar types non array accessible") {
    REQUIRE(mol.addAtomProp<std::vector<int>>(signedIntToken, {1, 2, 3}) ==
            nullptr);
    std::vector<int> res;
    CHECK(mol.getAtomPropIfPresent<std::vector<int>>(signedIntToken, 0, res));
    CHECK(res == std::vector<int>{1, 2, 3});
    CHECK(mol.getAtomPropArrayIfPresent<std::vector<int>>(signedIntToken) ==
          nullptr);
  }

  SECTION("Request scalar from nonscalar fails") {
    REQUIRE(mol.addAtomProp<std::vector<int>>(signedIntToken, {1, 2, 3}) ==
            nullptr);
    int res;
    CHECK_THROWS_AS(mol.getAtomPropIfPresent<int>(signedIntToken, 0, res),
                    std::bad_any_cast);
  }

  SECTION("Request non-scalar from scalar fails") {
    REQUIRE(mol.addAtomProp(signedIntToken, 3) != nullptr);
    std::vector<int> res;
    CHECK_THROWS_AS(
        mol.getAtomPropIfPresent<std::vector<int>>(signedIntToken, 0, res),
        std::bad_any_cast);
  }
}

constexpr std::string_view testToken = "test";

template <typename initT, typename resT>
void checkCast(RDMol &mol) {
  std::string message =
      "Testing with type: " + std::string(typeid(initT).name()) + "->" +
      std::string(typeid(resT).name());
  INFO(message);

  // Check basic positive, negative, and overflow values
  constexpr std::array<int64_t, 3> testVals = {
      5, -10, int64_t(std::numeric_limits<int>::max()) + 1};
  for (auto &testVal : testVals) {
    auto typedVal = initT(testVal);
    mol.clearAtomPropIfPresent(testToken);
    mol.addAtomProp<initT>(testToken, typedVal);
    RDValue caster = typedVal;
    resT wantVal;
    bool expectThrowAnyCast = false;
    bool expectThrowBoostNumeric = false;
    try {
      wantVal = rdvalue_cast<resT>(caster);
    } catch (std::bad_any_cast &e) {
      expectThrowAnyCast = true;
    } catch (boost::bad_numeric_cast &e) {
      expectThrowBoostNumeric = true;
    }

    if (expectThrowAnyCast) {
      CHECK_THROWS_AS(mol.getAtomPropIfPresent<resT>(testToken, 0, wantVal),
                      std::bad_any_cast);
    } else if (expectThrowBoostNumeric) {
      CHECK_THROWS_AS(mol.getAtomPropIfPresent<resT>(testToken, 0, wantVal),
                      boost::bad_numeric_cast);
    } else {
      // This value is never used, but GCC can no longer deduce that it's
      // initialized, and maybe-uninitialized is currently treated as an error.
      resT gotVal = resT();
      REQUIRE(mol.getAtomPropIfPresent<resT>(testToken, 0, gotVal));
      CHECK(gotVal == wantVal);
    }
    RDValue::cleanup_rdvalue(caster);
  }
}

TEMPLATE_TEST_CASE("Property default type conversions", "", bool, char, int16_t,
                   int, unsigned int, int64_t, uint64_t, float, double) {
  auto molPtr = butane();
  RDMol &mol = *molPtr;
  SECTION("Cast to char") { checkCast<TestType, char>(mol); }
  SECTION("Cast to bool") { checkCast<TestType, bool>(mol); }
  SECTION("Cast to int16") { checkCast<TestType, int16_t>(mol); }
  SECTION("Cast to int") { checkCast<TestType, int>(mol); }
  SECTION("Cast to unsigned int") { checkCast<TestType, unsigned int>(mol); }
  SECTION("Cast to int64_t") { checkCast<TestType, int64_t>(mol); }
  SECTION("Cast to uint64_t") { checkCast<TestType, uint64_t>(mol); }
  SECTION("Cast to float") { checkCast<TestType, float>(mol); }
  SECTION("Cast to double") { checkCast<TestType, double>(mol); }
}

TEST_CASE("Bond stereo atoms") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;

  SECTION("Basic set") {
    mol.setBondStereoAtoms(1, 1, 2);
    const auto *stereoAtoms = mol.getBondStereoAtoms(1);
    REQUIRE(stereoAtoms != nullptr);
    CHECK(stereoAtoms[0] == 1);
    CHECK(stereoAtoms[1] == 2);
    CHECK(mol.hasBondStereoAtoms(1));

    CHECK(!mol.hasBondStereoAtoms(2));
    auto *stereoAtoms2 = mol.getBondStereoAtoms(2);
    CHECK(stereoAtoms2 != nullptr);
    CHECK(stereoAtoms2[0] == atomindex_t(-1));
  }

  SECTION("Clear") {
    mol.setBondStereoAtoms(1, 1, 2);
    CHECK(mol.hasBondStereoAtoms(1));
    mol.clearBondStereoAtoms(1);
    const auto *stereoAtoms = mol.getBondStereoAtoms(1);
    CHECK(stereoAtoms != nullptr);
    CHECK(stereoAtoms[0] == atomindex_t(-1));
    CHECK(!mol.hasBondStereoAtoms(1));
  }

}

TEST_CASE("RDMol add atom") {
  // CNPO
  auto molPtr = makeChain(
      {6, 7, 15, 8}, {BondType::SINGLE, BondType::SINGLE, BondType::SINGLE});
  RDMol &mol = *molPtr;
  REQUIRE(mol.getNumAtoms() == 4);
  REQUIRE(mol.getNumBonds() == 3);

  mol.setSingleAtomProp(signedIntToken, 1, 3);
  mol.setSingleBondProp(signedIntToken, 1,
                        4);  // Checking filter out of non-atom props
  REQUIRE(mol.hasAtomProp(signedIntToken, 1));

  std::vector<double> conf1(3 * mol.getNumAtoms(), 1.0);
  std::vector<double> conf2(3 * mol.getNumAtoms(), 2.0);
  mol.addConformer(conf1.data());
  mol.addConformer(conf2.data());

  AtomData &newAtom = mol.addAtom();
  SECTION("Default values and set") {
    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 3);
    CHECK(newAtom.getAtomicNum() == 0);
    newAtom.setAtomicNum(6);

    AtomData &secondHandle = mol.getAtom(4);
    CHECK(secondHandle.getAtomicNum() == 6);

    const double *confPos = mol.getConformerPositions(0);
    REQUIRE(confPos != nullptr);
    const double *confPos2 = mol.getConformerPositions(1);
    REQUIRE(confPos2 != nullptr);
    for (size_t i = 0; i < 12; i++) {
      CHECK(confPos[i] == 1.0);
      CHECK(confPos2[i] == 2.0);
    }
    for (size_t i = 12; i < 15; i++) {
      CHECK(confPos[12] == 0.0);
      CHECK(confPos2[12] == 0.0);
    }
  }

  SECTION("Properties") {
    // Check that previous properties were not displaced
    CHECK(mol.hasAtomProp(signedIntToken, 1));
    CHECK(!mol.hasAtomProp(signedIntToken, 2));
    mol.setSingleAtomProp(signedIntToken, 4, 5);
    CHECK(mol.hasAtomProp(signedIntToken, 4));
  }
}

std::vector<uint32_t> iteratorToIndexVector(
    const std::pair<const uint32_t *, const uint32_t *> &iter) {
  std::vector<uint32_t> res;
  for (const uint32_t *idx = iter.first; idx != iter.second; idx++) {
    res.push_back(*idx);
  }
  return res;
}

TEST_CASE("Add Bond") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;

  SECTION("Bond to self throws") {
    CHECK_THROWS_AS(mol.addBond(1, 1, BondEnums::BondType::SINGLE),
                    Invar::Invariant);
  }

  SECTION("Bond to out of bounds throws") {
    CHECK_THROWS_AS(mol.addBond(1, 5, BondEnums::BondType::SINGLE),
                    Invar::Invariant);
  }

  SECTION("Basic set") {
    BondData &newBond = mol.addBond(1, 3, BondEnums::BondType::DOUBLE);
    CHECK(mol.getNumBonds() == 4);
    CHECK(!newBond.getIsAromatic());
    CHECK(newBond.getBondType() == BondEnums::BondType::DOUBLE);
    newBond.setBondDir(BondEnums::BondDir::ENDUPRIGHT);

    BondData &sameBondNewRef = mol.getBond(3);
    CHECK(sameBondNewRef.getBondDir() == BondEnums::BondDir::ENDUPRIGHT);
  }

  SECTION("Iterate over bond atoms") {
    mol.addBond(1, 3, BondEnums::BondType::DOUBLE);

    auto atom1BondIterator = mol.getAtomBonds(1);
    auto atom2BondIterator = mol.getAtomBonds(2);
    auto atom3BondIterator = mol.getAtomBonds(3);

    std::vector<uint32_t> atom1BondIdxs =
        iteratorToIndexVector(atom1BondIterator);
    std::vector<uint32_t> atom2BondIdxs =
        iteratorToIndexVector(atom2BondIterator);
    std::vector<uint32_t> atom3BondIdxs =
        iteratorToIndexVector(atom3BondIterator);

    CHECK_THAT(atom1BondIdxs, Catch::Matchers::UnorderedEquals(
                                  std::vector<uint32_t>{0, 1, 3}));
    CHECK_THAT(atom2BondIdxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1, 2}));
    CHECK_THAT(atom3BondIdxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{2, 3}));

    auto neighbors1 = mol.getAtomNeighbors(1);
    auto neighbors2 = mol.getAtomNeighbors(2);
    auto neighbors3 = mol.getAtomNeighbors(3);

    std::vector<uint32_t> neighbors1Idxs = iteratorToIndexVector(neighbors1);
    std::vector<uint32_t> neighbors2Idxs = iteratorToIndexVector(neighbors2);
    std::vector<uint32_t> neighbors3Idxs = iteratorToIndexVector(neighbors3);

    CHECK_THAT(neighbors1Idxs, Catch::Matchers::UnorderedEquals(
                                   std::vector<uint32_t>{0, 2, 3}));
    CHECK_THAT(neighbors2Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1, 3}));
    CHECK_THAT(neighbors3Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1, 2}));
  }

  SECTION("Set reverse order") {
    BondData &newBond = mol.addBond(3, 1, BondEnums::BondType::DOUBLE);
    CHECK(mol.getNumBonds() == 4);
    CHECK(!newBond.getIsAromatic());
    CHECK(newBond.getBondType() == BondEnums::BondType::DOUBLE);
    CHECK(newBond.getBeginAtomIdx() == 3);
    CHECK(newBond.getEndAtomIdx() == 1);
  }

  SECTION("Set aromatic") {
    AtomData &atom1 = mol.getAtom(1);
    AtomData &atom3 = mol.getAtom(3);
    CHECK(atom1.getIsAromatic() == false);
    CHECK(atom3.getIsAromatic() == false);
    BondData &newBond = mol.addBond(1, 3, BondEnums::BondType::AROMATIC);
    CHECK(newBond.getIsAromatic());
    CHECK(atom1.getIsAromatic());
    CHECK(atom3.getIsAromatic());
  }

  SECTION("Set aromatic, noAromaticity") {
    AtomData &atom1 = mol.getAtom(1);
    AtomData &atom3 = mol.getAtom(3);
    CHECK(atom1.getIsAromatic() == false);
    CHECK(atom3.getIsAromatic() == false);
    BondData &newBond = mol.addBond(1, 3, BondEnums::BondType::AROMATIC, false);
    CHECK(newBond.getIsAromatic());
    CHECK(!atom1.getIsAromatic());
    CHECK(!atom3.getIsAromatic());
  }

  SECTION("Properties") {
    mol.setSingleAtomProp(signedIntToken, 1,
                          5);  // Checking filtering out of non-bond type props
    mol.setSingleBondProp(signedIntToken, 1, 3);
    mol.setSingleBondProp(signedIntToken, 2, 4);
    mol.setSingleBondProp(complexToken, 0, std::vector<int>({1, 2, 3}));

    CHECK(mol.hasBondProp(signedIntToken, 1));
    CHECK(mol.hasBondProp(signedIntToken, 2));
    CHECK(!mol.hasBondProp(signedIntToken, 0));

    mol.addBond(1, 3, BondEnums::BondType::DOUBLE);
    CHECK(!mol.hasBondProp(signedIntToken, 3));
    CHECK(mol.hasBondProp(signedIntToken, 1));
    CHECK(mol.hasBondProp(signedIntToken, 2));
    CHECK(mol.hasBondProp(complexToken, 0));
    CHECK(!mol.hasBondProp(complexToken, 3));

    mol.setSingleBondProp(signedIntToken, 3, 5);
    CHECK(mol.hasBondProp(signedIntToken, 3));
  }
}

TEST_CASE("Clear") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  mol.setAtomBookmark(0, 1);

  mol.clear();
  CHECK(mol.getNumAtoms() == 0);
  CHECK(mol.getNumBonds() == 0);
  CHECK(!mol.hasAtomBookmark(1));

  mol.addAtom().setAtomicNum(6);
  mol.addAtom().setAtomicNum(8);
  mol.addBond(0, 1, BondType::DOUBLE);
  CHECK(mol.getNumAtoms() == 2);
  CHECK(mol.getNumBonds() == 1);
  CHECK(iteratorToIndexVector(mol.getAtomNeighbors(0)) ==
        std::vector<uint32_t>{1});
  CHECK(iteratorToIndexVector(mol.getAtomNeighbors(1)) ==
        std::vector<uint32_t>{0});
  CHECK(iteratorToIndexVector(mol.getAtomBonds(1)) ==
        std::vector<uint32_t>{0});
}

TEST_CASE("Reuse after move") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  mol.getRingInfo().initialize(FIND_RING_TYPE_FAST);

  auto checkReusable = [](RDMol &movedFrom) {
    // Checked first, since adding a bond resets the ring information.
    RingInfo &rings = movedFrom.getRingInfo();
    CHECK(!rings.isInitialized());
    rings.initialize(FIND_RING_TYPE_OTHER_OR_UNKNOWN);
    rings.addRing(std::vector<int>{0, 1, 2}, std::vector<int>{0, 1, 2});
    CHECK(rings.numRings() == 1);
    CHECK(rings.numAtomRings(2) == 1);

    movedFrom.addAtom().setAtomicNum(6);
    movedFrom.addAtom().setAtomicNum(8);
    movedFrom.addBond(0, 1, BondType::DOUBLE);
    CHECK(movedFrom.getNumAtoms() == 2);
    CHECK(movedFrom.getNumBonds() == 1);
    CHECK(iteratorToIndexVector(movedFrom.getAtomNeighbors(0)) ==
          std::vector<uint32_t>{1});
    CHECK(iteratorToIndexVector(movedFrom.getAtomNeighbors(1)) ==
          std::vector<uint32_t>{0});
  };

  SECTION("Move constructor") {
    RDMol mol2(std::move(mol));
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getRingInfo().isInitialized());
    checkReusable(mol);
  }

  SECTION("Move assignment") {
    RDMol mol2;
    mol2 = std::move(mol);
    CHECK(mol2.getNumAtoms() == 4);
    CHECK(mol2.getRingInfo().isInitialized());
    checkReusable(mol);
  }
}

TEST_CASE("Atom valence") {
  SECTION("Neither implicit nor explicit set") {
    RDMol mol;
    mol.addAtom().setAtomicNum(6);
    CHECK_THROWS_AS(mol.getAtomValence(0, NeighborType::EXPLICIT),
                    Invar::Invariant);
    CHECK_THROWS_AS(mol.getAtomValence(0, NeighborType::IMPLICIT),
                    Invar::Invariant);
    CHECK(mol.getAtom(0).needsUpdatePropertyCache());
  }

  SECTION("Explicit valence set") {
    RDMol mol;
    mol.addAtom().setAtomicNum(6);
    mol.calcAtomExplicitValence(0, false);
    CHECK(mol.getAtomValence(0, NeighborType::EXPLICIT) == 0);
    CHECK_THROWS_AS(mol.getAtomValence(0, NeighborType::IMPLICIT),
                    Invar::Invariant);

    // Still needs implicit.
    CHECK(mol.getAtom(0).needsUpdatePropertyCache());
  }

  SECTION("Fixed implicit hydrogens set") {
    RDMol mol;
    AtomData &atom = mol.addAtom();
    atom.setAtomicNum(6);
    atom.setNumImplicitHs(0);
    CHECK(mol.getAtomValence(0, NeighborType::IMPLICIT) == 0);

    // A fixed count needs only the explicit valence.
    CHECK(atom.needsUpdatePropertyCache());
    mol.calcAtomExplicitValence(0, false);
    CHECK(!atom.needsUpdatePropertyCache());
  }

  SECTION("Correct after calculation") {
    auto molPtr = basicMol();
    RDMol &mol = *molPtr;

    mol.calcAtomImplicitValence(0, false);
    mol.calcAtomImplicitValence(1, false);
    mol.calcAtomImplicitValence(2, false);
    mol.calcAtomImplicitValence(3, false);

    CHECK(!mol.getAtom(0).needsUpdatePropertyCache());

    CHECK(mol.getAtomValence(0, NeighborType::EXPLICIT) == 1);
    CHECK(mol.getAtomValence(1, NeighborType::EXPLICIT) == 2);
    // Atom 2 has a double bond to atom 3.
    CHECK(mol.getAtomValence(2, NeighborType::EXPLICIT) == 3);
    CHECK(mol.getAtomValence(3, NeighborType::EXPLICIT) == 2);

    CHECK(mol.getAtomValence(0, NeighborType::IMPLICIT) == 3);
    CHECK(mol.getAtomValence(1, NeighborType::IMPLICIT) == 2);
    CHECK(mol.getAtomValence(2, NeighborType::IMPLICIT) == 1);
    CHECK(mol.getAtomValence(3, NeighborType::IMPLICIT) == 2);

    for (uint32_t atom = 0; atom < mol.getNumAtoms(); ++atom) {
      CHECK(mol.getAtomValence(atom, AtomEnums::NeighborType::ALL) == 4);
    }
  }

  SECTION("Valence violations without a cache") {
    auto molPtr = basicMol();
    RDMol &mol = *molPtr;
    REQUIRE(mol.getAtom(0).needsUpdatePropertyCache());
    for (uint32_t atom = 0; atom < mol.getNumAtoms(); ++atom) {
      CHECK(!mol.hasAtomValenceViolation(atom));
    }
    mol.getAtom(0).setFormalCharge(1);
    mol.getAtom(0).setAtomicNum(7);
    mol.addAtom().setAtomicNum(6);
    mol.addAtom().setAtomicNum(6);
    mol.addAtom().setAtomicNum(6);
    mol.addBond(0, 4, BondType::DOUBLE);
    mol.addBond(0, 5, BondType::DOUBLE);
    CHECK(mol.hasAtomValenceViolation(0));
  }
}

TEST_CASE("Fixed implicit hydrogen counts") {
  // In basicMol(), atom 0 has three computed implicit hydrogens.
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  mol.updatePropertyCache(false);
  REQUIRE(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 3);

  SECTION("Setting a count fixes it") {
    mol.getAtom(0).setNumImplicitHs(1);
    CHECK(mol.getAtom(0).getImplicitHsFixed());
    // The fixed count takes part in aromatic rounding, so the explicit
    // valence is computed again.
    CHECK(mol.getAtom(0).needsUpdatePropertyCache());
    mol.updatePropertyCache(false);
    CHECK(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 1);
    CHECK(mol.getAtomValence(0, NeighborType::EXPLICIT) == 1);
    mol.getAtom(0).clearPropertyCache();
    CHECK(mol.getAtom(0).getNumImplicitHs() == 1);
  }

  SECTION("A fixed count stays when bonds change") {
    mol.getAtom(0).setNumImplicitHs(3);
    mol.addAtom().setAtomicNum(6);
    mol.addBond(0, 4, BondType::SINGLE);
    mol.updatePropertyCache(false);
    CHECK(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 3);
    CHECK(mol.getAtomValence(0, AtomEnums::NeighborType::ALL) == 5);
    CHECK(mol.hasAtomValenceViolation(0));
  }

  SECTION("Fixing at the current count") {
    mol.getAtom(0).setImplicitHsFixed(true);
    CHECK(mol.getAtom(0).getImplicitHsFixed());
    CHECK(mol.getAtom(0).getNumImplicitHs() == 3);
    mol.addAtom().setAtomicNum(6);
    mol.addBond(0, 4, BondType::SINGLE);
    mol.updatePropertyCache(false);
    CHECK(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 3);
  }

  SECTION("Fixing needs a current count") {
    mol.getAtom(0).clearPropertyCache();
    CHECK_THROWS_AS(mol.getAtom(0).setImplicitHsFixed(true), Invar::Invariant);
  }

  SECTION("Aromatic rounding below the fixed count") {
    // Rounds the sum of 5 down to carbon's valence of 4.
    RDMol single;
    AtomData &atom = single.addAtom();
    atom.setAtomicNum(6);
    atom.setIsAromatic(true);
    atom.setNumImplicitHs(5);
    CHECK(single.calcAtomExplicitValence(0, false) == 0);
    CHECK(!atom.needsUpdatePropertyCache());
  }

  SECTION("Unfixing computes the count again") {
    mol.getAtom(0).setNumImplicitHs(1);
    mol.getAtom(0).setImplicitHsFixed(false);
    CHECK(!mol.getAtom(0).getImplicitHsFixed());
    CHECK(mol.getAtom(0).needsUpdatePropertyCache());
    CHECK_THROWS_AS(mol.getAtom(0).getNumImplicitHs(), Invar::Invariant);
    mol.updatePropertyCache(false);
    CHECK(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 3);
  }
}

TEST_CASE("Fixed counts in aromatic rounding") {
  // Pyrrole, with the nitrogen at index 0.
  RDMol mol;
  for (uint32_t atomicNum : {7, 6, 6, 6, 6}) {
    AtomData &atom = mol.addAtom();
    atom.setAtomicNum(atomicNum);
    atom.setIsAromatic(true);
  }
  for (uint32_t atom = 0; atom < 5; ++atom) {
    mol.addBond(atom, (atom + 1) % 5, BondType::AROMATIC).setIsAromatic(true);
  }
  mol.getAtom(0).setNumImplicitHs(1);
  mol.updatePropertyCache(false);
  // Rounding takes the bonds and hydrogen together to nitrogen's valence.
  CHECK(mol.getAtomValence(0, AtomEnums::NeighborType::ALL) == 3);
  CHECK(mol.getAtomValence(0, NeighborType::EXPLICIT) == 2);

  // A computed count starts from the bonds alone.
  mol.getAtom(0).setImplicitHsFixed(false);
  mol.calcAtomImplicitValence(0, false);
  CHECK(mol.getAtomValence(0, NeighborType::EXPLICIT) == 3);
  CHECK(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 0);
}

TEST_CASE("Hydrogens, degree, and valence by neighbor type") {
  // A carbon bonded to one hydrogen atom, with three implicit hydrogens.
  RDMol mol;
  mol.addAtom().setAtomicNum(6);
  mol.addAtom().setAtomicNum(1);
  mol.addBond(0, 1, BondType::SINGLE);
  mol.updatePropertyCache(false);

  CHECK(mol.getAtomNumHs(0, NeighborType::EXPLICIT) == 1);
  CHECK(mol.getAtomNumHs(0, NeighborType::IMPLICIT) == 3);
  CHECK(mol.getAtomNumHs(0, AtomEnums::NeighborType::ALL) == 4);
  CHECK(mol.getAtomDegree(0, NeighborType::EXPLICIT) == 1);
  CHECK(mol.getAtomDegree(0, NeighborType::IMPLICIT) == 3);
  CHECK(mol.getAtomDegree(0, AtomEnums::NeighborType::ALL) == 4);
  CHECK(mol.getAtomValence(0, NeighborType::EXPLICIT) == 1);
  CHECK(mol.getAtomValence(0, NeighborType::IMPLICIT) == 3);
  CHECK(mol.getAtomValence(0, AtomEnums::NeighborType::ALL) == 4);

  CHECK(mol.getAtomNumHs(1, AtomEnums::NeighborType::ALL) == 0);
  CHECK(mol.getAtomDegree(1, AtomEnums::NeighborType::ALL) == 1);
  CHECK(mol.getNumAtoms(false) == 2 + 3);
  CHECK(mol.getNumBonds(false) == 1 + 3);
}

TEST_CASE("Const substance groups and molecules are read-only") {
  SECTION("Substance-group properties change only through non-const groups") {
    STATIC_REQUIRE(SetsProp<RDMolSubstanceGroup>);
    STATIC_REQUIRE(ClearsProp<RDMolSubstanceGroup>);
    STATIC_REQUIRE(ClearsComputedProps<RDMolSubstanceGroup>);
    STATIC_REQUIRE(!SetsProp<const RDMolSubstanceGroup>);
    STATIC_REQUIRE(!ClearsProp<const RDMolSubstanceGroup>);
    STATIC_REQUIRE(!ClearsComputedProps<const RDMolSubstanceGroup>);
    // RDProps's setters are const, so a group must not convert to one.
    STATIC_REQUIRE(
        !std::is_convertible_v<const RDMolSubstanceGroup &, const RDProps &>);
  }

  SECTION("A const substance group's molecule is const") {
    STATIC_REQUIRE(std::is_same_v<decltype(std::declval<RDMolSubstanceGroup &>()
                                               .getOwningMol()),
                                  RDMol &>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<const RDMolSubstanceGroup &>()
                                    .getOwningMol()),
                       const RDMol &>);
  }

  SECTION("A const molecule's accessors return const objects") {
    using ConstMol = const RDMol &;
    STATIC_REQUIRE(
        refersToConst<decltype(std::declval<ConstMol>().getStereoGroups())>);
    STATIC_REQUIRE(
        refersToConst<decltype(std::declval<ConstMol>().getAtomQuery(0))>);
    STATIC_REQUIRE(
        refersToConst<decltype(std::declval<ConstMol>().getBondQuery(0))>);
    STATIC_REQUIRE(refersToConst<
                   decltype(std::declval<ConstMol>().getAtomMonomerInfo(0))>);
    STATIC_REQUIRE(
        refersToConst<decltype(std::declval<ConstMol>().getRingInfo())>);
    STATIC_REQUIRE(
        refersToConst<decltype(std::declval<ConstMol>().getSubstanceGroups())>);
    STATIC_REQUIRE(refersToConst<
                   decltype(std::declval<ConstMol>().getConformerPositions())>);
  }

  SECTION("Computed substance-group properties clear") {
    RDMol mol;
    RDMolSubstanceGroup group(&mol, "DAT");
    group.setProp("kept", 1);
    group.setProp("computed", 2, true);
    group.clearComputedProps();
    CHECK(group.hasProp("kept"));
    CHECK(!group.hasProp("computed"));
    group.clearProp("kept");
    CHECK(!group.hasProp("kept"));
    CHECK(group.getProp<std::string>("TYPE") == "DAT");
  }
}

TEST_CASE("Conformers") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  const int numDoublesInConf = 3 * mol.getNumAtoms();

  std::vector<double> conf0(numDoublesInConf, 1.0);
  std::vector<double> conf1(numDoublesInConf, 2.0);
  std::vector<double> conf2(numDoublesInConf, 3.0);

  SECTION("No conformers") {
    CHECK(mol.getNumConformers() == 0);
    CHECK_THROWS_AS(mol.getConformerPositions(), ConformerException);
    CHECK_THROWS_AS(mol.getConformerPositions(3), ConformerException);
  }

  SECTION("Access missing conformer") {
    mol.addConformer(conf1.data());
    CHECK_THROWS_AS(mol.getConformerPositions(15), ConformerException);
    CHECK_THROWS_AS(mol.is3DConformer(15), ConformerException);
  }

  SECTION("Add in order, and get") {
    uint32_t id1 = mol.addConformer(conf1.data());
    uint32_t id2 = mol.addConformer(conf0.data());
    uint32_t id3 = mol.addConformer(conf2.data());

    // Check that reserving is OK
    mol.allocateConformers(10);

    CHECK(mol.getNumConformers() == 3);
    CHECK(id1 == 0);
    CHECK(id2 == 1);
    CHECK(id3 == 2);

    double *res1 = mol.getConformerPositions(id1);
    CHECK(res1[0] == 2.0);
    CHECK(res1[numDoublesInConf - 1] == 2.0);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 1.0);
    CHECK(res2[numDoublesInConf - 1] == 1.0);
    double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[numDoublesInConf - 1] == 3.0);

    CHECK(mol.is3DConformer(id1));
    CHECK(mol.is3DConformer(id2));
    CHECK(mol.is3DConformer(id3));
  }

  SECTION("Get default conformer") {
    mol.addConformer(conf1.data());
    mol.addConformer(conf0.data());
    double *res1 = mol.getConformerPositions();
    CHECK(res1[0] == 2.0);
  }

  SECTION("Conformers are spaced by the atom capacity") {
    const uint32_t id0 = mol.addConformer(conf0.data());
    const uint32_t id1 = mol.addConformer(conf1.data());
    auto spacing = [&]() {
      return static_cast<size_t>(mol.getConformerPositions(id1) -
                                 mol.getConformerPositions(id0));
    };
    CHECK(mol.getConformerAtomCapacity() >= mol.getNumAtoms());
    CHECK(spacing() == 3 * mol.getConformerAtomCapacity());

    mol.allocateConformers(2, mol.getNumAtoms() + 5);
    CHECK(mol.getConformerAtomCapacity() >= mol.getNumAtoms() + 5);
    CHECK(spacing() == 3 * mol.getConformerAtomCapacity());
    CHECK(mol.getConformerPositions(id1)[0] == 2.0);
  }

  SECTION("Add in order, then add one non3D") {
    uint32_t id1 = mol.addConformer(conf1.data());
    uint32_t id2 = mol.addConformer(conf0.data());
    uint32_t id3 = mol.addConformer(conf2.data(), -1, false);

    CHECK(mol.getNumConformers() == 3);
    double *res1 = mol.getConformerPositions(id1);
    CHECK(res1[0] == 2.0);
    CHECK(res1[numDoublesInConf - 1] == 2.0);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 1.0);
    CHECK(res2[numDoublesInConf - 1] == 1.0);
    const double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[numDoublesInConf - 1] == 3.0);

    CHECK(mol.is3DConformer(id1));
    CHECK(mol.is3DConformer(id2));
    CHECK(!mol.is3DConformer(id3));
  }

  SECTION("Add in order, then add one with a different ID") {
    uint32_t id1 = mol.addConformer(conf1.data());
    uint32_t id2 = mol.addConformer(conf0.data());
    uint32_t id3 = mol.addConformer(conf2.data(), 42);

    CHECK(id3 == 42);

    CHECK(mol.getNumConformers() == 3);
    double *res1 = mol.getConformerPositions(id1);
    CHECK(res1[0] == 2.0);
    CHECK(res1[numDoublesInConf - 1] == 2.0);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 1.0);
    CHECK(res2[numDoublesInConf - 1] == 1.0);
    const double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[numDoublesInConf - 1] == 3.0);

    CHECK(mol.is3DConformer(id1));
    CHECK(mol.is3DConformer(id2));
    CHECK(mol.is3DConformer(id3));
  }

  SECTION("Add with an ID, then add others with default") {
    uint32_t id1 = mol.addConformer(conf1.data(), 42);
    uint32_t id2 = mol.addConformer(conf0.data(), -1, false);
    uint32_t id3 = mol.addConformer(conf2.data());

    CHECK(id1 == 42);

    CHECK(mol.getNumConformers() == 3);
    double *res1 = mol.getConformerPositions(id1);
    CHECK(res1[0] == 2.0);
    CHECK(res1[numDoublesInConf - 1] == 2.0);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 1.0);
    CHECK(res2[numDoublesInConf - 1] == 1.0);
    const double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[numDoublesInConf - 1] == 3.0);

    CHECK(mol.is3DConformer(id1));
    CHECK(!mol.is3DConformer(id2));
    CHECK(mol.is3DConformer(id3));
  }

  SECTION("Clear all conformers") {
    mol.addConformer(conf1.data(), 42);
    mol.addConformer(conf0.data(), -1, false);
    mol.addConformer(conf2.data());

    CHECK(mol.getNumConformers() == 3);
    mol.clearConformers();
    CHECK(mol.getNumConformers() == 0);
  }

  SECTION("Clear one conformer, previously set IDs") {
    uint32_t id1 = mol.addConformer(conf1.data(), 42);
    uint32_t id2 = mol.addConformer(conf0.data(), -1, false);
    uint32_t id3 = mol.addConformer(conf2.data());

    CHECK(mol.getNumConformers() == 3);
    mol.removeConformer(id1);
    CHECK(mol.getNumConformers() == 2);

    CHECK_THROWS_AS(mol.getConformerPositions(id1), ConformerException);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 1.0);
    CHECK(res2[numDoublesInConf - 1] == 1.0);
    double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[numDoublesInConf - 1] == 3.0);

    CHECK_THROWS_AS(mol.is3DConformer(id1), ConformerException);
    CHECK(!mol.is3DConformer(id2));
    CHECK(mol.is3DConformer(id3));
  }

  SECTION("Clear one conformer, no previously set IDs") {
    uint32_t id1 = mol.addConformer(conf1.data());
    uint32_t id2 = mol.addConformer(conf0.data());
    uint32_t id3 = mol.addConformer(conf2.data());

    CHECK(mol.getNumConformers() == 3);
    mol.removeConformer(id1);
    CHECK(mol.getNumConformers() == 2);

    CHECK_THROWS_AS(mol.getConformerPositions(id1), ConformerException);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 1.0);
    CHECK(res2[numDoublesInConf - 1] == 1.0);
    double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[numDoublesInConf - 1] == 3.0);

    CHECK_THROWS_AS(mol.is3DConformer(id1), ConformerException);
    CHECK(mol.is3DConformer(id2));
    CHECK(mol.is3DConformer(id3));
  }

  SECTION("Remove nonexistent conformer does nothing") {
    mol.addConformer(conf1.data());
    mol.addConformer(conf0.data());

    mol.removeConformer(50);
    CHECK(mol.getNumConformers() == 2);
  }

  SECTION("Valid behavior with no atoms") {
    RDMol emptyMol;
    CHECK(emptyMol.getNumConformers() == 0);
    CHECK_THROWS_AS(emptyMol.getConformerPositions(), ConformerException);
    CHECK_THROWS_AS(emptyMol.getConformerPositions(3), ConformerException);
    CHECK(emptyMol.addConformer(nullptr) == 0);
    CHECK(emptyMol.addConformer(nullptr, 5) == 5);
    CHECK(emptyMol.addConformer(nullptr) == 6);
    CHECK(emptyMol.getNumConformers() == 3);
    CHECK_NOTHROW(emptyMol.getConformerPositions());
    CHECK_NOTHROW(emptyMol.getConformerPositions(5));
    CHECK(emptyMol.is3DConformer(0) == true);
    emptyMol.removeConformer(5);
    CHECK(emptyMol.getNumConformers() == 2);
    emptyMol.clearConformers();
    CHECK(emptyMol.getNumConformers() == 0);
  }

  SECTION("Multiple conformers same ID valid") {
    uint32_t id1 = mol.addConformer(conf1.data(), 3, false);
    uint32_t id2 = mol.addConformer(conf0.data(), 3, true);
    CHECK(mol.getNumConformers() == 2);
    CHECK(id1 == id2);
    double *res1 = mol.getConformerPositions(id1);
    CHECK(res1[0] == 2.0);
    CHECK(!mol.is3DConformer(id1));
    CHECK(mol.findConformerIndex(3) == 0);
    CHECK(mol.getConformerPositionsByIndex(1)[0] == 1.0);
    CHECK(mol.is3DConformerByIndex(1));
  }

  SECTION("Adding an unset conformer returns its own positions") {
    mol.addConformer(conf1.data(), 3);
    const auto [id, positions] = mol.addConformer(3);
    CHECK(id == 3);
    CHECK(positions == mol.getConformerPositionsByIndex(1));
  }

  SECTION("Add a copy of one of the molecule's own conformers") {
    mol.addConformer(conf0.data());
    mol.addConformer(conf1.data());
    // Adding a conformer moves the others once they fill the memory they have.
    for (uint32_t i = 2; i < 10; ++i) {
      mol.addConformer(mol.getConformerPositionsByIndex(i % 2));
      const double *added = mol.getConformerPositionsByIndex(i);
      CHECK(std::vector<double>(added, added + numDoublesInConf) ==
            (i % 2 == 0 ? conf0 : conf1));
    }
  }

  SECTION("Access by index") {
    mol.addConformer(conf1.data(), 7);
    mol.addConformer(conf0.data(), 4, false);
    const RDMol &constMol = mol;
    CHECK(constMol.getConformerPositionsByIndex(0)[0] == 2.0);
    CHECK(constMol.getConformerPositionsByIndex(1)[0] == 1.0);
    CHECK(mol.is3DConformerByIndex(0));
    CHECK(!mol.is3DConformerByIndex(1));
    CHECK(mol.findConformerIndex(4) == 1);
    CHECK(mol.findConformerIndex(-1) == 0);
    CHECK_THROWS_AS(mol.findConformerIndex(5), ConformerException);
    CHECK_THROWS_AS(mol.getConformerPositionsByIndex(2), Invar::Invariant);
    CHECK_THROWS_AS(constMol.getConformerPositionsByIndex(2), Invar::Invariant);
    CHECK_THROWS_AS(mol.is3DConformerByIndex(2), Invar::Invariant);
    CHECK_THROWS_AS(mol.setConformerId(2, 0), Invar::Invariant);
    CHECK_THROWS_AS(mol.setConformerIs3D(2, true), Invar::Invariant);
  }

  SECTION("Set the ID and whether a conformer is 3D") {
    // Without IDs of their own, conformers have no ID table to write to.
    const bool ownIds = GENERATE(true, false);
    CAPTURE(ownIds);
    mol.addConformer(conf1.data(), ownIds ? 5 : 0);
    mol.addConformer(conf0.data(), ownIds ? 6 : 1);
    SECTION("ID") {
      mol.setConformerId(1, 9);
      CHECK(mol.getConformerId(0) == (ownIds ? 5 : 0));
      CHECK(mol.getConformerId(1) == 9);
      CHECK(mol.getConformerPositions(9)[0] == 1.0);
      CHECK(mol.is3DConformer(9));
      CHECK_THROWS_AS(mol.getConformerPositions(ownIds ? 6 : 1),
                      ConformerException);
      CHECK_THROWS_AS(mol.setConformerId(1, 3000000000u), ValueErrorException);
      CHECK(mol.getConformerId(1) == 9);
      CHECK(mol.addConformer(conf2.data()) == 10);
    }
    SECTION("3D flag") {
      mol.setConformerIs3D(1, false);
      CHECK(mol.is3DConformerByIndex(0));
      CHECK(!mol.is3DConformerByIndex(1));
      mol.setConformerIs3D(1, true);
      CHECK(mol.is3DConformerByIndex(1));
      CHECK(mol.getConformerId(0) == (ownIds ? 5 : 0));
      CHECK(mol.getConformerId(1) == (ownIds ? 6 : 1));
    }
  }
}

TEST_CASE("Whether a molecule has a query") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  CHECK(!mol.hasQuery());
  SECTION("on an atom") {
    mol.setAtomQuery(1, std::make_unique<RDMol::QUERYATOM_QUERY>());
    CHECK(mol.hasQuery());
    mol.setAtomQuery(1, nullptr);
    CHECK(!mol.hasQuery());
  }
  SECTION("on a bond") {
    mol.setBondQuery(2, std::make_unique<RDMol::QUERYBOND_QUERY>());
    CHECK(mol.hasQuery());
  }
}

TEST_CASE("Remove bond") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;

  SECTION("Nullop") {
    mol.removeBond(5);
    CHECK(mol.getNumBonds() == 3);
  }

  SECTION("Basic remove") {
    int atomIdx1, atomIdx2;
    {
      BondData &bondToRemove = mol.getBond(1);
      atomIdx1 = bondToRemove.getBeginAtomIdx();
      atomIdx2 = bondToRemove.getEndAtomIdx();
    }

    // The valence caches are unset, so count graph neighbors only.
    uint32_t degree1 = mol.getAtomDegree(atomIdx1, NeighborType::EXPLICIT);
    uint32_t degree2 = mol.getAtomDegree(atomIdx2, NeighborType::EXPLICIT);

    mol.removeBond(1);
    CHECK(mol.getNumBonds() == 2);
    // Check that the index has shifted down.
    CHECK(mol.getBond(0).getBondType() == BondEnums::BondType::SINGLE);
    CHECK(mol.getBond(1).getBondType() == BondEnums::BondType::DOUBLE);

    CHECK(mol.getAtomDegree(atomIdx1, NeighborType::EXPLICIT) == degree1 - 1);
    CHECK(mol.getAtomDegree(atomIdx2, NeighborType::EXPLICIT) == degree2 - 1);

    auto neighbors0 = mol.getAtomNeighbors(0);
    auto neighbors1 = mol.getAtomNeighbors(1);
    auto neighbors2 = mol.getAtomNeighbors(2);
    auto neighbors3 = mol.getAtomNeighbors(3);

    std::vector<uint32_t> neighbors0Idxs = iteratorToIndexVector(neighbors0);
    std::vector<uint32_t> neighbors1Idxs = iteratorToIndexVector(neighbors1);
    std::vector<uint32_t> neighbors2Idxs = iteratorToIndexVector(neighbors2);
    std::vector<uint32_t> neighbors3Idxs = iteratorToIndexVector(neighbors3);

    CHECK_THAT(neighbors0Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1}));
    CHECK_THAT(neighbors1Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{0}));
    CHECK_THAT(neighbors2Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{3}));
    CHECK_THAT(neighbors3Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{2}));
  }

  SECTION("Properties") {
    mol.setSingleBondProp(signedIntToken, 1, 3);
    mol.setSingleBondProp(signedIntToken, 2, 4);

    mol.removeBond(1);

    // Check that we shifted down, and index 1 now points to what was previously
    // index 2.
    CHECK(mol.getNumBonds() == 2);
    // This value is never used, but GCC can no longer deduce that it's
    // initialized, and maybe-uninitialized is currently treated as an error.
    int res = 0;
    CHECK(mol.getBondPropIfPresent(signedIntToken, 1, res));
    CHECK(res == 4);
  }

  SECTION("Bookmarks") {
    mol.setBondBookmark(0, 4);
    mol.setBondBookmark(0, 3);
    mol.setBondBookmark(1, 0);
    mol.setBondBookmark(1, 3);
    mol.setBondBookmark(1, 4);
    mol.setBondBookmark(2, 0);
    mol.setBondBookmark(2, 3);
    mol.removeBond(1);
    // The bookmark for bond 0 should be the same.
    CHECK(mol.getBondWithBookmark(4) == 0);
    // The bookmark for bond 2 should now be 1.
    CHECK(mol.getBondWithBookmark(0) == 1);

    std::vector<int> res = mol.getAllBondsWithBookmarks(3);
    // The previous bond 1 bookmark is gone, but bond 2 shifts to 1 now.
    CHECK(res == std::vector<int>{0, 1});

    // Only atom 0 should still be here.
    res = mol.getAllBondsWithBookmarks(4);
    CHECK(res == std::vector<int>{0});
  }

  SECTION("Substance groups") {
    auto &sgs = mol.getSubstanceGroups();
    REQUIRE(sgs.size() == 0);

    RDMolSubstanceGroup &sg = sgs.emplace_back(&mol, "A");
    sg.addAtomWithIdx(0);
    sg.addBondWithIdx(1);
    sg.addBondWithIdx(2);
    sg.setProp("index", 0);
    RDMolSubstanceGroup &sg2 = sgs.emplace_back(&mol, "B");
    sg2.addAtomWithIdx(1);
    sg2.addBondWithIdx(0);
    sg2.setProp("PARENT", 0);
    RDMolSubstanceGroup &sg3 = sgs.emplace_back(&mol, "C");
    sg3.addAtomWithIdx(2);
    sg3.addBondWithIdx(2);

    mol.removeBond(1);

    CHECK(sgs.size() == 1);
    // SG 0 should be removed. Since it is the parent of 1, so is 1. 2 Remains
    // shifted down.
    CHECK(sgs[0].getAtoms() == std::vector<unsigned int>{2});
    CHECK(sgs[0].getBonds() == std::vector<unsigned int>{1});
  }
}

TEST_CASE("Remove bond with stereo") {
  // C/C=C/C: the middle bond is trans, so the stereo atoms are 0 and 3, on the
  // far ends of the double bond respectively. The other 2 ends of the 4 bonds
  // that determine the cis/trans stereo are hydrogens.
  auto molPtr = makeChain(
      {6, 6, 6, 6}, {BondType::SINGLE, BondType::DOUBLE, BondType::SINGLE});
  RDMol &mol = *molPtr;
  mol.getBond(0).setBondDir(BondEnums::BondDir::ENDUPRIGHT);
  mol.getBond(2).setBondDir(BondEnums::BondDir::ENDUPRIGHT);
  REQUIRE(mol.getNumAtoms() == 4);
  REQUIRE(mol.getNumBonds() == 3);

  auto &doubleBond = mol.getBond(1);
  doubleBond.setStereo(BondEnums::BondStereo::STEREOTRANS);
  mol.setBondStereoAtoms(1, 0, 3);
  REQUIRE(mol.getBond(1).getStereo() == BondEnums::BondStereo::STEREOTRANS);
  REQUIRE(mol.getBondStereoAtoms(1)[0] == 0);
  REQUIRE(mol.getBondStereoAtoms(1)[1] == 3);
  REQUIRE(mol.hasBondStereoAtoms(1));

  mol.removeBond(0);
  CHECK(mol.getNumBonds() == 2);
  CHECK(mol.getBond(1).getStereo() == BondEnums::BondStereo::STEREONONE);
  CHECK(!mol.hasBondStereoAtoms(1));
}

TEST_CASE("Remove Atom") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;

  SECTION("Basic, no bond removal, no stereochem") {
    // Change up atom numbers for better testing.
    mol.getAtom(1).setAtomicNum(7);
    mol.getAtom(2).setAtomicNum(8);

    REQUIRE(mol.getNumAtoms() == 4);
    REQUIRE(mol.getNumBonds() == 3);
    REQUIRE(mol.getAtom(0).getAtomicNum() == 6);
    REQUIRE(mol.getAtom(1).getAtomicNum() == 7);
    REQUIRE(mol.getBond(0).getBeginAtomIdx() == 0);
    REQUIRE(mol.getBond(0).getEndAtomIdx() == 1);
    mol.removeAtom(0);

    CHECK(mol.getNumAtoms() == 3);
    CHECK(mol.getNumBonds() == 2);

    CHECK(mol.getAtom(0).getAtomicNum() == 7);
    CHECK(mol.getAtom(1).getAtomicNum() == 8);

    // Check that bond atom refs are updated.
    CHECK(mol.getBond(0).getBeginAtomIdx() == 0);
    CHECK(mol.getBond(0).getEndAtomIdx() == 1);

    // Check atom neighbor iteration unchanged except for indices
    auto neighbors0 = mol.getAtomNeighbors(0);
    auto neighbors1 = mol.getAtomNeighbors(1);
    auto neighbors2 = mol.getAtomNeighbors(2);

    std::vector<uint32_t> neighbors0Idxs = iteratorToIndexVector(neighbors0);
    std::vector<uint32_t> neighbors1Idxs = iteratorToIndexVector(neighbors1);
    std::vector<uint32_t> neighbors2Idxs = iteratorToIndexVector(neighbors2);

    CHECK_THAT(neighbors0Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1}));
    CHECK_THAT(neighbors1Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{0, 2}));
    CHECK_THAT(neighbors2Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1}));
  }

  SECTION("Removes associated bonds") {
    REQUIRE(mol.getNumAtoms() == 4);
    REQUIRE(mol.getNumBonds() == 3);

    mol.removeAtom(1);
    // C is now disconnected, O and F are still connected.

    CHECK(mol.getNumAtoms() == 3);
    CHECK(mol.getNumBonds() == 1);

    auto neighbors0 = mol.getAtomNeighbors(0);
    auto neighbors1 = mol.getAtomNeighbors(1);
    auto neighbors2 = mol.getAtomNeighbors(2);

    std::vector<uint32_t> neighbors0Idxs = iteratorToIndexVector(neighbors0);
    std::vector<uint32_t> neighbors1Idxs = iteratorToIndexVector(neighbors1);
    std::vector<uint32_t> neighbors2Idxs = iteratorToIndexVector(neighbors2);

    CHECK_THAT(neighbors0Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{}));
    CHECK_THAT(neighbors1Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{2}));
    CHECK_THAT(neighbors2Idxs,
               Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1}));
  }

  SECTION("Stereo groups") {
    auto groups = std::make_unique<StereoGroups>();
    groups->addGroup(RDKit::StereoGroupType::STEREO_ABSOLUTE,
                     std::vector<uint32_t>{1}, std::vector<uint32_t>{});
    groups->addGroup(RDKit::StereoGroupType::STEREO_OR,
                     std::vector<uint32_t>{0, 1, 2}, std::vector<uint32_t>{},
                     /*readId=*/5);
    groups->addGroup(RDKit::StereoGroupType::STEREO_AND,
                     std::vector<uint32_t>{2, 3}, std::vector<uint32_t>{});
    mol.setStereoGroups(std::move(groups));

    mol.removeAtom(1);
    StereoGroups *res = mol.getStereoGroups();
    REQUIRE(res != nullptr);
    REQUIRE(res->getNumGroups() == 2);
    auto group1Atoms = iteratorToIndexVector(res->getAtoms(0));
    auto group2Atoms = iteratorToIndexVector(res->getAtoms(1));

    CHECK(group1Atoms == std::vector<uint32_t>{0, 1});
    CHECK(group2Atoms == std::vector<uint32_t>{1, 2});
  }

  SECTION("Bookmarks") {
    mol.setAtomBookmark(0, 0);
    mol.setAtomBookmark(1, 0);
    mol.setAtomBookmark(2, 0);
    mol.setAtomBookmark(3, 0);
    mol.setAtomBookmark(1, 1);
    mol.setAtomBookmark(2, 1);
    mol.setAtomBookmark(3, 2);

    mol.setBondBookmark(0, 0);
    mol.setBondBookmark(1, 0);
    mol.setBondBookmark(2, 0);
    mol.setBondBookmark(0, 1);
    mol.setBondBookmark(1, 1);
    mol.setBondBookmark(2, 2);

    // Before deletion, we have {bookmark: indices}
    // atoms:
    // 0: 0, 1, 2, 3
    // 1: 1, 2
    // 2: 3
    // bonds:
    // 0: 0, 1, 2
    // 1: 0, 1
    // 2: 2

    // We are deleting bonds 0 and 1, atom 1. Bond 2 now maps to 0. Atoms 2 and
    // 3 now map to 1 and 2.
    mol.removeAtom(1);

    std::vector<int> atomBookmarks0 = mol.getAllAtomsWithBookmarks(0);
    std::vector<int> atomBookmarks1 = mol.getAllAtomsWithBookmarks(1);
    std::vector<int> atomBookmarks2 = mol.getAllAtomsWithBookmarks(2);

    std::vector<int> bondBookmarks0 = mol.getAllBondsWithBookmarks(0);
    std::vector<int> bondBookmarks2 = mol.getAllBondsWithBookmarks(2);

    CHECK(atomBookmarks0 == std::vector<int>{0, 1, 2});
    CHECK(atomBookmarks1 == std::vector<int>{1});
    CHECK(atomBookmarks2 == std::vector<int>{2});

    CHECK(bondBookmarks0 == std::vector<int>{0});
    CHECK(!mol.hasBondBookmark(1));
    CHECK(bondBookmarks2 == std::vector<int>{0});
  }

  SECTION("Duplicate bookmarks") {
    mol.setAtomBookmark(1, 7);
    mol.setAtomBookmark(1, 7);
    mol.setAtomBookmark(2, 7);
    mol.removeAtom(1);
    CHECK(mol.getAllAtomsWithBookmarks(7) == std::vector<int>{1});
  }

  SECTION("Monomer info") {
    mol.setAtomMonomerInfo(
        2, std::make_unique<AtomMonomerInfo>(AtomMonomerInfo::OTHER, "C2"));
    mol.setAtomMonomerInfo(
        3, std::make_unique<AtomMonomerInfo>(AtomMonomerInfo::OTHER, "C3"));
    // Atom 1 has no monomer info; the entries after it still shift down.
    mol.removeAtom(1);
    CHECK(mol.getAtomMonomerInfo(0) == nullptr);
    REQUIRE(mol.getAtomMonomerInfo(1) != nullptr);
    CHECK(mol.getAtomMonomerInfo(1)->getName() == "C2");
    REQUIRE(mol.getAtomMonomerInfo(2) != nullptr);
    CHECK(mol.getAtomMonomerInfo(2)->getName() == "C3");
  }

  SECTION("Properties") {
    {
      int *atomProps = mol.addAtomProp(signedIntToken, 0);
      std::iota(atomProps, atomProps + mol.getNumAtoms(), 0);
      int *bondProps = mol.addBondProp(signedIntToken, 0);
      std::iota(bondProps, bondProps + mol.getNumBonds(), 0);
    }
    mol.removeAtom(1);
    int *atomProps = mol.getAtomPropArrayIfPresent<int>(signedIntToken);
    int *bondProps = mol.getBondPropArrayIfPresent<int>(signedIntToken);
    CHECK(atomProps[0] == 0);
    CHECK(atomProps[1] == 2);
    CHECK(atomProps[2] == 3);
    CHECK(bondProps[0] == 2);
  }

  SECTION("Conformers") {
    const int numDoublesInConf = 3 * mol.getNumAtoms();

    std::vector<double> conf0(numDoublesInConf, 1.0);
    std::vector<double> conf1(numDoublesInConf, 2.0);
    std::vector<double> conf2(numDoublesInConf, 3.0);

    uint32_t id1 = mol.addConformer(conf0.data());
    uint32_t id2 = mol.addConformer(conf1.data(), 3);
    uint32_t id3 = mol.addConformer(conf2.data(), -1, false);

    mol.removeAtom(1);
    const int newNumDoublesInConf = 3 * mol.getNumAtoms();

    CHECK(mol.getNumConformers() == 3);
    double *res1 = mol.getConformerPositions(id1);
    CHECK(res1[0] == 1.0);
    CHECK(res1[newNumDoublesInConf - 1] == 1.0);
    double *res2 = mol.getConformerPositions(id2);
    CHECK(res2[0] == 2.0);
    CHECK(res2[newNumDoublesInConf - 1] == 2.0);
    const double *res3 = mol.getConformerPositions(id3);
    CHECK(res3[0] == 3.0);
    CHECK(res3[newNumDoublesInConf - 1] == 3.0);

    CHECK(mol.is3DConformer(id1));
    CHECK(mol.is3DConformer(id2));
    CHECK(!mol.is3DConformer(id3));
  }
}

void checkBasicEdit(const RDMol &mol) {
  CHECK(mol.getNumAtoms() == 3);
  CHECK(mol.getNumBonds() == 1);

  // Check that the atom and bond indices have shifted down.
  CHECK(mol.getAtom(0).getAtomicNum() == 6);
  CHECK(mol.getAtom(1).getAtomicNum() == 6);
  CHECK(mol.getAtom(2).getAtomicNum() == 7);

  CHECK(mol.getBond(0).getBondType() == BondEnums::BondType::DOUBLE);

  // check neighbors
  auto neighbors0 = mol.getAtomNeighbors(0);
  auto neighbors1 = mol.getAtomNeighbors(1);
  auto neighbors2 = mol.getAtomNeighbors(2);

  std::vector<uint32_t> neighbors0Idxs = iteratorToIndexVector(neighbors0);
  std::vector<uint32_t> neighbors1Idxs = iteratorToIndexVector(neighbors1);
  std::vector<uint32_t> neighbors2Idxs = iteratorToIndexVector(neighbors2);

  CHECK_THAT(neighbors0Idxs,
             Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{}));
  CHECK_THAT(neighbors1Idxs,
             Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{2}));
  CHECK_THAT(neighbors2Idxs,
             Catch::Matchers::UnorderedEquals(std::vector<uint32_t>{1}));
}

TEST_CASE("Batch edits") {
  // OCC=NC
  auto molPtr = makeChain({8, 6, 6, 7, 6},
                          {BondType::SINGLE, BondType::SINGLE, BondType::DOUBLE,
                           BondType::SINGLE});
  RDMol &mol = *molPtr;
  mol.setAtomBookmark(0, 0);
  mol.setAtomBookmark(1, 1);
  mol.setBondBookmark(0, 0);
  mol.setBondBookmark(3, 0);
  mol.setSingleAtomProp(signedIntToken, 0, 1);
  mol.setSingleAtomProp(signedIntToken, 1, 2);
  mol.setSingleAtomProp(signedIntToken, 4, 3);
  mol.setSingleBondProp(signedIntToken, 0, 3);
  mol.setSingleBondProp(signedIntToken, 2, 4);

  SECTION("Empty") {
    mol.beginBatchEdit();
    mol.commitBatchEdit();
    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 4);
  }

  SECTION("Edit empty mol") {
    RDMol empty;
    empty.beginBatchEdit();
    empty.commitBatchEdit();
    CHECK(empty.getNumAtoms() == 0);
    CHECK(empty.getNumBonds() == 0);
  }

  SECTION("Basics") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeBond(1);
    mol.removeAtom(
        4);  // Note that if incorrectly set, this would be past nAtoms.
    // Include that atoms and bonds aren't deleted until end of edit.

    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 4);
    mol.commitBatchEdit();

    checkBasicEdit(mol);

    // Include that after finishing, we can begin again.
    mol.beginBatchEdit();
  }

  SECTION("commit does nothing if no begin") {
    mol.commitBatchEdit();
    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 4);
  }

  SECTION("Can't begin twice") {
    mol.beginBatchEdit();
    CHECK_THROWS_AS(mol.beginBatchEdit(), ValueErrorException);
  }

  SECTION("Remove all atoms and bonds") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeAtom(1);
    mol.removeAtom(2);
    mol.removeAtom(3);
    mol.removeAtom(4);
    mol.removeBond(0);
    mol.removeBond(1);
    mol.removeBond(2);
    mol.removeBond(3);
    mol.commitBatchEdit();

    CHECK(mol.getNumAtoms() == 0);
    CHECK(mol.getNumBonds() == 0);
  }

  SECTION("Adding atoms/bonds during edit") {
    mol.beginBatchEdit();
    mol.addAtom().setAtomicNum(5);
    mol.addBond(2, 4, BondEnums::BondType::AROMATIC);
    mol.removeAtom(3);
    mol.removeBond(0);
    mol.addAtom().setAtomicNum(9);
    mol.removeAtom(5);

    mol.commitBatchEdit();

    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 2);

    // OCC=NC 9
    CHECK(mol.getAtom(0).getAtomicNum() == 8);
    CHECK(mol.getAtom(1).getAtomicNum() == 6);
    CHECK(mol.getAtom(2).getAtomicNum() == 6);
    CHECK(mol.getAtom(3).getAtomicNum() == 6);
    CHECK(mol.getAtom(4).getAtomicNum() == 9);

    CHECK(mol.getBond(0).getBondType() == BondEnums::BondType::SINGLE);
    CHECK(mol.getBond(1).getBondType() == BondEnums::BondType::AROMATIC);
  }

  SECTION("Bookmarks updated") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeBond(1);
    mol.removeAtom(4);
    mol.commitBatchEdit();

    CHECK(!mol.hasAtomBookmark(0));
    CHECK(mol.getAtomWithBookmark(1) == 0);
    CHECK(!mol.hasBondBookmark(0));
  }

  SECTION("Properties updated") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeBond(1);
    mol.removeAtom(4);
    mol.commitBatchEdit();

    int res;
    CHECK(mol.getAtomPropIfPresent(signedIntToken, 0, res));
    CHECK(res == 2);
    CHECK(mol.getBondPropIfPresent(signedIntToken, 0, res));
    CHECK(res == 4);
  }

  SECTION("Copy during edit") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeBond(1);
    mol.removeAtom(4);

    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 4);

    RDMol mol2(mol);

    mol2.commitBatchEdit();
    checkBasicEdit(mol2);
  }

  SECTION("Move during edit") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeBond(1);
    mol.removeAtom(4);

    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 4);

    RDMol mol2(std::move(mol));

    mol2.commitBatchEdit();
    checkBasicEdit(mol2);
  }

  SECTION("Rollback") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeBond(1);
    mol.removeAtom(4);

    mol.rollbackBatchEdit();
    mol.commitBatchEdit();

    CHECK(mol.getNumAtoms() == 5);
    CHECK(mol.getNumBonds() == 4);
  }

  SECTION("Double delete is nullop") {
    mol.beginBatchEdit();
    mol.removeAtom(0);
    mol.removeAtom(0);
    mol.commitBatchEdit();
    CHECK(mol.getNumAtoms() == 4);
    CHECK(mol.getNumBonds() == 3);
  }

  SECTION("Delete end atom is safe after previous deletion") {
    mol.beginBatchEdit();
    mol.removeAtom(3);
    mol.removeAtom(4);
    mol.commitBatchEdit();
    CHECK(mol.getNumAtoms() == 3);
    CHECK(mol.getNumBonds() == 2);
  }
}

TEST_CASE("Atom and bond properties after clearing and removal") {
  using common_properties::_chiralPermutation;
  using common_properties::molAtomMapNumber;
  auto molPtr = butane();
  RDMol &mol = *molPtr;

  SECTION("getAtomMapNum ignores a cleared map number") {
    mol.setSingleAtomProp(molAtomMapNumber, 0, 1);
    mol.setSingleAtomProp(molAtomMapNumber, 1, 2);
    mol.clearSingleAtomProp(molAtomMapNumber, 1);
    CHECK(mol.getAtomMapNum(0) == 1);
    CHECK(mol.getAtomMapNum(1) == 0);
  }

  SECTION(
      "getAtomMapNum reads a map number stored as a string, as ROMol does") {
    mol.setSingleAtomProp(molAtomMapNumber, 1, std::string("3"));
    CHECK(mol.getAtomMapNum(0) == 0);
    CHECK(mol.getAtomMapNum(1) == 3);
  }

  SECTION("invertAtomChirality ignores a cleared permutation") {
    mol.getAtom(1).setChiralTag(AtomEnums::ChiralType::CHI_TETRAHEDRAL);
    mol.getAtom(2).setChiralTag(AtomEnums::ChiralType::CHI_TETRAHEDRAL);
    mol.setSingleAtomProp(_chiralPermutation, 1, 1u);
    mol.setSingleAtomProp(_chiralPermutation, 2, 1u);
    mol.clearSingleAtomProp(_chiralPermutation, 1);
    CHECK(!mol.invertAtomChirality(1));
    CHECK(!mol.hasAtomProp(_chiralPermutation, 1));
    CHECK(mol.invertAtomChirality(2));
    CHECK(mol.getAtomProp<unsigned int>(_chiralPermutation, 2) == 2u);
  }

  SECTION("Clearing what remains after removing atoms drops the property") {
    for (uint32_t i = 0; i < 4; ++i) {
      mol.setSingleAtomProp(signedIntToken, i, static_cast<int>(i));
    }
    mol.removeAtom(3);
    mol.removeAtom(2);
    for (uint32_t i = 0; i < 2; ++i) {
      mol.clearSingleAtomProp(signedIntToken, i);
    }
    CHECK(mol.getPropList(true, true, RDProperties::Scope::ATOM).empty());
  }

  SECTION("Clearing what remains after a batch removal drops the property") {
    for (uint32_t i = 0; i < 4; ++i) {
      mol.setSingleAtomProp(signedIntToken, i, static_cast<int>(i));
    }
    mol.beginBatchEdit();
    mol.removeAtom(2);
    mol.removeAtom(3);
    mol.commitBatchEdit();
    for (uint32_t i = 0; i < 2; ++i) {
      mol.clearSingleAtomProp(signedIntToken, i);
    }
    CHECK(mol.getPropList(true, true, RDProperties::Scope::ATOM).empty());
  }

  SECTION("Clearing what remains after removing bonds drops the property") {
    for (uint32_t i = 0; i < 3; ++i) {
      mol.setSingleBondProp(signedIntToken, i, static_cast<int>(i));
    }
    mol.removeBond(2);
    mol.removeBond(1);
    mol.clearSingleBondProp(signedIntToken, 0);
    CHECK(mol.getPropList(true, true, RDProperties::Scope::BOND).empty());
  }

  SECTION("Clearing a property set twice drops it") {
    mol.setSingleAtomProp(signedIntToken, 0, 1);
    mol.setSingleAtomProp(signedIntToken, 0, 2);
    mol.clearSingleAtomProp(signedIntToken, 0);
    CHECK(mol.getPropList(true, true, RDProperties::Scope::ATOM).empty());

    mol.setSingleBondProp(signedIntToken, 0, 1);
    mol.setSingleBondProp(signedIntToken, 0, 2);
    mol.clearSingleBondAllProps(0);
    CHECK(mol.getPropList(true, true, RDProperties::Scope::BOND).empty());
  }
}

namespace {
// Counts its live copies, so a test can tell whether a value leaked.
struct Counted {
  static inline int live = 0;
  Counted() { ++live; }
  Counted(const Counted &) { ++live; }
  ~Counted() { --live; }
};
}  // namespace

TEST_CASE("A bond takes the properties of another") {
  const bool preserveExisting = GENERATE(false, true);
  const bool sameMol = GENERATE(false, true);
  RDMol mol;
  for (int i = 0; i < 3; ++i) {
    mol.addAtom();
  }
  mol.addBond(0, 1, BondEnums::BondType::SINGLE);
  mol.addBond(1, 2, BondEnums::BondType::SINGLE);
  RDMol separate(mol);
  RDMol &other = sameMol ? mol : separate;
  mol.setSingleBondProp("kept", 0, 1);
  mol.setSingleBondProp("replaced", 0, 2);
  other.setSingleBondProp("replaced", 1, 3);
  const bool computed = true;
  other.setSingleBondProp("added", 1, std::string("value"), computed);

  mol.updateBondProps(0, other, 1, preserveExisting);
  CHECK(mol.hasBondProp("kept", 0) == preserveExisting);
  CHECK(mol.getBondProp<int>("replaced", 0) == 3);
  CHECK(mol.getBondProp<std::string>("added", 0) == "value");
  CHECK(other.getBondProp<int>("replaced", 1) == 3);
  mol.clearSingleBondAllProps(0, true);
  CHECK(!mol.hasBondProp("added", 0));
  CHECK(mol.hasBondProp("replaced", 0));

  mol.updateBondProps(0, mol, 0);
  CHECK(mol.hasBondProp("replaced", 0));
}

TEST_CASE("A property needs a name") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  const auto message =
      Catch::Matchers::Message("Cannot set value with empty key");
  CHECK_THROWS_MATCHES(mol.setMolProp("", 1), ValueErrorException, message);
  CHECK_THROWS_MATCHES(mol.setSingleAtomProp("", 0, 1), ValueErrorException,
                       message);
  CHECK_THROWS_MATCHES(mol.addBondProp("", 1), ValueErrorException, message);
  CHECK(mol.getPropList().empty());
}

TEST_CASE("Adding a copy of an atom") {
  RDMol other;
  other.addAtom().setAtomicNum(6);
  other.addAtom().setAtomicNum(7);
  other.getAtom(1).setFormalCharge(1);
  other.getAtom(1).setNumImplicitHs(3);
  other.setSingleAtomProp("text", 1, std::string("a"));
  other.setSingleAtomProp("computed", 1, 4, true);
  other.setSingleAtomProp("mixed", 1, 1.5);
  other.setSingleAtomProp("first", 0, 1);
  other.setAtomMonomerInfo(
      1, std::make_unique<AtomMonomerInfo>(AtomMonomerInfo::OTHER, "name"));
  auto query = std::make_unique<RDMol::QUERYATOM_QUERY>();
  query->setDescription("query");
  other.setAtomQuery(1, std::move(query));

  // An atom of this molecule, whose storage the addition moves, or of another.
  const bool same = GENERATE(true, false);
  CAPTURE(same);
  RDMol separate;
  separate.addAtom().setAtomicNum(8);
  separate.setSingleAtomProp("mixed", 0, 2);
  RDMol &mol = same ? other : separate;
  const uint32_t numAtoms = mol.getNumAtoms();
  REQUIRE(mol.addAtom(other, 1) == numAtoms);
  REQUIRE(mol.getNumAtoms() == numAtoms + 1);

  CHECK(mol.getAtom(numAtoms).getAtomicNum() == 7);
  CHECK(mol.getAtom(numAtoms).getFormalCharge() == 1);
  CHECK(mol.getAtom(numAtoms).getNumImplicitHs() == 3);
  CHECK(mol.getAtom(numAtoms).getImplicitHsFixed());
  CHECK(mol.getAtomProp<std::string>("text", numAtoms) == "a");
  CHECK(mol.getAtomProp<int>("computed", numAtoms) == 4);
  CHECK(mol.getAtomProp<double>("mixed", numAtoms) == 1.5);
  CHECK(!mol.hasAtomProp("first", numAtoms));
  CHECK(mol.getAtomMonomerInfo(numAtoms)->getName() == "name");
  CHECK(mol.getAtomMonomerInfo(numAtoms) != other.getAtomMonomerInfo(1));
  CHECK(mol.getAtomQuery(numAtoms)->getDescription() == "query");
  CHECK(mol.getAtomQuery(numAtoms) != other.getAtomQuery(1));
  if (!same) {
    CHECK(mol.getAtomProp<int>("mixed", 0) == 2);
    CHECK(!mol.hasAtomProp("text", 0));
    CHECK(mol.getAtomQuery(0) == nullptr);
  }
  mol.clearComputedProps();
  CHECK(!mol.hasAtomProp("computed", numAtoms));
  CHECK_THROWS_AS(mol.addAtom(other, 50), Invar::Invariant);
}

TEST_CASE("Replacing an atom") {
  RDMol mol;
  mol.addAtom().setAtomicNum(6);
  mol.addAtom().setAtomicNum(8);
  mol.addBond(0, 1, BondEnums::BondType::SINGLE);
  mol.setSingleAtomProp("both", 0, 1);
  mol.setSingleAtomProp("old", 0, 2);
  auto query = std::make_unique<RDMol::QUERYATOM_QUERY>();
  query->setDescription("query");
  mol.setAtomQuery(0, std::move(query));
  mol.setAtomMonomerInfo(
      0, std::make_unique<AtomMonomerInfo>(AtomMonomerInfo::OTHER, "name"));

  RDMol other;
  other.addAtom().setAtomicNum(7);
  other.setSingleAtomProp("both", 0, std::string("a"));

  const bool preserveProps = GENERATE(true, false);
  CAPTURE(preserveProps);
  mol.replaceAtom(0, other, 0, preserveProps);
  CHECK(mol.getAtom(0).getAtomicNum() == 7);
  CHECK(mol.getAtomDegree(0, NeighborType::EXPLICIT) == 1);
  CHECK(mol.getAtomProp<std::string>("both", 0) == "a");
  CHECK(mol.hasAtomProp("old", 0) == preserveProps);
  CHECK(mol.getAtomQuery(0) == nullptr);
  CHECK(mol.getAtomMonomerInfo(0) == nullptr);

  mol.replaceAtom(0, mol, 0);
  CHECK(mol.getAtomProp<std::string>("both", 0) == "a");
  CHECK_THROWS_AS(mol.replaceAtom(2, other, 0), Invar::Invariant);
  CHECK_THROWS_AS(mol.replaceAtom(0, other, 1), Invar::Invariant);
}

TEST_CASE("Replacing a bond") {
  RDMol mol;
  for (int i = 0; i < 3; ++i) {
    mol.addAtom().setAtomicNum(6);
  }
  mol.getAtom(0).setNumImplicitHs(3);
  mol.getAtom(1).setNumImplicitHs(1);
  mol.addBond(0, 1, BondEnums::BondType::SINGLE);
  mol.addBond(2, 1, BondEnums::BondType::SINGLE);
  auto query = std::make_unique<RDMol::QUERYBOND_QUERY>();
  query->setDescription("query");
  mol.setBondQuery(1, std::move(query));

  RDMol other;
  other.addAtom();
  other.addAtom();
  other.addBond(0, 1, BondEnums::BondType::TRIPLE);

  mol.replaceBond(0, other, 0);
  CHECK(mol.getBond(0).getBondType() == BondEnums::BondType::TRIPLE);
  CHECK(mol.getAtom(0).getNumImplicitHs() == 1);
  CHECK(mol.getAtom(1).getNumImplicitHs() == 0);

  // A bond of this molecule, which keeps its own atoms and query.
  mol.replaceBond(0, mol, 1);
  CHECK(mol.getBond(0).getBeginAtomIdx() == 0);
  CHECK(mol.getBond(0).getEndAtomIdx() == 1);
  CHECK(mol.getBondQuery(0)->getDescription() == "query");
  CHECK(mol.getBondQuery(0) != mol.getBondQuery(1));
  CHECK(mol.getAtom(0).getNumImplicitHs() == 1);
  mol.replaceBond(1, other, 0);
  CHECK(mol.getBondQuery(1) == nullptr);
  CHECK_THROWS_AS(mol.replaceBond(2, other, 0), Invar::Invariant);
  CHECK_THROWS_AS(mol.replaceBond(0, other, 1), Invar::Invariant);
}

TEST_CASE("Inserting a molecule") {
  RDMol other;
  for (int i = 0; i < 3; ++i) {
    other.addAtom().setAtomicNum(6 + i);
  }
  other.addBond(1, 2, BondEnums::BondType::DOUBLE);
  other.addBond(0, 1, BondEnums::BondType::SINGLE);
  other.setSingleBondProp("bond", 1, std::string("b"));
  auto query = std::make_unique<RDMol::QUERYBOND_QUERY>();
  query->setDescription("query");
  other.setBondQuery(0, std::move(query));
  other.setSingleAtomProp(common_properties::_ringStereoAtoms, 0,
                          std::vector<int>{3, -2}, true);
  other.setSingleAtomProp(common_properties::_ringStereoOtherAtom, 0, 2u, true);
  JointRingIds ids;
  ids.joint = {4};
  ids.excluded = {0, 5};
  other.setSingleAtomProp(common_properties::_CXJointRingIDs, 1, ids);
  RDMolSubstanceGroup group(&other, "DAT");
  group.setAtoms({0});
  group.setParentAtoms({1});
  group.setBonds({1});
  group.addCState(1, RDGeom::Point3D());
  group.addAttachPoint(0, 2, "1");
  group.addAttachPoint(1, -1, "2");
  addSubstanceGroup(other, group);

  const bool same = GENERATE(true, false);
  CAPTURE(same);
  RDMol separate;
  separate.addAtom();
  separate.addAtom();
  separate.addBond(0, 1, BondEnums::BondType::SINGLE);
  separate.setSingleBondProp("own", 0, 1);
  RDMol &mol = same ? other : separate;
  const int atomOffset = mol.getNumAtoms();
  const unsigned int bondOffset = mol.getNumBonds();
  const unsigned int ringOffset = same ? 6 : 1;
  const RDMol source(other);
  mol.insertMol(other);

  REQUIRE(mol.getNumAtoms() == atomOffset + source.getNumAtoms());
  REQUIRE(mol.getNumBonds() == bondOffset + source.getNumBonds());
  for (unsigned int bond = 0; bond < source.getNumBonds(); ++bond) {
    const auto begin = source.getBond(bond).getBeginAtomIdx() + atomOffset;
    const auto end = source.getBond(bond).getEndAtomIdx() + atomOffset;
    CHECK(mol.getBond(bondOffset + bond).getBeginAtomIdx() == begin);
    CHECK(mol.getBond(bondOffset + bond).getEndAtomIdx() == end);
    CHECK(mol.getBondIndexBetweenAtoms(begin, end) == bondOffset + bond);
  }
  CHECK(mol.getAtomDegree(atomOffset + 1, NeighborType::EXPLICIT) == 2);
  CHECK(mol.getBondProp<std::string>("bond", bondOffset + 1) == "b");
  CHECK(!mol.hasBondProp("bond", bondOffset));
  CHECK(mol.getBondQuery(bondOffset)->getDescription() == "query");
  CHECK(mol.getBondQuery(bondOffset + 1) == nullptr);
  CHECK(mol.getAtomProp<std::vector<int>>(common_properties::_ringStereoAtoms,
                                          atomOffset) ==
        std::vector<int>{3 + atomOffset, -2 - atomOffset});
  CHECK(mol.getAtomProp<unsigned int>(common_properties::_ringStereoOtherAtom,
                                      atomOffset) == 2u + atomOffset);
  const auto newIds = mol.getAtomProp<JointRingIds>(
      common_properties::_CXJointRingIDs, atomOffset + 1);
  CHECK(newIds.joint == std::vector<unsigned int>{4 + ringOffset});
  CHECK(newIds.excluded ==
        std::vector<unsigned int>{ringOffset, 5 + ringOffset});

  const RDMolSubstanceGroup &added = mol.getSubstanceGroups().back();
  const unsigned int offset = atomOffset;
  CHECK(&added.getOwningMol() == &mol);
  CHECK(added.getAtoms() == std::vector<unsigned int>{offset});
  CHECK(added.getParentAtoms() == std::vector<unsigned int>{offset + 1});
  CHECK(added.getBonds() == std::vector<unsigned int>{bondOffset + 1});
  CHECK(added.getCStates()[0].bondIdx == bondOffset + 1);
  CHECK(added.getAttachPoints()[0].aIdx == offset);
  CHECK(added.getAttachPoints()[0].lvIdx == atomOffset + 2);
  CHECK(added.getAttachPoints()[1].lvIdx == -1);
}

TEST_CASE("Adding a substance group checks its atoms and bonds") {
  RDMol source;
  RDMol mol;
  for (int i = 0; i < 4; ++i) {
    source.addAtom().setAtomicNum(6);
    if (i) {
      source.addBond(i - 1, i, BondEnums::BondType::SINGLE);
    }
  }
  mol.addAtom().setAtomicNum(6);
  mol.addAtom().setAtomicNum(6);
  mol.addBond(0, 1, BondEnums::BondType::SINGLE);

  RDMolSubstanceGroup group(&source, "GEN");
  std::string message;
  SECTION("Atom") {
    group.setAtoms({0, 2});
    message = "Atom index 2 is out of range";
  }
  SECTION("Parent atom") {
    group.setParentAtoms({3});
    message = "Atom index 3 is out of range";
  }
  SECTION("Bond") {
    group.setBonds({0, 1});
    message = "Bond index 1 is out of range";
  }
  SECTION("CState") {
    group.setAtoms({0, 1});
    group.setBonds({1});
    group.addCState(1, {});
    group.setBonds({});
    message = "Bond index 1 is out of range";
  }
  SECTION("Attachment point") {
    group.addAttachPoint(2, -1, "");
    message = "Atom index 2 is out of range";
  }
  SECTION("Leaving atom") {
    group.addAttachPoint(0, 3, "");
    message = "Atom index 3 is out of range";
  }
  SECTION("All in range") {
    group.setAtoms({0});
    group.setParentAtoms({0});
    group.setBonds({0});
    group.addCState(0, {});
    group.addAttachPoint(0, -1, "");
    group.addAttachPoint(0, 1, "");
  }
  if (message.empty()) {
    CHECK(addSubstanceGroup(mol, group) == 0);
    REQUIRE(mol.getSubstanceGroups().size() == 1);
    CHECK(&mol.getSubstanceGroups()[0].getOwningMol() == &mol);
  } else {
    CHECK_THROWS_WITH(addSubstanceGroup(mol, group), message);
    CHECK(mol.getSubstanceGroups().empty());
  }
}

TEST_CASE("Stereo groups") {
  SECTION("Absolute groups are merged") {
    RDMol mol;
    for (int i = 0; i < 4; ++i) {
      mol.addAtom().setAtomicNum(6);
    }
    mol.addBond(0, 1, BondEnums::BondType::SINGLE);
    mol.addBond(1, 2, BondEnums::BondType::SINGLE);
    auto groups = std::make_unique<StereoGroups>();
    groups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {2, 1}, {1});
    groups->addGroup(StereoGroupType::STEREO_OR, {0}, {}, 5);
    groups->setWriteID(1, 7);
    groups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {3}, {0});
    mol.setStereoGroups(std::move(groups));
    const StereoGroups *res = std::as_const(mol).getStereoGroups();
    REQUIRE(res->getNumGroups() == 2);
    CHECK(res->getGroupType(0) == StereoGroupType::STEREO_OR);
    CHECK(res->getReadID(0) == 5);
    CHECK(res->getWriteID(0) == 7);
    CHECK(res->getGroupType(1) == StereoGroupType::STEREO_ABSOLUTE);
    CHECK(iteratorToIndexVector(res->getAtoms(1)) ==
          std::vector<uint32_t>{3, 2, 1});
    CHECK(iteratorToIndexVector(res->getBonds(1)) ==
          std::vector<uint32_t>{0, 1});

    groups = std::make_unique<StereoGroups>();
    groups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {1}, {});
    groups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {1, 2}, {});
    CHECK_THROWS_WITH(mol.setStereoGroups(std::move(groups)),
                      "Duplicate atom in StereoGroup");
    CHECK(std::as_const(mol).getStereoGroups() == res);

    mol.setStereoGroups(nullptr);
    CHECK(mol.getStereoGroups() == nullptr);
  }

  SECTION("No duplicates") {
    StereoGroups groups;
    CHECK_THROWS_WITH(
        groups.addGroup(StereoGroupType::STEREO_OR, {2, 0, 2}, {}),
        "Duplicate atom in StereoGroup");
    CHECK_THROWS_WITH(
        groups.addGroup(StereoGroupType::STEREO_OR, {2, 0}, {1, 1}),
        "Duplicate bond in StereoGroup");
    CHECK(groups.getNumGroups() == 0);
    groups.addGroup(StereoGroupType::STEREO_OR, {1, 0}, {1});
    CHECK(groups.getNumGroups() == 1);
  }

  SECTION("Copy a group") {
    StereoGroups source;
    source.addGroup(StereoGroupType::STEREO_ABSOLUTE, {3}, {});
    source.addGroup(StereoGroupType::STEREO_AND, {2, 0}, {1}, 5);
    source.setWriteID(1, 7);
    StereoGroups target;
    target.addGroup(source, 1);
    source.addGroup(source, 1);
    for (const auto &[groups, index] :
         {std::pair(&target, 0u), std::pair(&source, 2u)}) {
      REQUIRE(groups->getNumGroups() == index + 1);
      CHECK(groups->getGroupType(index) == StereoGroupType::STEREO_AND);
      CHECK(iteratorToIndexVector(groups->getAtoms(index)) ==
            std::vector<uint32_t>{2, 0});
      CHECK(iteratorToIndexVector(groups->getBonds(index)) ==
            std::vector<uint32_t>{1});
      CHECK(groups->getReadID(index) == 5);
      CHECK(groups->getWriteID(index) == 7);
    }
  }
}

TEST_CASE("Inserting a molecule with stereo groups") {
  auto makeMol = []() {
    RDMol res;
    for (int i = 0; i < 3; ++i) {
      res.addAtom().setAtomicNum(6);
    }
    res.addBond(0, 1, BondEnums::BondType::SINGLE);
    auto groups = std::make_unique<StereoGroups>();
    groups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {0}, {});
    groups->addGroup(StereoGroupType::STEREO_AND, {1}, {0}, 5);
    groups->setWriteID(1, 7);
    res.setStereoGroups(std::move(groups));
    return res;
  };
  RDMol mol = makeMol();
  mol.insertMol(makeMol());

  using Indices = std::vector<uint32_t>;
  const StereoGroups &groups = *std::as_const(mol).getStereoGroups();
  auto atomsOf = [&groups](uint32_t group) {
    return Indices(groups.getAtoms(group).first, groups.getAtoms(group).second);
  };
  auto bondsOf = [&groups](uint32_t group) {
    return Indices(groups.getBonds(group).first, groups.getBonds(group).second);
  };
  REQUIRE(groups.getNumGroups() == 3);
  CHECK(atomsOf(0) == Indices{1});
  CHECK(bondsOf(0) == Indices{0});
  CHECK(groups.getReadID(0) == 5);
  CHECK(groups.getWriteID(0) == 7);
  CHECK(atomsOf(1) == Indices{4});
  CHECK(bondsOf(1) == Indices{1});
  CHECK(groups.getReadID(1) == 5);
  CHECK(groups.getWriteID(1) == StereoGroups::undefinedGroupId);
  CHECK(groups.getGroupType(2) == StereoGroupType::STEREO_ABSOLUTE);
  CHECK(atomsOf(2) == Indices{0, 3});
}

TEST_CASE("Property storage") {
  using RDProperties::Scope;
  auto molPtr = butane();
  RDMol &mol = *molPtr;

  SECTION("Clearing computed properties releases their values") {
    {
      RDMol counted;
      counted.addMolProp("computed", Counted(), true);
      counted.addMolProp("kept", Counted());
      counted.clearComputedProps();
      CHECK(counted.hasProp("kept"));
      CHECK(Counted::live == 1);
    }
    CHECK(Counted::live == 0);
  }

  SECTION("Clearing a molecule property releases its value") {
    {
      RDMol counted;
      counted.addMolProp("cleared", Counted());
      counted.addMolProp("kept", Counted());
      counted.clearMolPropIfPresent("cleared");
      CHECK(Counted::live == 1);
    }
    CHECK(Counted::live == 0);
  }

  SECTION("Clearing one element's property releases its value") {
    mol.setSingleAtomProp("counted", 0, Counted());
    mol.setSingleAtomProp("counted", 1, Counted());
    CHECK(Counted::live == 2);
    mol.clearSingleAtomProp("counted", 0);
    CHECK(Counted::live == 1);
    mol.clearSingleAtomAllProps(1);
    CHECK(Counted::live == 0);
  }

  SECTION("Copies of a molecule own their property values") {
    {
      RDMol original;
      original.addAtom();
      original.setSingleAtomProp("counted", 0, Counted());
      original.addMolProp("counted", Counted());
      RDMol copy(original);
      CHECK(Counted::live == 4);
      RDMol assigned;
      assigned = copy;
      CHECK(Counted::live == 6);
      RDMol moved(std::move(assigned));
      CHECK(Counted::live == 6);
    }
    CHECK(Counted::live == 0);
  }

  SECTION("A value of another type converts the values") {
    auto family = [&mol]() {
      return mol.beginProps(true, Scope::ATOM)->getRawType();
    };
    mol.setSingleAtomProp(signedIntToken, 0, 1);
    mol.setSingleAtomProp(signedIntToken, 1, 3u);
    CHECK(family() == RDProperties::PropertyType::INT32);
    mol.setSingleAtomProp(signedIntToken, 2, std::string("x"));
    CHECK(family() == RDProperties::PropertyType::ANY);
    CHECK(mol.getAtomProp<int>(signedIntToken, 0) == 1);
    CHECK(mol.getAtomProp<unsigned int>(signedIntToken, 1) == 3u);
    CHECK(mol.getAtomProp<std::string>(signedIntToken, 2) == "x");
    CHECK(!mol.hasAtomProp(signedIntToken, 3));
  }

  SECTION("An integer out of the values' range converts the values") {
    constexpr auto large = std::numeric_limits<unsigned int>::max();
    mol.setSingleAtomProp(signedIntToken, 0, -1);
    mol.setSingleAtomProp(signedIntToken, 1, large);
    CHECK(mol.getAtomProp<int>(signedIntToken, 0) == -1);
    CHECK(mol.getAtomProp<unsigned int>(signedIntToken, 1) == large);
  }

  SECTION("Each atom's value is computed or not") {
    mol.setSingleAtomProp("note", 0, 1);
    mol.setSingleAtomProp("note", 1, 2, true);
    // As in ROMol, a computed value stays computed when it is set again.
    mol.setSingleAtomProp("note", 1, 3);
    mol.setSingleAtomProp("rank", 0, 1, true);
    CHECK(mol.getPropList(true, false, Scope::ATOM) ==
          std::vector<std::string>{"note"});
    CHECK(mol.getPropList(true, false, Scope::ATOM, 0) ==
          std::vector<std::string>{"note"});
    CHECK(mol.getPropList(true, false, Scope::ATOM, 1).empty());
    CHECK(mol.beginProps(false, Scope::ATOM, 1) == mol.endProps());

    SECTION("and a property set on no atom is not computed") {
      RDMol empty;
      empty.addAtomProp("none", 0, true);
      CHECK(empty.getPropList(true, false, Scope::ATOM) ==
            std::vector<std::string>{"none"});
    }
    SECTION("when the molecule's computed properties are cleared") {
      mol.clearComputedProps();
      CHECK(mol.getAtomProp<int>("note", 0) == 1);
      CHECK(!mol.hasAtomProp("note", 1));
      CHECK(mol.getPropList(true, true, Scope::ATOM) ==
            std::vector<std::string>{"note"});
      // Clearing the value clears its mark.
      mol.setSingleAtomProp("note", 1, 4);
      mol.clearComputedProps();
      CHECK(mol.getAtomProp<int>("note", 1) == 4);
    }
    SECTION("when one atom's computed properties are cleared") {
      mol.clearSingleAtomAllProps(0, true);
      mol.clearSingleAtomAllProps(1, true);
      CHECK(mol.hasAtomProp("note", 0));
      CHECK(!mol.hasAtomProp("note", 1));
      CHECK(!mol.hasAtomProp("rank", 0));
    }
    SECTION("when an atom is removed") {
      mol.removeAtom(0, false);
      mol.setSingleAtomProp("note", 1, 5);
      mol.clearComputedProps();
      CHECK(!mol.hasAtomProp("note", 0));
      CHECK(mol.getAtomProp<int>("note", 1) == 5);
    }
  }

  SECTION("Lookups take names as strings") {
    mol.setSingleAtomProp(signedIntToken, 1, 7);
    mol.addMolProp("molecule", 2);
    CHECK(mol.hasAtomProp("signed int", 1));
    CHECK(mol.hasAtomProp(std::string("signed int"), 1));
    CHECK(mol.getAtomProp<int>(std::string_view("signed int"), 1) == 7);
    CHECK(mol.getMolProp<int>("molecule") == 2);
    mol.clearSingleAtomProp(std::string("signed int"), 1);
    CHECK(!mol.hasAtomProp(signedIntToken, 1));
  }

  SECTION("Copying a property onto another copies its values") {
    mol.addAtomProp(signedIntToken, 3);
    mol.addAtomProp(floatToken, 2.0f);
    mol.setSingleAtomProp(floatToken, 1, 4.0f);
    auto it = mol.beginProps(true, Scope::ATOM);
    RDProperties::Property copy = *it;
    ++it;
    copy = *it;
    CHECK(copy.name() == floatToken);
    CHECK(rdvalue_cast<float>(copy.getValueAsRDValue(1).get()) == 4.0f);
  }

  SECTION("Element property calls reject out-of-range indices") {
    mol.addAtomProp(signedIntToken, 3);
    mol.addBondProp(signedIntToken, 3);
    int value = 0;
    CHECK_THROWS_AS(mol.setSingleAtomProp(signedIntToken, 4, 1),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.setSingleAtomProp(unusedToken, 4, 1),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.hasAtomProp(signedIntToken, 4), IndexErrorException);
    CHECK_THROWS_AS(mol.hasAtomProp(unusedToken, 4), IndexErrorException);
    CHECK_THROWS_AS(mol.getAtomProp<int>(signedIntToken, 4),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.getAtomPropIfPresent(signedIntToken, 4, value),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.getAtomPropIfPresent(unusedToken, 4, value),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.clearSingleAtomProp(signedIntToken, 4),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.clearSingleAtomAllProps(4), IndexErrorException);
    CHECK_THROWS_AS(mol.getPropList(true, true, Scope::ATOM, 4),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.beginProps(true, Scope::ATOM, 4), IndexErrorException);

    CHECK_THROWS_AS(mol.setSingleBondProp(signedIntToken, 3, 1),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.hasBondProp(signedIntToken, 3), IndexErrorException);
    CHECK_THROWS_AS(mol.getBondProp<int>(signedIntToken, 3),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.getBondPropIfPresent(signedIntToken, 3, value),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.clearSingleBondProp(signedIntToken, 3),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.clearSingleBondAllProps(3), IndexErrorException);
    CHECK_THROWS_AS(mol.getPropList(true, true, Scope::BOND, 3),
                    IndexErrorException);
    CHECK_THROWS_AS(mol.beginProps(true, Scope::BOND, 3), IndexErrorException);

    CHECK(mol.getAtomProp<int>(signedIntToken, 3) == 3);
    CHECK(mol.getBondProp<int>(signedIntToken, 2) == 3);
  }

  SECTION("Whole-array access needs every element set") {
    mol.setSingleAtomProp(signedIntToken, 1, 7);
    CHECK(mol.getAtomPropArrayIfPresent<int>(signedIntToken) == nullptr);
    int *atomValues = mol.addAtomProp(signedIntToken, 5);
    REQUIRE(atomValues != nullptr);
    CHECK(atomValues[0] == 5);
    CHECK(atomValues[1] == 7);
    CHECK(mol.getAtomProp<int>(signedIntToken, 0) == 5);
    CHECK(mol.getAtomPropArrayIfPresent<int>(signedIntToken) == atomValues);

    mol.setSingleBondProp(signedIntToken, 1, 7);
    CHECK(mol.getBondPropArrayIfPresent<int>(signedIntToken) == nullptr);
    int *bondValues = mol.addBondProp(signedIntToken, 5);
    REQUIRE(bondValues != nullptr);
    CHECK(bondValues[1] == 7);
    CHECK(mol.getBondProp<int>(signedIntToken, 2) == 5);

    mol.addAtom();
    mol.addBond(3, 4, BondType::SINGLE);
    CHECK(mol.getAtomPropArrayIfPresent<int>(signedIntToken) == nullptr);
    CHECK(mol.getBondPropArrayIfPresent<int>(signedIntToken) == nullptr);
  }
}

TEST_CASE("Ranges give handles with ROMol's member names") {
  auto molPtr = basicMol();
  RDMol &mol = *molPtr;
  const RDMol &constMol = mol;
  STATIC_CHECK(
      std::is_same_v<decltype(*mol.atoms().begin()), RDMol::AtomHandle>);
  STATIC_CHECK(std::is_same_v<decltype(*constMol.atoms().begin()),
                              RDMol::ConstAtomHandle>);
  STATIC_CHECK(
      std::is_same_v<decltype(*mol.bonds().begin()), RDMol::BondHandle>);
  STATIC_CHECK(std::is_same_v<decltype(*constMol.bonds().begin()),
                              RDMol::ConstBondHandle>);

  uint32_t numAtoms = 0;
  for (const auto atom : constMol.atoms()) {
    CHECK(atom.getIdx() == numAtoms++);
    CHECK(atom.getAtomicNum() ==
          static_cast<int>(constMol.getAtom(atom.getIdx()).getAtomicNum()));
    std::vector<unsigned int> neighbors;
    for (const auto neighbor : constMol.atomNeighbors(atom.getIdx())) {
      neighbors.push_back(neighbor.getIdx());
    }
    std::vector<unsigned int> others;
    for (const auto bond : constMol.atomBonds(atom.getIdx())) {
      others.push_back(bond.getOtherAtom(atom).getIdx());
    }
    CHECK(neighbors == others);
    CHECK(neighbors.size() == atom.getDegree());
  }
  CHECK(numAtoms == mol.getNumAtoms());

  uint32_t numBonds = 0;
  for (const auto bond : constMol.bonds()) {
    CHECK(bond.getIdx() == numBonds++);
  }
  CHECK(numBonds == mol.getNumBonds());

  // A handle of a molecule that is not const edits it.
  for (const auto atom : mol.atoms()) {
    atom.setFormalCharge(1);
  }
  for (const auto neighbor : mol.atomNeighbors(1)) {
    neighbor.setFormalCharge(2);
  }
  for (const auto bond : mol.atomBonds(1)) {
    bond.setBondType(BondType::TRIPLE);
  }
  for (const auto atom : constMol.atoms()) {
    CHECK(atom.getFormalCharge() ==
          (constMol.getBondIndexBetweenAtoms(1, atom.getIdx()) <
                   constMol.getNumBonds()
               ? 2
               : 1));
  }
  for (const auto bond : constMol.bonds()) {
    const bool changed =
        bond.getBeginAtomIdx() == 1 || bond.getEndAtomIdx() == 1;
    CHECK((bond.getBondType() == BondType::TRIPLE) == changed);
  }
}

// Explicit main needed as Catch returns odd exit codes by default and messes
// with gcovr.
int main(int argc, char *argv[]) { return Catch::Session().run(argc, argv); }
