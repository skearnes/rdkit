//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include <DataStructs/ExplicitBitVect.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RDMolQueries.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/rdmol_test_molecules.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <typeinfo>
#include <utility>
#include <vector>

using namespace RDKit;
using Catch::Matchers::ContainsSubstring;
using RDProperties::Scope;

namespace {

constexpr unsigned int everything =
    PicklerOps::AllProps | PicklerOps::CoordsAsDouble;

template <class Target>
void describeQuery(std::ostream &out,
                   const Queries::Query<int, Target, true> &query);

template <class Range>
void describeRange(std::ostream &out, const Range &range) {
  out << '[';
  for (const auto &value : range) {
    out << value << ' ';
  }
  out << ']';
}

void describeMonomerInfo(std::ostream &out, const AtomMonomerInfo &info) {
  out << "monomer " << info.getMonomerType() << ' ' << info.getName() << ' '
      << info.getResidueName() << ' ' << info.getResidueNumber() << ' '
      << info.getChainId() << ' ' << info.getMonomerClass();
  if (const auto *residue = dynamic_cast<const AtomPDBResidueInfo *>(&info)) {
    out << ' ' << residue->getSerialNumber() << ' ' << residue->getAltLoc()
        << ' ' << residue->getInsertionCode() << ' ' << residue->getOccupancy()
        << ' ' << residue->getTempFactor() << ' ' << residue->getIsHeteroAtom()
        << ' ' << residue->getSecondaryStructure() << ' '
        << residue->getSegmentNumber();
  }
  out << '\n';
}

void describeValue(std::ostream &out, const RDValue &value) {
  out << value.getTag() << ' ';
  if (rdvalue_is<JointRingIds>(value)) {
    const auto ids = rdvalue_cast<JointRingIds>(value);
    describeRange(out, ids.joint);
    describeRange(out, ids.excluded);
    return;
  }
  // rdvalue_tostring reads these as strings, which they are not.
  if (rdvalue_is<ExplicitBitVect>(value)) {
    describeRange(out, rdvalue_cast<ExplicitBitVect>(value).toString());
  } else if (rdvalue_is<char>(value)) {
    out << rdvalue_cast<char>(value);
  } else if (rdvalue_is<int64_t>(value)) {
    out << rdvalue_cast<int64_t>(value);
  } else if (rdvalue_is<uint64_t>(value)) {
    out << rdvalue_cast<uint64_t>(value);
  } else {
    std::string text;
    rdvalue_tostring(value, text);
    out << text;
  }
}

void describeProps(std::ostream &out, const RDMol &mol, Scope scope,
                   uint32_t size) {
  std::map<std::string, std::string> described;
  for (auto it = mol.beginProps(true, scope); it != mol.endProps(); ++it) {
    std::ostringstream text;
    text << std::setprecision(17) << static_cast<int>(it->getRawType());
    for (uint32_t index = 0; index < size; ++index) {
      if (scope == Scope::ATOM && !mol.hasAtomProp(it->name(), index)) {
        continue;
      }
      if (scope == Scope::BOND && !mol.hasBondProp(it->name(), index)) {
        continue;
      }
      text << ", " << index << ' ' << it->isComputed(index) << ' ';
      describeValue(text, it->getValueAsRDValue(index).get());
    }
    described[it->name()] = text.str();
  }
  for (const auto &[name, text] : described) {
    out << "property " << static_cast<int>(scope) << ' ' << name << ": " << text
        << '\n';
  }
}

//! Lists all that a pickle keeps of a molecule, so that two molecules are equal
//! if their descriptions are.
//! A recursive query's molecule is pickled with the default flags, so a pickle
//! may leave out some of its properties; they are listed only if \c withProps.
std::string describe(const RDMol &mol, bool withProps = true) {
  std::ostringstream out;
  out << std::setprecision(17);
  out << "stereo done " << mol.getIsStereochemDone() << '\n';
  for (uint32_t index = 0; index < mol.getNumAtoms(); ++index) {
    const AtomData &atom = mol.getAtom(index);
    out << "atom " << index << ' ' << atom.getAtomicNum() << ' '
        << int(atom.getFormalCharge()) << ' ' << atom.getIsotope() << ' '
        << int(atom.getChiralTag()) << ' ' << int(atom.getHybridization())
        << ' ' << atom.getIsAromatic() << ' ' << atom.getNumRadicalElectrons()
        << ' ' << atom.getImplicitHsFixed() << ' '
        << atom.needsUpdatePropertyCache();
    if (!atom.needsUpdatePropertyCache()) {
      out << ' ' << mol.getAtomValence(index, AtomEnums::NeighborType::EXPLICIT)
          << ' ' << atom.getNumImplicitHs();
    } else if (atom.getImplicitHsFixed()) {
      out << ' ' << atom.getNumImplicitHs();
    }
    const auto [bonds, bondsEnd] = mol.getAtomBonds(index);
    describeRange(out, std::vector(bonds, bondsEnd));
    const auto [neighbors, neighborsEnd] = mol.getAtomNeighbors(index);
    describeRange(out, std::vector(neighbors, neighborsEnd));
    out << '\n';
    if (const auto *query = mol.getAtomQuery(index)) {
      describeQuery(out, *query);
    }
    if (const auto *info = mol.getAtomMonomerInfo(index)) {
      describeMonomerInfo(out, *info);
    }
  }
  for (uint32_t index = 0; index < mol.getNumBonds(); ++index) {
    const BondData &bond = mol.getBond(index);
    out << "bond " << index << ' ' << bond.getBeginAtomIdx() << ' '
        << bond.getEndAtomIdx() << ' ' << int(bond.getBondType()) << ' '
        << int(bond.getBondDir()) << ' ' << int(bond.getStereo()) << ' '
        << bond.getStereoAtoms()[0] << ' ' << bond.getStereoAtoms()[1] << ' '
        << bond.getIsAromatic() << ' ' << bond.getIsConjugated() << '\n';
    if (const auto *query = mol.getBondQuery(index)) {
      describeQuery(out, *query);
    }
  }

  const RingInfo &rings = mol.getRingInfo();
  out << "rings " << rings.isInitialized();
  if (rings.isInitialized()) {
    out << ' ' << rings.getRingType();
    for (const auto &ring : rings.atomRings()) {
      describeRange(out, ring);
    }
    for (const auto &ring : rings.bondRings()) {
      describeRange(out, ring);
    }
  }
  out << '\n';

  for (uint32_t index = 0; index < mol.getNumConformers(); ++index) {
    const uint32_t id = mol.getConformerId(index);
    const double *positions = mol.getConformerPositions(id);
    out << "conformer " << id << ' ' << mol.is3DConformer(id);
    describeRange(
        out, std::vector(positions, positions + 3 * size_t(mol.getNumAtoms())));
    out << '\n';
  }

  if (withProps) {
    describeProps(out, mol, Scope::MOL, 1);
    describeProps(out, mol, Scope::ATOM, mol.getNumAtoms());
    describeProps(out, mol, Scope::BOND, mol.getNumBonds());
  }

  if (const StereoGroups *groups = mol.getStereoGroups()) {
    for (uint32_t index = 0; index < groups->getNumGroups(); ++index) {
      out << "stereo group " << static_cast<int>(groups->getGroupType(index))
          << ' ' << groups->getReadID(index) << ' '
          << groups->getWriteID(index);
      const auto [atoms, atomsEnd] = groups->getAtoms(index);
      describeRange(out, std::vector(atoms, atomsEnd));
      const auto [bonds, bondsEnd] = groups->getBonds(index);
      describeRange(out, std::vector(bonds, bondsEnd));
      out << '\n';
    }
  }

  const auto describePoint = [&out](const RDGeom::Point3D &point) {
    out << " (" << point.x << ' ' << point.y << ' ' << point.z << ')';
  };
  for (const RDMolSubstanceGroup &group : mol.getSubstanceGroups()) {
    out << "substance group " << (&group.getOwningMol() == &mol) << ' '
        << group.getIsValid();
    describeRange(out, group.getAtoms());
    describeRange(out, group.getParentAtoms());
    describeRange(out, group.getBonds());
    for (const auto &bracket : group.getBrackets()) {
      std::for_each(bracket.begin(), bracket.end(), describePoint);
    }
    for (const auto &state : group.getCStates()) {
      out << " state " << state.bondIdx;
      describePoint(state.vector);
    }
    for (const auto &point : group.getAttachPoints()) {
      out << " point " << point.aIdx << ' ' << point.lvIdx << ' ' << point.id;
    }
    std::map<std::string, std::string> props;
    for (const auto &pair : group.getDict()) {
      std::ostringstream text;
      describeValue(text, pair.val);
      props[pair.key] = text.str();
    }
    for (const auto &[name, value] : props) {
      out << ' ' << name << '=' << value;
    }
    out << '\n';
  }
  return out.str();
}

template <class Target>
void describeQuery(std::ostream &out,
                   const Queries::Query<int, Target, true> &query) {
  out << "query " << typeid(query).name() << ' ' << query.getDescription()
      << ' ' << query.getNegation() << " '" << query.getTypeLabel() << "'";
  if (const auto *equality =
          dynamic_cast<const Queries::EqualityQuery<int, Target, true> *>(
              &query)) {
    out << ' ' << equality->getVal() << ' ' << equality->getTol();
  }
  if (const auto *range =
          dynamic_cast<const Queries::RangeQuery<int, Target, true> *>(
              &query)) {
    const auto [lowerOpen, upperOpen] = range->getEndsOpen();
    out << ' ' << range->getLower() << ' ' << range->getUpper() << ' '
        << range->getTol() << ' ' << lowerOpen << ' ' << upperOpen;
  }
  if (const auto *set =
          dynamic_cast<const Queries::SetQuery<int, Target, true> *>(&query)) {
    describeRange(out, std::vector<int>(set->beginSet(), set->endSet()));
  }
  if (const auto *property =
          dynamic_cast<const HasPropQuery<Target> *>(&query)) {
    out << ' ' << property->getPropName();
  }
  if (const auto *property =
          dynamic_cast<const HasPropWithValueQueryBase *>(&query)) {
    const auto pair = property->getPair();
    out << ' ' << pair.key << ' ' << property->getTolerance() << ' ';
    describeValue(out, pair.val);
  }
  if constexpr (std::is_same_v<Target, RDMol::ConstAtomHandle>) {
    if (const auto *recursive =
            dynamic_cast<const RDMolRecursiveStructureQuery *>(&query)) {
      out << ' ' << recursive->getSerialNumber() << " {\n"
          << describe(recursive->getQueryMol(), false) << "}";
    }
  }
  out << '\n';
  for (auto child = query.beginChildren(); child != query.endChildren();
       ++child) {
    describeQuery(out, **child);
  }
}

std::string pickled(const RDMol &mol, unsigned int flags = everything) {
  std::string pickle;
  MolPickler::pickleMol(mol, pickle, flags);
  return pickle;
}

RDMol unpickled(const std::string &pickle, unsigned int flags = everything) {
  RDMol mol;
  MolPickler::molFromPickle(pickle, mol, flags);
  return mol;
}

void checkRoundTrip(const RDMol &mol) {
  CHECK(describe(unpickled(pickled(mol))) == describe(mol));
}

RDMol fromSmiles(const std::string &smiles, bool sanitize = true) {
  INFO(smiles);
  v2::SmilesParse::SmilesParserParams params;
  params.sanitize = sanitize;
  params.removeHs = sanitize;
  const auto mol = v2::SmilesParse::MolFromSmiles(smiles, params);
  REQUIRE(mol);
  return toRDMol(*mol);
}

RDMol fromSmarts(const std::string &smarts) {
  INFO(smarts);
  const auto mol = v2::SmilesParse::MolFromSmarts(smarts);
  REQUIRE(mol);
  return toRDMol(*mol);
}

//! A chain of carbon atoms.
RDMol chain(uint32_t numAtoms) {
  RDMol mol;
  for (uint32_t index = 0; index < numAtoms; ++index) {
    mol.addAtom().setAtomicNum(6);
    if (index > 0) {
      mol.addBond(index - 1, index, BondEnums::BondType::SINGLE);
    }
  }
  return mol;
}

//! A molecule with some of everything that a pickle holds.
RDMol withEverything() {
  RDMol mol = fromSmiles("C[C@H](F)/C=C/c1ccccc1 |o3:1|");
  mol.addMolProp("name", std::string("everything"));
  mol.setSingleAtomProp("partial", 2, 0.25);
  mol.setSingleAtomProp("note", 1, std::string("center"));
  mol.setSingleBondProp("weight", 0, 3u, true);
  const std::vector<double> positions(3 * size_t(mol.getNumAtoms()), 1.5);
  mol.addConformer(positions.data(), 4, false);
  mol.setAtomMonomerInfo(
      0, std::make_unique<AtomPDBResidueInfo>(" CA ", 1, "", "ALA", 2, "A"));
  RDMolSubstanceGroup group(&mol, "SUP");
  group.addAtomWithIdx(1);
  group.addBondWithIdx(0);
  group.addBracket({RDGeom::Point3D(1, 2, 0), {3, 4, 0}, {0, 0, 0}});
  group.addCState(0, {1, 1, 0});
  group.addAttachPoint(1, 0, "1");
  group.setProp("LABEL", std::string("Me"));
  addSubstanceGroup(mol, std::move(group));
  const RDMol query = fromSmarts("[#6;$(C=O),R2]-,=[!#7]");
  mol.insertMol(query);
  return mol;
}

}  // namespace

TEST_CASE("Pickled molecules read back the same") {
  for (const std::string &smiles : test::corpus()) {
    INFO(smiles);
    checkRoundTrip(fromSmiles(smiles));
    checkRoundTrip(fromSmiles(smiles, false));
  }
  checkRoundTrip(RDMol());
  checkRoundTrip(withEverything());
}

TEST_CASE("Pickled benchmark molecules read back the same") {
  for (const auto &[smiles, label] : test::benchSmiles()) {
    INFO(label);
    checkRoundTrip(fromSmiles(smiles));
  }
}

TEST_CASE("Pickles hold indices of any size") {
  const uint32_t numAtoms = GENERATE(127u, 128u, 129u, 300u, 16500u);
  checkRoundTrip(chain(numAtoms));
}

TEST_CASE("Pickles keep atoms' and bonds' data") {
  RDMol mol = fromSmiles("CC=CC");
  AtomData &atom = mol.getAtom(0);
  atom.setFormalCharge(-128);
  atom.setIsotope(65535);
  atom.setNumRadicalElectrons(3);
  atom.setChiralTag(AtomEnums::ChiralType::CHI_OCTAHEDRAL);
  atom.setHybridization(AtomEnums::HybridizationType::OTHER);
  atom.setNumImplicitHs(254);
  mol.getAtom(1).clearPropertyCache();
  BondData &bond = mol.getBond(1);
  bond.setStereoAtoms(0, 3);
  bond.setStereo(BondEnums::BondStereo::STEREOATROPCCW);
  bond.setBondDir(BondEnums::BondDir::UNKNOWN);
  mol.getBond(2).setBondType(BondEnums::BondType::ZERO);
  checkRoundTrip(mol);
}

TEST_CASE("Pickles keep the order of an atom's bonds") {
  RDMol mol = fromSmiles("C[C@](F)(Cl)Br");
  const uint32_t start = mol.getAtomBondStartsVector()[1];
  std::swap(mol.getBondDataIndicesVector()[start],
            mol.getBondDataIndicesVector()[start + 1]);
  std::swap(mol.getOtherAtomIndicesVector()[start],
            mol.getOtherAtomIndicesVector()[start + 1]);
  checkRoundTrip(mol);
}

TEST_CASE("Pickles keep ring information") {
  RDMol mol = fromSmiles("C1CC2CCC1CC2");
  SECTION("Of each kind") {
    mol.getRingInfo().reset();
    checkRoundTrip(mol);
    const auto type =
        GENERATE(FIND_RING_TYPE_FAST, FIND_RING_TYPE_SSSR,
                 FIND_RING_TYPE_SYMM_SSSR, FIND_RING_TYPE_OTHER_OR_UNKNOWN);
    mol.getRingInfo().initialize(type);
    checkRoundTrip(mol);
  }
  SECTION("With each atom's and bond's rings") {
    const RDMol result = unpickled(pickled(mol));
    for (uint32_t atom = 0; atom < mol.getNumAtoms(); ++atom) {
      CHECK(result.getRingInfo().numAtomRings(atom) ==
            mol.getRingInfo().numAtomRings(atom));
    }
    for (uint32_t bond = 0; bond < mol.getNumBonds(); ++bond) {
      CHECK(result.getRingInfo().numBondRings(bond) ==
            mol.getRingInfo().numBondRings(bond));
    }
  }
}

TEST_CASE("Pickles keep conformers") {
  RDMol mol = fromSmiles("CCO");
  std::vector<double> positions = {0.1, 0.2, 0.3, 1.1,  1.2,
                                   1.3, 2.1, 2.2, 1e-12};
  mol.addConformer(positions.data());
  positions[0] = -7.7;
  mol.addConformer(positions.data());

  SECTION("With IDs that are their indices") { checkRoundTrip(mol); }
  SECTION("With IDs of their own, in two dimensions") {
    mol.addConformer(positions.data(), 2000000000, false);
    checkRoundTrip(mol);
  }
  SECTION("With room for more atoms") {
    mol.addAtom().setAtomicNum(8);
    mol.addAtom().setAtomicNum(9);
    checkRoundTrip(mol);
  }
  SECTION("In single precision by default") {
    const RDMol result = unpickled(pickled(mol, PicklerOps::NoProps));
    REQUIRE(result.getNumConformers() == 2);
    const double *actual = result.getConformerPositions(1);
    for (size_t i = 0; i < positions.size(); ++i) {
      CHECK(actual[i] == static_cast<double>(static_cast<float>(positions[i])));
    }
  }
  SECTION("Unless told not to") {
    const unsigned int without = everything | PicklerOps::NoConformers;
    CHECK(unpickled(pickled(mol, without)).getNumConformers() == 0);
    CHECK(pickled(mol, without).size() < pickled(mol).size());
    mol.addMolProp("after", 1);
    const RDMol skipped = unpickled(pickled(mol), without);
    CHECK(skipped.getNumConformers() == 0);
    CHECK(skipped.getMolProp<int>("after") == 1);
  }
}

TEST_CASE("Pickles keep properties") {
  RDMol mol = fromSmiles("CCO");
  SECTION("Of a molecule") {
    mol.addMolProp("int", -1);
    mol.addMolProp("unsigned", 4000000000u);
    mol.addMolProp("bool", true);
    mol.addMolProp("float", 0.1f);
    mol.addMolProp("double", 0.1, true);
    mol.addMolProp("string", std::string("a\0b", 3));
    mol.addMolProp("empty", std::string());
    mol.addMolProp("ints", std::vector<int>{1, -2});
    mol.addMolProp("unsigneds", std::vector<unsigned int>{1, 2});
    mol.addMolProp("floats", std::vector<float>{0.5f});
    mol.addMolProp("doubles", std::vector<double>{0.1, 0.2});
    mol.addMolProp("strings", std::vector<std::string>{"a", ""});
    mol.addMolProp("bits", ExplicitBitVect(20));
    checkRoundTrip(mol);
  }
  SECTION("Of every atom or bond") {
    mol.addAtomProp("char", 'x');
    mol.addAtomProp("bool", true);
    mol.addAtomProp("int", -3);
    mol.addAtomProp("unsigned", 3u);
    mol.addAtomProp("int64", int64_t(-1) << 40);
    mol.addAtomProp("uint64", uint64_t(1) << 63);
    mol.addAtomProp("float", 0.1f);
    mol.addAtomProp("double", 0.1, true);
    mol.addAtomProp("string", std::string("value"));
    mol.addBondProp("int", 5);
    checkRoundTrip(mol);
  }
  SECTION("Of some atoms and bonds") {
    mol.setSingleAtomProp("double", 1, 0.1);
    mol.setSingleAtomProp("string", 2, std::string("value"));
    mol.setSingleBondProp("vector", 1, std::vector<int>{1, 2, 3});
    checkRoundTrip(mol);
  }
  SECTION("With computed values beside others") {
    mol.setSingleAtomProp("value", 0, 1, true);
    mol.setSingleAtomProp("value", 1, 2);
    checkRoundTrip(mol);
  }
  SECTION("With values of several types") {
    mol.setSingleAtomProp("value", 0, 1);
    mol.setSingleAtomProp("value", 1, std::string("one"));
    mol.setSingleAtomProp("value", 2, std::vector<double>{1.0});
    checkRoundTrip(mol);
  }
  SECTION("Except values that cannot be pickled") {
    struct Opaque {};
    mol.addMolProp("opaque", std::any(Opaque()));
    mol.addMolProp("kept", 1);
    mol.setSingleAtomProp("value", 0, std::any(Opaque()));
    mol.setSingleAtomProp("value", 1, std::string("kept"));
    const RDMol result = unpickled(pickled(mol));
    CHECK(!result.hasProp("opaque"));
    CHECK(result.getMolProp<int>("kept") == 1);
    CHECK(!result.hasAtomProp("value", 0));
    CHECK(result.getAtomProp<std::string>("value", 1) == "kept");
  }
}

TEST_CASE("Pickles keep the properties that their flags name") {
  RDMol mol = fromSmiles("CC");
  mol.clearProps();
  mol.addMolProp("public", 1);
  mol.addMolProp("_private", 1);
  mol.addMolProp("computed", 1, true);
  for (const char *name : {"public", "_private"}) {
    mol.setSingleAtomProp(name, 0, 1);
    mol.setSingleBondProp(name, 0, 1);
  }
  mol.setSingleAtomProp("computed", 0, 1, true);
  mol.setSingleAtomProp("computed", 1, 1);
  mol.setSingleAtomProp(common_properties::molAtomMapNumber, 0, 12);
  mol.setSingleAtomProp(common_properties::dummyLabel, 0, std::string("R1"));
  mol.setSingleBondProp(common_properties::_MolFileBondEndPts, 0,
                        std::string("(1 2)"));
  mol.setSingleBondProp(common_properties::_MolFileBondAttach, 0,
                        std::string("ANY"));

  const auto names = [](const RDMol &result) {
    std::vector<std::string> found;
    for (const auto scope : {Scope::MOL, Scope::ATOM, Scope::BOND}) {
      for (auto it = result.beginProps(true, scope); it != result.endProps();
           ++it) {
        if (!it->name().starts_with("_MolFile") &&
            it->name() != common_properties::molAtomMapNumber &&
            it->name() != common_properties::dummyLabel) {
          const std::string prefix =
              std::string("mab").substr(static_cast<size_t>(scope), 1);
          found.push_back(prefix + ":" + it->name());
        }
      }
    }
    std::sort(found.begin(), found.end());
    return found;
  };
  const auto checkAlwaysKept = [](const RDMol &result) {
    CHECK(result.getAtomProp<int>(common_properties::molAtomMapNumber, 0) ==
          12);
    CHECK(result.getAtomProp<std::string>(common_properties::dummyLabel, 0) ==
          "R1");
    CHECK(result.getBondProp<std::string>(common_properties::_MolFileBondEndPts,
                                          0) == "(1 2)");
    CHECK(result.getBondProp<std::string>(common_properties::_MolFileBondAttach,
                                          0) == "ANY");
  };

  using Names = std::vector<std::string>;
  const auto [flags, expected] = GENERATE(table<unsigned int, Names>(
      {{PicklerOps::NoProps, {}},
       {PicklerOps::MolProps, {"m:public"}},
       {PicklerOps::AtomProps, {"a:computed", "a:public"}},
       {PicklerOps::BondProps, {"b:public"}},
       {PicklerOps::MolProps | PicklerOps::PrivateProps,
        {"m:_private", "m:public"}},
       {PicklerOps::MolProps | PicklerOps::ComputedProps,
        {"m:computed", "m:public"}},
       {PicklerOps::AllProps,
        {"a:_private", "a:computed", "a:public", "b:_private", "b:public",
         "m:_private", "m:computed", "m:public"}}}));
  INFO(flags);
  const RDMol written = unpickled(pickled(mol, flags));
  CHECK(names(written) == expected);
  checkAlwaysKept(written);
  CHECK(written.hasAtomProp("computed", 0) ==
        (written.hasAtomProp("computed", 1) &&
         (flags & PicklerOps::ComputedProps)));

  // As in v1, a reader chooses only between the molecule's, the atoms', and the
  // bonds' properties.
  const RDMol read = unpickled(pickled(mol), flags);
  checkAlwaysKept(read);
  CHECK(read.hasProp("computed") == bool(flags & PicklerOps::MolProps));
  CHECK(read.hasAtomProp("_private", 0) == bool(flags & PicklerOps::AtomProps));
  CHECK(read.hasBondProp("_private", 0) == bool(flags & PicklerOps::BondProps));
}

TEST_CASE("Pickles use the default property flags") {
  RDMol mol = fromSmiles("CC");
  mol.addMolProp("name", 1);
  const unsigned int before = MolPickler::getDefaultPickleProperties();
  std::string pickle;
  MolPickler::setDefaultPickleProperties(PicklerOps::NoProps);
  MolPickler::pickleMol(mol, pickle);
  CHECK(pickle == pickled(mol, PicklerOps::NoProps));
  MolPickler::setDefaultPickleProperties(PicklerOps::MolProps);
  MolPickler::pickleMol(mol, pickle);
  CHECK(pickle == pickled(mol, PicklerOps::MolProps));
  MolPickler::setDefaultPickleProperties(before);

  RDMol result;
  MolPickler::molFromPickle(pickle, result);
  CHECK(result.hasProp("name"));
}

TEST_CASE("Pickles keep queries") {
  SECTION("From SMARTS") {
    const std::string smarts = GENERATE(
        "[#6]", "[C,N;!R]", "[!$(C=O)]-,=[$([#7]-[$(S=O)])]", "*~*", "[R]",
        "[R2]", "[r5]", "[r{3-5}]", "[x2]", "[D{2-}]", "[D{-3}]", "[h]",
        "[13C@H+:3]", "[^2]", "[X4&v4]", "[z2]", "[Z]", "C!@C", "C/C=C\\C",
        "[#6]@[#7]", "[c,n]:c", "[H]C", "[*]-[!#1]", "[C;H0,H1]", "[k3]");
    checkRoundTrip(fromSmarts(smarts));
  }
  SECTION("On properties") {
    using AtomTarget = RDMol::ConstAtomHandle;
    using BondTarget = RDMol::ConstBondHandle;
    RDMol mol = fromSmiles("CCCCCCCCC");
    uint32_t atom = 0;
    const auto add = [&mol, &atom](auto query) {
      mol.setAtomQuery(atom++, std::move(query));
    };
    ExplicitBitVect bits(16);
    bits.setBit(3);
    add(std::make_unique<HasPropQuery<AtomTarget>>("name"));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, int>>("p", 3, 1));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, unsigned int>>(
        "p", 3u, 1u));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, bool>>("p", true));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, float>>("p", 0.5f,
                                                                   0.25f));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, double>>("p", 0.5,
                                                                    0.1));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, std::string>>(
        "p", "value"));
    add(std::make_unique<HasPropWithValueQuery<AtomTarget, ExplicitBitVect>>(
        "p", bits, 0.5));
    mol.setBondQuery(0, std::make_unique<HasPropQuery<BondTarget>>("name"));
    mol.getAtom(0);
    checkRoundTrip(mol);

    const RDMol result = unpickled(pickled(mol));
    RDMol target = fromSmiles("CC");
    target.setSingleAtomProp("p", 1, 4);
    const auto atoms = std::as_const(target).atoms();
    auto second = atoms.begin();
    ++second;
    CHECK(result.getAtomQuery(1)->Match(*second));
    CHECK(!result.getAtomQuery(1)->Match(*atoms.begin()));
  }
  SECTION("With type labels and serial numbers") {
    RDMol mol = fromSmarts("C-,=C");
    mol.getAtomQuery(0)->setTypeLabel("atom label");
    mol.getBondQuery(0)->setTypeLabel("bond label");
    auto inner = std::make_shared<const RDMol>(fromSmarts("C=O"));
    mol.setAtomQuery(1,
                     std::make_unique<RDMolRecursiveStructureQuery>(inner, 17));
    checkRoundTrip(mol);
  }
  SECTION("With joint ring IDs") {
    RDMol mol = fromSmarts("[R][R]");
    JointRingIds ids;
    ids.joint = {1, 2};
    ids.excluded = {3};
    mol.setSingleAtomProp(common_properties::_CXJointRingIDs, 1, ids);
    checkRoundTrip(mol);
    const RDMol result = unpickled(pickled(mol, PicklerOps::NoProps));
    CHECK(
        result.getAtomProp<JointRingIds>(common_properties::_CXJointRingIDs, 1)
            .joint == ids.joint);
  }
  SECTION("That match as before") {
    const RDMol query =
        unpickled(pickled(fromSmarts("[#7;R]"), PicklerOps::NoProps));
    const RDMol target = fromSmiles("NC1CNC1");
    std::vector<unsigned int> matches;
    for (const auto atom : target.atoms()) {
      if (query.getAtomQuery(0)->Match(atom)) {
        matches.push_back(atom.getIdx());
      }
    }
    CHECK(matches == std::vector<unsigned int>{3});
  }
}

TEST_CASE("Pickles keep monomer information") {
  RDMol mol = fromSmiles("CCC");
  auto residue = std::make_unique<AtomPDBResidueInfo>(
      " CA ", 12, "B", "GLY", 34, "C", "D", 0.5, 20.25, true, 2, 3, "PEPTIDE");
  mol.setAtomMonomerInfo(2, std::move(residue));
  mol.setAtomMonomerInfo(0, std::make_unique<AtomMonomerInfo>(
                                AtomMonomerInfo::OTHER, "name", "RES", 5, "X"));
  checkRoundTrip(mol);
}

TEST_CASE("Pickles keep stereo groups") {
  RDMol mol = fromSmiles("C[C@H](F)[C@H](F)[C@H](F)C");
  auto groups = std::make_unique<StereoGroups>();
  groups->addGroup(StereoGroupType::STEREO_ABSOLUTE, {1}, {});
  groups->addGroup(StereoGroupType::STEREO_OR, {3}, {2}, 7);
  groups->addGroup(StereoGroupType::STEREO_AND, {5}, {}, 4000000000u);
  groups->setWriteID(1, 9);
  mol.setStereoGroups(std::move(groups));
  checkRoundTrip(mol);
}

TEST_CASE("Pickles keep substance groups") {
  RDMol mol = fromSmiles("CCOCC");
  RDMolSubstanceGroup group(&mol, "DAT");
  group.setAtoms({0, 1});
  group.setParentAtoms({1});
  group.setBonds({1});
  group.addBracket({RDGeom::Point3D(0.1, 0.2, 0.3), {1, 2, 3}, {4, 5, 6}});
  group.addCState(1, {0.1, 0.2, 0.3});
  group.addAttachPoint(1, -1, "");
  group.addAttachPoint(0, 1, "id");
  group.setProp("FIELDNAME", std::string("name"));
  group.setProp("DATAFIELDS", std::vector<std::string>{"a", "b"});
  group.setProp("_private", 1);
  group.setProp("computed", 1, true);
  addSubstanceGroup(mol, group);
  group.setIsValid(false);
  addSubstanceGroup(mol, group);
  REQUIRE(!mol.getSubstanceGroups().back().getIsValid());
  checkRoundTrip(mol);
}

TEST_CASE("Pickles leave out flags and bookmarks") {
  RDMol mol = fromSmiles("CC");
  mol.getAtom(0).setFlags(1);
  mol.getBond(0).setFlags(1);
  mol.setAtomBookmark(0, 1);
  mol.setBondBookmark(0, 1);
  const RDMol result = unpickled(pickled(mol));
  CHECK(result.getAtom(0).getFlags() == 0);
  CHECK(result.getBond(0).getFlags() == 0);
  CHECK(result.getAtomBookmarks().empty());
  CHECK(result.getBondBookmarks().empty());
}

TEST_CASE("Reading a pickle replaces the molecule") {
  const RDMol source = fromSmiles("CCO");
  RDMol target = withEverything();
  target.setAtomBookmark(0, 1);
  MolPickler::molFromPickle(pickled(source), target);
  CHECK(describe(target) == describe(source));
  CHECK(target.getAtomBookmarks().empty());

  SECTION("Unless it fails") {
    std::string pickle = pickled(withEverything());
    pickle.resize(pickle.size() / 2);
    CHECK_THROWS_AS(MolPickler::molFromPickle(pickle, target),
                    MolPicklerException);
    CHECK(describe(target) == describe(source));
  }
}

TEST_CASE("Streams hold pickles one after another") {
  const RDMol first = withEverything();
  const RDMol second = fromSmiles("CCO");
  std::stringstream stream(std::ios_base::binary | std::ios_base::in |
                           std::ios_base::out);
  MolPickler::pickleMol(first, stream, everything);
  MolPickler::pickleMol(second, stream, everything);
  stream << "after";
  RDMol mol;
  MolPickler::molFromPickle(stream, mol);
  CHECK(describe(mol) == describe(first));
  MolPickler::molFromPickle(stream, mol);
  CHECK(describe(mol) == describe(second));
  std::string rest;
  stream >> rest;
  CHECK(rest == "after");
}

TEST_CASE("Pickles of the other molecule type raise an error that names it") {
  const std::unique_ptr<RWMol> mol(SmilesToMol("CCO"));
  REQUIRE(mol);
  std::string pickle;
  MolPickler::pickleMol(*mol, pickle);
  CHECK_THROWS_WITH(unpickled(pickle), ContainsSubstring("ROMol"));

  ROMol result;
  CHECK_THROWS_WITH(MolPickler::molFromPickle(pickled(toRDMol(*mol)), result),
                    ContainsSubstring("RDMol"));
}

TEST_CASE("Pickles of a later format raise an error") {
  const std::string pickle = pickled(fromSmiles("CCO"));
  const auto withByte = [&pickle](size_t index, char value) {
    std::string result = pickle;
    result[index] = value;
    return result;
  };
  CHECK_THROWS_WITH(unpickled(withByte(4, 100)),
                    ContainsSubstring("later version"));
  // The version of the format that ROMol's pickles share
  CHECK_THROWS_WITH(unpickled(withByte(7, 1)),
                    ContainsSubstring("later version"));
  CHECK_THROWS_WITH(unpickled(withByte(4, 0)),
                    ContainsSubstring("version is missing"));
}

TEST_CASE("Invalid pickles raise an error that says what is wrong") {
  // A payload's parts, as RDMolPickler.cpp writes them. A column starts with 1
  // if all of its values are equal, as they are here.
  using Bytes = std::vector<int>;
  const auto atoms = [](int size, int numImplicitHs = 0, int flags = 0,
                        int chiralTag = 0) {
    Bytes bytes(size + 1, 6);
    bytes[0] = size;
    for (const int value :
         {0, numImplicitHs, flags, 0 /* charge */, chiralTag, 0 /* radicals */,
          0 /* hybridization */, 0 /* isotope */}) {
      bytes.insert(bytes.end(), {1, value});
    }
    bytes.push_back(0);  // the isotope's second byte
    return bytes;
  };
  const auto bonds = [](const Bytes &ends) {
    Bytes bytes = {static_cast<int>(ends.size() / 2)};
    bytes.insert(bytes.end(), ends.begin(), ends.end());
    for (int column = 0; column < 4; ++column) {
      bytes.insert(bytes.end(), {1, 0});
    }
    return bytes;
  };
  const auto read = [](const std::vector<Bytes> &payload) {
    std::string pickle = pickled(RDMol()).substr(0, 17);
    for (const Bytes &part : payload) {
      pickle.append(part.begin(), part.end());
    }
    pickle[9] = static_cast<char>(pickle.size() - 17);
    return unpickled(pickle);
  };
  const Bytes noBonds = {0};
  const Bytes noProps = {0};
  const Bytes bondOrder = {2};
  const Bytes stereoAtoms = {4};
  const Bytes rings = {8};
  const Bytes conformers = {16};
  // The molecule's property "a", which is 7. An RDValue's bytes start with an
  // empty name, which has a four-byte size.
  const auto property = [](int valueType) {
    return Bytes{1, 1, 'a', 0, 0, 0, 0, 0, valueType, 7, 0, 0, 0};
  };

  CHECK(read({{0}, atoms(2), bonds({0, 1}), noProps}).getNumBonds() == 1);
  CHECK(read({bondOrder, atoms(3), bonds({0, 1, 1, 2}), {0, 1, 0, 1}, noProps})
            .getNumBonds() == 2);
  CHECK(read({stereoAtoms,
              atoms(4),
              bonds({0, 1, 1, 2, 2, 3}),
              {1, 1, 0, 3},
              noProps})
            .getNumBonds() == 3);
  CHECK(read({rings, atoms(1), noBonds, {0, 0}, noProps}).getNumAtoms() == 1);
  CHECK(read({{0}, atoms(1), noBonds, property(DTags::IntTag), noProps})
            .getMolProp<int>("a") == 7);

  const std::vector<std::pair<std::vector<Bytes>, std::string>> invalid = {
      {{{0}, atoms(1), noBonds, noProps, {0}}, "data after the end"},
      {{{0}, atoms(1), noBonds}, "unexpected end"},
      {{Bytes(11, 0x80)}, "a count is too long"},
      // a part that does not exist
      {{{0x80, 0x08}, atoms(1), noBonds, noProps}, "an index is out of range"},
      {{{0}, {100, 6}}, "a size is out of range"},
      {{{0}, atoms(1, 0, 0, 100), noBonds, noProps}, "a value is out of range"},
      {{{0}, atoms(1, 0, 4), noBonds, noProps}, "a value is out of range"},
      {{{0}, atoms(1, 255, 2), noBonds, noProps},
       "a fixed number of hydrogens"},
      {{{0}, atoms(2), bonds({0, 2}), noProps}, "an index is out of range"},
      {{{0}, atoms(2), bonds({1, 1}), noProps}, "an atom to itself"},
      {{{0}, atoms(2), bonds({0, 1, 1, 0}), noProps}, "join the same atoms"},
      {{bondOrder, atoms(3), bonds({0, 1, 1, 2}), {1, 0, 1, 1}, noProps},
       "a bond of other atoms"},
      {{bondOrder, atoms(3), bonds({0, 1, 1, 2}), {0, 0, 0, 1}, noProps},
       "join the same atoms"},
      {{stereoAtoms,
        atoms(4),
        bonds({0, 1, 1, 2, 2, 3}),
        {2, 1, 0, 3, 1, 0, 3},
        noProps},
       "out of order"},
      {{conformers, atoms(1), noBonds, {1, 2}, Bytes(27, 0)},
       "a size is out of range"},
      {{{0}, atoms(1), noBonds, {1, 0}}, "no name"},
      {{{0},
        atoms(1),
        noBonds,
        property(DTags::IntTag),
        property(DTags::IntTag),
        noProps},
       "another's"},
      {{{0}, atoms(1), noBonds, {2, 1, 'a', 2, 1, 0}, noProps}, "no values"},
      {{{0}, atoms(1), noBonds, property(100), noProps}, "unknown type"},
  };
  for (const auto &[payload, message] : invalid) {
    INFO(message);
    CHECK_THROWS_WITH(read(payload), ContainsSubstring(message));
  }
}

TEST_CASE("Damaged pickles raise an error or make a valid molecule") {
  const std::string pickle = pickled(withEverything());
  SECTION("When cut short") {
    for (size_t size = 0; size < pickle.size(); ++size) {
      INFO(size);
      const std::string part = pickle.substr(0, size);
      CHECK_THROWS_AS(unpickled(part), MolPicklerException);
      std::istringstream stream(part);
      RDMol mol;
      CHECK_THROWS_AS(MolPickler::molFromPickle(stream, mol),
                      MolPicklerException);
    }
  }
  SECTION("When altered") {
    for (const unsigned char change : {1, 2, 255}) {
      for (size_t i = 0; i < pickle.size(); ++i) {
        INFO(i << ' ' << int(change));
        std::string altered = pickle;
        altered[i] = static_cast<char>(altered[i] ^ change);
        std::string described;
        try {
          described = describe(unpickled(altered));
        } catch (const MolPicklerException &) {
          continue;
        }
        CHECK(!described.empty());
      }
    }
  }
}

TEST_CASE("Threads can pickle and read at once", "[threads]") {
  const RDMol mol = withEverything();
  const std::string expected = pickled(mol);
  constexpr size_t numThreads = 4;
  std::vector<std::string> results(numThreads);
  std::vector<std::thread> threads;
  for (std::string &result : results) {
    threads.emplace_back([&mol, &expected, &result]() {
      for (int i = 0; i < 20; ++i) {
        RDMol copy;
        MolPickler::molFromPickle(expected, copy);
        MolPickler::pickleMol(copy, result, everything);
        MolPickler::pickleMol(mol, result, everything);
      }
    });
  }
  for (std::thread &thread : threads) {
    thread.join();
  }
  for (const std::string &result : results) {
    CHECK(result == expected);
  }
}
