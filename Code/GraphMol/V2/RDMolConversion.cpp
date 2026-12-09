//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/RDMolConversion.h>

#include <GraphMol/Conformer.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/SubstanceGroup.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/RDProps.h>
#include <RDGeneral/types.h>

#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace RDKit::v2 {
namespace detail {

//! Copies the valence caches that v1's Atom and AtomData keep private.
/*!
  The conversions copy a set cache rather than recomputing it, because a
  cache can hold what recomputing would not give: setAromaticity leaves the
  nitrogen of a Kekule pyrrole its hydrogen, which recomputing takes away.
  v1 counts its stored hydrogens in the explicit valence; AtomData counts
  them with the implicit hydrogens.
*/
class ValenceCaches {
  using AtomValenceCaches = RDKit::detail::AtomValenceCaches;

 public:
  //! Copies the set caches of \c from to \c to, which toRDMol made from it.
  static void copy(const Atom &from, AtomData &to) {
    PRECONDITION(!from.needsUpdatePropertyCache(), "the caches are not set");
    const int explicitValence = AtomValenceCaches::explicitValence(from);
    const int numExplicitHs = from.getNumExplicitHs();
    CHECK_INVARIANT(explicitValence >= numExplicitHs,
                    "the explicit valence omits the stored hydrogens");
    to.explicitValence = static_cast<uint8_t>(explicitValence - numExplicitHs);
    if (!to.implicitHsFixed) {
      to.numImplicitHs =
          static_cast<uint8_t>(AtomValenceCaches::implicitValence(from));
    }
  }

  //! Copies the set caches of \c from to \c to, which toRWMol made from it.
  static void copy(const AtomData &from, Atom &to) {
    PRECONDITION(!from.needsUpdatePropertyCache(), "the caches are not set");
    const int numExplicitHs = to.getNumExplicitHs();
    AtomValenceCaches::set(to, from.explicitValence + numExplicitHs,
                           to.getNoImplicit() ? 0 : from.numImplicitHs);
  }
};

}  // namespace detail

namespace {

// The conversions cast between the v1 enums nested in Atom and Bond and the
// v2 enums in GraphMolEnums.h, which must keep the same values.
#define RDK_SAME_ENUMERATOR(V1, V2, NAME)                                 \
  static_assert(static_cast<int>(V1::NAME) == static_cast<int>(V2::NAME), \
                #V1 "::" #NAME " differs from " #V2 "::" #NAME)

RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    UNSPECIFIED);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType, S);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType, SP);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    SP2);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    SP3);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    SP2D);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    SP3D);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    SP3D2);
RDK_SAME_ENUMERATOR(Atom::HybridizationType, AtomEnums::HybridizationType,
                    OTHER);

RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType, CHI_UNSPECIFIED);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType,
                    CHI_TETRAHEDRAL_CW);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType,
                    CHI_TETRAHEDRAL_CCW);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType, CHI_OTHER);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType, CHI_TETRAHEDRAL);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType, CHI_ALLENE);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType, CHI_SQUAREPLANAR);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType,
                    CHI_TRIGONALBIPYRAMIDAL);
RDK_SAME_ENUMERATOR(Atom::ChiralType, AtomEnums::ChiralType, CHI_OCTAHEDRAL);

RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, UNSPECIFIED);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, SINGLE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, DOUBLE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, TRIPLE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, QUADRUPLE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, QUINTUPLE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, HEXTUPLE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, ONEANDAHALF);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, TWOANDAHALF);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, THREEANDAHALF);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, FOURANDAHALF);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, FIVEANDAHALF);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, AROMATIC);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, IONIC);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, HYDROGEN);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, THREECENTER);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, DATIVEONE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, DATIVE);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, DATIVEL);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, DATIVER);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, OTHER);
RDK_SAME_ENUMERATOR(Bond::BondType, BondEnums::BondType, ZERO);

RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, NONE);
RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, BEGINWEDGE);
RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, BEGINDASH);
RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, ENDDOWNRIGHT);
RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, ENDUPRIGHT);
RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, EITHERDOUBLE);
RDK_SAME_ENUMERATOR(Bond::BondDir, BondEnums::BondDir, UNKNOWN);

RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREONONE);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOANY);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOZ);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOE);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOCIS);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOTRANS);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOATROPCW);
RDK_SAME_ENUMERATOR(Bond::BondStereo, BondEnums::BondStereo, STEREOATROPCCW);

#undef RDK_SAME_ENUMERATOR

//! Returns the names of the properties marked computed in \c props.
std::unordered_set<std::string> computedNames(const RDProps &props) {
  STR_VECT names;
  props.getPropIfPresent(RDKit::detail::computedPropName, names);
  return {names.begin(), names.end()};
}

//! Returns, for each property name on \c elements, whether every element
//! with that property marks it computed. RDMol keeps one computed flag per
//! atom or bond property, so a property computed on only some elements is
//! not marked computed, and clearing computed properties keeps it.
template <typename Range>
std::unordered_map<std::string, bool> computedOnAll(Range elements) {
  std::unordered_map<std::string, bool> result;
  for (const auto *element : elements) {
    const auto computed = computedNames(*element);
    for (const auto &pair : element->getDict()) {
      if (pair.key == RDKit::detail::computedPropName) {
        continue;
      }
      auto it = result.try_emplace(pair.key, true).first;
      it->second = it->second && computed.contains(pair.key);
    }
  }
  return result;
}

template <typename T>
void setElementProp(RDMol &mol, RDProperties::Scope scope,
                    const PropToken &name, uint32_t index, const T &value,
                    bool computed) {
  if (scope == RDProperties::Scope::ATOM) {
    mol.setSingleAtomProp(name, index, value, computed, true);
  } else {
    mol.setSingleBondProp(name, index, value, computed, true);
  }
}

//! Sets an atom or bond property from a v1 value. Scalars go in typed arrays,
//! where accessors such as RDMol::getAtomMapNum look for them.
void setElementProp(RDMol &mol, RDProperties::Scope scope,
                    const PropToken &name, uint32_t index,
                    const RDValue &value, bool computed) {
  switch (value.getTag()) {
    case RDTypeTag::IntTag:
      setElementProp(mol, scope, name, index, rdvalue_cast<int>(value),
                     computed);
      break;
    case RDTypeTag::UnsignedIntTag:
      setElementProp(mol, scope, name, index,
                     rdvalue_cast<unsigned int>(value), computed);
      break;
    case RDTypeTag::DoubleTag:
      setElementProp(mol, scope, name, index, rdvalue_cast<double>(value),
                     computed);
      break;
    case RDTypeTag::FloatTag:
      setElementProp(mol, scope, name, index, rdvalue_cast<float>(value),
                     computed);
      break;
    case RDTypeTag::BoolTag:
      setElementProp(mol, scope, name, index, rdvalue_cast<bool>(value),
                     computed);
      break;
    default:
      setElementProp<RDValue>(mol, scope, name, index, value, computed);
  }
}

template <typename Range>
void copyElementProps(Range elements, RDProperties::Scope scope,
                      RDMol &mol) {
  const auto computed = computedOnAll(elements);
  for (const auto *element : elements) {
    for (const auto &pair : element->getDict()) {
      if (pair.key == RDKit::detail::computedPropName) {
        continue;
      }
      setElementProp(mol, scope, PropToken(pair.key), element->getIdx(),
                     pair.val, computed.at(pair.key));
    }
  }
}

//! Appends a property to \c props. \c value is copied.
void addProp(Dict &props, STR_VECT &computed, const RDProperties::Property &prop,
             const RDValue &value) {
  Dict::Pair pair(prop.name().getString());
  copy_rdvalue(pair.val, value);
  props.insert(std::move(pair));
  if (prop.isComputed()) {
    computed.push_back(prop.name().getString());
  }
}

//! Appends the properties of one RDMol atom or bond to \c props.
void copyElementProps(const RDMol &mol, RDProperties::Scope scope,
                      uint32_t index, RDProps &props) {
  STR_VECT computed;
  for (auto it = mol.beginProps(true, scope, index); it != mol.endProps();
       ++it) {
    // Array values come back as copies the caller owns.
    RDValue value = it->getValueAsRDValue(index);
    addProp(props.getDict(), computed, *it, value);
    RDValue::cleanup_rdvalue(value);
  }
  if (!computed.empty()) {
    props.setProp(RDKit::detail::computedPropName, computed);
  }
}

}  // namespace

RDMol toRDMol(const ROMol &mol) {
  RDMol result;
  const uint32_t numAtoms = mol.getNumAtoms();
  const uint32_t numBonds = mol.getNumBonds();

  auto &atomData = result.getAtomDataVector();
  atomData.resize(numAtoms);
  // A copy with valence caches, made only for an atom whose implicit hydrogen
  // total is needed and whose own cache is unset.
  std::unique_ptr<RWMol> withCaches;
  for (const Atom *atom : mol.atoms()) {
    if (atom->hasQuery()) {
      throw ValueErrorException("toRDMol does not support query atoms");
    }
    if (atom->getMacroAtomInfo() != nullptr) {
      throw ValueErrorException(
          "toRDMol does not support macro atom information");
    }
    // Atom stores these fields in the same widths as AtomData.
    AtomData &data = atomData[atom->getIdx()];
    data.setAtomicNum(atom->getAtomicNum());
    if (atom->getNoImplicit()) {
      data.setNumImplicitHs(atom->getNumExplicitHs());
    } else if (atom->getNumExplicitHs() > 0) {
      // v1 computes hydrogens on top of the stored count; RDMol fixes the
      // total.
      const Atom *cached = atom;
      if (atom->needsUpdatePropertyCache()) {
        if (!withCaches) {
          withCaches = std::make_unique<RWMol>(mol);
          withCaches->updatePropertyCache(false);
        }
        cached = withCaches->getAtomWithIdx(atom->getIdx());
      }
      data.setNumImplicitHs(cached->getTotalNumHs());
    }
    data.setFormalCharge(static_cast<int8_t>(atom->getFormalCharge()));
    data.setIsotope(atom->getIsotope());
    data.setChiralTag(
        static_cast<AtomEnums::ChiralType>(atom->getChiralTag()));
    data.setHybridization(
        static_cast<AtomEnums::HybridizationType>(atom->getHybridization()));
    data.setIsAromatic(atom->getIsAromatic());
    data.setNumRadicalElectrons(atom->getNumRadicalElectrons());
    data.setFlags(atom->getFlags());
  }

  auto &bondData = result.getBondDataVector();
  bondData.resize(numBonds);
  for (const Bond *bond : mol.bonds()) {
    if (bond->hasQuery()) {
      throw ValueErrorException("toRDMol does not support query bonds");
    }
    BondData &data = bondData[bond->getIdx()];
    data.setBondType(static_cast<BondEnums::BondType>(bond->getBondType()));
    data.setBeginAtomIdx(bond->getBeginAtomIdx());
    data.setEndAtomIdx(bond->getEndAtomIdx());
    data.setBondDir(static_cast<BondEnums::BondDir>(bond->getBondDir()));
    data.setStereo(static_cast<BondEnums::BondStereo>(bond->getStereo()));
    data.setIsAromatic(bond->getIsAromatic());
    data.setIsConjugated(bond->getIsConjugated());
    if (const INT_VECT &stereoAtoms = bond->getStereoAtoms();
        stereoAtoms.size() == 2) {
      data.setStereoAtoms(stereoAtoms[0], stereoAtoms[1]);
    }
    data.setFlags(bond->getFlags());
  }

  // Each atom's bonds keep ROMol's order, which chiral tags refer to.
  auto &atomBondStarts = result.getAtomBondStartsVector();
  auto &otherAtomIndices = result.getOtherAtomIndicesVector();
  auto &bondDataIndices = result.getBondDataIndicesVector();
  atomBondStarts.assign(1, 0);
  otherAtomIndices.reserve(2 * numBonds);
  bondDataIndices.reserve(2 * numBonds);
  for (const Atom *atom : mol.atoms()) {
    for (const Bond *bond : mol.atomBonds(atom)) {
      otherAtomIndices.push_back(bond->getOtherAtomIdx(atom->getIdx()));
      bondDataIndices.push_back(bond->getIdx());
    }
    atomBondStarts.push_back(otherAtomIndices.size());
  }

  std::vector<double> positions(3 * numAtoms);
  for (auto it = mol.beginConformers(); it != mol.endConformers(); ++it) {
    const Conformer &conformer = **it;
    if (conformer.getNumAtoms() != numAtoms) {
      throw ValueErrorException(
          "toRDMol requires each conformer to have a position for every atom");
    }
    for (uint32_t atom = 0; atom < numAtoms; ++atom) {
      const RDGeom::Point3D &position = conformer.getAtomPos(atom);
      positions[3 * atom] = position.x;
      positions[3 * atom + 1] = position.y;
      positions[3 * atom + 2] = position.z;
    }
    if (!std::in_range<int32_t>(conformer.getId())) {
      throw ValueErrorException("conformer ID " +
                                std::to_string(conformer.getId()) +
                                " does not fit in an RDMol");
    }
    result.addConformer(positions.data(),
                        static_cast<int32_t>(conformer.getId()),
                        conformer.is3D());
  }

  const auto molComputed = computedNames(mol);
  for (const auto &pair : mol.getDict()) {
    if (pair.key == RDKit::detail::computedPropName ||
        pair.key == RDKit::common_properties::_StereochemDone) {
      continue;
    }
    result.addMolProp(PropToken(pair.key), pair.val,
                      molComputed.contains(pair.key));
  }
  result.setIsStereochemDone(
      mol.hasProp(RDKit::common_properties::_StereochemDone));
  copyElementProps(mol.atoms(), RDProperties::Scope::ATOM, result);
  copyElementProps(mol.bonds(), RDProperties::Scope::BOND, result);

  if (const auto &groups = mol.getStereoGroups(); !groups.empty()) {
    auto stereoGroups = std::make_unique<StereoGroups>();
    for (const StereoGroup &group : groups) {
      std::vector<uint32_t> atoms;
      std::vector<uint32_t> bonds;
      for (const Atom *atom : group.getAtoms()) {
        atoms.push_back(atom->getIdx());
      }
      for (const Bond *bond : group.getBonds()) {
        bonds.push_back(bond->getIdx());
      }
      stereoGroups->addGroup(group.getGroupType(), atoms, bonds,
                             group.getReadId());
      stereoGroups->setWriteID(stereoGroups->getNumGroups() - 1,
                               group.getWriteId());
    }
    result.setStereoGroups(std::move(stereoGroups));
  }

  for (const RDKit::SubstanceGroup &source : RDKit::getSubstanceGroups(mol)) {
    std::string type;
    source.getPropIfPresent("TYPE", type);
    SubstanceGroup dest(&result, type);
    dest.getDict() = source.getDict();
    dest.setIsValid(source.getIsValid());
    dest.setAtoms(source.getAtoms());
    dest.setParentAtoms(source.getParentAtoms());
    dest.setBonds(source.getBonds());
    dest.getBrackets() = source.getBrackets();
    for (const auto &cstate : source.getCStates()) {
      dest.getCStates().push_back({cstate.bondIdx, cstate.vector});
    }
    for (const auto &attachPoint : source.getAttachPoints()) {
      dest.getAttachPoints().push_back(
          {attachPoint.aIdx, attachPoint.lvIdx, attachPoint.id});
    }
    addSubstanceGroup(result, std::move(dest));
  }

  result.getRingInfo() = *mol.getRingInfo();

  for (const Atom *atom : mol.atoms()) {
    if (const AtomMonomerInfo *info = atom->getMonomerInfo();
        info != nullptr) {
      result.setAtomMonomerInfo(atom->getIdx(),
                                std::unique_ptr<AtomMonomerInfo>(info->copy()));
    }
  }

  // ROMol has no const accessors for its bookmarks.
  auto &source = const_cast<ROMol &>(mol);
  for (const auto &[mark, atoms] : *source.getAtomBookmarks()) {
    for (const Atom *atom : atoms) {
      result.setAtomBookmark(atom->getIdx(), mark);
    }
  }
  for (const auto &[mark, bonds] : *source.getBondBookmarks()) {
    for (const Bond *bond : bonds) {
      result.setBondBookmark(bond->getIdx(), mark);
    }
  }

  for (const Atom *atom : mol.atoms()) {
    if (!atom->needsUpdatePropertyCache()) {
      detail::ValenceCaches::copy(*atom, result.getAtom(atom->getIdx()));
    }
  }
  return result;
}

RWMol toRWMol(const RDMol &mol) {
  RWMol result;
  const uint32_t numAtoms = mol.getNumAtoms();
  const uint32_t numBonds = mol.getNumBonds();

  for (uint32_t index = 0; index < numAtoms; ++index) {
    if (mol.hasAtomQuery(index)) {
      throw ValueErrorException("toRWMol does not support query atoms");
    }
    const AtomData &data = mol.getAtom(index);
    auto atom = std::make_unique<Atom>(data.getAtomicNum());
    if (data.getImplicitHsFixed()) {
      atom->setNumExplicitHs(data.getNumImplicitHs());
      atom->setNoImplicit(true);
    }
    atom->setFormalCharge(data.getFormalCharge());
    atom->setIsotope(data.getIsotope());
    atom->setChiralTag(static_cast<Atom::ChiralType>(data.getChiralTag()));
    atom->setHybridization(
        static_cast<Atom::HybridizationType>(data.getHybridization()));
    atom->setIsAromatic(data.getIsAromatic());
    atom->setNumRadicalElectrons(data.getNumRadicalElectrons());
    atom->getFlags() = data.getFlags();
    // updateLabel would add a bookmark the RDMol does not have.
    result.addAtom(atom.release(), false, true);
  }

  for (uint32_t index = 0; index < numBonds; ++index) {
    if (mol.hasBondQuery(index)) {
      throw ValueErrorException("toRWMol does not support query bonds");
    }
    const BondData &data = mol.getBond(index);
    auto bond =
        std::make_unique<Bond>(static_cast<Bond::BondType>(data.getBondType()));
    bond->setBeginAtomIdx(data.getBeginAtomIdx());
    bond->setEndAtomIdx(data.getEndAtomIdx());
    bond->setBondDir(static_cast<Bond::BondDir>(data.getBondDir()));
    if (data.hasStereoAtoms()) {
      const atomindex_t *stereoAtoms = data.getStereoAtoms();
      bond->getStereoAtoms() = {static_cast<int>(stereoAtoms[0]),
                                static_cast<int>(stereoAtoms[1])};
    }
    bond->setStereo(static_cast<Bond::BondStereo>(data.getStereo()));
    bond->setIsAromatic(data.getIsAromatic());
    bond->setIsConjugated(data.getIsConjugated());
    bond->getFlags() = data.getFlags();
    result.addBond(bond.release(), true);
  }

  // ROMol orders each atom's bonds by index, and chiral tags refer to that
  // order, so an RDMol that orders them differently has no equivalent.
  for (uint32_t index = 0; index < numAtoms; ++index) {
    const auto [begin, end] = mol.getAtomBonds(index);
    const auto *bond = begin;
    for (const Bond *resultBond :
         result.atomBonds(result.getAtomWithIdx(index))) {
      if (bond == end || resultBond->getIdx() != *bond) {
        throw ValueErrorException(
            "toRWMol requires each atom's bonds to be in index order");
      }
      ++bond;
    }
    CHECK_INVARIANT(bond == end, "atom has bonds missing from the RWMol");
  }

  for (uint32_t index = 0; index < mol.getNumConformers(); ++index) {
    const uint32_t id = mol.getConformerId(index);
    const double *positions = mol.getConformerPositions(id);
    auto conformer = std::make_unique<Conformer>(numAtoms);
    conformer->setId(id);
    conformer->set3D(mol.is3DConformer(id));
    for (uint32_t atom = 0; atom < numAtoms; ++atom) {
      conformer->setAtomPos(
          atom, RDGeom::Point3D(positions[3 * atom], positions[3 * atom + 1],
                                positions[3 * atom + 2]));
    }
    result.addConformer(conformer.release(), false);
  }

  STR_VECT molComputed;
  for (auto it = mol.beginProps(true, RDProperties::Scope::MOL);
       it != mol.endProps(); ++it) {
    // Molecule values come back as views of the RDMol's own.
    addProp(result.getDict(), molComputed, *it, it->getValueAsRDValue());
  }
  if (mol.getIsStereochemDone()) {
    result.setProp(RDKit::common_properties::_StereochemDone, 1);
    molComputed.push_back(
        std::string(RDKit::common_properties::_StereochemDone));
  }
  if (!molComputed.empty()) {
    result.setProp(RDKit::detail::computedPropName, molComputed);
  }
  for (uint32_t index = 0; index < numAtoms; ++index) {
    copyElementProps(mol, RDProperties::Scope::ATOM, index,
                     *result.getAtomWithIdx(index));
  }
  for (uint32_t index = 0; index < numBonds; ++index) {
    copyElementProps(mol, RDProperties::Scope::BOND, index,
                     *result.getBondWithIdx(index));
  }

  if (const StereoGroups *groups = mol.getStereoGroups(); groups != nullptr) {
    std::vector<StereoGroup> stereoGroups;
    for (uint32_t group = 0; group < groups->getNumGroups(); ++group) {
      std::vector<Atom *> atoms;
      std::vector<Bond *> bonds;
      for (auto [it, end] = groups->getAtoms(group); it != end; ++it) {
        atoms.push_back(result.getAtomWithIdx(*it));
      }
      for (auto [it, end] = groups->getBonds(group); it != end; ++it) {
        bonds.push_back(result.getBondWithIdx(*it));
      }
      StereoGroup &added = stereoGroups.emplace_back(
          groups->getGroupType(group), std::move(atoms), std::move(bonds),
          groups->getReadID(group));
      added.setWriteId(groups->getWriteID(group));
    }
    result.setStereoGroups(std::move(stereoGroups));
  }

  for (const SubstanceGroup &source : mol.getSubstanceGroups()) {
    std::string type;
    source.getPropIfPresent("TYPE", type);
    RDKit::SubstanceGroup dest(&result, type);
    dest.getDict() = source.getDict();
    dest.setIsValid(source.getIsValid());
    dest.setAtoms(source.getAtoms());
    dest.setParentAtoms(source.getParentAtoms());
    dest.setBonds(source.getBonds());
    dest.getBrackets() = source.getBrackets();
    for (const auto &cstate : source.getCStates()) {
      dest.getCStates().push_back({cstate.bondIdx, cstate.vector});
    }
    for (const auto &attachPoint : source.getAttachPoints()) {
      dest.getAttachPoints().push_back(
          {attachPoint.aIdx, attachPoint.lvIdx, attachPoint.id});
    }
    RDKit::addSubstanceGroup(result, std::move(dest));
  }

  *result.getRingInfo() = mol.getRingInfo();

  for (uint32_t index = 0; index < numAtoms; ++index) {
    if (const AtomMonomerInfo *info = mol.getAtomMonomerInfo(index);
        info != nullptr) {
      result.getAtomWithIdx(index)->setMonomerInfo(info->copy());
    }
  }

  for (const auto &[mark, atoms] : mol.getAtomBookmarks()) {
    for (const int atom : atoms) {
      result.setAtomBookmark(result.getAtomWithIdx(atom), mark);
    }
  }
  for (const auto &[mark, bonds] : mol.getBondBookmarks()) {
    for (const int bond : bonds) {
      result.setBondBookmark(result.getBondWithIdx(bond), mark);
    }
  }

  for (uint32_t index = 0; index < numAtoms; ++index) {
    if (const AtomData &data = mol.getAtom(index);
        !data.needsUpdatePropertyCache()) {
      detail::ValenceCaches::copy(data, *result.getAtomWithIdx(index));
    }
  }
  return result;
}

}  // namespace RDKit::v2
