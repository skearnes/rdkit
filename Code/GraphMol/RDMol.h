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
#pragma once

#include <GraphMol/RDMolEnums.h>

#include <GraphMol/details.h>
#include <GraphMol/RDMolSubstanceGroup.h>

#include <RDGeneral/export.h>
#include <RDGeneral/types.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <GraphMol/Conformer.h>  // ConformerException
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/StereoGroup.h>  // StereoGroupType
#include <Query/Query.h>

#include <boost/container/vector.hpp>
#include <boost/dynamic_bitset.hpp>

#include <any>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

namespace RDKit::Shared {
template <class Mol>
class AtomHandle;
template <class Mol>
class BondHandle;
}  // namespace RDKit::Shared

namespace RDKit {

class MolPickler;
class RDMol;
namespace detail {
class ValenceCaches;
}

class AtomData {
  static constexpr uint8_t unsetValenceVal =
      std::numeric_limits<uint8_t>::max();

  uint8_t atomicNum = 0;
  uint8_t explicitValence = unsetValenceVal;
  // The fixed count, or the computed count's cache; always set when fixed.
  uint8_t numImplicitHs = unsetValenceVal;
  bool isAromatic = false;
  bool implicitHsFixed = false;
  int8_t formalCharge = 0;
  uint8_t chiralTag = AtomEnums::ChiralType::CHI_UNSPECIFIED;
  uint64_t d_flags = 0;
  uint8_t numRadicalElectrons = 0;
  uint8_t hybridization = AtomEnums::HybridizationType::UNSPECIFIED;
  uint16_t isotope = 0;

  friend class RDMol;
  friend class MolPickler;
  friend class detail::ValenceCaches;

 public:
  uint32_t getAtomicNum() const { return atomicNum; }
  void setAtomicNum(uint32_t num) { atomicNum = num; }
  //! Returns the number of implicit hydrogens, which are not in the graph.
  /*!
    A computed count needs a preceding call to
    RDMol::calcAtomImplicitValence or RDMol::updatePropertyCache.
  */
  uint32_t getNumImplicitHs() const {
    PRECONDITION(numImplicitHs != unsetValenceVal,
                 "getNumImplicitHs() called without preceding call to "
                 "calcImplicitValence()");
    return numImplicitHs;
  }
  //! Fixes the number of implicit hydrogens at \c num.
  void setNumImplicitHs(uint32_t num) {
    PRECONDITION(num < unsetValenceVal,
                 "setNumImplicitHs called with too large number");
    numImplicitHs = num;
    implicitHsFixed = true;
    explicitValence = unsetValenceVal;
  }
  //! Returns whether the number of implicit hydrogens is fixed rather than
  //! computed from the valence model.
  bool getImplicitHsFixed() const { return implicitHsFixed; }
  //! Fixes the number of implicit hydrogens at its current value, or makes it
  //! computed again.
  /*!
    Fixing needs the current count: a fixed count, or a computed count after
    RDMol::calcAtomImplicitValence or RDMol::updatePropertyCache.
  */
  void setImplicitHsFixed(bool fixed) {
    if (fixed == implicitHsFixed) {
      return;
    }
    if (fixed) {
      PRECONDITION(numImplicitHs != unsetValenceVal,
                   "setImplicitHsFixed(true) called without preceding call to "
                   "calcImplicitValence()");
    } else {
      numImplicitHs = unsetValenceVal;
    }
    implicitHsFixed = fixed;
    explicitValence = unsetValenceVal;
  }
  int8_t getFormalCharge() const { return formalCharge; }
  void setFormalCharge(int8_t charge) { formalCharge = charge; }

  uint32_t getIsotope() const { return isotope; }
  void setIsotope(uint32_t value) { isotope = value; }

  AtomEnums::ChiralType getChiralTag() const {
    return AtomEnums::ChiralType(chiralTag);
  }
  void setChiralTag(AtomEnums::ChiralType tag) { chiralTag = uint8_t(tag); }

  AtomEnums::HybridizationType getHybridization() const {
    return AtomEnums::HybridizationType(hybridization);
  }
  void setHybridization(AtomEnums::HybridizationType value) {
    hybridization = uint8_t(value);
  }

  bool getIsAromatic() const { return isAromatic; }
  void setIsAromatic(bool value) { isAromatic = value; }

  uint32_t getNumRadicalElectrons() const { return numRadicalElectrons; }
  void setNumRadicalElectrons(uint32_t num) { numRadicalElectrons = num; }

  bool needsUpdatePropertyCache() const {
    return explicitValence == unsetValenceVal ||
           numImplicitHs == unsetValenceVal;
  }
  //! Clears the cached valences; a fixed count of implicit hydrogens stays.
  void clearPropertyCache() {
    explicitValence = unsetValenceVal;
    if (!implicitHsFixed) {
      numImplicitHs = unsetValenceVal;
    }
  }

  double getMass() const;

  //! Flags that can be used by to store information on atoms.
  //!   These are not serialized and should be treated as temporary values.
  //!   No guarantees are made about preserving these flags across library
  //!   calls.
  void setFlags(std::uint64_t flags) { d_flags = flags; }
  std::uint64_t getFlags() const { return d_flags; }
  std::uint64_t &getFlags() { return d_flags; }
};

inline uint32_t getTwiceBondType(BondEnums::BondType type) {
  using BondEnums::BondType;
  switch (type) {
    case BondType::UNSPECIFIED:
    case BondType::IONIC:
    case BondType::ZERO:
    case BondType::OTHER:
      return 0;
    case BondType::SINGLE:
      return 2;
    case BondType::DOUBLE:
      return 4;
    case BondType::TRIPLE:
      return 6;
    case BondType::QUADRUPLE:
      return 8;
    case BondType::QUINTUPLE:
      return 10;
    case BondType::HEXTUPLE:
      return 12;
    case BondType::ONEANDAHALF:
      return 3;
    case BondType::TWOANDAHALF:
      return 5;
    case BondType::THREEANDAHALF:
      return 7;
    case BondType::FOURANDAHALF:
      return 9;
    case BondType::FIVEANDAHALF:
      return 11;
    case BondType::AROMATIC:
      return 3;
    case BondType::DATIVEONE:
      return 2;  // FIX: this should probably be different
    case BondType::DATIVE:
    case BondType::DATIVEL:
    case BondType::DATIVER:
      return 2;  // FIX: again probably wrong
    case BondType::HYDROGEN:
    case BondType::THREECENTER:
      return 0;
    default:
      UNDER_CONSTRUCTION("Bad bond type");
      return 0;
  }
}

class BondData {
  uint8_t bondType = BondEnums::BondType::UNSPECIFIED;
  uint8_t dirTag = BondEnums::BondDir::NONE;
  uint8_t stereo = BondEnums::BondStereo::STEREONONE;
  bool isAromatic = false;
  bool isConjugated = false;
  atomindex_t beginAtomIdx = atomindex_t(-1);
  atomindex_t endAtomIdx = atomindex_t(-1);
  atomindex_t stereoAtoms[2] = {atomindex_t(-1), atomindex_t(-1)};
  uint64_t d_flags = 0;

  friend class RDMol;

 public:
  BondEnums::BondType getBondType() const {
    return BondEnums::BondType(bondType);
  }
  void setBondType(BondEnums::BondType type) { bondType = uint8_t(type); }

  BondEnums::BondStereo getStereo() const {
    return BondEnums::BondStereo(stereo);
  }
  void setStereo(BondEnums::BondStereo value) {
    // PRECONDITION(value <= BondEnums::BondStereo::STEREOE || hasStereoAtoms(),
    //              "Stereo atoms should be specified before specifying
    //              CIS/TRANS " "bond stereochemistry")
    stereo = uint8_t(value);
  }

  atomindex_t getBeginAtomIdx() const { return beginAtomIdx; }
  void setBeginAtomIdx(atomindex_t atomIdx) { beginAtomIdx = atomIdx; }
  atomindex_t getEndAtomIdx() const { return endAtomIdx; }
  void setEndAtomIdx(atomindex_t atomIdx) { endAtomIdx = atomIdx; }

  atomindex_t getOtherAtomIdx(const atomindex_t thisIdx) const {
    PRECONDITION(beginAtomIdx == thisIdx || endAtomIdx == thisIdx, "bad index");
    return (beginAtomIdx == thisIdx) ? endAtomIdx : beginAtomIdx;
  }

  BondEnums::BondDir getBondDir() const { return BondEnums::BondDir(dirTag); }
  void setBondDir(BondEnums::BondDir dir) { dirTag = BondEnums::BondDir(dir); }

  bool getIsAromatic() const { return isAromatic; }
  void setIsAromatic(bool value) { isAromatic = value; }

  bool getIsConjugated() const { return isConjugated; }
  void setIsConjugated(bool value) { isConjugated = value; }

  //! Twice what a bond of this type adds to the atom's valence. A bond's query
  //! can change that: see RDMol::getTwiceBondValenceContrib.
  uint32_t getTwiceValenceContrib(const atomindex_t atomIndex) const {
    if (atomIndex != beginAtomIdx && atomIndex != endAtomIdx) {
      return 0;
    }
    using BondEnums::BondType;
    if ((bondType == BondType::DATIVE || bondType == BondType::DATIVEONE) &&
        atomIndex != endAtomIdx) {
      return 0;
    } else if (bondType == BondType::HYDROGEN) {
      return 0;
    }
    return getTwiceBondType(BondType(bondType));
  }

  //! Half of getTwiceValenceContrib.
  double getValenceContrib(const atomindex_t atomIndex) const {
    return 0.5 * getTwiceValenceContrib(atomIndex);
  }

  void clearStereoAtoms() {
    stereoAtoms[0] = atomindex_t(-1);
    stereoAtoms[1] = atomindex_t(-1);
  }
  bool hasStereoAtoms() const {
    PRECONDITION(
        (stereoAtoms[0] == atomindex_t(-1)) ==
            (stereoAtoms[1] == atomindex_t(-1)),
        "BondData::hasStereoAtoms called and only one valid stereo atom index");
    return stereoAtoms[0] != atomindex_t(-1) &&
           stereoAtoms[1] != atomindex_t(-1);
  }
  void setStereoAtoms(atomindex_t a, atomindex_t b,
                      bool checkAtomIndices = true) {
    if (checkAtomIndices) {
      PRECONDITION(a != atomindex_t(-1) && b != atomindex_t(-1),
                   "BondData::setStereoAtoms called with invalid indices");
    }
    stereoAtoms[0] = a;
    stereoAtoms[1] = b;
  }
  const atomindex_t *getStereoAtoms() const { return stereoAtoms; }

  //! Flags that can be used by to store information on bonds.
  //!   These are not serialized and should be treated as temporary values.
  //!   No guarantees are made about preserving these flags across library
  //!   calls.
  void setFlags(std::uint64_t flags) { d_flags = flags; }
  std::uint64_t getFlags() const { return d_flags; }
  std::uint64_t &getFlags() { return d_flags; }
};

struct RDKIT_GRAPHMOL_EXPORT StereoGroups {
  static constexpr uint32_t undefinedGroupId = 0;

  // 1 per group
  std::vector<StereoGroupType> stereoTypes;
  std::vector<uint32_t> readIds;
  std::vector<uint32_t> writeIds;

  // Size n_groups + 1
  std::vector<uint32_t> atomBegins = {0};
  std::vector<uint32_t> bondBegins = {0};

  // Size atomBegins[n_atoms]
  std::vector<uint32_t> atoms;
  // Size bondBegins[n_bonds]
  std::vector<uint32_t> bonds;

  //! Returns the number of stereo groups.
  uint32_t getNumGroups() const { return stereoTypes.size(); }
  //! Removes a stereo group by index.
  void removeGroup(uint32_t groupIndex);

  //! Appends a stereo group without a write ID. Throws ValueErrorException for
  //! an atom or bond given twice.
  void addGroup(StereoGroupType type, const std::vector<uint32_t> &atomIndices,
                const std::vector<uint32_t> &bondIndices,
                uint32_t readId = undefinedGroupId);
  //! Appends a copy of one of \c source's groups, IDs included.
  void addGroup(const StereoGroups &source, uint32_t groupIndex);

  StereoGroupType getGroupType(uint32_t groupIndex) const {
    URANGE_CHECK(groupIndex, stereoTypes.size());
    return stereoTypes[groupIndex];
  }

  uint32_t getReadID(uint32_t groupIndex) const {
    URANGE_CHECK(groupIndex, readIds.size());
    return readIds[groupIndex];
  }

  uint32_t getWriteID(uint32_t groupIndex) const {
    URANGE_CHECK(groupIndex, writeIds.size());
    return writeIds[groupIndex];
  }
  void setWriteID(uint32_t groupIndex, uint32_t value) {
    URANGE_CHECK(groupIndex, writeIds.size());
    writeIds[groupIndex] = value;
  }

  std::pair<uint32_t *, uint32_t *> getAtoms(uint32_t groupIndex) {
    URANGE_CHECK(groupIndex + 1, atomBegins.size());
    return {atoms.data() + atomBegins[groupIndex],
            atoms.data() + atomBegins[groupIndex + 1]};
  }
  std::pair<const uint32_t *, const uint32_t *> getAtoms(
      uint32_t groupIndex) const {
    URANGE_CHECK(groupIndex + 1, atomBegins.size());
    return {atoms.data() + atomBegins[groupIndex],
            atoms.data() + atomBegins[groupIndex + 1]};
  }
  std::pair<uint32_t *, uint32_t *> getBonds(uint32_t groupIndex) {
    URANGE_CHECK(groupIndex + 1, bondBegins.size());
    return {bonds.data() + bondBegins[groupIndex],
            bonds.data() + bondBegins[groupIndex + 1]};
  }
  std::pair<const uint32_t *, const uint32_t *> getBonds(
      uint32_t groupIndex) const {
    URANGE_CHECK(groupIndex + 1, bondBegins.size());
    return {bonds.data() + bondBegins[groupIndex],
            bonds.data() + bondBegins[groupIndex + 1]};
  }

  //! Compare two groups for equality. Does not compare read and write IDs.
  bool GroupsEq(uint32_t index1, uint32_t index2);
  //! Removes the atoms in \c atomIndices, sorted in increasing order, from
  //! all groups, renumbers the others, and removes the groups left with no
  //! atoms or bonds.
  void removeAtomsFromGroups(const std::vector<uint32_t> &atomIndices);
  //! Removes the bonds in \c bondIndices, sorted in increasing order, from
  //! all groups, renumbers the others, and removes the groups left with no
  //! atoms or bonds.
  void removeBondsFromGroups(const std::vector<uint32_t> &bondIndices);
  //! Remove any group containing the specified atom.
  void removeGroupsWithAtom(uint32_t atomIndex);
  //! Remove any group containing any of the specified atoms.
  void removeGroupsWithAtoms(const std::vector<uint32_t> &atomIndices);
  //! Remove any group containing the specified bond.
  void removeGroupsWithBond(uint32_t bondIndex);
  //! Remove any group containing any of the specified bonds.
  void removeGroupsWithBonds(const std::vector<uint32_t> &bondIndices);
  //! Populates write IDs for stereo groups that don't have them.
  void assignStereoGroupIds();
  //! Populates all write IDs from read IDs.
  void forwardStereoGroupIds();
};

struct ConformerIdAndFlags {
  uint32_t id;
  bool is3D;
};

namespace Ranges {
template <bool ISBOND, bool ISCONST>
class IndexRange;
template <bool ISBOND, bool ISCONST>
class IndirectRange;
}  // namespace Ranges

class RDKIT_GRAPHMOL_EXPORT RDMol;

namespace RDProperties {
enum class PropertyType : uint8_t {
  CHAR,    // 8 bit
  BOOL,    // 8 bit,
  INT32,   // 32 bit
  UINT32,  // 32 bit
  INT64,   // 64 bit
  UINT64,  // 64 bit
  FLOAT,   // 32 bit
  DOUBLE,  // 64 bit
  ANY      // RDValue
};

template <typename T>
struct TypeToPropertyType {
  static constexpr PropertyType family = PropertyType::ANY;
};
template <>
struct TypeToPropertyType<bool> {
  static constexpr PropertyType family = PropertyType::BOOL;
};
template <>
struct TypeToPropertyType<char> {
  static constexpr PropertyType family = PropertyType::CHAR;
};
template <>
struct TypeToPropertyType<int> {
  static constexpr PropertyType family = PropertyType::INT32;
};
template <>
struct TypeToPropertyType<unsigned int> {
  static constexpr PropertyType family = PropertyType::UINT32;
};
template <>
struct TypeToPropertyType<int64_t> {
  static constexpr PropertyType family = PropertyType::INT64;
};
template <>
struct TypeToPropertyType<uint64_t> {
  static constexpr PropertyType family = PropertyType::UINT64;
};
template <>
struct TypeToPropertyType<float> {
  static constexpr PropertyType family = PropertyType::FLOAT;
};
template <>
struct TypeToPropertyType<double> {
  static constexpr PropertyType family = PropertyType::DOUBLE;
};

inline PropertyType RDValueTagToPropertyType(
    decltype(std::declval<RDValue>().getTag()) tag) {
  switch (tag) {
    case RDTypeTag::BoolTag:
      return PropertyType::BOOL;
    case RDTypeTag::IntTag:
      return PropertyType::INT32;
    case RDTypeTag::UnsignedIntTag:
      return PropertyType::UINT32;
    case RDTypeTag::FloatTag:
      return PropertyType::FLOAT;
    case RDTypeTag::DoubleTag:
      return PropertyType::DOUBLE;
    default:
      return PropertyType::ANY;
  }
}

//! Builds an RDValue holding \c value, which the caller then owns. An RDValue
//! is copied deeply, and a C string is stored as a std::string.
template <typename T>
RDValue makeRDValue(const T &value) {
  if constexpr (std::is_same_v<T, RDValue>) {
    RDValue result;
    copy_rdvalue(result, value);
    return result;
  } else if constexpr (std::is_convertible_v<const T &, const char *>) {
    const char *text = value;
    return RDValue(std::string(text == nullptr ? "" : text));
  } else {
    return RDValue(value);
  }
}

//! Converts \c value to T as from_rdvalue does, except that a value of any
//! type reads as a string.
template <typename T>
T fromRDValue(const RDValue &value) {
  if constexpr (std::is_same_v<std::remove_cv_t<std::remove_reference_t<T>>,
                               std::string>) {
    std::string result;
    rdvalue_tostring(value, result);
    return result;
  } else {
    return from_rdvalue<T>(value);
  }
}

//! Owns an RDValue: copies are deep, and destruction releases its data.
class OwnedRDValue {
  RDValue d_value;

 public:
  OwnedRDValue() = default;
  //! Holds \c value, as makeRDValue builds it.
  template <typename T,
            typename = std::enable_if_t<!std::is_same_v<T, OwnedRDValue>>>
  explicit OwnedRDValue(const T &value) : d_value(makeRDValue(value)) {}
  OwnedRDValue(const OwnedRDValue &other)
      : d_value(makeRDValue(other.d_value)) {}
  OwnedRDValue(OwnedRDValue &&other) noexcept : d_value(other.release()) {}
  OwnedRDValue &operator=(const OwnedRDValue &other) {
    if (this != &other) {
      OwnedRDValue copy(other);
      *this = std::move(copy);
    }
    return *this;
  }
  OwnedRDValue &operator=(OwnedRDValue &&other) noexcept {
    if (this != &other) {
      RDValue::cleanup_rdvalue(d_value);
      d_value = other.release();
    }
    return *this;
  }
  ~OwnedRDValue() { RDValue::cleanup_rdvalue(d_value); }

  //! Takes over the data of \c value.
  static OwnedRDValue adopt(const RDValue &value) {
    OwnedRDValue result;
    result.d_value = value;
    return result;
  }

  const RDValue &get() const { return d_value; }

  //! Returns the value, which the caller then owns, and leaves this empty.
  RDValue release() {
    const RDValue result = d_value;
    d_value = RDValue();
    return result;
  }
};

//! The vector a PropArray keeps values of type T in. Its vector of bool holds
//! real bools, so the array can hand out a pointer to them.
template <typename T>
using PropVector =
    std::conditional_t<std::is_same_v<T, bool>, boost::container::vector<bool>,
                       std::vector<T>>;

//! Whether \c a and \c b are both the 32-bit or both the 64-bit integers, of
//! either signedness.
constexpr bool sameSizeIntegerFamilies(PropertyType a, PropertyType b) {
  const auto is32 = [](PropertyType family) {
    return family == PropertyType::INT32 || family == PropertyType::UINT32;
  };
  const auto is64 = [](PropertyType family) {
    return family == PropertyType::INT64 || family == PropertyType::UINT64;
  };
  return (is32(a) && is32(b)) || (is64(a) && is64(b));
}

//! One property's values for every atom or every bond, and which are set and
//! which are computed
class RDKIT_GRAPHMOL_EXPORT PropArray {
 public:
  //! The values, in a vector of their family's type. The alternatives follow
  //! the order of PropertyType.
  using Storage =
      std::variant<PropVector<char>, PropVector<bool>, PropVector<int32_t>,
                   PropVector<uint32_t>, PropVector<int64_t>,
                   PropVector<uint64_t>, PropVector<float>, PropVector<double>,
                   PropVector<OwnedRDValue>>;

  PropArray() = default;
  //! Makes \c size unset elements of \c family's type.
  PropArray(uint32_t size, PropertyType family);

  uint32_t size() const { return static_cast<uint32_t>(d_states.size()); }
  PropertyType family() const {
    return static_cast<PropertyType>(d_values.index());
  }
  bool isSet(uint32_t index) const { return d_states[index] != State::UNSET; }
  uint32_t numSet() const { return d_numSet; }
  //! Whether element \c index is set and marked computed.
  bool isComputed(uint32_t index) const {
    return d_states[index] == State::COMPUTED;
  }
  //! Whether any element is set and all that are set are marked computed.
  bool allComputed() const;
  //! Marks element \c index, which is set, as computed or not.
  void setComputed(uint32_t index, bool computed) {
    PRECONDITION(isSet(index), "element is not set");
    d_states[index] = computed ? State::COMPUTED : State::SET;
  }
  //! Marks the computed elements unset.
  void unsetComputed();

  //! Returns the values if they have type T, else nullptr.
  template <typename T>
  PropVector<T> *valuesIf() {
    return std::get_if<PropVector<T>>(&d_values);
  }
  //! \overload
  template <typename T>
  const PropVector<T> *valuesIf() const {
    return std::get_if<PropVector<T>>(&d_values);
  }

  //! Sets element \c index to \c value. The values become RDValues if their
  //! type cannot hold it: they take \c value's type, or the integer type of the
  //! same size and other signedness when \c value is in its range. An element
  //! that was unset is not computed.
  template <typename T>
  void setValue(uint32_t index, const T &value) {
    if (!canHold(value)) {
      convertToRDValue();
    }
    std::visit(
        [index, &value](auto &values) {
          using Stored = typename std::decay_t<decltype(values)>::value_type;
          if constexpr (std::is_same_v<Stored, OwnedRDValue>) {
            values[index] = OwnedRDValue(value);
          } else if constexpr (std::is_same_v<Stored, T> ||
                               sameSizeIntegerFamilies(
                                   TypeToPropertyType<Stored>::family,
                                   TypeToPropertyType<T>::family)) {
            values[index] = static_cast<Stored>(value);
          } else {
            // canHold rules this out.
            throw ValueErrorException("Property type mismatch");
          }
        },
        d_values);
    if (!isSet(index)) {
      d_states[index] = State::SET;
      ++d_numSet;
    }
  }

  //! Marks element \c index unset and releases an RDValue's data.
  void unset(uint32_t index);

  //! Returns a copy of element \c index as an RDValue.
  OwnedRDValue toRDValue(uint32_t index) const;

  //! Returns element \c index converted to T, as fromRDValue converts.
  template <typename T>
  T getValueAs(uint32_t index) const {
    using RawType = std::remove_cv_t<std::remove_reference_t<T>>;
    if (const auto *values = valuesIf<OwnedRDValue>()) {
      return fromRDValue<T>((*values)[index].get());
    }
    if constexpr (TypeToPropertyType<RawType>::family != PropertyType::ANY) {
      if (const auto *values = valuesIf<RawType>()) {
        return (*values)[index];
      }
    }
    return fromRDValue<T>(toRDValue(index).get());
  }

  //! Sets element \c index to element \c sourceIndex of \c source, which is
  //! set, computed mark included.
  void copyElement(uint32_t index, const PropArray &source,
                   uint32_t sourceIndex);

  //! Adds an unset element at the end.
  void appendElement();
  //! Removes the elements set in \c removed, which has one bit per element.
  void removeElements(const boost::dynamic_bitset<> &removed);
  //! Moves the element at each index in \c newOrder to that index's position
  //! in it. \c newOrder holds the index of every element once.
  void reorderElements(const std::vector<uint32_t> &newOrder);

  //! Stores the values as RDValues, if they are not already.
  void convertToRDValue();

 private:
  enum class State : uint8_t {
    UNSET,
    SET,
    COMPUTED
  };

  //! Whether the values' type holds \c value unchanged.
  template <typename T>
  bool canHold(const T &value) const {
    return std::visit(
        [&value](const auto &values) {
          using Stored = typename std::decay_t<decltype(values)>::value_type;
          if constexpr (std::is_same_v<Stored, OwnedRDValue> ||
                        std::is_same_v<Stored, T>) {
            return true;
          } else if constexpr (sameSizeIntegerFamilies(
                                   TypeToPropertyType<Stored>::family,
                                   TypeToPropertyType<T>::family)) {
            return std::in_range<Stored>(value);
          } else {
            return false;
          }
        },
        d_values);
  }

  Storage d_values;
  std::vector<State> d_states;
  uint32_t d_numSet = 0;
};

static_assert(
    std::is_same_v<std::variant_alternative_t<size_t(PropertyType::DOUBLE),
                                              PropArray::Storage>,
                   PropVector<double>>);
static_assert(std::is_same_v<std::variant_alternative_t<
                                 size_t(PropertyType::ANY), PropArray::Storage>,
                             PropVector<OwnedRDValue>>);

class RDKIT_GRAPHMOL_EXPORT PropIterator;

enum class Scope : uint8_t {
  MOL,   // Just 1 value (can be an array value)
  ATOM,  // 1 value per atom
  BOND   // 1 value per bond
};

//! A named property of a molecule, or of every atom or every bond
class RDKIT_GRAPHMOL_EXPORT Property {
  std::string d_name;
  Scope d_scope = Scope::MOL;
  //! Whether a molecule property is computed
  bool d_isComputed = false;
  //! The value of a molecule property
  OwnedRDValue d_inPlaceData;
  //! The values of an atom or bond property
  PropArray d_arrayData;

  friend class PropIterator;
  friend class RDKit::MolPickler;
  friend class RDKit::RDMol;

 public:
  static constexpr uint32_t anyIndex = uint32_t(-1);

  const std::string &name() const { return d_name; }
  Scope scope() const { return d_scope; }
  //! Whether the molecule property is computed, or element \c index of an atom
  //! or bond property, or with \c anyIndex every element that is set.
  bool isComputed(uint32_t index = anyIndex) const {
    if (d_scope == Scope::MOL) {
      return d_isComputed;
    }
    return index == anyIndex ? d_arrayData.allComputed()
                             : d_arrayData.isComputed(index);
  }

  //! Returns the family of an atom or bond property's values. A molecule
  //! property's is PropertyType::ANY.
  PropertyType getRawType() const {
    if (d_scope == Scope::MOL) {
      return PropertyType::ANY;
    }
    return d_arrayData.family();
  }

  //! Returns a copy of the value: that of element \c index, for an atom or
  //! bond property.
  OwnedRDValue getValueAsRDValue(uint32_t index = 0) const {
    if (d_scope == Scope::MOL) {
      return d_inPlaceData;
    }
    return d_arrayData.toRDValue(index);
  }
};

class RDKIT_GRAPHMOL_EXPORT PropIterator {
  std::vector<Property>::const_iterator d_current;
  std::vector<Property>::const_iterator d_end;
  bool d_includeComputed;
  Scope d_scope;
  uint32_t d_index;

  bool currentScopeIsCorrect() const {
    if (d_current->scope() != d_scope) {
      return false;
    }
    if (d_scope != Scope::MOL && d_index != anyIndexMarker &&
        !d_current->d_arrayData.isSet(d_index)) {
      return false;
    }
    return d_includeComputed || !d_current->isComputed(d_index);
  }

 public:
  static constexpr uint32_t anyIndexMarker = Property::anyIndex;

  using difference_type = size_t;
  using value_type = Property;
  using pointer = const Property *;
  using reference = const Property &;
  using iterator_category = std::forward_iterator_tag;

  PropIterator() = default;
  PropIterator(PropIterator &&) = default;
  PropIterator(const PropIterator &) = default;
  PropIterator &operator=(PropIterator &&) = default;
  PropIterator &operator=(const PropIterator &) = default;

  PropIterator(std::vector<Property>::const_iterator current,
               std::vector<Property>::const_iterator end, bool includeComputed,
               Scope scope, uint32_t index)
      : d_current(current),
        d_end(end),
        d_includeComputed(includeComputed),
        d_scope(scope),
        d_index(index) {
    // Iterate to the first matching property.
    while (d_current != d_end && !currentScopeIsCorrect()) {
      ++d_current;
    }
  }

  const Property &operator*() const {
    PRECONDITION(d_current != d_end, "PropIterator::operator* end");
    PRECONDITION(d_current->scope() == d_scope,
                 "PropIterator::operator* scope");
    PRECONDITION(d_includeComputed || !d_current->isComputed(d_index),
                 "PropIterator::operator* isComputed");
    PRECONDITION(d_scope == Scope::MOL || d_index == anyIndexMarker ||
                     (d_index < d_current->d_arrayData.size() &&
                      d_current->d_arrayData.isSet(d_index)),
                 "PropIterator::operator* index")
    return *d_current;
  }
  const Property *operator->() const { return &**this; }

  PropIterator &operator++() {
    PRECONDITION(d_current != d_end, "PropIterator::operator++ end");
    PRECONDITION(d_scope == Scope::MOL || d_index == anyIndexMarker ||
                     d_index < d_current->d_arrayData.size(),
                 "PropIterator::operator++ index");
    while (true) {
      ++d_current;
      if (d_current == d_end) {
        break;
      }
      if (currentScopeIsCorrect()) {
        break;
      }
    }
    return *this;
  }

  PropIterator operator++(int) {
    auto copy = *this;
    ++(*this);
    return copy;
  }

  bool operator==(const PropIterator &that) const {
    return d_current == that.d_current;
  }
  bool operator!=(const PropIterator &that) const { return !(*this == that); }
};
}  // namespace RDProperties

//! A molecule stored in flat arrays.
/*!
  Any number of threads may call const methods on one RDMol at once, as long
  as no thread calls a non-const method. Nothing behind a const method is
  computed lazily: caches such as the valence counts are filled only by
  non-const calls like updatePropertyCache.
*/
class RDKIT_GRAPHMOL_EXPORT RDMol {
  friend class MolPickler;

 public:
  //! An atom or bond of the molecule: the molecule and an index, with the
  //! members of Atom or Bond. Include GraphMol/RDMolAccess.h, which defines
  //! them, to use them. A handle does not keep its molecule alive, and removing
  //! atoms or bonds invalidates the handles to them and to those after them.
  using AtomHandle = Shared::AtomHandle<RDMol>;
  using ConstAtomHandle = Shared::AtomHandle<const RDMol>;
  using BondHandle = Shared::BondHandle<RDMol>;
  using ConstBondHandle = Shared::BondHandle<const RDMol>;

 private:
  std::vector<AtomData> atomData;
  std::vector<uint32_t> atomBondStarts = {0u};
  std::vector<uint32_t> otherAtomIndices;
  std::vector<uint32_t> bondDataIndices;
  std::vector<BondData> bondData;

  std::unique_ptr<StereoGroups> stereoGroups;
  RingInfo ringInfo;

  // FIXME: Sort out a more efficient representation for substance groups.
  std::vector<RDMolSubstanceGroup> substanceGroups;

  size_t numConformers = 0;
  size_t conformerAtomCapacity = 0;

  // All conformers are stored in conformerPositionData, which consists of
  // numConformers x conformerAtomCapacity x 3 doubles.
  // It's resized when adding conformers or when the number of atoms exceeds
  // conformerAtomCapacity.
  std::vector<double> conformerPositionData;

  // This is unused if all conformer IDs are equal to their index and
  // all conformers are 3D.
  std::vector<ConformerIdAndFlags> conformerIdsAndFlags;

 public:
  using QUERYATOM_QUERY = Queries::Query<int, ConstAtomHandle, true>;
  using QUERYBOND_QUERY = Queries::Query<int, ConstBondHandle, true>;

 private:
  std::vector<std::unique_ptr<QUERYATOM_QUERY>> atomQueries;
  std::vector<std::unique_ptr<QUERYBOND_QUERY>> bondQueries;

  bool isStereochemDone = false;

  //! Atom tracker for batch edits. A batch edit is in progress if non-null.
  std::unique_ptr<boost::dynamic_bitset<>> dp_delAtoms;
  //! Bond tracker for batch edits. A batch edit is in progress if non-null.
  std::unique_ptr<boost::dynamic_bitset<>> dp_delBonds;

  std::vector<RDProperties::Property> properties;

  //! Map of bookmarks to atom indices associated with that bookmark
  std::unordered_map<int, std::vector<int>> atomBookmarks;
  //! Map of bookmarks to bond indices associated with that bookmark
  std::unordered_map<int, std::vector<int>> bondBookmarks;

  std::unordered_map<int, std::unique_ptr<AtomMonomerInfo>> monomerInfo;

 public:
  using ADJ_ITER_PAIR = std::pair<const uint32_t *, const uint32_t *>;

  RDMol();
  explicit RDMol(const RDMol &other);
  RDMol(const RDMol &other, bool quickCopy, int confId = -1);
  RDMol &operator=(const RDMol &other);
  RDMol(RDMol &&other) noexcept;
  RDMol &operator=(RDMol &&other) noexcept;

  ~RDMol();
  void clear();

  // Returns the number of explicit atoms
  uint32_t getNumAtoms() const { return uint32_t(atomData.size()); }
  uint32_t getNumAtoms(bool onlyExplicit) const {
    const uint32_t numAtoms = uint32_t(atomData.size());
    uint32_t res = numAtoms;
    if (!onlyExplicit) {
      for (uint32_t atom = 0; atom < numAtoms; ++atom) {
        res += getAtomNumHs(atom, AtomEnums::NeighborType::IMPLICIT);
      }
    }
    return res;
  }
  uint32_t getNumHeavyAtoms() const {
    const uint32_t numAtoms = uint32_t(atomData.size());
    uint32_t res = 0;
    for (uint32_t i = 0; i != numAtoms; ++i) {
      if (atomData[i].getAtomicNum() > 1) {
        ++res;
      }
    }
    return res;
  };

  const AtomData &getAtom(uint32_t atomIndex) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    return atomData[atomIndex];
  }
  AtomData &getAtom(uint32_t atomIndex) {
    URANGE_CHECK(atomIndex, getNumAtoms());
    return atomData[atomIndex];
  }
  const BondData &getBond(uint32_t bondIndex) const {
    URANGE_CHECK(bondIndex, getNumBonds());
    return bondData[bondIndex];
  }
  BondData &getBond(uint32_t bondIndex) {
    URANGE_CHECK(bondIndex, getNumBonds());
    return bondData[bondIndex];
  }

  //! Returns the number of hydrogens on an atom: hydrogen atoms bonded to it
  //! (\c EXPLICIT), its implicit hydrogens (\c IMPLICIT), or both.
  /*!
    Implicit hydrogens that are computed need a preceding call to
    updatePropertyCache or calcAtomImplicitValence, except on an atom with a
    query, which has none until then.
  */
  uint32_t getAtomNumHs(uint32_t atomIndex,
                        AtomEnums::NeighborType which) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    uint32_t res = 0;
    if (which != AtomEnums::NeighborType::EXPLICIT) {
      res += countImplicitHs(atomIndex);
    }
    if (which != AtomEnums::NeighborType::IMPLICIT) {
      for (uint32_t pos = atomBondStarts[atomIndex];
           pos < atomBondStarts[atomIndex + 1]; ++pos) {
        if (atomData[otherAtomIndices[pos]].getAtomicNum() == 1) {
          ++res;
        }
      }
    }
    return res;
  }
  //! Returns an atom's degree: its neighbors in the graph (\c EXPLICIT), its
  //! implicit hydrogens (\c IMPLICIT), or both. Counts implicit hydrogens as
  //! getAtomNumHs does.
  uint32_t getAtomDegree(uint32_t atomIndex,
                         AtomEnums::NeighborType which) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    uint32_t res = 0;
    if (which != AtomEnums::NeighborType::EXPLICIT) {
      res += countImplicitHs(atomIndex);
    }
    if (which != AtomEnums::NeighborType::IMPLICIT) {
      res += atomBondStarts[atomIndex + 1] - atomBondStarts[atomIndex];
    }
    return res;
  }
  //! Returns an atom's valence: from its bonds (\c EXPLICIT), from its
  //! implicit hydrogens (\c IMPLICIT), or both.
  /*!
    Needs a preceding call to updatePropertyCache, or to calcAtomExplicitValence
    and calcAtomImplicitValence, for the parts it includes.
  */
  uint32_t getAtomValence(uint32_t atomIndex,
                          AtomEnums::NeighborType which) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    const AtomData &atom = atomData[atomIndex];
    uint32_t res = 0;
    if (which != AtomEnums::NeighborType::EXPLICIT) {
      res += atom.getNumImplicitHs();
    }
    if (which != AtomEnums::NeighborType::IMPLICIT) {
      PRECONDITION(atom.explicitValence != AtomData::unsetValenceVal,
                   "getAtomValence() called without preceding call to "
                   "calcAtomExplicitValence()");
      res += atom.explicitValence;
    }
    return res;
  }
  uint32_t getNumBonds(bool onlyHeavy = true) const {
    // By default return the bonds that connect only the heavy atoms
    // hydrogen connecting bonds are ignores
    uint32_t numBonds = uint32_t(bondData.size());
    if (!onlyHeavy) {
      // If we need hydrogen connecting bonds add them up
      for (uint32_t atom = 0, numAtoms = getNumAtoms(); atom < numAtoms;
           ++atom) {
        numBonds += getAtomNumHs(atom, AtomEnums::NeighborType::IMPLICIT);
      }
    }
    return numBonds;
  }

  bool isAromaticAtom(atomindex_t atomIndex) const {
    PRECONDITION(atomIndex < getNumAtoms(),
                 "RDMol::isAromaticAtom called with out of bounds atomIndex");
    const AtomData &atom = atomData[atomIndex];
    if (atom.getIsAromatic()) {
      return true;
    }
    uint32_t atomBegin = atomBondStarts[atomIndex];
    const uint32_t atomEnd = atomBondStarts[atomIndex + 1];
    for (; atomBegin < atomEnd; ++atomBegin) {
      const BondData &bond = bondData[bondDataIndices[atomBegin]];
      if (bond.getIsAromatic() ||
          bond.getBondType() == BondEnums::BondType::AROMATIC) {
        return true;
      }
    }

    return false;
  }

  // These bond stereo atoms functions are on RDMol instead of BondData so that
  // they can check the atom indices against the molecule.

  void clearBondStereoAtoms(uint32_t bondIndex) {
    URANGE_CHECK(bondIndex, getNumBonds());
    bondData[bondIndex].clearStereoAtoms();
  }
  bool hasBondStereoAtoms(uint32_t bondIndex) const {
    URANGE_CHECK(bondIndex, getNumBonds());
    return bondData[bondIndex].hasStereoAtoms();
  }
  void setBondStereoAtoms(uint32_t bondIndex, atomindex_t a, atomindex_t b,
                          bool checkAtomIndices = true) {
    URANGE_CHECK(bondIndex, getNumBonds());
    if (checkAtomIndices) {
      URANGE_CHECK(a, getNumAtoms());
      URANGE_CHECK(b, getNumAtoms());
    }
    bondData[bondIndex].setStereoAtoms(a, b, checkAtomIndices);
  }
  const atomindex_t *getBondStereoAtoms(uint32_t bondIndex) const {
    URANGE_CHECK(bondIndex, getNumBonds());
    return bondData[bondIndex].getStereoAtoms();
  }

  uint32_t calcAtomExplicitValence(atomindex_t atomIndex, bool strict);
  uint32_t calcAtomImplicitValence(atomindex_t atomIndex, bool strict);

  bool hasAtomValenceViolation(atomindex_t atomIndex) const;

  //! inverts the atom's \c chiralTag, returns whether or not a change was made
  bool invertAtomChirality(atomindex_t atomIndex);

  ADJ_ITER_PAIR getAtomNeighbors(atomindex_t atomIndex) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    uint32_t atomBegin = atomBondStarts[atomIndex];
    uint32_t atomEnd = atomBondStarts[atomIndex + 1];
    return ADJ_ITER_PAIR(otherAtomIndices.data() + atomBegin,
                         otherAtomIndices.data() + atomEnd);
  }
  ADJ_ITER_PAIR getAtomBonds(atomindex_t atomIndex) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    uint32_t atomBegin = atomBondStarts[atomIndex];
    uint32_t atomEnd = atomBondStarts[atomIndex + 1];
    return ADJ_ITER_PAIR(bondDataIndices.data() + atomBegin,
                         bondDataIndices.data() + atomEnd);
  }
  uint32_t getBondIndexBetweenAtoms(atomindex_t atom0,
                                    atomindex_t atom1) const {
    URANGE_CHECK(atom0, getNumAtoms());
    URANGE_CHECK(atom1, getNumAtoms());
    uint32_t atomBegin = atomBondStarts[atom0];
    const uint32_t atomEnd = atomBondStarts[atom0 + 1];
    for (; atomBegin < atomEnd; ++atomBegin) {
      uint32_t otherAtomIndex = otherAtomIndices[atomBegin];
      if (otherAtomIndex == atom1) {
        return bondDataIndices[atomBegin];
      }
    }
    return std::numeric_limits<std::uint32_t>::max();
  }
  const uint32_t *getAtomBondStarts() const { return atomBondStarts.data(); }
  const uint32_t *getOtherAtomIndices() const {
    return otherAtomIndices.data();
  }
  const uint32_t *getBondDataIndices() const { return bondDataIndices.data(); }

  // For RDKit use only
  std::vector<AtomData> &getAtomDataVector() { return atomData; }
  const std::vector<AtomData> &getAtomDataVector() const { return atomData; }
  // For RDKit use only
  std::vector<BondData> &getBondDataVector() { return bondData; }
  const std::vector<BondData> &getBondDataVector() const { return bondData; }
  // For RDKit use only
  std::vector<uint32_t> &getAtomBondStartsVector() { return atomBondStarts; }
  const std::vector<uint32_t> &getAtomBondStartsVector() const {
    return atomBondStarts;
  }
  // For RDKit use only
  std::vector<uint32_t> &getOtherAtomIndicesVector() {
    return otherAtomIndices;
  }
  const std::vector<uint32_t> &getOtherAtomIndicesVector() const {
    return otherAtomIndices;
  }
  // For RDKit use only
  std::vector<uint32_t> &getBondDataIndicesVector() { return bondDataIndices; }
  const std::vector<uint32_t> &getBondDataIndicesVector() const {
    return bondDataIndices;
  }

  // Property names are views, such as RDKit::common_properties' names. Calls
  // that take an atom or bond index throw IndexErrorException
  // when it is out of range.

  bool hasProp(std::string_view name) const;
  bool hasAtomProp(std::string_view name, uint32_t index) const;
  bool hasBondProp(std::string_view name, uint32_t index) const;

  std::vector<std::string> getPropList(
      bool includePrivate = true, bool includeComputed = true,
      RDProperties::Scope scope = RDProperties::Scope::MOL,
      uint32_t index = RDProperties::PropIterator::anyIndexMarker) const;

  RDProperties::PropIterator beginProps(
      bool includeComputed = true,
      RDProperties::Scope scope = RDProperties::Scope::MOL,
      uint32_t index = RDProperties::PropIterator::anyIndexMarker) const {
    if (scope != RDProperties::Scope::MOL &&
        index != RDProperties::PropIterator::anyIndexMarker) {
      checkElementIndex(scope, index);
    }
    return RDProperties::PropIterator(properties.cbegin(), properties.cend(),
                                      includeComputed, scope, index);
  }
  RDProperties::PropIterator endProps() const {
    return RDProperties::PropIterator(
        properties.cend(), properties.cend(), true, RDProperties::Scope::MOL,
        RDProperties::PropIterator::anyIndexMarker);
  }

  //! Returns molecule property \c name, or throws KeyErrorException.
  template <typename T>
  T getMolProp(std::string_view name) const {
    const RDProperties::Property *prop =
        findProp(name, RDProperties::Scope::MOL);
    if (prop == nullptr) {
      throw KeyErrorException(std::string(name));
    }
    return RDProperties::fromRDValue<T>(prop->d_inPlaceData.get());
  }

  //! Returns atom \c index's property \c name, or throws KeyErrorException.
  template <typename T>
  T getAtomProp(std::string_view name, uint32_t index) const {
    return getElementProp<T>(name, RDProperties::Scope::ATOM, index);
  }

  //! Returns bond \c index's property \c name, or throws KeyErrorException.
  template <typename T>
  T getBondProp(std::string_view name, uint32_t index) const {
    return getElementProp<T>(name, RDProperties::Scope::BOND, index);
  }

  //! Sets \c res to molecule property \c name and returns true, or returns
  //! false if there is none.
  template <typename T>
  bool getMolPropIfPresent(std::string_view name, T &res) const {
    const RDProperties::Property *prop =
        findProp(name, RDProperties::Scope::MOL);
    if (prop == nullptr) {
      return false;
    }
    res = RDProperties::fromRDValue<T>(prop->d_inPlaceData.get());
    return true;
  }

  //! Sets \c res to atom \c index's property \c name and returns true, or
  //! returns false if it has none.
  template <typename T>
  bool getAtomPropIfPresent(std::string_view name, uint32_t index,
                            T &res) const {
    return getElementPropIfPresent<T>(name, RDProperties::Scope::ATOM, index,
                                      res);
  }

  //! Sets \c res to bond \c index's property \c name and returns true, or
  //! returns false if it has none.
  template <typename T>
  bool getBondPropIfPresent(std::string_view name, uint32_t index,
                            T &res) const {
    return getElementPropIfPresent<T>(name, RDProperties::Scope::BOND, index,
                                      res);
  }

  //! Returns the values of atom property \c name, one per atom, or nullptr
  //! unless every atom has one and they are a scalar type T. Use
  //! getAtomPropIfPresent for other types.
  template <typename T>
  T *getAtomPropArrayIfPresent(std::string_view name) {
    return propArrayIfPresent<T>(*this, name, RDProperties::Scope::ATOM);
  }
  //! \overload
  template <typename T>
  const T *getAtomPropArrayIfPresent(std::string_view name) const {
    return propArrayIfPresent<T>(*this, name, RDProperties::Scope::ATOM);
  }

  //! Returns the values of bond property \c name, one per bond, or nullptr
  //! unless every bond has one and they are a scalar type T. Use
  //! getBondPropIfPresent for other types.
  template <typename T>
  T *getBondPropArrayIfPresent(std::string_view name) {
    return propArrayIfPresent<T>(*this, name, RDProperties::Scope::BOND);
  }
  //! \overload
  template <typename T>
  const T *getBondPropArrayIfPresent(std::string_view name) const {
    return propArrayIfPresent<T>(*this, name, RDProperties::Scope::BOND);
  }

  //! Sets molecule property \c name to \c value, replacing any it had. As in
  //! ROMol, a property set as computed stays computed until it is cleared.
  template <typename T>
  void addMolProp(std::string_view name, const T &value,
                  bool computed = false) {
    RDProperties::Property *prop = findProp(name, RDProperties::Scope::MOL);
    if (prop == nullptr) {
      prop = &addEmptyProp(name, RDProperties::Scope::MOL,
                           RDProperties::PropertyType::ANY);
    }
    prop->d_inPlaceData = RDProperties::OwnedRDValue(value);
    prop->d_isComputed = computed || prop->d_isComputed;
  }

  //! Alias of addMolProp
  template <typename T>
  void setMolProp(std::string_view name, const T &value,
                  bool computed = false) {
    addMolProp(name, value, computed);
  }

  //! Gives every atom property \c name: atoms that have it keep their values
  //! and the rest get \c defaultValue. A property of another type than T is
  //! replaced. Returns the values if T is a scalar type, else nullptr.
  template <typename T>
  T *addAtomProp(std::string_view name, T defaultValue, bool computed = false) {
    addPerElementProp(name, RDProperties::Scope::ATOM, defaultValue, computed);
    return getAtomPropArrayIfPresent<T>(name);
  }

  //! Gives every bond property \c name: bonds that have it keep their values
  //! and the rest get \c defaultValue. A property of another type than T is
  //! replaced. Returns the values if T is a scalar type, else nullptr.
  template <typename T>
  T *addBondProp(std::string_view name, T defaultValue, bool computed = false) {
    addPerElementProp(name, RDProperties::Scope::BOND, defaultValue, computed);
    return getBondPropArrayIfPresent<T>(name);
  }

  //! Sets atom \c index's property \c name, whatever type the property's other
  //! values have. As in ROMol, a value set as computed stays computed until it
  //! is cleared.
  /*!
    A property whose values have different types keeps them as RDValues, for
    which getAtomPropArrayIfPresent returns nullptr.
  */
  template <typename T>
  void setSingleAtomProp(std::string_view name, const std::uint32_t index,
                         const T &value, bool computed = false) {
    setSingleProp(name, RDProperties::Scope::ATOM, index, value, computed);
  }

  //! Sets bond \c index's property \c name, as setSingleAtomProp does.
  template <typename T>
  void setSingleBondProp(std::string_view name, const std::uint32_t index,
                         const T &value, bool computed = false) {
    setSingleProp(name, RDProperties::Scope::BOND, index, value, computed);
  }

  //! Clears molecule property \c name if present
  void clearMolPropIfPresent(std::string_view name) {
    clearPropIfPresent(name, RDProperties::Scope::MOL);
  }
  //! Clears atom property \c name from every atom, if present
  void clearAtomPropIfPresent(std::string_view name) {
    clearPropIfPresent(name, RDProperties::Scope::ATOM);
  }
  //! Clears bond property \c name from every bond, if present
  void clearBondPropIfPresent(std::string_view name) {
    clearPropIfPresent(name, RDProperties::Scope::BOND);
  }

  //! Clears atom \c atomIndex's property \c name, if present
  void clearSingleAtomProp(std::string_view name,
                           const std::uint32_t atomIndex) {
    clearSingleProp(name, RDProperties::Scope::ATOM, atomIndex);
  }
  //! Clears bond \c bondIndex's property \c name, if present
  void clearSingleBondProp(std::string_view name,
                           const std::uint32_t bondIndex) {
    clearSingleProp(name, RDProperties::Scope::BOND, bondIndex);
  }

  //! Clears atom \c atomIndex's properties, or only its computed ones
  void clearSingleAtomAllProps(const std::uint32_t atomIndex,
                               const bool onlyComputed = false) {
    clearSingleElementAllProps(RDProperties::Scope::ATOM, atomIndex,
                               onlyComputed);
  }
  //! Gives a bond the properties of a bond of \c other, which may be this
  //! molecule. The bond keeps its others only with \c preserveExisting.
  void updateBondProps(uint32_t bondIndex, const RDMol &other,
                       uint32_t otherIndex, bool preserveExisting = false);
  //! Clears bond \c bondIndex's properties, or only its computed ones
  void clearSingleBondAllProps(const std::uint32_t bondIndex,
                               const bool onlyComputed = false) {
    clearSingleElementAllProps(RDProperties::Scope::BOND, bondIndex,
                               onlyComputed);
  }

  //! Clear all mol, atom, and bond properties.
  void clearProps();

  //! Associates an atom index with a bookmark
  void setAtomBookmark(int atomIdx, int mark);
  //! Associates an atom index with a bookmark, removing any previous bookmark
  //! with the same mark
  void replaceAtomBookmark(int atomIdx, int mark);
  //! Returns a vector of atom indices associated with a bookmark
  std::vector<int> getAllAtomsWithBookmarks(int mark) const;
  //! Returns the first atom index associated with a bookmark. This will be the
  //! first atom bookmarked with the given mark.
  int getAtomWithBookmark(int mark) const;
  //! Removes a bookmark.
  void clearAtomBookmark(int mark);
  //! Removes a bookmark from a specific atom, and the bookmark once no atom
  //! has it.
  void clearAtomBookmark(int atomIdx, int mark);
  //! Removes all atom bookmarks.
  void clearAllAtomBookmarks();
  //! Returns whether a bookmark exists.
  bool hasAtomBookmark(int mark) const;

  //! Associates a bond index with a bookmark
  void setBondBookmark(int bondIdx, int mark);
  //! Returns a vector of Bond indices associated with a bookmark
  std::vector<int> getAllBondsWithBookmarks(int mark) const;
  //! Returns the first bond index associated with a bookmark. This will be the
  //! first bond bookmarked with the given mark.
  int getBondWithBookmark(int mark) const;
  //! Removes a bookmark.
  void clearBondBookmark(int mark);
  //! Removes a bookmark from a specific bond, and the bookmark once no bond
  //! has it.
  void clearBondBookmark(int bondIdx, int mark);
  //! Removes all bond bookmarks.
  void clearAllBondBookmarks();
  //! Returns whether a bookmark exists.
  bool hasBondBookmark(int mark) const;

  //! Returns the atom indices associated with each bookmark.
  const std::unordered_map<int, std::vector<int>> &getAtomBookmarks() const {
    return atomBookmarks;
  }
  //! Returns the bond indices associated with each bookmark.
  const std::unordered_map<int, std::vector<int>> &getBondBookmarks() const {
    return bondBookmarks;
  }

  const StereoGroups *getStereoGroups() const { return stereoGroups.get(); }
  StereoGroups *getStereoGroups() { return stereoGroups.get(); }
  //! Replaces the stereo groups. Several absolute groups become one at the end,
  //! and the call throws ValueErrorException if they share atoms or bonds.
  void setStereoGroups(std::unique_ptr<StereoGroups> &&groups);

  std::vector<RDMolSubstanceGroup> &getSubstanceGroups() {
    return substanceGroups;
  }
  const std::vector<RDMolSubstanceGroup> &getSubstanceGroups() const {
    return substanceGroups;
  }

  bool getIsStereochemDone() const { return isStereochemDone; }
  void setIsStereochemDone(bool value) { isStereochemDone = value; }

  //! \name Properties
  //! @{

  //! Clears the computed properties and whether stereochemistry was
  //! perceived, which ROMol keeps as a computed property, and the ring
  //! information if \c includeRings.
  void clearComputedProps(bool includeRings = true);
  //! calculates any of our lazy \c properties
  /*!
    <b>Notes:</b>
       - this calls \c updatePropertyCache() on each of our Atoms and Bonds
  */
  void updatePropertyCache(bool strict = true);

  void updateAtomPropertyCache(atomindex_t atomIndex, bool strict = true) {
    calcAtomExplicitValence(atomIndex, strict);
    calcAtomImplicitValence(atomIndex, strict);
  }
  bool needsUpdatePropertyCache() const;
  void clearPropertyCache();
  //! Returns whether any atom or bond has a query.
  bool hasQuery() const;

  //! @}

  int getAtomMapNum(uint32_t atomIndex) const {
    int mapNum = 0;
    getAtomPropIfPresent(common_properties::molAtomMapNumber, atomIndex,
                         mapNum);
    return mapNum;
  }

  const QUERYATOM_QUERY *getAtomQuery(uint32_t atomIndex) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    PRECONDITION(atomQueries.size() == 0 || atomQueries.size() == getNumAtoms(),
                 "atomQueries invalid size");
    return (atomQueries.size() == 0) ? nullptr : atomQueries[atomIndex].get();
  }
  QUERYATOM_QUERY *getAtomQuery(uint32_t atomIndex) {
    URANGE_CHECK(atomIndex, getNumAtoms());
    PRECONDITION(atomQueries.size() == 0 || atomQueries.size() == getNumAtoms(),
                 "atomQueries invalid size");
    return (atomQueries.size() == 0) ? nullptr : atomQueries[atomIndex].get();
  }
  const QUERYBOND_QUERY *getBondQuery(uint32_t bondIndex) const {
    URANGE_CHECK(bondIndex, getNumBonds());
    PRECONDITION(bondQueries.size() == 0 || bondQueries.size() == getNumBonds(),
                 "bondQueries invalid size");
    return (bondQueries.size() == 0) ? nullptr : bondQueries[bondIndex].get();
  }
  QUERYBOND_QUERY *getBondQuery(uint32_t bondIndex) {
    URANGE_CHECK(bondIndex, getNumBonds());
    PRECONDITION(bondQueries.size() == 0 || bondQueries.size() == getNumBonds(),
                 "bondQueries invalid size");
    return (bondQueries.size() == 0) ? nullptr : bondQueries[bondIndex].get();
  }
  bool hasAtomQuery(uint32_t atomIndex) const {
    return getAtomQuery(atomIndex) != nullptr;
  }
  bool hasBondQuery(uint32_t bondIndex) const {
    return getBondQuery(bondIndex) != nullptr;
  }
  //! Returns twice what the bond adds to the atom's valence. A bond whose query
  //! allows for other bond types adds nothing, as in v1.
  uint32_t getTwiceBondValenceContrib(uint32_t bondIndex,
                                      atomindex_t atomIndex) const;

  //! Returns the atom's monomer info, or nullptr if it has none.
  const AtomMonomerInfo *getAtomMonomerInfo(atomindex_t atomIndex) const {
    URANGE_CHECK(atomIndex, getNumAtoms());
    auto it = monomerInfo.find(atomIndex);
    return (it == monomerInfo.end()) ? nullptr : it->second.get();
  }
  //! \overload
  AtomMonomerInfo *getAtomMonomerInfo(atomindex_t atomIndex) {
    URANGE_CHECK(atomIndex, getNumAtoms());
    auto it = monomerInfo.find(atomIndex);
    return (it == monomerInfo.end()) ? nullptr : it->second.get();
  }
  //! Sets the atom's monomer info; a null info clears it.
  void setAtomMonomerInfo(atomindex_t atomIndex,
                          std::unique_ptr<AtomMonomerInfo> info) {
    URANGE_CHECK(atomIndex, getNumAtoms());
    if (info == nullptr) {
      monomerInfo.erase(atomIndex);
    } else {
      monomerInfo[atomIndex] = std::move(info);
    }
  }

  //! Add a new atom to the molecule.
  AtomData &addAtom();
  //! Adds a copy of an atom, with its properties, query, and monomer info, and
  //! returns the new atom's index. \c other may be this molecule.
  atomindex_t addAtom(const RDMol &other, atomindex_t atomIndex);
  //! Replaces an atom's fields, properties, query, and monomer info with those
  //! of an atom of \c other, which may be this molecule.
  /*!
    The atom keeps its index, bonds, coordinates, and membership in groups.
    With \c preserveProps it also keeps the properties that the other atom does
    not have.
  */
  void replaceAtom(atomindex_t atomIndex, const RDMol &other,
                   atomindex_t otherIndex, bool preserveProps = false);
  //! Replaces a bond's fields, properties, and query with those of a bond of
  //! \c other, which may be this molecule.
  /*!
    The bond keeps its index and the atoms it joins. It takes the other bond's
    stereo atoms only if they are neighbors of its own atoms here, and becomes
    STEREONONE if it needs stereo atoms and has none. A higher bond order takes
    hydrogens from atoms with a fixed count of them, as far as they have any.
    With \c preserveProps it also keeps the properties that the other bond does
    not have. Without \c keepSubstanceGroups the substance groups that refer to
    the bond are removed.
  */
  void replaceBond(uint32_t bondIndex, const RDMol &other, uint32_t otherIndex,
                   bool preserveProps = false, bool keepSubstanceGroups = true);
  //! Adds copies of the atoms, bonds, stereo groups, and substance groups of
  //! \c other, which may be this molecule.
  /*!
    Absolute stereo groups merge into one, and the added groups have no write
    ID. If this molecule has no conformers it takes other's, with its earlier
    atoms at the origin. If both have the same number, the added atoms take
    their positions in order; otherwise they are at the origin. The properties
    of \c other itself are not copied.
  */
  void insertMol(const RDMol &other);
  //! Renumbers the atoms. MolOps::renumberAtoms returns a renumbered copy.
  /*!
    Everything that refers to atoms by index is updated, and the molecule's own
    computed properties are cleared. Bonds keep their indices.

    \param newOrder the current index of the atom to go at each new index.
      Throws ValueErrorException unless it holds each index once.
  */
  void renumberAtoms(const std::vector<unsigned int> &newOrder);
  //! Add a new bond to the molecule between the atoms with the given indices.
  //! If updateAromaticity is true, the atoms will be marked as aromatic if the
  //! bond is aromatic.
  BondData &addBond(uint32_t beginAtomIdx, uint32_t endAtomIdx,
                    BondEnums::BondType bondType,
                    bool updateAromaticity = true);
  //! Removes atom \c atomIndex and its bonds, then clears computed
  //! properties if \c clearProps. In a batch edit, marks the atom for
  //! removal.
  void removeAtom(atomindex_t atomIndex, bool clearProps = true);
  //! Removes bond \c bondIndex, if there is one. In a batch edit, marks the
  //! bond for removal.
  void removeBond(uint32_t bondIndex);

  //! Begin batch edit. All changes will be made upon commit.
  void beginBatchEdit();
  //! Removes the marked atoms, their bonds, and the marked bonds, then clears
  //! computed properties if anything was removed.
  void commitBatchEdit();
  //! Rollback batch edit to discard changes.
  void rollbackBatchEdit();
  //! Whether a batch edit is in progress.
  bool isInBatchEdit() const { return dp_delAtoms != nullptr; }

  //! Returns the number of conformers.
  uint32_t getNumConformers() const;
  //! Returns the ID of the conformer at the given index.
  uint32_t getConformerId(uint32_t index) const {
    URANGE_CHECK(index, getNumConformers());
    return conformerIdsAndFlags.empty() ? index
                                        : conformerIdsAndFlags[index].id;
  }
  //! Return the coordinates of the conformer with the given ID.
  const double *getConformerPositions(int32_t id = -1) const;
  //! Return the coordinates of the conformer with the given ID.
  double *getConformerPositions(int32_t id = -1);
  //! Returns the number of atoms each conformer's block of positions holds.
  /*!
    At least getNumAtoms() once the molecule has conformers. Consecutive
    conformers' positions start 3 * getConformerAtomCapacity() doubles apart.
  */
  size_t getConformerAtomCapacity() const { return conformerAtomCapacity; }
  //! Return whether the conformer with the given ID is 3D.
  bool is3DConformer(uint32_t id) const;
  //! Returns the index of the first conformer with ID \c id, or 0 if \c id is
  //! negative. Throws ConformerException if there is no such conformer.
  uint32_t findConformerIndex(int32_t id) const;
  //! Returns the coordinates of the conformer at the given index, which reaches
  //! every conformer even if several share an ID.
  const double *getConformerPositionsByIndex(uint32_t index) const;
  //! \overload
  double *getConformerPositionsByIndex(uint32_t index);
  //! Returns whether the conformer at the given index is 3D.
  bool is3DConformerByIndex(uint32_t index) const;
  //! Sets the ID of the conformer at the given index. Other conformers may have
  //! the same ID. Throws ValueErrorException if it does not fit in an int32_t.
  void setConformerId(uint32_t index, uint32_t id);
  //! Sets whether the conformer at the given index is 3D.
  void setConformerIs3D(uint32_t index, bool is3D);
  //! Remove all conformers.
  void clearConformers();
  //! Removes the first conformer with ID \c id, if there is one, keeping the
  //! others in order.
  void removeConformer(uint32_t id);
  //! Adds a conformer and returns its ID, assigning one if \c id < 0. The
  //! positions may be those of one of this molecule's conformers.
  uint32_t addConformer(const double *positions, int32_t id = -1,
                        bool is3D = true);
  //! Adds an unset conformer and returns its ID and positions, assigning an
  //! ID if \c id < 0.
  std::pair<uint32_t, double *> addConformer(int32_t id = -1, bool is3D = true);
  //! Allocates memory for n conformers. Helpful for performance when adding
  //! many conformers or atoms.
  void allocateConformers(size_t newNumConformers) {
    allocateConformers(newNumConformers, getNumAtoms());
  }
  //! \overload
  void allocateConformers(size_t newNumConformers, size_t newNumAtoms);

  const RingInfo &getRingInfo() const { return ringInfo; }
  RingInfo &getRingInfo() { return ringInfo; }

  void setAtomQuery(atomindex_t atomIndex,
                    std::unique_ptr<QUERYATOM_QUERY> query);
  void setBondQuery(uint32_t bondIndex, std::unique_ptr<QUERYBOND_QUERY> query);

  // Handles of the atoms and bonds, for range-based for loops.
  Ranges::IndexRange<false, false> atoms();
  Ranges::IndexRange<false, true> atoms() const;
  Ranges::IndexRange<true, false> bonds();
  Ranges::IndexRange<true, true> bonds() const;
  Ranges::IndirectRange<false, false> atomNeighbors(atomindex_t atomIndex);
  Ranges::IndirectRange<false, true> atomNeighbors(atomindex_t atomIndex) const;
  Ranges::IndirectRange<true, false> atomBonds(atomindex_t atomIndex);
  Ranges::IndirectRange<true, true> atomBonds(atomindex_t atomIndex) const;

 private:
  //! Returns an atom's implicit hydrogens, as getAtomNumHs counts them.
  uint32_t countImplicitHs(uint32_t atomIndex) const {
    const AtomData &atom = atomData[atomIndex];
    if (atom.numImplicitHs == AtomData::unsetValenceVal &&
        hasAtomQuery(atomIndex)) {
      return 0;
    }
    return atom.getNumImplicitHs();
  }

  //! Removes the atoms set in \c atoms, their bonds, and the bonds set in
  //! \c bonds, then clears computed properties if \c clearComputed and
  //! anything was removed.
  void removeAtomsAndBonds(const boost::dynamic_bitset<> &atoms,
                           boost::dynamic_bitset<> bonds, bool clearComputed);
  //! Removes the bonds set in \c removed.
  void batchRemoveBonds(const boost::dynamic_bitset<> &removed);
  //! Removes the atoms set in \c removed, which have no bonds.
  void batchRemoveAtoms(const boost::dynamic_bitset<> &removed);
  //! Moves each atom's data as renumberAtoms does, except that the ring
  //! information and the atoms' ring stereo properties keep their indices.
  //! \c newIndices holds the new index of each atom.
  void moveAtoms(const std::vector<uint32_t> &newOrder,
                 const std::vector<uint32_t> &newIndices);

  //! Returns the number of atoms or of bonds, for \c scope.
  uint32_t numElements(RDProperties::Scope scope) const {
    return scope == RDProperties::Scope::ATOM ? getNumAtoms() : getNumBonds();
  }

  //! Throws IndexErrorException unless \c index is that of an atom or a bond,
  //! for \c scope.
  void checkElementIndex(RDProperties::Scope scope, uint32_t index) const;

  //! Returns property \c name of \c scope, or nullptr; \c MolType is RDMol
  //! or const RDMol.
  template <typename MolType>
  static auto *findPropIn(MolType &mol, std::string_view name,
                          RDProperties::Scope scope) {
    for (auto &property : mol.properties) {
      if (property.d_scope == scope && property.d_name == name) {
        return &property;
      }
    }
    return static_cast<decltype(&mol.properties.front())>(nullptr);
  }

  const RDProperties::Property *findProp(std::string_view name,
                                         RDProperties::Scope scope) const {
    return findPropIn(*this, name, scope);
  }
  RDProperties::Property *findProp(std::string_view name,
                                   RDProperties::Scope scope) {
    return findPropIn(*this, name, scope);
  }

  //! Appends property \c name of \c scope, with no value set.
  RDProperties::Property &addEmptyProp(std::string_view name,
                                       RDProperties::Scope scope,
                                       RDProperties::PropertyType family);

  //! Returns the values of atom or bond property \c name, or nullptr unless
  //! every element has one and they have type T; \c MolType is RDMol or
  //! const RDMol.
  template <typename T, typename MolType>
  static auto *propArrayIfPresent(MolType &mol, std::string_view name,
                                  RDProperties::Scope scope) {
    using Result = std::conditional_t<std::is_const_v<MolType>, const T, T>;
    if constexpr (RDProperties::TypeToPropertyType<T>::family ==
                  RDProperties::PropertyType::ANY) {
      return static_cast<Result *>(nullptr);
    } else {
      auto *prop = mol.findProp(name, scope);
      if (prop == nullptr ||
          prop->d_arrayData.numSet() != prop->d_arrayData.size()) {
        return static_cast<Result *>(nullptr);
      }
      auto *values = prop->d_arrayData.template valuesIf<T>();
      return values == nullptr ? static_cast<Result *>(nullptr)
                               : values->data();
    }
  }

  template <typename T>
  T getElementProp(std::string_view name, RDProperties::Scope scope,
                   uint32_t index) const {
    checkElementIndex(scope, index);
    const RDProperties::Property *prop = findProp(name, scope);
    if (prop == nullptr || !prop->d_arrayData.isSet(index)) {
      throw KeyErrorException(std::string(name));
    }
    return prop->d_arrayData.getValueAs<T>(index);
  }

  template <typename T>
  bool getElementPropIfPresent(std::string_view name, RDProperties::Scope scope,
                               uint32_t index, T &res) const {
    checkElementIndex(scope, index);
    const RDProperties::Property *prop = findProp(name, scope);
    if (prop == nullptr || !prop->d_arrayData.isSet(index)) {
      return false;
    }
    res = prop->d_arrayData.getValueAs<T>(index);
    return true;
  }

  //! Gives every atom or bond property \c name, as addAtomProp does.
  template <typename T>
  void addPerElementProp(std::string_view name, RDProperties::Scope scope,
                         const T &defaultValue, bool computed) {
    constexpr auto family = RDProperties::TypeToPropertyType<T>::family;
    RDProperties::Property *prop = findProp(name, scope);
    if (prop != nullptr && prop->d_arrayData.family() != family) {
      clearPropIfPresent(name, scope);
      prop = nullptr;
    }
    if (prop == nullptr) {
      prop = &addEmptyProp(name, scope, family);
    }
    RDProperties::PropArray &values = prop->d_arrayData;
    for (uint32_t i = 0; i < values.size(); ++i) {
      if (!values.isSet(i)) {
        values.setValue(i, defaultValue);
        values.setComputed(i, computed);
      } else if (computed) {
        values.setComputed(i, true);
      }
    }
  }

  template <typename T>
  void setSingleProp(std::string_view name, RDProperties::Scope scope,
                     std::uint32_t index, const T &value, bool computed) {
    checkElementIndex(scope, index);
    constexpr auto family = RDProperties::TypeToPropertyType<T>::family;
    RDProperties::Property *prop = findProp(name, scope);
    if (prop == nullptr) {
      prop = &addEmptyProp(name, scope, family);
    }
    RDProperties::PropArray &values = prop->d_arrayData;
    const bool wasComputed = values.isComputed(index);
    values.setValue(index, value);
    values.setComputed(index, computed || wasComputed);
  }

  //! Copies the properties of an atom or bond of \c other, which may be this
  //! molecule, to atom or bond \c index.
  void copyElementProps(RDProperties::Scope scope, uint32_t index,
                        const RDMol &other, uint32_t otherIndex);
  bool hasElementProp(std::string_view name, RDProperties::Scope scope,
                      uint32_t index) const;
  void clearPropIfPresent(std::string_view name, RDProperties::Scope scope);
  void clearSingleProp(std::string_view name, RDProperties::Scope scope,
                       uint32_t index);
  void clearSingleElementAllProps(RDProperties::Scope scope, uint32_t index,
                                  bool onlyComputed);

  int calculateAtomExplicitValence(atomindex_t atomIndex, bool strict,
                                   bool checkIt) const;
  int calculateAtomImplicitValence(atomindex_t atomIndex, bool strict,
                                   bool checkIt) const;
};

namespace Ranges {
//! This class is only intended to be used by IndexRange
template <bool ISBOND, bool ISCONST>
class IndexIter {
  using MolType = std::conditional_t<ISCONST, const RDMol, RDMol>;
  MolType *d_mol;
  uint32_t d_index;

  using value_type = std::conditional_t<ISBOND, Shared::BondHandle<MolType>,
                                        Shared::AtomHandle<MolType>>;
  using iterator_category = std::forward_iterator_tag;

  friend class IndexRange<ISBOND, ISCONST>;

  IndexIter(MolType *mol, uint32_t index) : d_mol(mol), d_index(index) {}

 public:
  IndexIter(const IndexIter &) = default;
  IndexIter &operator=(const IndexIter &) = default;

  value_type operator*() const { return value_type(*d_mol, d_index); }

  IndexIter &operator++() {
    ++d_index;
    return *this;
  }
  IndexIter operator++(int) {
    IndexIter copy = *this;
    ++d_index;
    return copy;
  }
  bool operator==(const IndexIter &other) const {
    return d_index == other.d_index && d_mol == other.d_mol;
  }
  bool operator!=(const IndexIter &other) const { return !(*this == other); }
};

//! This class is only intended to be used by range-based for loops via
//! RDMol::atoms() and  RDMol::bonds()
template <bool ISBOND, bool ISCONST>
class IndexRange {
  using MolType = std::conditional_t<ISCONST, const RDMol, RDMol>;
  using Iter = IndexIter<ISBOND, ISCONST>;
  MolType *d_mol;

  friend class RDKit::RDMol;
  IndexRange(MolType *mol) : d_mol(mol) {}

 public:
  IndexRange(const IndexRange<ISBOND, ISCONST> &) = default;
  IndexRange &operator=(const IndexRange<ISBOND, ISCONST> &) = default;
  Iter begin() const { return Iter(d_mol, 0); }
  Iter end() const {
    return Iter(d_mol, ISBOND ? d_mol->getNumBonds() : d_mol->getNumAtoms());
  }
};

//! This class is only intended to be used by IndirectRange
template <bool ISBOND, bool ISCONST>
class IndirectIter {
  using MolType = std::conditional_t<ISCONST, const RDMol, RDMol>;
  MolType *d_mol;
  const uint32_t *d_indices;

  using value_type = std::conditional_t<ISBOND, Shared::BondHandle<MolType>,
                                        Shared::AtomHandle<MolType>>;
  using iterator_category = std::forward_iterator_tag;

  friend class IndirectRange<ISBOND, ISCONST>;

  IndirectIter(MolType *mol, const uint32_t *indices)
      : d_mol(mol), d_indices(indices) {}

 public:
  IndirectIter(const IndirectIter &) = default;
  IndirectIter &operator=(const IndirectIter &) = default;

  value_type operator*() const { return value_type(*d_mol, *d_indices); }

  IndirectIter &operator++() {
    ++d_indices;
    return *this;
  }
  IndirectIter operator++(int) {
    IndirectIter copy = *this;
    ++d_indices;
    return copy;
  }
  bool operator==(const IndirectIter &other) const {
    return d_indices == other.d_indices && d_mol == other.d_mol;
  }
  bool operator!=(const IndirectIter &other) const { return !(*this == other); }
};

//! This class is only intended to be used by range-based for loops via
//! RDMol::atomNeighbors() and RDMol::atomBonds()
template <bool ISBOND, bool ISCONST>
class IndirectRange {
  using MolType = std::conditional_t<ISCONST, const RDMol, RDMol>;
  using Iter = IndirectIter<ISBOND, ISCONST>;
  MolType *d_mol;
  const uint32_t *d_begin;
  const uint32_t *d_end;

  friend class RDKit::RDMol;
  IndirectRange(MolType *mol, const uint32_t *beginIndices,
                const uint32_t *endIndices)
      : d_mol(mol), d_begin(beginIndices), d_end(endIndices) {}

 public:
  IndirectRange(const IndirectRange<ISBOND, ISCONST> &) = default;
  IndirectRange &operator=(const IndirectRange<ISBOND, ISCONST> &) = default;
  Iter begin() const { return Iter(d_mol, d_begin); }
  Iter end() const { return Iter(d_mol, d_end); }
};

}  // namespace Ranges

inline Ranges::IndexRange<false, false> RDMol::atoms() {
  return Ranges::IndexRange<false, false>(this);
}
inline Ranges::IndexRange<false, true> RDMol::atoms() const {
  return Ranges::IndexRange<false, true>(this);
}
inline Ranges::IndexRange<true, false> RDMol::bonds() {
  return Ranges::IndexRange<true, false>(this);
}
inline Ranges::IndexRange<true, true> RDMol::bonds() const {
  return Ranges::IndexRange<true, true>(this);
}
inline Ranges::IndirectRange<false, false> RDMol::atomNeighbors(
    atomindex_t atomIndex) {
  auto [begin, end] = getAtomNeighbors(atomIndex);
  return Ranges::IndirectRange<false, false>(this, begin, end);
}
inline Ranges::IndirectRange<false, true> RDMol::atomNeighbors(
    atomindex_t atomIndex) const {
  auto [begin, end] = getAtomNeighbors(atomIndex);
  return Ranges::IndirectRange<false, true>(this, begin, end);
}
inline Ranges::IndirectRange<true, false> RDMol::atomBonds(
    atomindex_t atomIndex) {
  auto [begin, end] = getAtomBonds(atomIndex);
  return Ranges::IndirectRange<true, false>(this, begin, end);
}
inline Ranges::IndirectRange<true, true> RDMol::atomBonds(
    atomindex_t atomIndex) const {
  auto [begin, end] = getAtomBonds(atomIndex);
  return Ranges::IndirectRange<true, true>(this, begin, end);
}

namespace QueryOps {
//! Returns whether a bond query or any of its children matches bond order, as
//! ROMol's \c RDKit::QueryOps::hasBondTypeQuery does. False for a null query.
RDKIT_GRAPHMOL_EXPORT bool hasBondTypeQuery(
    const RDMol::QUERYBOND_QUERY *query);
//! Returns whether a bond query constrains bond order beyond a single bond
//! type, as ROMol's \c RDKit::QueryOps::hasComplexBondTypeQuery does. False for
//! a null query.
RDKIT_GRAPHMOL_EXPORT bool hasComplexBondTypeQuery(
    const RDMol::QUERYBOND_QUERY *query);
//! Returns whether a bond query is complex, as ROMol's \c RDKit::isComplexQuery
//! does for a bond: anything but a single bond order, a single-or-aromatic
//! query, or an \c Or of single and aromatic bond orders. A \c BondOrder
//! child of that \c Or that is not an equality query has no order to read,
//! so it counts as complex. False for a null query.
RDKIT_GRAPHMOL_EXPORT bool isComplexQuery(const RDMol::QUERYBOND_QUERY *query);
//! Returns whether an atom query is complex, as ROMol's
//! \c RDKit::isComplexQuery does for an atom: anything but a null query, an
//! atomic number or atom type, or an \c And of those with other queries that
//! holds an atomic number or atom type. False for a null query.
RDKIT_GRAPHMOL_EXPORT bool isComplexQuery(const RDMol::QUERYATOM_QUERY *query);
//! Returns whether an atom is a metal by the definition of ROMol's \c M query,
//! as ROMol's \c RDKit::QueryOps::isMetal does. Dummy atoms are not metals.
RDKIT_GRAPHMOL_EXPORT bool isMetal(const AtomData &atom);
//! Returns whether an atom is a dummy atom, as ROMol's \c RDKit::isAtomDummy
//! does: atomic number 0 without a query, or an \c AtomNull query that is not
//! negated.
RDKIT_GRAPHMOL_EXPORT bool isAtomDummy(const RDMol &mol, uint32_t atomIndex);
}  // namespace QueryOps

//! Returns an atom's number of pi electrons, as ROMol's \c numPiElectrons does:
//! 1 for an aromatic atom, 0 for an sp3 one, and otherwise the explicit
//! valence less the atom's fixed hydrogens and the bonds that contribute to
//! its valence. Needs the explicit valence computed.
RDKIT_GRAPHMOL_EXPORT unsigned int numPiElectrons(const RDMol &mol,
                                                  atomindex_t atomIndex);

}  // namespace RDKit
