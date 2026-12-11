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
#include <GraphMol/V2/RDMol.h>

#include <GraphMol/PeriodicTable.h>
#include <GraphMol/SanitException.h>
#include <RDGeneral/Exceptions.h>
#include <GraphMol/V2/vector_utils.h>
#include <Query/EqualityQuery.h>

#include <boost/tokenizer.hpp>

#include <algorithm>
#include <array>
#include <cstring>
#include <type_traits>

namespace RDKit::v2 {

double AtomData::getMass() const {
  auto *table = PeriodicTable::getTable();
  if (isotope) {
    double res = table->getMassForIsotope(atomicNum, isotope);
    if (atomicNum != 0 && res == 0.0) {
      res = isotope;
    }
    return res;
  }
  return table->getAtomicWeight(atomicNum);
}

RDMol::RDMol(const RDMol &other) : RDMol(other, false, -1) {}

RDMol::RDMol(const RDMol &other, bool quickCopy, int confId)
    : atomData(other.atomData),
      atomBondStarts(other.atomBondStarts),
      otherAtomIndices(other.otherAtomIndices),
      bondDataIndices(other.bondDataIndices),
      bondData(other.bondData),
      ringInfo(other.ringInfo) {
  if (other.stereoGroups != nullptr) {
    stereoGroups = std::make_unique<StereoGroups>(*other.stereoGroups);
  }
  if (!quickCopy) {
    substanceGroups = other.substanceGroups;
    for (auto &sg : substanceGroups) {
      sg.setOwningMol(this);
    }
  }

  if (other.atomQueries.size() != 0) {
    atomQueries.reserve(other.atomQueries.size());
    for (auto &&query : other.atomQueries) {
      atomQueries.emplace_back((query != nullptr) ? query->copy() : nullptr);
    }
  }
  if (other.bondQueries.size() != 0) {
    bondQueries.reserve(other.bondQueries.size());
    for (auto &&query : other.bondQueries) {
      bondQueries.emplace_back((query != nullptr) ? query->copy() : nullptr);
    }
  }

  if (other.dp_delAtoms != nullptr) {
    dp_delAtoms = std::make_unique<boost::dynamic_bitset<>>(*other.dp_delAtoms);
    dp_delBonds = std::make_unique<boost::dynamic_bitset<>>(*other.dp_delBonds);
  }

  for (const auto &[key, value] : other.monomerInfo) {
    monomerInfo[key] = std::unique_ptr<AtomMonomerInfo>(value->copy());
  }

  // A quick copy drops properties, bookmarks, conformers, substance groups,
  // and the stereochemistry flag.
  if (quickCopy) {
    return;
  }
  isStereochemDone = other.isStereochemDone;
  properties = other.properties;
  atomBookmarks = other.atomBookmarks;
  bondBookmarks = other.bondBookmarks;

  if (confId < 0) {
    // Copy all conformers
    conformerIdsAndFlags = other.conformerIdsAndFlags;
    conformerPositionData = other.conformerPositionData;
    numConformers = other.numConformers;
    conformerAtomCapacity = other.conformerAtomCapacity;
    return;
  }
  uint32_t index = other.numConformers;
  try {
    index = other.findConformerIndex(confId);
  } catch (const ConformerException &) {
    // A missing conformer ID copies no conformers.
  }
  if (index != other.numConformers) {
    allocateConformers(1, other.getNumAtoms());
    const double *otherData =
        other.conformerPositionData.data() + index * other.conformerAtomCapacity * 3;
    std::copy(otherData, otherData + other.getNumAtoms() * 3,
              conformerPositionData.begin());
    // Without an ID table, a conformer is 3D and its ID is its index. The copy
    // needs a table unless its one conformer is 3D with ID 0.
    const ConformerIdAndFlags idAndFlags =
        other.conformerIdsAndFlags.empty()
            ? ConformerIdAndFlags{index, true}
            : other.conformerIdsAndFlags[index];
    if (idAndFlags.id != 0 || !idAndFlags.is3D) {
      conformerIdsAndFlags.push_back(idAndFlags);
    }
    numConformers = 1;
  }
}

RDMol &RDMol::operator=(const RDMol &other) {
  if (this != &other) {
    RDMol copy(other);
    *this = std::move(copy);
  }
  return *this;
}

RDMol::RDMol(RDMol &&other) noexcept
    : atomData(std::move(other.atomData)),
      atomBondStarts(std::move(other.atomBondStarts)),
      otherAtomIndices(std::move(other.otherAtomIndices)),
      bondDataIndices(std::move(other.bondDataIndices)),
      bondData(std::move(other.bondData)),
      stereoGroups(std::move(other.stereoGroups)),
      ringInfo(std::move(other.ringInfo)),
      substanceGroups(std::move(other.substanceGroups)),
      numConformers(std::exchange(other.numConformers, 0)),
      conformerAtomCapacity(std::exchange(other.conformerAtomCapacity, 0)),
      conformerPositionData(std::move(other.conformerPositionData)),
      conformerIdsAndFlags(std::move(other.conformerIdsAndFlags)),
      atomQueries(std::move(other.atomQueries)),
      bondQueries(std::move(other.bondQueries)),
      isStereochemDone(std::exchange(other.isStereochemDone, false)),
      dp_delAtoms(std::move(other.dp_delAtoms)),
      dp_delBonds(std::move(other.dp_delBonds)),
      properties(std::move(other.properties)),
      atomBookmarks(std::move(other.atomBookmarks)),
      bondBookmarks(std::move(other.bondBookmarks)),
      monomerInfo(std::move(other.monomerInfo)) {
  // Leaves the moved-from molecule empty but usable: atomBondStarts holds
  // one more entry than there are atoms, and a moved-from RingInfo lacks the
  // leading entries of its ring and membership starts.
  other.atomBondStarts.assign(1, 0u);
  other.ringInfo = RingInfo();
  for (auto &sg : substanceGroups) {
    sg.setOwningMol(this);
  }
}

RDMol &RDMol::operator=(RDMol &&other) noexcept {
  if (this == &other) {
    return *this;
  }
  atomData = std::move(other.atomData);
  atomBondStarts = std::move(other.atomBondStarts);
  otherAtomIndices = std::move(other.otherAtomIndices);
  bondDataIndices = std::move(other.bondDataIndices);
  bondData = std::move(other.bondData);
  stereoGroups = std::move(other.stereoGroups);
  ringInfo = std::move(other.ringInfo);
  substanceGroups = std::move(other.substanceGroups);
  numConformers = std::exchange(other.numConformers, 0);
  conformerAtomCapacity = std::exchange(other.conformerAtomCapacity, 0);
  conformerPositionData = std::move(other.conformerPositionData);
  conformerIdsAndFlags = std::move(other.conformerIdsAndFlags);
  atomQueries = std::move(other.atomQueries);
  bondQueries = std::move(other.bondQueries);
  isStereochemDone = std::exchange(other.isStereochemDone, false);
  dp_delAtoms = std::move(other.dp_delAtoms);
  dp_delBonds = std::move(other.dp_delBonds);
  properties = std::move(other.properties);
  atomBookmarks = std::move(other.atomBookmarks);
  bondBookmarks = std::move(other.bondBookmarks);
  monomerInfo = std::move(other.monomerInfo);
  // Leaves the moved-from molecule empty but usable: atomBondStarts holds
  // one more entry than there are atoms, and a moved-from RingInfo lacks the
  // leading entries of its ring and membership starts.
  other.atomBondStarts.assign(1, 0u);
  other.ringInfo = RingInfo();
  for (auto &sg : substanceGroups) {
    sg.setOwningMol(this);
  }
  return *this;
}

RDProperties::PropArray::PropArray() {
  size = 0;
  family = RDProperties::PropertyType::CHAR;
  data = nullptr;
}

RDProperties::PropArray::PropArray(uint32_t size, PropertyType family,
                                   bool isSet)
    : size(size), family(family) {
  construct(isSet);
}

namespace {

constexpr bool is8BitType(RDProperties::PropertyType family) {
  static_assert(sizeof(bool) == sizeof(char),
                "size assumption bool==char violated");
  return family == RDProperties::PropertyType::CHAR ||
         family == RDProperties::PropertyType::BOOL;
}

constexpr bool is32BitType(RDProperties::PropertyType family) {
  static_assert(sizeof(float) == sizeof(int),
                "size assumption float==int violated");
  return family == RDProperties::PropertyType::INT32 ||
         family == RDProperties::PropertyType::UINT32 ||
         family == RDProperties::PropertyType::FLOAT;
}

constexpr bool is64BitType(RDProperties::PropertyType family) {
  static_assert(sizeof(double) == sizeof(int64_t),
                "size assumption double==int64_t violated");
  return family == RDProperties::PropertyType::INT64 ||
         family == RDProperties::PropertyType::UINT64 ||
         family == RDProperties::PropertyType::DOUBLE;
}

}  // namespace

RDProperties::PropArray::PropArray(const RDProperties::PropArray &other)
    : RDProperties::PropArray(other.size, other.family, false) {
  if (is8BitType(family)) {
    std::copy(static_cast<char *>(other.data),
              static_cast<char *>(other.data) + size,
              static_cast<char *>(data));
  } else if (is32BitType(family)) {
    std::copy(static_cast<int32_t *>(other.data),
              static_cast<int32_t *>(other.data) + size,
              static_cast<int32_t *>(data));
  } else if (is64BitType(family)) {
    std::copy(static_cast<int64_t *>(other.data),
              static_cast<int64_t *>(other.data) + size,
              static_cast<int64_t *>(data));
  } else {
    for (uint32_t i = 0; i < size; ++i) {
      copy_rdvalue(static_cast<RDValue *>(data)[i],
                   static_cast<RDValue *>(other.data)[i]);
    }
  }
  std::copy(other.isSetMask.get(), other.isSetMask.get() + size,
            isSetMask.get());
  numSet = other.numSet;
};

RDProperties::PropArray &RDProperties::PropArray::operator=(
    const RDProperties::PropArray &other) {
  if (this == &other) {
    return *this;
  }
  if (size > 0) {
    destroy();
  }
  size = other.size;
  family = other.family;
  construct(/*isSet=*/false);
  isSetMask = std::make_unique<bool[]>(size);
  std::copy(other.isSetMask.get(), other.isSetMask.get() + size,
            isSetMask.get());
  numSet = other.numSet;
  return *this;
}

RDProperties::PropArray::PropArray(RDProperties::PropArray &&other) {
  size = other.size;
  family = other.family;
  data = other.data;
  isSetMask = std::move(other.isSetMask);
  numSet = other.numSet;
  other.data = nullptr;
  other.size = 0;
}

RDProperties::PropArray &RDProperties::PropArray::operator=(
    RDProperties::PropArray &&other) {
  if (this == &other) {
    return *this;
  }
  if (size > 0) {
    destroy();
  }
  size = other.size;
  family = other.family;
  data = other.data;
  isSetMask = std::move(other.isSetMask);
  numSet = other.numSet;
  other.data = nullptr;
  other.size = 0;
  return *this;
}

RDProperties::PropArray::~PropArray() noexcept { destroy(); }

void RDProperties::PropArray::construct(bool isSet) {
  PRECONDITION(data == nullptr, "Constructing on existing data");
  isSetMask = std::make_unique<bool[]>(size);
  std::fill(isSetMask.get(), isSetMask.get() + size, isSet);
  numSet = isSet ? size : 0;
  if (is8BitType(family)) {
    data = new char[size];
  } else if (is32BitType(family)) {
    data = new int32_t[size];
  } else if (is64BitType(family)) {
    data = new int64_t[size];
  } else {
    // These are default constructed
    data = new RDValue[size];
  }
}

void RDProperties::PropArray::destroy() {
  if (is8BitType(family)) {
    delete[] static_cast<char *>(data);
  } else if (is32BitType(family)) {
    delete[] static_cast<int32_t *>(data);
  } else if (is64BitType(family)) {
    delete[] static_cast<double *>(data);
  } else {
    for (uint32_t i = 0; i < size; ++i) {
      RDValue::cleanup_rdvalue(static_cast<RDValue *>(data)[i]);
    }
    delete[] static_cast<RDValue *>(data);
  }
}

RDValue RDProperties::PropArray::toRDValue(uint32_t idx) const {
  PRECONDITION(data != nullptr, "Accessing null prop array");
  switch (family) {
    case RDProperties::PropertyType::CHAR:
      return RDValue(static_cast<char *>(data)[idx]);
    case RDProperties::PropertyType::BOOL:
      return RDValue(static_cast<bool *>(data)[idx]);
    case RDProperties::PropertyType::INT32:
      return RDValue(static_cast<int32_t *>(data)[idx]);
    case RDProperties::PropertyType::UINT32:
      return RDValue(static_cast<uint32_t *>(data)[idx]);
    case RDProperties::PropertyType::FLOAT:
      return RDValue(static_cast<float *>(data)[idx]);
    case RDProperties::PropertyType::INT64:
      return RDValue(static_cast<int64_t *>(data)[idx]);
    case RDProperties::PropertyType::UINT64:
      return RDValue(static_cast<uint64_t *>(data)[idx]);
    case RDProperties::PropertyType::DOUBLE:
      return RDValue(static_cast<double *>(data)[idx]);
    default:
      RDValue res;
      copy_rdvalue(res, static_cast<RDValue *>(data)[idx]);
      return res;
  }
}

void RDProperties::PropArray::appendElement() {
  ++size;
  std::unique_ptr<bool[]> newMask = std::make_unique<bool[]>(size);
  std::copy(isSetMask.get(), isSetMask.get() + size - 1, newMask.get());
  newMask[size - 1] = false;
  isSetMask = std::move(newMask);
  if (is8BitType(family)) {
    auto *newData = new char[size];
    std::copy(static_cast<char *>(data), static_cast<char *>(data) + size - 1,
              newData);
    delete[] static_cast<char *>(data);
    data = newData;
  } else if (is32BitType(family)) {
    auto *newData = new int32_t[size];
    std::copy(static_cast<int32_t *>(data),
              static_cast<int32_t *>(data) + size - 1, newData);
    delete[] static_cast<int32_t *>(data);
    data = newData;
  } else if (is64BitType(family)) {
    auto *newData = new int64_t[size];
    std::copy(static_cast<int64_t *>(data),
              static_cast<int64_t *>(data) + size - 1, newData);
    delete[] static_cast<int64_t *>(data);
    data = newData;
  } else {
    auto *newData = new RDValue[size];
    for (uint32_t i = 0; i < size - 1; ++i) {
      RDValue *orig = static_cast<RDValue *>(data) + i;
      // TODO: A move should be possible here.
      copy_rdvalue(newData[i], *orig);
      RDValue::cleanup_rdvalue(*orig);
    }
    newData[size - 1] = RDValue();
    delete[] static_cast<RDValue *>(data);
    data = newData;
  }
}

void RDProperties::PropArray::removeElement(uint32_t index) {
  URANGE_CHECK(index, size);
  if (isSetMask[index]) {
    --numSet;
  }

  // Shift down isSetMask. Note that isSetMask is now at least one element
  // larger than data, but this is never a problem. If elements are added
  // instead of removed, the mask is recreated.
  std::copy(isSetMask.get() + index + 1, isSetMask.get() + size,
            isSetMask.get() + index);

  if (is8BitType(family)) {
    std::copy(static_cast<char *>(data) + index + 1,
              static_cast<char *>(data) + size,
              static_cast<char *>(data) + index);
  } else if (is32BitType(family)) {
    std::copy(static_cast<int32_t *>(data) + index + 1,
              static_cast<int32_t *>(data) + size,
              static_cast<int32_t *>(data) + index);
  } else if (is64BitType(family)) {
    std::copy(static_cast<int64_t *>(data) + index + 1,
              static_cast<int64_t *>(data) + size,
              static_cast<int64_t *>(data) + index);
  } else {
    auto *dataPtr = static_cast<RDValue *>(data);
    for (uint32_t i = index + 1; i < size; ++i) {
      copy_rdvalue(dataPtr[i - 1], dataPtr[i]);
    }
    RDValue::cleanup_rdvalue(dataPtr[size - 1]);
  }
  --size;
}

namespace {
//! Moves the values not set in \c removed to the front, in order, with
//! their set flags, and returns how many there are. RDValues own heap data,
//! so removed ones are cleaned up and moved ones leave empty values behind.
template <typename T>
uint32_t keepUnremoved(T *values, bool *isSetMask, uint32_t &numSet,
                       const boost::dynamic_bitset<> &removed) {
  uint32_t kept = 0;
  for (uint32_t i = 0; i < removed.size(); ++i) {
    if (removed[i]) {
      if (isSetMask[i]) {
        --numSet;
      }
      if constexpr (std::is_same_v<T, RDValue>) {
        RDValue::cleanup_rdvalue(values[i]);
        values[i] = RDValue();
      }
      continue;
    }
    if (kept != i) {
      values[kept] = values[i];
      isSetMask[kept] = isSetMask[i];
      if constexpr (std::is_same_v<T, RDValue>) {
        values[i] = RDValue();
      }
    }
    ++kept;
  }
  return kept;
}
}  // namespace

void RDProperties::PropArray::removeElements(
    const boost::dynamic_bitset<> &removed) {
  PRECONDITION(removed.size() == size, "removal mask size mismatch");
  if (is8BitType(family)) {
    size = keepUnremoved(static_cast<char *>(data), isSetMask.get(), numSet,
                         removed);
  } else if (is32BitType(family)) {
    size = keepUnremoved(static_cast<int32_t *>(data), isSetMask.get(), numSet,
                         removed);
  } else if (is64BitType(family)) {
    size = keepUnremoved(static_cast<int64_t *>(data), isSetMask.get(), numSet,
                         removed);
  } else {
    size = keepUnremoved(static_cast<RDValue *>(data), isSetMask.get(), numSet,
                         removed);
  }
}

namespace {
template <typename T>
RDValue *convertToRDValueHelper(const T *data, bool *isSetMask, uint32_t size) {
  RDValue *output = new RDValue[size];
  for (uint32_t i = 0; i < size; ++i) {
    if (isSetMask[i]) {
      output[i] = RDValue(data[i]);
    }
  }
  return output;
}
}  // namespace

void RDProperties::PropArray::convertToRDValue() {
  if (family == RDProperties::PropertyType::ANY) {
    return;
  }
  PRECONDITION(data != nullptr, "Accessing null prop array");
  // This null value will never be used. It's to avoid uninitialized value
  // warnings.
  RDValue *newData = nullptr;
  switch (family) {
    case RDProperties::PropertyType::CHAR:
      newData = convertToRDValueHelper(static_cast<char *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::BOOL:
      newData = convertToRDValueHelper(static_cast<bool *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::INT32:
      newData = convertToRDValueHelper(static_cast<int32_t *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::UINT32:
      newData = convertToRDValueHelper(static_cast<uint32_t *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::FLOAT:
      newData = convertToRDValueHelper(static_cast<float *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::INT64:
      newData = convertToRDValueHelper(static_cast<int64_t *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::UINT64:
      newData = convertToRDValueHelper(static_cast<uint64_t *>(data),
                                       isSetMask.get(), size);
      break;
    case RDProperties::PropertyType::DOUBLE:
      newData = convertToRDValueHelper(static_cast<double *>(data),
                                       isSetMask.get(), size);
      break;
    default:
      throw ValueErrorException(
          "Unsupported type in Properties::PropArray::convertToRDValue");
  }
  destroy();
  data = newData;
  family = RDProperties::PropertyType::ANY;
}

void StereoGroups::addGroup(StereoGroupType type,
                            const std::vector<uint32_t> &atomIndices,
                            const std::vector<uint32_t> &bondIndices,
                            uint32_t readId) {
  const uint32_t currentNumGroups = stereoTypes.size();
  stereoTypes.push_back(type);
  readIds.push_back(readId);
  writeIds.push_back(undefinedGroupId);
  const int atomBegin = atomBegins[currentNumGroups];
  const int bondBegin = bondBegins[currentNumGroups];
  atomBegins.push_back(atomBegin + atomIndices.size());
  bondBegins.push_back(bondBegin + bondIndices.size());
  atoms.insert(atoms.end(), atomIndices.begin(), atomIndices.end());
  bonds.insert(bonds.end(), bondIndices.begin(), bondIndices.end());
}

bool StereoGroups::GroupsEq(uint32_t index1, uint32_t index2) {
  URANGE_CHECK(index1, stereoTypes.size());
  URANGE_CHECK(index2, stereoTypes.size());
  if (stereoTypes[index1] != stereoTypes[index2]) {
    return false;
  }
  // Note read and write IDs not part of comparison

  const uint32_t atomBegin1 = atomBegins[index1];
  const uint32_t atomEnd1 = atomBegins[index1 + 1];
  const uint32_t atomBegin2 = atomBegins[index2];
  const uint32_t atomEnd2 = atomBegins[index2 + 1];
  if (atomEnd1 - atomBegin1 != atomEnd2 - atomBegin2) {
    return false;
  }

  const uint32_t bondBegin1 = bondBegins[index1];
  const uint32_t bondEnd1 = bondBegins[index1 + 1];
  const uint32_t bondBegin2 = bondBegins[index2];
  const uint32_t bondEnd2 = bondBegins[index2 + 1];
  if (bondEnd1 - bondBegin1 != bondEnd2 - bondBegin2) {
    return false;
  }

  return std::equal(atoms.begin() + atomBegin1, atoms.begin() + atomEnd1,
                    atoms.begin() + atomBegin2) &&
         std::equal(bonds.begin() + bondBegin1, bonds.begin() + bondEnd1,
                    bonds.begin() + bondBegin2);
}

void StereoGroups::removeGroup(uint32_t groupIndex) {
  URANGE_CHECK(groupIndex, stereoTypes.size());
  const uint32_t atomBegin = atomBegins[groupIndex];
  const uint32_t atomEnd = atomBegins[groupIndex + 1];
  const uint32_t bondBegin = bondBegins[groupIndex];
  const uint32_t bondEnd = bondBegins[groupIndex + 1];

  const uint32_t numAtomsErased = atomEnd - atomBegin;
  const uint32_t numBondsErased = bondEnd - bondBegin;

  stereoTypes.erase(stereoTypes.begin() + groupIndex);
  readIds.erase(readIds.begin() + groupIndex);
  writeIds.erase(writeIds.begin() + groupIndex);
  atomBegins.erase(atomBegins.begin() + groupIndex);
  bondBegins.erase(bondBegins.begin() + groupIndex);

  atoms.erase(atoms.begin() + atomBegin, atoms.begin() + atomEnd);
  bonds.erase(bonds.begin() + bondBegin, bonds.begin() + bondEnd);

  for (uint32_t j = groupIndex; j < atomBegins.size(); ++j) {
    atomBegins[j] -= numAtomsErased;
  }
  for (uint32_t j = groupIndex; j < bondBegins.size(); ++j) {
    bondBegins[j] -= numBondsErased;
  }
}

namespace {
//! Whether \c index is in \c sortedIndices, sorted in increasing order.
bool isRemovedIndex(const std::vector<uint32_t> &sortedIndices,
                    uint32_t index) {
  return std::binary_search(sortedIndices.begin(), sortedIndices.end(), index);
}

//! The index that \c index becomes once the indices in \c sortedIndices,
//! sorted in increasing order, are removed.
uint32_t indexAfterRemoving(const std::vector<uint32_t> &sortedIndices,
                            uint32_t index) {
  const auto numBefore =
      std::lower_bound(sortedIndices.begin(), sortedIndices.end(), index) -
      sortedIndices.begin();
  return index - static_cast<uint32_t>(numBefore);
}

template <typename T>
void removeGroups(StereoGroups &groups, const T &keepPredicate) {
  // Do a single pass to remove any groups, to avoid n^2 time
  const uint32_t numGroups = groups.stereoTypes.size();
  uint32_t runningNumGroups = 0;
  uint32_t runningNumAtoms = 0;
  uint32_t runningNumBonds = 0;
  for (uint32_t i = 0; i < numGroups; i++) {
    if (!keepPredicate(groups, i)) {
      continue;
    }

    uint32_t beginNumAtoms = runningNumAtoms;
    uint32_t beginNumBonds = runningNumBonds;

    // Group is kept, so copy it to its new location
    if (runningNumAtoms != groups.atomBegins[i]) {
      for (uint32_t j = groups.atomBegins[i], end = groups.atomBegins[i + 1];
           j < end; ++j) {
        groups.atoms[runningNumAtoms] = groups.atoms[j];
        ++runningNumAtoms;
      }
    } else {
      runningNumAtoms = groups.atomBegins[i + 1];
    }

    if (runningNumBonds != groups.bondBegins[i]) {
      for (uint32_t j = groups.bondBegins[i], end = groups.bondBegins[i + 1];
           j < end; ++j) {
        groups.bonds[runningNumBonds] = groups.bonds[j];
        ++runningNumBonds;
      }
    } else {
      runningNumBonds = groups.bondBegins[i + 1];
    }

    groups.atomBegins[runningNumGroups] = beginNumAtoms;
    groups.bondBegins[runningNumGroups] = beginNumBonds;
    groups.stereoTypes[runningNumGroups] = groups.stereoTypes[i];
    groups.readIds[runningNumGroups] = groups.readIds[i];
    groups.writeIds[runningNumGroups] = groups.writeIds[i];

    ++runningNumGroups;
  }

  groups.atoms.resize(runningNumAtoms);
  groups.bonds.resize(runningNumBonds);

  groups.atomBegins[runningNumGroups] = runningNumAtoms;
  groups.bondBegins[runningNumGroups] = runningNumBonds;
  groups.atomBegins.resize(runningNumGroups + 1);
  groups.bondBegins.resize(runningNumGroups + 1);
  groups.stereoTypes.resize(runningNumGroups);
  groups.readIds.resize(runningNumGroups);
  groups.writeIds.resize(runningNumGroups);
}
}  // namespace

void StereoGroups::removeAtomFromGroups(uint32_t atomIndex,
                                        bool decrementIndices) {
  const uint32_t numGroups = stereoTypes.size();
  uint32_t runningNumAtoms = 0;
  for (uint32_t i = 0; i < numGroups; i++) {
    const uint32_t atomBegin = atomBegins[i];
    const uint32_t atomEnd = atomBegins[i + 1];

    // set atomBegins again now that we've stored the previous value.
    atomBegins[i] = runningNumAtoms;

    for (uint32_t j = atomBegin; j < atomEnd; ++j) {
      if (atoms[j] != atomIndex) {
        atoms[runningNumAtoms] = atoms[j];
        if (decrementIndices && atoms[j] > atomIndex) {
          atoms[runningNumAtoms]--;
        }
        ++runningNumAtoms;
      }
    }
  }
  atomBegins[numGroups] = runningNumAtoms;
  atoms.resize(runningNumAtoms);

  // Remove groups that have both no atoms and no bonds
  // Equivalently, keep groups that have at least one atom or bond
  removeGroups(*this, [](const StereoGroups &groups, uint32_t i) {
    return groups.atomBegins[i] != groups.atomBegins[i + 1] ||
           groups.bondBegins[i] != groups.bondBegins[i + 1];
  });
}

void StereoGroups::removeBondFromGroups(uint32_t bondIndex,
                                        bool decrementIndices) {
  const uint32_t numGroups = stereoTypes.size();
  uint32_t runningNumBonds = 0;
  for (uint32_t i = 0; i < numGroups; i++) {
    const uint32_t bondBegin = bondBegins[i];
    const uint32_t bondEnd = bondBegins[i + 1];

    // set atomBegins again now that we've stored the previous value.
    bondBegins[i] = runningNumBonds;

    for (uint32_t j = bondBegin; j < bondEnd; ++j) {
      if (bonds[j] != bondIndex) {
        bonds[runningNumBonds] = bonds[j];
        if (decrementIndices && bonds[j] > bondIndex) {
          bonds[runningNumBonds]--;
        }
        ++runningNumBonds;
      }
    }
  }
  bondBegins[numGroups] = runningNumBonds;
  bonds.resize(runningNumBonds);

  // Remove groups that have both no atoms and no bonds
  // Equivalently, keep groups that have at least one atom or bond
  removeGroups(*this, [](const StereoGroups &groups, uint32_t i) {
    return groups.atomBegins[i] != groups.atomBegins[i + 1] ||
           groups.bondBegins[i] != groups.bondBegins[i + 1];
  });
}

void StereoGroups::removeAtomsFromGroups(
    const std::vector<uint32_t> &atomIndices) {
  const uint32_t numGroups = stereoTypes.size();
  uint32_t runningNumAtoms = 0;
  for (uint32_t i = 0; i < numGroups; i++) {
    const uint32_t atomBegin = atomBegins[i];
    const uint32_t atomEnd = atomBegins[i + 1];
    atomBegins[i] = runningNumAtoms;
    for (uint32_t j = atomBegin; j < atomEnd; ++j) {
      if (!isRemovedIndex(atomIndices, atoms[j])) {
        atoms[runningNumAtoms++] = indexAfterRemoving(atomIndices, atoms[j]);
      }
    }
  }
  atomBegins[numGroups] = runningNumAtoms;
  atoms.resize(runningNumAtoms);

  removeGroups(*this, [](const StereoGroups &groups, uint32_t i) {
    return groups.atomBegins[i] != groups.atomBegins[i + 1] ||
           groups.bondBegins[i] != groups.bondBegins[i + 1];
  });
}

void StereoGroups::removeBondsFromGroups(
    const std::vector<uint32_t> &bondIndices) {
  const uint32_t numGroups = stereoTypes.size();
  uint32_t runningNumBonds = 0;
  for (uint32_t i = 0; i < numGroups; i++) {
    const uint32_t bondBegin = bondBegins[i];
    const uint32_t bondEnd = bondBegins[i + 1];
    bondBegins[i] = runningNumBonds;
    for (uint32_t j = bondBegin; j < bondEnd; ++j) {
      if (!isRemovedIndex(bondIndices, bonds[j])) {
        bonds[runningNumBonds++] = indexAfterRemoving(bondIndices, bonds[j]);
      }
    }
  }
  bondBegins[numGroups] = runningNumBonds;
  bonds.resize(runningNumBonds);

  removeGroups(*this, [](const StereoGroups &groups, uint32_t i) {
    return groups.atomBegins[i] != groups.atomBegins[i + 1] ||
           groups.bondBegins[i] != groups.bondBegins[i + 1];
  });
}

void StereoGroups::removeGroupsWithAtom(const uint32_t atomIndex) {
  removeGroups(*this, [atomIndex](const StereoGroups &groups, uint32_t i) {
    const uint32_t atomBegin = groups.atomBegins[i];
    const uint32_t atomEnd = groups.atomBegins[i + 1];
    for (uint32_t j = atomBegin; j < atomEnd; ++j) {
      if (groups.atoms[j] == atomIndex) {
        return false;
      }
    }
    return true;
  });
}

void StereoGroups::removeGroupsWithAtoms(
    const std::vector<uint32_t> &atomIndices) {
  removeGroups(*this, [&atomIndices](const StereoGroups &groups, uint32_t i) {
    const uint32_t atomBegin = groups.atomBegins[i];
    const uint32_t atomEnd = groups.atomBegins[i + 1];
    for (uint32_t j = atomBegin; j < atomEnd; ++j) {
      if (std::find(atomIndices.begin(), atomIndices.end(), groups.atoms[j]) !=
          atomIndices.end()) {
        return false;
      }
    }
    return true;
  });
}

void StereoGroups::removeGroupsWithBond(const uint32_t bondIndex) {
  removeGroups(*this, [bondIndex](const StereoGroups &groups, uint32_t i) {
    const uint32_t bondBegin = groups.bondBegins[i];
    const uint32_t bondEnd = groups.bondBegins[i + 1];
    for (uint32_t j = bondBegin; j < bondEnd; ++j) {
      if (groups.bonds[j] == bondIndex) {
        return false;
      }
    }
    return true;
  });
}

void StereoGroups::removeGroupsWithBonds(
    const std::vector<uint32_t> &bondIndices) {
  removeGroups(*this, [&bondIndices](const StereoGroups &groups, uint32_t i) {
    const uint32_t bondBegin = groups.bondBegins[i];
    const uint32_t bondEnd = groups.bondBegins[i + 1];
    for (uint32_t j = bondBegin; j < bondEnd; ++j) {
      if (std::find(bondIndices.begin(), bondIndices.end(), groups.bonds[j]) !=
          bondIndices.end()) {
        return false;
      }
    }
    return true;
  });
}

// Stero group ID assignment adapted directly from StereoGroup.cpp
namespace {
void storeIdsInUse(boost::dynamic_bitset<> &ids, unsigned int &groupId) {
  if (groupId == StereoGroups::undefinedGroupId) {
    return;
  } else if (groupId >= ids.size()) {
    ids.resize(groupId + 1);
  }
  if (ids[groupId]) {
    // This id is duplicate, let's reset it so we can reassign it later
    BOOST_LOG(rdWarningLog)
        << "StereoGroup ID " << groupId
        << " is used by more than one group, and will be reassigned"
        << std::endl;
    groupId = 0;
  } else {
    ids[groupId] = true;
  }
};

void assignMissingIds(const boost::dynamic_bitset<> &ids, unsigned &nextId,
                      unsigned &groupId) {
  if (groupId == StereoGroups::undefinedGroupId) {
    ++nextId;
    while (nextId < ids.size() && ids[nextId]) {
      ++nextId;
    }
    groupId = nextId;
  }
};
}  // namespace

void StereoGroups::assignStereoGroupIds() {
  if (getNumGroups() == 0) {
    return;
  }

  boost::dynamic_bitset<> andIds;
  boost::dynamic_bitset<> orIds;

  for (uint32_t i = 0; i < stereoTypes.size(); i++) {
    const StereoGroupType groupType = stereoTypes[i];
    if (groupType == StereoGroupType::STEREO_AND) {
      storeIdsInUse(andIds, writeIds[i]);
    } else if (groupType == StereoGroupType::STEREO_OR) {
      storeIdsInUse(orIds, writeIds[i]);
    }
  }

  unsigned andId = undefinedGroupId;
  unsigned orId = undefinedGroupId;
  for (uint32_t i = 0; i < stereoTypes.size(); i++) {
    const StereoGroupType groupType = stereoTypes[i];
    if (groupType == StereoGroupType::STEREO_AND) {
      assignMissingIds(andIds, andId, writeIds[i]);
    } else if (groupType == StereoGroupType::STEREO_OR) {
      assignMissingIds(orIds, orId, writeIds[i]);
    }
  }
}

void StereoGroups::forwardStereoGroupIds() {
  for (uint32_t i = 0; i < stereoTypes.size(); i++) {
    writeIds[i] = readIds[i];
  }
}

RDMol::~RDMol() = default;

void RDMol::clear() {
  atomData.resize(0);
  atomBondStarts.assign(1, 0u);
  otherAtomIndices.resize(0);
  bondDataIndices.resize(0);
  bondData.resize(0);
  stereoGroups.reset();
  ringInfo.reset();
  substanceGroups.clear();
  numConformers = 0;
  conformerAtomCapacity = 0;
  conformerPositionData.clear();
  conformerIdsAndFlags.clear();
  atomQueries.resize(0);
  bondQueries.resize(0);
  isStereochemDone = false;
  dp_delAtoms.reset();
  dp_delBonds.reset();
  properties.resize(0);
  atomBookmarks.clear();
  bondBookmarks.clear();
  monomerInfo.clear();
}

namespace {

// Descriptions of queries that constrain bond order. Pickled queries can still
// carry the older descriptions.
const std::vector<std::string> bondOrderQueryFunctions{
    std::string("BondOrder"), std::string("SingleOrAromaticBond"),
    std::string("DoubleOrAromaticBond"), std::string("SingleOrDoubleBond"),
    std::string("SingleOrDoubleOrAromaticBond")};

bool hasComplexBondTypeQueryHelper(const RDMol::QUERYBOND_QUERY &qry,
                                   bool seenBondOrder) {
  const auto df = qry.getDescription();
  bool isBondOrder = (df == "BondOrder");
  // is this a bond order query?
  if (std::find(bondOrderQueryFunctions.begin(), bondOrderQueryFunctions.end(),
                df) != bondOrderQueryFunctions.end()) {
    if (seenBondOrder || !isBondOrder || qry.getNegation()) {
      return true;
    }
  }
  for (auto child = qry.beginChildren(); child != qry.endChildren(); ++child) {
    if (hasComplexBondTypeQueryHelper(**child, seenBondOrder || isBondOrder)) {
      return true;
    }
    if ((*child)->getDescription() == "BondOrder") {
      seenBondOrder = true;
    }
  }
  return false;
}

unsigned int getEffectiveAtomicNum(const AtomData &atom, bool checkValue,
                                   const atomindex_t atomIndex) {
  auto effectiveAtomicNum =
      static_cast<int>(atom.getAtomicNum()) - atom.getFormalCharge();
  if (checkValue &&
      (effectiveAtomicNum < 0 ||
       effectiveAtomicNum >
           static_cast<int>(PeriodicTable::getTable()->getMaxAtomicNumber()))) {
    throw AtomValenceException("Effective atomic number out of range",
                               atomIndex);
  }
  effectiveAtomicNum = std::clamp(
      effectiveAtomicNum, 0,
      static_cast<int>(PeriodicTable::getTable()->getMaxAtomicNumber()));
  return static_cast<unsigned int>(effectiveAtomicNum);
}

bool canBeHypervalent(const AtomData &atom, unsigned int effectiveAtomicNum) {
  return (effectiveAtomicNum > 16 &&
          (atom.getAtomicNum() == 15 || atom.getAtomicNum() == 16)) ||
         (effectiveAtomicNum > 34 &&
          (atom.getAtomicNum() == 33 || atom.getAtomicNum() == 34));
}

}  // namespace

namespace QueryOps {
bool hasBondTypeQuery(const RDMol::QUERYBOND_QUERY *query) {
  if (query == nullptr) {
    return false;
  }
  const auto description = query->getDescription();
  const auto typeLabel = query->getTypeLabel();
  if (typeLabel == "BondOrder" ||
      (typeLabel.empty() &&
       std::ranges::find(bondOrderQueryFunctions, description) !=
           bondOrderQueryFunctions.end())) {
    return true;
  }
  for (auto child = query->beginChildren(); child != query->endChildren();
       ++child) {
    if (hasBondTypeQuery(child->get())) {
      return true;
    }
  }
  return false;
}

bool hasComplexBondTypeQuery(const RDMol::QUERYBOND_QUERY *query) {
  if (query == nullptr) {
    return false;
  }
  return hasComplexBondTypeQueryHelper(*query, false);
}

bool isComplexQuery(const RDMol::QUERYBOND_QUERY *query) {
  if (query == nullptr) {
    return false;
  }
  // negated things are always complex:
  if (query->getNegation()) {
    return true;
  }
  const auto descr = query->getDescription();
  if (descr == "BondOrder" || descr == "SingleOrAromaticBond") {
    return false;
  }
  if (descr == "BondAnd" || descr == "BondXor") {
    return true;
  }
  if (descr == "BondOr") {
    // detect the types of queries that appear for unspecified bonds in
    // SMARTS:
    if (query->endChildren() - query->beginChildren() == 2) {
      using BondEqualsQuery = Queries::EqualityQuery<int, ConstRDMolBond, true>;
      for (auto child = query->beginChildren(); child != query->endChildren();
           ++child) {
        if ((*child)->getDescription() != "BondOrder" ||
            (*child)->getNegation()) {
          return true;
        }
        const auto *equals =
            dynamic_cast<const BondEqualsQuery *>(child->get());
        if (equals == nullptr || (equals->getVal() != BondEnums::SINGLE &&
                                  equals->getVal() != BondEnums::AROMATIC)) {
          return true;
        }
      }
      return false;
    }
  }
  return true;
}

namespace {
bool complexAtomQueryHelper(const RDMol::QUERYATOM_QUERY *query,
                            bool &hasAtNum) {
  if (query == nullptr) {
    return false;
  }
  if (query->getNegation()) {
    return true;
  }
  const auto descr = query->getDescription();
  if (descr == "AtomAtomicNum" || descr == "AtomType") {
    hasAtNum = true;
    return false;
  }
  if (descr == "AtomOr" || descr == "AtomXor") {
    return true;
  }
  if (descr == "AtomAnd") {
    for (auto child = query->beginChildren(); child != query->endChildren();
         ++child) {
      if (complexAtomQueryHelper(child->get(), hasAtNum)) {
        return true;
      }
    }
  }
  return false;
}
}  // namespace

bool isComplexQuery(const RDMol::QUERYATOM_QUERY *query) {
  if (query == nullptr) {
    return false;
  }
  // negated things are always complex:
  if (query->getNegation()) {
    return true;
  }
  const auto descr = query->getDescription();
  if (descr == "AtomNull" || descr == "AtomAtomicNum" || descr == "AtomType") {
    return false;
  }
  if (descr == "AtomOr" || descr == "AtomXor") {
    return true;
  }
  if (descr == "AtomAnd") {
    bool hasAtNum = false;
    if (complexAtomQueryHelper(query, hasAtNum)) {
      return true;
    }
    return !hasAtNum;
  }
  return true;
}

bool isMetal(const AtomData &atom) {
  // The elements v1's M query excludes, from Marvin Sketch's definition.
  static constexpr std::array<uint32_t, 23> nonMetals{
      0,  1,  2,  5,  6,  7,  8,  9,  10, 14, 15, 16,
      17, 18, 33, 34, 35, 36, 52, 53, 54, 85, 86};
  return std::ranges::find(nonMetals, atom.getAtomicNum()) == nonMetals.end();
}

bool isAtomDummy(const RDMol &mol, uint32_t atomIndex) {
  const auto query = mol.getAtomQuery(atomIndex);
  if (query == nullptr) {
    return mol.getAtom(atomIndex).getAtomicNum() == 0;
  }
  return !query->getNegation() && query->getDescription() == "AtomNull";
}
}  // namespace QueryOps

int RDMol::calculateAtomExplicitValence(atomindex_t atomIndex, bool strict,
                                        bool checkIt) const {
  const AtomData &atom = getAtom(atomIndex);

  // FIX: contributions of bonds to valence are being done at best
  // approximately
  // A fixed hydrogen count joins the bonds in the sum below, so aromatic
  // rounding treats the two together, and is taken back out at the end.
  const uint32_t fixedHs = atom.implicitHsFixed ? atom.numImplicitHs : 0;
  uint32_t accumx2 = 2 * fixedHs;
  if (getNumBonds() > 0) {
    auto [atomBondBegin, atomBondEnd] = getAtomBonds(atomIndex);
    for (; atomBondBegin != atomBondEnd; ++atomBondBegin) {
      const BondData &bond = getBond(*atomBondBegin);
      accumx2 += bond.getTwiceValenceContrib(atomIndex);
    }
  }

  const auto &ovalens =
      PeriodicTable::getTable()->getValenceList(atom.getAtomicNum());
  // if we start with an atom that doesn't have specified valences, we stick
  // with that. otherwise we will use the effective valence
  unsigned int effectiveAtomicNum = atom.getAtomicNum();
  if (ovalens.size() > 1 || ovalens[0] != -1) {
    effectiveAtomicNum = getEffectiveAtomicNum(atom, checkIt, atomIndex);
  }
  unsigned int dv =
      PeriodicTable::getTable()->getDefaultValence(effectiveAtomicNum);
  const auto &valens =
      PeriodicTable::getTable()->getValenceList(effectiveAtomicNum);
  if (accumx2 > 2 * dv && isAromaticAtom(atomIndex)) {
    // this needs some explanation : if the atom is aromatic and
    // accum > dv we assume that no hydrogen can be added
    // to this atom.  We set x = (v + chr) such that x is the
    // closest possible integer to "accum" but less than
    // "accum".
    //
    // "v" here is one of the allowed valences. For example:
    //    sulfur here : O=c1ccs(=O)cc1
    //    nitrogen here : c1cccn1C

    int pval = dv;
    for (auto val : valens) {
      if (val == -1) {
        break;
      }
      if (2 * val > int(accumx2)) {
        break;
      } else {
        pval = val;
      }
    }
    // if we're within 1.5 of the allowed valence, go ahead and take it.
    // this reflects things like the N in c1cccn1C, which starts with
    // accum of 4, but which can be kekulized to C1=CC=CN1C, where
    // the valence is 3 or the bridging N in c1ccn2cncc2c1, which starts
    // with a valence of 4.5, but can be happily kekulized down to a valence
    // of 3
    if (accumx2 - 2 * pval <= 3) {
      accumx2 = 2 * pval;
    }
  }
  // despite promising to not to blame it on him - this a trick Greg
  // came up with: if we have a bond order sum of x.5 (i.e. 1.5, 2.5
  // etc) we would like it to round to the higher integer value --
  // 2.5 to 3 instead of 2 -- so we will add 1 to accumx2.
  // this plays a role in the number of hydrogen that are implicitly
  // added. This will only happen when the accum is a non-integer
  // value and less than the default valence (otherwise the above if
  // statement should have caught it). An example of where this can
  // happen is the following smiles:
  //    C1ccccC1
  // Daylight accepts this smiles and we should be able to Kekulize
  // correctly.
  uint32_t res = (accumx2 + 1) / 2;

  if (strict || checkIt) {
    int maxValence = valens.back();
    int offset = 0;
    // we have to include a special case here for negatively charged P, S, As,
    // and Se, which all support "hypervalent" forms, but which can be
    // isoelectronic to Cl/Ar or Br/Kr, which do not support hypervalent forms.
    if (canBeHypervalent(atom, effectiveAtomicNum)) {
      maxValence = ovalens.back();
      offset -= atom.getFormalCharge();
    }
    // we have historically accepted two-coordinate [H-] as a valid atom. This
    // is highly questionable, but changing it requires some thought. For now we
    // will just keep accepting it
    if (atom.getAtomicNum() == 1 && atom.getFormalCharge() == -1) {
      maxValence = 2;
    }
    // maxValence == -1 signifies that we'll take anything at the high end
    if (maxValence >= 0 && ovalens.back() >= 0 &&
        (int(res) + offset) > maxValence) {
      // the explicit valence is greater than any
      // allowed valence for the atoms

      if (strict) {
        // raise an error
        std::ostringstream errout;
        errout << "Explicit valence for atom # " << atomIndex << " "
               << PeriodicTable::getTable()->getElementSymbol(
                      atom.getAtomicNum())
               << ", " << res << ", is greater than permitted";
        std::string msg = errout.str();
        BOOST_LOG(rdErrorLog) << msg << std::endl;
        throw AtomValenceException(msg, atomIndex);
      } else {
        return -1;
      }
    }
  }
  // Aromatic rounding can leave the sum below the fixed count when the bonds
  // contribute little; the explicit valence is then 0.
  return res >= fixedHs ? res - fixedHs : 0;
}

// Returns a fixed count as is. Otherwise uses the atom's explicit valence,
// computing it with calculateAtomExplicitValence when the cache is unset.
int RDMol::calculateAtomImplicitValence(atomindex_t atomIndex, bool strict,
                                        bool checkIt) const {
  const AtomData &atom = getAtom(atomIndex);
  if (atom.implicitHsFixed) {
    return atom.numImplicitHs;
  }
  int explicitValence = atom.explicitValence;
  if (atom.explicitValence == AtomData::unsetValenceVal) {
    explicitValence = calculateAtomExplicitValence(atomIndex, strict, checkIt);
  }
  // special cases
  auto atomicNum = atom.getAtomicNum();
  if (atomicNum == 0) {
    return 0;
  }
  for (auto [begin, end] = getAtomBonds(atomIndex); begin != end; ++begin) {
    if (QueryOps::hasComplexBondTypeQuery(getBondQuery(*begin))) {
      return 0;
    }
  }

  auto formalCharge = atom.getFormalCharge();
  auto numRadicalElectrons = atom.getNumRadicalElectrons();
  if (explicitValence == 0 && numRadicalElectrons == 0 && atomicNum == 1) {
    if (formalCharge == 1 || formalCharge == -1) {
      return 0;
    } else if (formalCharge == 0) {
      return 1;
    } else {
      if (strict) {
        std::ostringstream errout;
        errout << "Unreasonable formal charge on atom # " << atomIndex << ".";
        std::string msg = errout.str();
        BOOST_LOG(rdErrorLog) << msg << std::endl;
        throw AtomValenceException(msg, atomIndex);
      } else if (checkIt) {
        return -1;
      } else {
        return 0;
      }
    }
  }
  int explicitPlusRadV = explicitValence + atom.getNumRadicalElectrons();

  const auto &ovalens = PeriodicTable::getTable()->getValenceList(atomicNum);
  // if we start with an atom that doesn't have specified valences, we stick
  // with that. otherwise we will use the effective valence for the rest of
  // this.
  unsigned int effectiveAtomicNum = atomicNum;
  if (ovalens.size() > 1 || ovalens[0] != -1) {
    effectiveAtomicNum = getEffectiveAtomicNum(atom, checkIt, atomIndex);
  }
  if (effectiveAtomicNum == 0) {
    return 0;
  }

  // this is basically the difference between the allowed valence of
  // the atom and the explicit valence already specified - tells how
  // many Hs to add
  //

  // The d-block and f-block of the periodic table (i.e. transition metals,
  // lanthanoids and actinoids) have no default valence.
  int dv = PeriodicTable::getTable()->getDefaultValence(effectiveAtomicNum);
  if (dv == -1) {
    return 0;
  }

  // here is how we are going to deal with the possibility of
  // multiple valences
  // - check the explicit valence "ev"
  // - if it is already equal to one of the allowed valences for the
  //    atom return 0
  // - otherwise take return difference between next larger allowed
  //   valence and "ev"
  // if "ev" is greater than all allowed valences for the atom raise an
  // exception
  // finally aromatic cases are dealt with differently - these atoms are allowed
  // only default valences

  // we have to include a special case here for negatively charged P, S, As,
  // and Se, which all support "hypervalent" forms, but which can be
  // isoelectronic to Cl/Ar or Br/Kr, which do not support hypervalent forms.
  if (canBeHypervalent(atom, effectiveAtomicNum)) {
    effectiveAtomicNum = atomicNum;
    explicitPlusRadV -= formalCharge;
  }
  const auto &valens =
      PeriodicTable::getTable()->getValenceList(effectiveAtomicNum);

  int res = 0;
  // if we have an aromatic case treat it differently
  if (isAromaticAtom(atomIndex)) {
    if (explicitPlusRadV <= dv) {
      res = dv - explicitPlusRadV;
    } else {
      // As we assume when finding the explicitPlusRadValence if we are
      // aromatic we should not be adding any hydrogen and already
      // be at an accepted valence state,

      // FIX: this is just ERROR checking and probably moot - the
      // explicitPlusRadValence function called above should assure us that
      // we satisfy one of the accepted valence states for the
      // atom. The only diff I can think of is in the way we handle
      // formal charge here vs the explicit valence function.
      bool satis = false;
      for (auto vi = valens.begin(); vi != valens.end() && *vi > 0; ++vi) {
        if (explicitPlusRadV == *vi) {
          satis = true;
          break;
        }
      }
      if (!satis && (strict || checkIt)) {
        if (strict) {
          std::ostringstream errout;
          errout << "Explicit valence for aromatic atom # " << atomIndex
                 << " not equal to any accepted valence\n";
          std::string msg = errout.str();
          BOOST_LOG(rdErrorLog) << msg << std::endl;
          throw AtomValenceException(msg, atomIndex);
        } else {
          return -1;
        }
      }
      res = 0;
    }
  } else {
    // non-aromatic case we are allowed to have non default valences
    // and be able to add hydrogens
    res = -1;
    for (auto vi = valens.begin(); vi != valens.end() && *vi >= 0; ++vi) {
      int tot = *vi;
      if (explicitPlusRadV <= tot) {
        res = tot - explicitPlusRadV;
        break;
      }
    }
    if (res < 0) {
      if ((strict || checkIt) && valens.back() != -1 && ovalens.back() > 0) {
        // this means that the explicit valence is greater than any
        // allowed valence for the atoms
        if (strict) {
          // raise an error
          std::ostringstream errout;
          errout << "Explicit valence for atom # " << atomIndex << " "
                 << PeriodicTable::getTable()->getElementSymbol(atomicNum)
                 << " greater than permitted";
          std::string msg = errout.str();
          BOOST_LOG(rdErrorLog) << msg << std::endl;
          throw AtomValenceException(msg, atomIndex);
        } else {
          return -1;
        }
      } else {
        res = 0;
      }
    }
  }
  return res;
}

uint32_t RDMol::calcAtomExplicitValence(atomindex_t atomIndex, bool strict) {
  bool checkIt = false;
  AtomData &atom = getAtom(atomIndex);
  atom.explicitValence =
      calculateAtomExplicitValence(atomIndex, strict, checkIt);
  return atom.explicitValence;
}

uint32_t RDMol::calcAtomImplicitValence(atomindex_t atomIndex, bool strict) {
  AtomData &atom = getAtom(atomIndex);
  if (atom.explicitValence == AtomData::unsetValenceVal) {
    calcAtomExplicitValence(atomIndex, strict);
  }
  bool checkIt = false;
  atom.numImplicitHs = calculateAtomImplicitValence(atomIndex, strict, checkIt);
  return atom.numImplicitHs;
}

bool RDMol::hasAtomValenceViolation(atomindex_t atomIndex) const {
  // Ignore dummy atoms, query atoms, or atoms attached to query bonds
  auto [begin, end] = getAtomBonds(atomIndex);
  auto is_query = [this](auto b) { return hasBondQuery(b); };
  const AtomData &atom = getAtom(atomIndex);
  auto atomicNum = atom.getAtomicNum();
  if (atomicNum == 0 || hasAtomQuery(atomIndex) ||
      std::any_of(begin, end, is_query)) {
    return false;
  }

  unsigned int effectiveAtomicNum;
  try {
    bool checkIt = true;
    effectiveAtomicNum = getEffectiveAtomicNum(atom, checkIt, atomIndex);
  } catch (const AtomValenceException &) {
    return true;
  }

  // special case for H:
  if (atomicNum == 1) {
    if (atom.getFormalCharge() > 1 || atom.getFormalCharge() < -1) {
      return true;
    }
  } else {
    // Non-H checks for absurd charge values:
    //   1. the formal charge is larger than the atomic number
    //   2. the formal charge moves us to a different row of the periodic table
    if (int(atom.getFormalCharge()) > int(atomicNum) ||
        PeriodicTable::getTable()->getRow(atomicNum) !=
            PeriodicTable::getTable()->getRow(effectiveAtomicNum)) {
      return true;
    }
  }

  bool strict = false;
  bool checkIt = true;
  if (calculateAtomExplicitValence(atomIndex, strict, checkIt) == -1 ||
      calculateAtomImplicitValence(atomIndex, strict, checkIt) == -1) {
    return true;
  }
  return false;
}

// These are copied from Atom.cpp
static const unsigned char octahedral_invert[31] = {
    0,   //  0 -> 0
    2,   //  1 -> 2
    1,   //  2 -> 1
    16,  //  3 -> 16
    14,  //  4 -> 14
    15,  //  5 -> 15
    18,  //  6 -> 18
    17,  //  7 -> 17
    10,  //  8 -> 10
    11,  //  9 -> 11
    8,   // 10 -> 8
    9,   // 11 -> 9
    13,  // 12 -> 13
    12,  // 13 -> 12
    4,   // 14 -> 4
    5,   // 15 -> 5
    3,   // 16 -> 3
    7,   // 17 -> 7
    6,   // 18 -> 6
    24,  // 19 -> 24
    23,  // 20 -> 23
    22,  // 21 -> 22
    21,  // 22 -> 21
    20,  // 23 -> 20
    19,  // 24 -> 19
    30,  // 25 -> 30
    29,  // 26 -> 29
    28,  // 27 -> 28
    27,  // 28 -> 27
    26,  // 29 -> 26
    25   // 30 -> 25
};

static const unsigned char trigonalbipyramidal_invert[21] = {
    0,   //  0 -> 0
    2,   //  1 -> 2
    1,   //  2 -> 1
    4,   //  3 -> 4
    3,   //  4 -> 3
    6,   //  5 -> 6
    5,   //  6 -> 5
    8,   //  7 -> 8
    7,   //  8 -> 7
    11,  //  9 -> 11
    12,  // 10 -> 12
    9,   // 11 -> 9
    10,  // 12 -> 10
    14,  // 13 -> 14
    13,  // 14 -> 13
    20,  // 15 -> 20
    19,  // 16 -> 19
    18,  // 17 -> 28
    17,  // 18 -> 17
    16,  // 19 -> 16
    15   // 20 -> 15
};

bool RDMol::invertAtomChirality(atomindex_t atomIndex) {
  AtomData &atom = getAtom(atomIndex);
  using AtomEnums::ChiralType;
  const ChiralType type = atom.getChiralTag();
  if (type == ChiralType::CHI_TETRAHEDRAL_CW) {
    atom.setChiralTag(ChiralType::CHI_TETRAHEDRAL_CCW);
    return true;
  }
  if (type == ChiralType::CHI_TETRAHEDRAL_CCW) {
    atom.setChiralTag(ChiralType::CHI_TETRAHEDRAL_CW);
    return true;
  }
  uint32_t *permProp = getAtomPropArrayIfPresent<uint32_t>(
      common_properties::_chiralPermutationToken);
  if (permProp == nullptr ||
      !hasAtomProp(common_properties::_chiralPermutationToken, atomIndex)) {
    return false;
  }

  uint32_t perm = permProp[atomIndex];
  switch (type) {
    case ChiralType::CHI_TETRAHEDRAL:
      if (perm == 1) {
        perm = 2;
      } else if (perm == 2) {
        perm = 1;
      } else {
        perm = 0;
      }
      permProp[atomIndex] = perm;
      return perm != 0;
    case ChiralType::CHI_TRIGONALBIPYRAMIDAL:
      perm = (perm <= 20) ? trigonalbipyramidal_invert[perm] : 0;
      permProp[atomIndex] = perm;
      return perm != 0;
    case ChiralType::CHI_OCTAHEDRAL:
      perm = (perm <= 30) ? octahedral_invert[perm] : 0;
      permProp[atomIndex] = perm;
      return perm != 0;
    default:
      break;
  }
  return false;
}

void RDMol::clearComputedProps(bool includeRings) {
  // the SSSR information:
  if (includeRings) {
    ringInfo.reset();
  }

  // Clear "computed" properties
  size_t destPropIndex = 0;
  for (size_t sourcePropIndex = 0, numProps = properties.size();
       sourcePropIndex < numProps; ++sourcePropIndex) {
    if (!properties[sourcePropIndex].isComputed()) {
      if (destPropIndex != sourcePropIndex) {
        properties[destPropIndex] = std::move(properties[sourcePropIndex]);
      }
      ++destPropIndex;
    }
  }
  if (destPropIndex != properties.size()) {
    properties.resize(destPropIndex);
  }
}

std::vector<std::string> RDMol::getPropList(bool includePrivate,
                                            bool includeComputed,
                                            RDProperties::Scope scope,
                                            uint32_t index) const {
  PRECONDITION(
      scope == RDProperties::Scope::MOL ||
          index == RDProperties::PropIterator::anyIndexMarker ||
          (scope == RDProperties::Scope::ATOM && index < getNumAtoms()) ||
          (scope == RDProperties::Scope::BOND && index < getNumBonds()),
      "RDMol::getPropList index out of range");
  std::vector<std::string> res;
  for (const auto &prop : properties) {
    if (prop.scope() != scope) {
      continue;
    }
    if (scope != RDProperties::Scope::MOL &&
        index != RDProperties::PropIterator::anyIndexMarker &&
        !prop.d_arrayData.isSetMask[index]) {
      continue;
    }
    if (!includeComputed && prop.isComputed()) {
      continue;
    }
    const std::string &name = prop.name().getString();
    if (!includePrivate && name[0] == '_') {
      continue;
    }
    res.push_back(name);
  }
  return res;
}

void RDMol::clearProps() { properties.clear(); }

void RDMol::copyProp(const PropToken &destinationName, const RDMol &sourceMol,
                     const PropToken &sourceName, RDProperties::Scope scope) {
  PRECONDITION(scope == RDProperties::Scope::MOL ||
                   (scope == RDProperties::Scope::ATOM &&
                    getNumAtoms() == sourceMol.getNumAtoms()) ||
                   (scope == RDProperties::Scope::BOND &&
                    getNumBonds() == sourceMol.getNumBonds()),
               "Atom or bond counts must match in RDMol::copyProp");
  const auto *sourceProp = sourceMol.findProp(sourceName, scope);
  PRECONDITION(sourceProp != nullptr,
               "Source property missing in RDMol::copyProp");
  if (!sourceProp) {
    return;
  }
  auto *existingDestProp = findProp(destinationName, scope);
  if (existingDestProp != nullptr) {
    // No need to copy to self
    if (existingDestProp != sourceProp) {
      // Overwrite existing
      *existingDestProp = *sourceProp;
    }
    return;
  }
  auto &destProp = properties.emplace_back(*sourceProp);
  destProp.d_name = destinationName;
}

void RDMol::copySingleProp(const PropToken &destinationName,
                           uint32_t destinationIndex, const RDMol &sourceMol,
                           const PropToken &sourceName, uint32_t sourceIndex,
                           RDProperties::Scope scope) {
  PRECONDITION(scope != RDProperties::Scope::MOL,
               "RDMol::copyPropSingleIndex doesn't support molecule scope");
  PRECONDITION(
      (scope == RDProperties::Scope::ATOM &&
       sourceIndex < sourceMol.getNumAtoms() &&
       destinationIndex < getNumAtoms()) ||
          (scope == RDProperties::Scope::BOND &&
           sourceIndex < sourceMol.getNumBonds() &&
           destinationIndex < getNumBonds()),
      "atom or bond indices must be in bounds in RDMol::copyPropSingleIndex");
  const auto *sourceProp = sourceMol.findProp(sourceName, scope);
  PRECONDITION(sourceProp != nullptr,
               "Source property missing in RDMol::copyProp");

  auto *destProp = findProp(destinationName, scope);
  if (destProp == nullptr) {
    destProp = &properties.emplace_back();
    destProp->d_name = destinationName;
    destProp->d_isComputed = sourceProp->d_isComputed;
    destProp->d_scope = scope;
    uint32_t destSize =
        (scope == RDProperties::Scope::ATOM) ? getNumAtoms() : getNumBonds();
    destProp->d_arrayData = RDProperties::PropArray(
        destSize, sourceProp->d_arrayData.family, false);
  } else if (sourceProp->d_arrayData.family != destProp->d_arrayData.family) {
    // Check if types are compatible signed/unsigned integer pairs
    auto sourceFamily = sourceProp->d_arrayData.family;
    auto destFamily = destProp->d_arrayData.family;
    bool integerCompatible =
        (sourceFamily == RDProperties::PropertyType::INT32 &&
         destFamily == RDProperties::PropertyType::UINT32) ||
        (sourceFamily == RDProperties::PropertyType::UINT32 &&
         destFamily == RDProperties::PropertyType::INT32) ||
        (sourceFamily == RDProperties::PropertyType::INT64 &&
         destFamily == RDProperties::PropertyType::UINT64) ||
        (sourceFamily == RDProperties::PropertyType::UINT64 &&
         destFamily == RDProperties::PropertyType::INT64);

    if (!integerCompatible) {
      // Convert to RDValue to support type mismatch
      if (destProp->d_arrayData.family != RDProperties::PropertyType::ANY) {
        destProp->d_arrayData.convertToRDValue();
      }
      PRECONDITION(
          destProp->d_arrayData.family == RDProperties::PropertyType::ANY,
          "convertToRDValue should make family ANY");
      destProp->d_isComputed = sourceProp->d_isComputed;
      auto *destData = static_cast<RDValue *>(destProp->d_arrayData.data);
      RDValue::cleanup_rdvalue(destData[destinationIndex]);
      static_cast<RDValue *>(destData)[destinationIndex] =
          sourceProp->d_arrayData.getValueAs<RDValue>(sourceIndex);

      // Set the isSetMask when copying with type conversion
      bool &isSet = destProp->d_arrayData.isSetMask[destinationIndex];
      if (!isSet) {
        isSet = true;
        ++destProp->d_arrayData.numSet;
      }
      return;
    }
    // If integer-compatible, fall through to direct copy
  }

  // Copy directly (including integer-compatible types with different family
  // enums)
  destProp->d_isComputed = sourceProp->d_isComputed;
  auto sourceFamily = sourceProp->d_arrayData.family;
  auto destFamily = destProp->d_arrayData.family;
  const auto *sourceData = sourceProp->d_arrayData.data;
  auto *destData = destProp->d_arrayData.data;

  if ((sourceFamily == RDProperties::PropertyType::INT32 ||
       sourceFamily == RDProperties::PropertyType::UINT32) &&
      (destFamily == RDProperties::PropertyType::INT32 ||
       destFamily == RDProperties::PropertyType::UINT32)) {
    // Copy 32-bit integer (signed or unsigned)
    static_cast<int32_t *>(destData)[destinationIndex] =
        static_cast<const int32_t *>(sourceData)[sourceIndex];
  } else if ((sourceFamily == RDProperties::PropertyType::INT64 ||
              sourceFamily == RDProperties::PropertyType::UINT64) &&
             (destFamily == RDProperties::PropertyType::INT64 ||
              destFamily == RDProperties::PropertyType::UINT64)) {
    // Copy 64-bit integer (signed or unsigned)
    static_cast<int64_t *>(destData)[destinationIndex] =
        static_cast<const int64_t *>(sourceData)[sourceIndex];
  } else if (is8BitType(destFamily)) {
    static_cast<char *>(destData)[destinationIndex] =
        static_cast<const char *>(sourceData)[sourceIndex];
  } else if (is32BitType(destFamily)) {
    static_cast<int32_t *>(destData)[destinationIndex] =
        static_cast<const int32_t *>(sourceData)[sourceIndex];
  } else if (is64BitType(destFamily)) {
    static_cast<int64_t *>(destData)[destinationIndex] =
        static_cast<const int64_t *>(sourceData)[sourceIndex];
  } else {
    copy_rdvalue(static_cast<RDValue *>(destData)[destinationIndex],
                 static_cast<const RDValue *>(sourceData)[sourceIndex]);
  }
  bool &isSet = destProp->d_arrayData.isSetMask[destinationIndex];
  if (!isSet) {
    isSet = true;
    ++destProp->d_arrayData.numSet;
  }
}

bool RDMol::hasProp(const PropToken &name) const {
  return findProp(name, RDProperties::Scope::MOL) != nullptr;
}

bool RDMol::hasAtomProp(const PropToken &name,
                        const std::uint32_t index) const {
  const RDProperties::Property *prop =
      findProp(name, RDProperties::Scope::ATOM);
  if (prop == nullptr) {
    return false;
  }
  return prop->d_arrayData.isSetMask[index];
}

bool RDMol::hasBondProp(const PropToken &name,
                        const std::uint32_t index) const {
  const RDProperties::Property *prop =
      findProp(name, RDProperties::Scope::BOND);
  if (prop == nullptr) {
    return false;
  }
  return prop->d_arrayData.isSetMask[index];
}

void RDMol::updatePropertyCache(bool strict) {
  for (uint32_t atomIndex = 0, numAtoms = getNumAtoms(); atomIndex < numAtoms;
       ++atomIndex) {
    updateAtomPropertyCache(atomIndex, strict);
  }
  for (uint32_t bondIndex = 0, numBonds = getNumBonds(); bondIndex < numBonds;
       ++bondIndex) {
    updateBondPropertyCache(bondIndex, strict);
  }
}

bool RDMol::needsUpdatePropertyCache() const {
  for (uint32_t atomIndex = 0, numAtoms = getNumAtoms(); atomIndex < numAtoms;
       ++atomIndex) {
    if (getAtom(atomIndex).needsUpdatePropertyCache()) {
      return true;
    }
  }
  // there is no test for bonds yet since they do not obtain a valence property
  return false;
}

void RDMol::clearPropertyCache() {
  for (uint32_t atomIndex = 0, numAtoms = getNumAtoms(); atomIndex < numAtoms;
       ++atomIndex) {
    getAtom(atomIndex).clearPropertyCache();
  }
}

AtomData &RDMol::addAtom() {
  const atomindex_t newAtomIndex = atomData.size();
  auto &newAtom = atomData.emplace_back();
  atomBondStarts.push_back(bondDataIndices.size());

  // Handle properties
  for (RDProperties::Property &property : properties) {
    if (property.scope() != RDProperties::Scope::ATOM) {
      continue;
    }
    property.d_arrayData.appendElement();
  }

  // Resize atomQueries, but only if it's already in use
  if (atomQueries.size() != 0 && atomQueries.size() == newAtomIndex) {
    atomQueries.emplace_back(nullptr);
  }

  if (numConformers > 0) {
    allocateConformers(numConformers, getNumAtoms());
    for (size_t i = 0; i < numConformers; i++) {
      const size_t lastElementAtomIdx =
          i * 3 * conformerAtomCapacity + 3 * newAtomIndex;
      for (int j = 0; j < 3; j++) {
        conformerPositionData[lastElementAtomIdx + j] = 0.0;
      }
    }
  }

  return newAtom;
}

BondData &RDMol::addBond(uint32_t beginAtomIdx, uint32_t endAtomIdx,
                         BondEnums::BondType bondType, bool updateAromaticity) {
  URANGE_CHECK(beginAtomIdx, getNumAtoms());
  URANGE_CHECK(endAtomIdx, getNumAtoms());
  PRECONDITION(beginAtomIdx != endAtomIdx,
               "Cannot create a bond between an atom and itself");
  PRECONDITION(getBondIndexBetweenAtoms(beginAtomIdx, endAtomIdx) ==
                   std::numeric_limits<uint32_t>::max(),
               "Bond already exists between atoms");
  const int firstAtomIdx = std::max(beginAtomIdx, endAtomIdx);
  const int secondAtomIdx = std::min(beginAtomIdx, endAtomIdx);

  // Insert the larger atom index first
  const uint32_t newBondIndex = bondData.size();
  auto &newBond = bondData.emplace_back();
  bondDataIndices.insert(
      bondDataIndices.begin() + atomBondStarts[firstAtomIdx + 1],
      bondData.size() - 1);
  bondDataIndices.insert(
      bondDataIndices.begin() + atomBondStarts[secondAtomIdx + 1],
      bondData.size() - 1);
  otherAtomIndices.insert(
      otherAtomIndices.begin() + atomBondStarts[firstAtomIdx + 1],
      secondAtomIdx);
  otherAtomIndices.insert(
      otherAtomIndices.begin() + atomBondStarts[secondAtomIdx + 1],
      firstAtomIdx);

  newBond.bondType = bondType;
  newBond.beginAtomIdx = beginAtomIdx;
  newBond.endAtomIdx = endAtomIdx;

  for (uint32_t i = 0; i < atomBondStarts.size(); i++) {
    auto &atomBondStart = atomBondStarts[i];
    if (i > endAtomIdx) {
      atomBondStart++;
    }
    if (i > beginAtomIdx) {
      atomBondStart++;
    }
  }

  if (bondType == BondEnums::BondType::AROMATIC) {
    newBond.setIsAromatic(true);
    if (updateAromaticity) {
      getAtom(beginAtomIdx).setIsAromatic(true);
      getAtom(endAtomIdx).setIsAromatic(true);
    }
  }

  // Handle properties
  for (RDProperties::Property &property : properties) {
    if (property.scope() != RDProperties::Scope::BOND) {
      continue;
    }
    property.d_arrayData.appendElement();
  }

  // Resize bondQueries, but only if it's already in use
  if (bondQueries.size() != 0 && bondQueries.size() == newBondIndex) {
    bondQueries.emplace_back(nullptr);
  }

  // we're in a batch edit, and at least one of the bond ends is scheduled
  // for deletion, so mark the new bond for deletion too:
  if (dp_delAtoms &&
      ((beginAtomIdx < dp_delAtoms->size() &&
        dp_delAtoms->test(beginAtomIdx)) ||
       (endAtomIdx < dp_delAtoms->size() && dp_delAtoms->test(endAtomIdx)))) {
    if (dp_delBonds->size() < newBondIndex + 1) {
      dp_delBonds->resize(newBondIndex + 1);
    }
    dp_delBonds->set(newBondIndex);
  }

  // NOTE: This diverges from reference, but we decided this is the most
  // straightforward way to avoid other problems when unpickling atoms.
  // // reset property cache
  // getAtom(beginAtomIdx).clearPropertyCache();
  // getAtom(endAtomIdx).clearPropertyCache();

  return newBond;
}

namespace {

//! Removes all instances of index from the bookmarks and decrements all
//! indices greater than index. A bookmark whose list empties stays in the
//! map: getAll*WithBookmarks returns it as an empty list, and has*Bookmark
//! reports it as absent.
void removeIndexAndDecrementBookmarks(
    std::unordered_map<int, std::vector<int>> &bookmarks, int index) {
  for (auto &[mark, indices] : bookmarks) {
    indices.erase(std::remove(indices.begin(), indices.end(), index),
                  indices.end());
    for (int &idx : indices) {
      if (idx > index) {
        --idx;
      }
    }
  }
}

//! Removes the indices in \c sortedIndices, sorted in increasing order, from
//! the bookmarks and renumbers the others, as removeIndexAndDecrementBookmarks
//! does for each index in decreasing order.
void removeIndicesFromBookmarks(
    std::unordered_map<int, std::vector<int>> &bookmarks,
    const std::vector<uint32_t> &sortedIndices) {
  for (auto &[mark, indices] : bookmarks) {
    size_t kept = 0;
    for (int index : indices) {
      if (index >= 0 &&
          isRemovedIndex(sortedIndices, static_cast<uint32_t>(index))) {
        continue;
      }
      indices[kept++] = index < 0
                            ? index
                            : static_cast<int>(indexAfterRemoving(
                                  sortedIndices, static_cast<uint32_t>(index)));
    }
    indices.resize(kept);
  }
}

//! Erases the elements of \c values set in \c removed, keeping the order of
//! the others.
template <typename T>
void eraseMarked(std::vector<T> &values,
                 const boost::dynamic_bitset<> &removed) {
  size_t kept = 0;
  for (size_t i = 0; i < values.size(); ++i) {
    if (i < removed.size() && removed[i]) {
      continue;
    }
    if (kept != i) {
      values[kept] = std::move(values[i]);
    }
    ++kept;
  }
  values.resize(kept);
}

//! Updates bond \c bondIndex's _MolFileBondEndPts, a V3000 list of 1-based
//! atom indices, for the removal of atom \c atomIndex: drops the atom,
//! renumbers the atoms after it, and clears the list and _MolFileBondAttach
//! once no atoms remain.
void adjustMolFileBondEndPts(RDMol &mol, uint32_t bondIndex,
                             uint32_t atomIndex) {
  std::string sprop;
  if (!mol.getBondPropIfPresent(common_properties::_MolFileBondEndPtsToken,
                                bondIndex, sprop)) {
    return;
  }
  if (sprop.empty() || sprop.front() != '(' || sprop.back() != ')') {
    return;
  }

  // This code could be optimized to avoid separate strings
  // or even avoid a vector of ints, if it becomes a bottleneck.
  sprop = sprop.substr(1, sprop.length() - 2);
  boost::char_separator<char> sep(" ");
  boost::tokenizer<boost::char_separator<char>> tokens(sprop, sep);
  unsigned int num_ats = std::stod(*tokens.begin());
  std::vector<unsigned int> oats;
  auto beg = tokens.begin();
  ++beg;
  std::transform(beg, tokens.end(), std::back_inserter(oats),
                 [](const std::string &a) { return std::stod(a); });

  auto idx_pos = std::find(oats.begin(), oats.end(), atomIndex + 1);
  if (idx_pos != oats.end()) {
    oats.erase(idx_pos);
    --num_ats;
  }
  if (!num_ats) {
    mol.clearSingleBondProp(common_properties::_MolFileBondEndPtsToken,
                            bondIndex);
    mol.clearSingleBondProp(common_properties::_MolFileBondAttachToken,
                            bondIndex);
  } else {
    sprop = "(" + std::to_string(num_ats) + " ";
    for (auto &i : oats) {
      if (i > atomIndex + 1) {
        --i;
      }
      sprop += std::to_string(i) + " ";
    }
    sprop[sprop.length() - 1] = ')';
    mol.setSingleBondProp(common_properties::_MolFileBondEndPtsToken, bondIndex,
                          sprop);
  }
}

void removeIndexAndDecrementMonomerInfo(
    std::unordered_map<int, std::unique_ptr<AtomMonomerInfo>> &monomerInfo,
    int index, uint32_t numAtoms) {
  monomerInfo.erase(index);
  for (uint32_t i = index + 1; i < numAtoms; ++i) {
    auto mit = monomerInfo.find(i);
    if (mit != monomerInfo.end()) {
      monomerInfo[i - 1] = std::move(mit->second);
      monomerInfo.erase(mit);
    }
  }
}
}  // namespace

void RDMol::removeAtom(atomindex_t atomIndex, bool clearProps) {
  URANGE_CHECK(atomIndex, getNumAtoms());

  if (dp_delAtoms != nullptr) {
    if (dp_delAtoms->size() < getNumAtoms()) {
      dp_delAtoms->resize(getNumAtoms(), false);
    }
    dp_delAtoms->set(atomIndex);
    return;
  }

  // Remove bonds attached to the atom.  removeBond will change this array,
  // so we copy it, first.
  // TODO: To avoid having to copy the atom indices to a new array and delete
  // the bonds based on atom indices, and shift bond properties multiple times,
  // delete all of the bonds in bulk.
  const uint32_t numAtomsOrig = getNumAtoms();
  auto [atomBondsBegin, atomBondsEnd] = getAtomBonds(atomIndex);
  constexpr uint32_t localBufferSize = 8;
  uint32_t localBuffer[localBufferSize];
  uint32_t numBonds = atomBondsEnd - atomBondsBegin;
  std::unique_ptr<uint32_t[]> bondsDeleter;
  uint32_t *bondsToDelete;
  if (numBonds < localBufferSize) {
    bondsToDelete = localBuffer;
  } else {
    bondsToDelete = new uint32_t[numBonds];
    bondsDeleter.reset(bondsToDelete);
  }
  for (uint32_t i = 0; i < numBonds; i++) {
    bondsToDelete[i] = atomBondsBegin[i];
  }
  // Sort in descending order so that we can remove bonds without changing the
  // indexing
  std::sort(bondsToDelete, bondsToDelete + numBonds, std::greater<uint32_t>());

  for (uint32_t i = 0; i < numBonds; ++i) {
    removeBond(bondsToDelete[i]);
  }

  // Update atom indices in otherAtomIndices
  for (unsigned int &a : otherAtomIndices) {
    if (a > atomIndex) {
      --a;
    }
  }
  // Update bond data
  for (BondData &bond : bondData) {
    if (bond.beginAtomIdx > atomIndex) {
      --bond.beginAtomIdx;
    }
    if (bond.endAtomIdx > atomIndex) {
      --bond.endAtomIdx;
    }
  }

  // Update queries
  if (atomQueries.size() != 0) {
    atomQueries.erase(atomQueries.begin() + atomIndex);
  }

  // Handle conformers
  if (atomIndex != numAtomsOrig - 1) {
    const int conformerOffset = conformerAtomCapacity * 3;
    const int copySize =
        sizeof(conformerPositionData[0]) * 3 * (numAtomsOrig - atomIndex - 1);

    for (uint32_t i = 0; i < numConformers; i++) {
      std::memmove(
          &conformerPositionData[i * conformerOffset + atomIndex * 3],
          &conformerPositionData[i * conformerOffset + (atomIndex + 1) * 3],
          copySize);
    }
  }

  // Update bookmarks
  removeIndexAndDecrementBookmarks(atomBookmarks, atomIndex);

  // update MonomerInfo
  if (!monomerInfo.empty()) {
    removeIndexAndDecrementMonomerInfo(monomerInfo, atomIndex, numAtomsOrig);
  }

  // Update atom indices in bond stereoAtoms
  for (size_t i = 0, n = getNumBonds(); i < n; ++i) {
    if (hasBondStereoAtoms(i)) {
      const atomindex_t *stereoAtoms = getBondStereoAtoms(i);
      if (stereoAtoms[0] == atomIndex || stereoAtoms[1] == atomIndex) {
        clearBondStereoAtoms(i);
      } else {
        atomindex_t newStereoAtom0 = stereoAtoms[0];
        atomindex_t newStereoAtom1 = stereoAtoms[1];
        if (newStereoAtom0 > atomIndex) {
          --newStereoAtom0;
        }
        if (newStereoAtom1 > atomIndex) {
          --newStereoAtom1;
        }
        setBondStereoAtoms(i, newStereoAtom0, newStereoAtom1);
      }
    }
  }

  // Update substance groups.
  removeSubstanceGroupsReferencingAtom(*this, atomIndex);

  // Update stereo groups.
  if (stereoGroups != nullptr) {
    stereoGroups->removeAtomFromGroups(atomIndex, /*decrement=*/true);
  }

  // Clear computed properties
  if (clearProps) {
    clearComputedProps(true);
  }

  // Shift atom property data back
  for (RDProperties::Property &property : properties) {
    if (property.scope() != RDProperties::Scope::ATOM) {
      continue;
    }
    property.d_arrayData.removeElement(atomIndex);
  }

  // Update special cases of properties referring to atom indices.
  // The _ringStereoAtomsAll, _ringStereoAtomsBegins, and
  // _ringStereoGroup properties are all "computed", so should be removed above.
  // TODO: Do they need to be removed in case !clearProps?

  if (findProp(common_properties::_MolFileBondEndPtsToken,
               RDProperties::Scope::BOND) != nullptr) {
    for (uint32_t i = 0, n = getNumBonds(); i < n; ++i) {
      adjustMolFileBondEndPts(*this, i, atomIndex);
    }
  }

  // There aren't any other special cases yet.
  // Shift back atomData and atomBondStarts
  atomData.erase(atomData.begin() + atomIndex);
  atomBondStarts.erase(atomBondStarts.begin() + atomIndex);

  // Reset our ring info structure, because it is pretty likely
  // to be wrong now. This might have already been done in removeBond or
  // clearComputedProps above, but removing an isolated atom can still
  // invalidate ringInfo.
  ringInfo.reset();
}

void RDMol::removeBond(uint32_t bondIndex) {
  // Removing a nonexistent bond is a no-op.
  if (bondIndex >= getNumBonds()) {
    return;
  }

  if (dp_delBonds != nullptr) {
    if (dp_delBonds->size() < getNumBonds()) {
      dp_delBonds->resize(getNumBonds(), false);
    }
    dp_delBonds->set(bondIndex);
    return;
  }

  uint32_t startAtom = getBond(bondIndex).beginAtomIdx;
  uint32_t endAtom = getBond(bondIndex).endAtomIdx;
  // Handle props
  for (RDProperties::Property &property : properties) {
    if (property.scope() != RDProperties::Scope::BOND) {
      continue;
    }
    property.d_arrayData.removeElement(bondIndex);
  }

  // Update queries
  if (bondQueries.size() != 0) {
    bondQueries.erase(bondQueries.begin() + bondIndex);
  }

  // remove any bookmarks which point to this bond:
  removeIndexAndDecrementBookmarks(bondBookmarks, bondIndex);

  // Handle stereo. We loop over all bonds of both atoms, searching to see if
  // the second atom of the pair was listed as the stereo atom of one of these
  // bonds.
  std::array<std::pair<uint32_t, uint32_t>, 2> iterateAndLookupIndices = {
      std::pair<uint32_t, uint32_t>{startAtom, endAtom},
      std::pair<uint32_t, uint32_t>{endAtom, startAtom}};

  for (const auto &[iterateOverBondsIndex, lookForAtomAsStereoIndex] :
       iterateAndLookupIndices) {
    auto [begin, end] = getAtomBonds(iterateOverBondsIndex);
    for (auto bondIterator = begin; bondIterator != end; ++bondIterator) {
      if (*bondIterator == bondIndex) {
        // This is the self bond, it's going away anyway.
        continue;
      }
      auto stereoAtoms = getBondStereoAtoms(*bondIterator);
      if (stereoAtoms[0] == lookForAtomAsStereoIndex ||
          stereoAtoms[1] == lookForAtomAsStereoIndex) {
        clearBondStereoAtoms(*bondIterator);
        // github #6900 if we remove stereo atoms we need to remove
        //  the CIS and or TRANS since this requires stereo atoms
        BondData &oBondData = getBond(*bondIterator);
        const BondEnums::BondStereo stereo = oBondData.getStereo();
        if (stereo == BondEnums::BondStereo::STEREOCIS ||
            stereo == BondEnums::BondStereo::STEREOTRANS) {
          oBondData.setStereo(BondEnums::BondStereo::STEREONONE);
        }
      }
    }
  }

  // reset our ring info structure, because it is pretty likely
  // to be wrong now:
  ringInfo.reset();
  // Handle substance groups
  removeSubstanceGroupsReferencingBond(*this, bondIndex);

  // Handle stereo groups
  if (stereoGroups != nullptr) {
    stereoGroups->removeBondFromGroups(bondIndex, /*decrement=*/true);
  }

  // Finally remove the bond and update index vectors.
  bondData.erase(bondData.begin() + bondIndex);

  // Find the relevant entry in bondDataIndices. Note that these may be out of
  // order.
  uint32_t beginSearchIdx = atomBondStarts[endAtom];
  uint32_t endSearchIdx = atomBondStarts[endAtom + 1];
  while (beginSearchIdx < endSearchIdx) {
    if (bondDataIndices[beginSearchIdx] == bondIndex) {
      break;
    }
    ++beginSearchIdx;
  }
  if (beginSearchIdx == endSearchIdx) {
    throw ValueErrorException("Bond not found in atomBondStarts range");
  }
  uint32_t endToErase = beginSearchIdx;

  // Now do the same for the begin atom.
  beginSearchIdx = atomBondStarts[startAtom];
  endSearchIdx = atomBondStarts[startAtom + 1];
  while (beginSearchIdx < endSearchIdx) {
    if (bondDataIndices[beginSearchIdx] == bondIndex) {
      break;
    }
    ++beginSearchIdx;
  }
  if (beginSearchIdx == endSearchIdx) {
    throw ValueErrorException("Bond not found in atomBondStarts range");
  }
  const uint32_t beginToErase = beginSearchIdx;

  const uint32_t removeIndices[2]{std::min(beginToErase, endToErase),
                                  std::max(beginToErase, endToErase)};
  eraseMultipleIndices(bondDataIndices, removeIndices, 2);
  eraseMultipleIndices(otherAtomIndices, removeIndices, 2);

  for (uint32_t i = 0; i < atomBondStarts.size(); i++) {
    auto &atomBondStart = atomBondStarts[i];
    if (i > endAtom) {
      atomBondStart--;
    }
    if (i > startAtom) {
      atomBondStart--;
    }
  }

  for (uint32_t &dataIndex : bondDataIndices) {
    if (dataIndex > bondIndex) {
      --dataIndex;
    }
  }
}

void RDMol::beginBatchEdit() {
  if (dp_delAtoms != nullptr) {
    throw ValueErrorException("Attempt to re-enter batchEdit mode");
  }
  dp_delAtoms = std::make_unique<boost::dynamic_bitset<>>(getNumAtoms(), false);
  dp_delBonds = std::make_unique<boost::dynamic_bitset<>>(getNumBonds(), false);
}

void RDMol::commitBatchEdit() {
  if (dp_delAtoms == nullptr) {
    return;
  }
  const auto removedAtoms = std::move(dp_delAtoms);
  const auto removedBonds = std::move(dp_delBonds);
  removedAtoms->resize(getNumAtoms(), false);
  removedBonds->resize(getNumBonds(), false);

  // A removed atom's bonds go with it.
  for (size_t atom = removedAtoms->find_first();
       atom != boost::dynamic_bitset<>::npos;
       atom = removedAtoms->find_next(atom)) {
    auto [begin, end] = getAtomBonds(atom);
    for (auto bondIterator = begin; bondIterator != end; ++bondIterator) {
      removedBonds->set(*bondIterator);
    }
  }

  if (removedBonds->any()) {
    batchRemoveBonds(*removedBonds);
  }
  if (removedAtoms->any()) {
    batchRemoveAtoms(*removedAtoms);
  }
}

void RDMol::batchRemoveBonds(const boost::dynamic_bitset<> &removed) {
  const uint32_t numBondsOrig = getNumBonds();
  PRECONDITION(removed.size() == numBondsOrig, "removal mask size mismatch");
  std::vector<uint32_t> removedIndices;
  std::vector<uint32_t> newIndices(numBondsOrig);
  for (uint32_t bond = 0, next = 0; bond < numBondsOrig; ++bond) {
    if (removed[bond]) {
      removedIndices.push_back(bond);
    } else {
      newIndices[bond] = next++;
    }
  }

  // A remaining bond loses its stereo atoms, and the cis or trans stereo that
  // needs them, when one of them is the far end of a removed bond.
  for (uint32_t bondIndex : removedIndices) {
    const uint32_t startAtom = getBond(bondIndex).beginAtomIdx;
    const uint32_t endAtom = getBond(bondIndex).endAtomIdx;
    for (const auto &[atom, otherAtom] :
         {std::pair{startAtom, endAtom}, std::pair{endAtom, startAtom}}) {
      auto [begin, end] = getAtomBonds(atom);
      for (auto bondIterator = begin; bondIterator != end; ++bondIterator) {
        if (removed[*bondIterator]) {
          continue;
        }
        auto stereoAtoms = getBondStereoAtoms(*bondIterator);
        if (stereoAtoms[0] == otherAtom || stereoAtoms[1] == otherAtom) {
          clearBondStereoAtoms(*bondIterator);
          BondData &oBondData = getBond(*bondIterator);
          const BondEnums::BondStereo stereo = oBondData.getStereo();
          if (stereo == BondEnums::BondStereo::STEREOCIS ||
              stereo == BondEnums::BondStereo::STEREOTRANS) {
            oBondData.setStereo(BondEnums::BondStereo::STEREONONE);
          }
        }
      }
    }
  }

  for (RDProperties::Property &property : properties) {
    if (property.scope() == RDProperties::Scope::BOND) {
      property.d_arrayData.removeElements(removed);
    }
  }
  if (!bondQueries.empty()) {
    eraseMarked(bondQueries, removed);
  }
  removeIndicesFromBookmarks(bondBookmarks, removedIndices);
  ringInfo.reset();
  removeSubstanceGroupsReferencingBonds(*this, removedIndices);
  if (stereoGroups != nullptr) {
    stereoGroups->removeBondsFromGroups(removedIndices);
  }
  eraseMarked(bondData, removed);

  // Drop the removed bonds from each atom's list, keeping the order of the
  // others, which chiral tags refer to.
  uint32_t kept = 0;
  for (uint32_t atom = 0, numAtoms = getNumAtoms(); atom < numAtoms; ++atom) {
    const uint32_t begin = atomBondStarts[atom];
    const uint32_t end = atomBondStarts[atom + 1];
    atomBondStarts[atom] = kept;
    for (uint32_t i = begin; i < end; ++i) {
      if (!removed[bondDataIndices[i]]) {
        bondDataIndices[kept] = newIndices[bondDataIndices[i]];
        otherAtomIndices[kept] = otherAtomIndices[i];
        ++kept;
      }
    }
  }
  atomBondStarts[getNumAtoms()] = kept;
  bondDataIndices.resize(kept);
  otherAtomIndices.resize(kept);
}

void RDMol::batchRemoveAtoms(const boost::dynamic_bitset<> &removed) {
  const uint32_t numAtomsOrig = getNumAtoms();
  PRECONDITION(removed.size() == numAtomsOrig, "removal mask size mismatch");
  std::vector<uint32_t> removedIndices;
  std::vector<uint32_t> newIndices(numAtomsOrig);
  for (uint32_t atom = 0, next = 0; atom < numAtomsOrig; ++atom) {
    if (removed[atom]) {
      PRECONDITION(atomBondStarts[atom] == atomBondStarts[atom + 1],
                   "a removed atom still has bonds");
      removedIndices.push_back(atom);
    } else {
      newIndices[atom] = next++;
    }
  }

  for (uint32_t &atom : otherAtomIndices) {
    atom = newIndices[atom];
  }
  for (BondData &bond : bondData) {
    bond.beginAtomIdx = newIndices[bond.beginAtomIdx];
    bond.endAtomIdx = newIndices[bond.endAtomIdx];
  }
  if (!atomQueries.empty()) {
    eraseMarked(atomQueries, removed);
  }

  const size_t conformerStride = conformerAtomCapacity * 3;
  for (size_t conformer = 0; conformer < numConformers; ++conformer) {
    double *positions = &conformerPositionData[conformer * conformerStride];
    uint32_t kept = 0;
    for (uint32_t atom = 0; atom < numAtomsOrig; ++atom) {
      if (removed[atom]) {
        continue;
      }
      if (kept != atom) {
        std::copy_n(positions + 3 * atom, 3, positions + 3 * kept);
      }
      ++kept;
    }
  }

  removeIndicesFromBookmarks(atomBookmarks, removedIndices);

  if (!monomerInfo.empty()) {
    // Information on an index past the last atom keeps its index, as
    // removeAtom leaves it.
    std::unordered_map<int, std::unique_ptr<AtomMonomerInfo>> remaining;
    for (auto &[index, info] : monomerInfo) {
      if (index < 0 || static_cast<uint32_t>(index) >= numAtomsOrig) {
        remaining[index] = std::move(info);
      } else if (!removed[index]) {
        remaining[newIndices[index]] = std::move(info);
      }
    }
    monomerInfo = std::move(remaining);
  }

  for (uint32_t bond = 0, numBonds = getNumBonds(); bond < numBonds; ++bond) {
    if (!hasBondStereoAtoms(bond)) {
      continue;
    }
    const atomindex_t *stereoAtoms = getBondStereoAtoms(bond);
    if (isRemovedIndex(removedIndices, stereoAtoms[0]) ||
        isRemovedIndex(removedIndices, stereoAtoms[1])) {
      clearBondStereoAtoms(bond);
    } else {
      setBondStereoAtoms(bond,
                         indexAfterRemoving(removedIndices, stereoAtoms[0]),
                         indexAfterRemoving(removedIndices, stereoAtoms[1]));
    }
  }

  removeSubstanceGroupsReferencingAtoms(*this, removedIndices);
  if (stereoGroups != nullptr) {
    stereoGroups->removeAtomsFromGroups(removedIndices);
  }
  clearComputedProps(true);
  for (RDProperties::Property &property : properties) {
    if (property.scope() == RDProperties::Scope::ATOM) {
      property.d_arrayData.removeElements(removed);
    }
  }

  // Each removed atom visits only the bonds that have end points.
  if (findProp(common_properties::_MolFileBondEndPtsToken,
               RDProperties::Scope::BOND) != nullptr) {
    std::vector<uint32_t> endPtsBonds;
    for (uint32_t bond = 0, numBonds = getNumBonds(); bond < numBonds; ++bond) {
      if (hasBondProp(common_properties::_MolFileBondEndPtsToken, bond)) {
        endPtsBonds.push_back(bond);
      }
    }
    for (auto atom = removedIndices.rbegin(); atom != removedIndices.rend();
         ++atom) {
      for (uint32_t bond : endPtsBonds) {
        adjustMolFileBondEndPts(*this, bond, *atom);
      }
    }
  }

  eraseMarked(atomData, removed);
  // The removed atoms have no bonds, so the others' starts stay as they are.
  uint32_t kept = 0;
  for (uint32_t atom = 0; atom < numAtomsOrig; ++atom) {
    if (!removed[atom]) {
      atomBondStarts[kept++] = atomBondStarts[atom];
    }
  }
  atomBondStarts[kept] = atomBondStarts[numAtomsOrig];
  atomBondStarts.resize(kept + 1);
  ringInfo.reset();
}

void RDMol::rollbackBatchEdit() {
  dp_delAtoms.reset();
  dp_delBonds.reset();
}

// -----------------------------
// Atom bookmarks
// -----------------------------

void RDMol::setAtomBookmark(int atomIdx, int mark) {
  atomBookmarks[mark].push_back(atomIdx);
}

void RDMol::replaceAtomBookmark(int atomIdx, int mark) {
  std::vector<int> &marks = atomBookmarks[mark];
  marks.resize(1);
  marks[0] = atomIdx;
}

std::vector<int> RDMol::getAllAtomsWithBookmarks(int mark) {
  auto it = atomBookmarks.find(mark);
  PRECONDITION(it != atomBookmarks.end(), "Bookmark not found");
  return it->second;
}

int RDMol::getAtomWithBookmark(int mark) {
  auto it = atomBookmarks.find(mark);
  PRECONDITION(it != atomBookmarks.end(), "Bookmark not found");
  return *it->second.begin();
}

void RDMol::clearAtomBookmark(int mark) { atomBookmarks.erase(mark); }

void RDMol::clearAtomBookmark(int atomIdx, int mark) {
  auto it = atomBookmarks.find(mark);
  if (it == atomBookmarks.end()) {
    return;
  }
  std::vector<int> &marks = it->second;
  auto removeIt = std::find(marks.begin(), marks.end(), atomIdx);
  if (removeIt != marks.end()) {
    marks.erase(removeIt);
  }
}

void RDMol::clearAllAtomBookmarks() { atomBookmarks.clear(); }

bool RDMol::hasAtomBookmark(int mark) const {
  if (auto it = atomBookmarks.find(mark); it != atomBookmarks.end()) {
    return !it->second.empty();
  }
  return false;
}

// -----------------------------
// Bond bookmarks
// -----------------------------

void RDMol::setBondBookmark(int bondIdx, int mark) {
  bondBookmarks[mark].push_back(bondIdx);
}

std::vector<int> RDMol::getAllBondsWithBookmarks(int mark) {
  auto it = bondBookmarks.find(mark);
  PRECONDITION(it != bondBookmarks.end(), "Bookmark not found");
  return it->second;
}

int RDMol::getBondWithBookmark(int mark) {
  auto it = bondBookmarks.find(mark);
  PRECONDITION(it != bondBookmarks.end(), "Bookmark not found");
  return *it->second.begin();
}

void RDMol::clearBondBookmark(int mark) { bondBookmarks.erase(mark); }

void RDMol::clearBondBookmark(int bondIdx, int mark) {
  auto it = bondBookmarks.find(mark);
  if (it == bondBookmarks.end()) {
    return;
  }
  std::vector<int> &marks = it->second;
  auto removeIt = std::find(marks.begin(), marks.end(), bondIdx);
  if (removeIt != marks.end()) {
    marks.erase(removeIt);
  }
}

void RDMol::clearAllBondBookmarks() { bondBookmarks.clear(); }

bool RDMol::hasBondBookmark(int mark) const {
  if (auto it = bondBookmarks.find(mark); it != bondBookmarks.end()) {
    return !it->second.empty();
  }
  return false;
}

void RDMol::setStereoGroups(std::unique_ptr<StereoGroups> &&groups) {
  stereoGroups = std::move(groups);
}

void RDMol::setAtomQuery(atomindex_t atomIndex,
                         std::unique_ptr<QUERYATOM_QUERY> query) {
  if (atomQueries.size() != getNumAtoms()) {
    atomQueries.resize(getNumAtoms());
  }
  atomQueries[atomIndex] = std::move(query);
}

void RDMol::setBondQuery(uint32_t bondIndex,
                         std::unique_ptr<QUERYBOND_QUERY> query) {
  if (bondQueries.size() != getNumBonds()) {
    bondQueries.resize(getNumBonds());
  }
  bondQueries[bondIndex] = std::move(query);
}

uint32_t RDMol::getNumConformers() const { return numConformers; }

namespace {

[[noreturn]] void throwIDNotFound(int id) {
  std::string exceptionMessage =
      "Can't find conformation with ID: " + std::to_string(id);
  throw ConformerException(std::move(exceptionMessage));
}

}  // namespace

uint32_t RDMol::findConformerIndex(int32_t id) const {
  // make sure we have more than one conformation
  if (numConformers == 0) {
    throw ConformerException("No conformations available on the molecule");
  }
  if (id < 0) {
    // Negative id means index 0
    return 0;
  }

  if (conformerIdsAndFlags.size() == 0) {
    // Fast path for ids being equal to indices
    if (size_t(id) >= numConformers) {
      throwIDNotFound(id);
    }
    return id;
  }

  CHECK_INVARIANT(conformerIdsAndFlags.size() == numConformers,
                  "conformerIdsAndFlags incorrect size in findConformerIndex");
  for (uint32_t i = 0; i < numConformers; ++i) {
    if (conformerIdsAndFlags[i].id == uint32_t(id)) {
      return i;
    }
  }
  throwIDNotFound(id);
}

const double *RDMol::getConformerPositions(int32_t id) const {
  uint32_t index = findConformerIndex(id);
  CHECK_INVARIANT(conformerAtomCapacity >= getNumAtoms(),
                  "Conformer positions not allocated in getConformerPositions");
  return conformerPositionData.data() +
         size_t(3) * conformerAtomCapacity * index;
}

double *RDMol::getConformerPositions(int32_t id) {
  uint32_t index = findConformerIndex(id);
  CHECK_INVARIANT(conformerAtomCapacity >= getNumAtoms(),
                  "Conformer positions not allocated in getConformerPositions");
  return conformerPositionData.data() +
         size_t(3) * conformerAtomCapacity * index;
}

bool RDMol::is3DConformer(uint32_t id) const {
  uint32_t index = findConformerIndex(id);
  if (index == numConformers) {
    throwIDNotFound(id);
  }
  return (conformerIdsAndFlags.size() == 0) || conformerIdsAndFlags[index].is3D;
}

void RDMol::clearConformers() {
  // Free the memory by swapping with empty vectors
  std::vector<double> tempDouble;
  conformerPositionData.swap(tempDouble);
  std::vector<ConformerIdAndFlags> tempIdsAndFlags;
  conformerIdsAndFlags.swap(tempIdsAndFlags);
  numConformers = 0;
  conformerAtomCapacity = 0;
}

static void expandConformerIdsAndFlags(
    std::vector<ConformerIdAndFlags> &conformerIdsAndFlags,
    size_t numConformers) {
  PRECONDITION(conformerIdsAndFlags.size() == 0,
               "Expanding conformerIdsAndFlags that's already expanded");
  conformerIdsAndFlags.reserve(numConformers);
  for (size_t i = 0; i < numConformers; ++i) {
    auto &confData = conformerIdsAndFlags.emplace_back();
    confData.id = i;
    confData.is3D = true;
  }
}

void RDMol::removeConformer(uint32_t id) {
  if (int32_t(id) < 0) {
    return;
  }
  uint32_t index;
  try {
    index = findConformerIndex(id);
  } catch (const ConformerException &) {
    return;
  }

  const uint32_t numAtoms = getNumAtoms();
  if (index != numConformers - 1) {
    // Overwrite the position at index with the position at numConformers - 1
    if (numAtoms > 0) {
      // Stride is 3*conformerAtomCapacity, but amount to copy is 3*numAtoms
      double *dest = conformerPositionData.data() +
                     size_t(3) * conformerAtomCapacity * index;
      const double *source =
          conformerPositionData.data() +
          size_t(3) * conformerAtomCapacity * (numConformers - 1);
      std::copy(source, source + size_t(3) * numAtoms, dest);
    }

    if (conformerIdsAndFlags.size() == 0) {
      // We can no longer have 0 to n based indexing, populate
      // conformerIdsAndFlags.
      expandConformerIdsAndFlags(conformerIdsAndFlags, numConformers - 1);
      conformerIdsAndFlags[index].id = numConformers - 1;
    } else {
      conformerIdsAndFlags[index] = conformerIdsAndFlags[numConformers - 1];
      conformerIdsAndFlags.pop_back();
    }
  } else if (conformerIdsAndFlags.size() != 0) {
    // Removing last conformer, so remove the last entry from
    // conformerIdsAndFlags
    conformerIdsAndFlags.pop_back();
  }

  numConformers--;
}

uint32_t RDMol::addConformer(const double *positions, int32_t id, bool is3D) {
  allocateConformers(numConformers + 1);
  const size_t numConformersPrev = numConformers;
  ++numConformers;

  if (getNumAtoms() > 0) {
    if (positions != nullptr) {
      std::copy(positions, positions + getNumAtoms() * 3,
                conformerPositionData.data() +
                    3 * conformerAtomCapacity * numConformersPrev);
    }
  }

  const bool hadLinearIds = conformerIdsAndFlags.size() == 0;
  // Case where we're allowed to set ID, and default flags.
  const bool allowsLinearIds =
      is3D && (id < 0 || size_t(id) == numConformersPrev);

  if (allowsLinearIds && hadLinearIds) {
    return numConformersPrev;
  }

  if (hadLinearIds) {
    // We now need to populate all IDs that were previously implicit.
    // We know they were 3D and the implict IDs were in order.
    expandConformerIdsAndFlags(conformerIdsAndFlags, numConformers);
    auto &newConfData = conformerIdsAndFlags.back();
    newConfData.is3D = is3D;
    newConfData.id = id < 0 ? numConformersPrev : id;
    return newConfData.id;
  }

  // Previous IDs are populated.
  auto &newConfData = conformerIdsAndFlags.emplace_back();

  if (id < 0) {
    // We need to find an ID to give the new conformer.
    int64_t max = -1;
    for (const auto &confData : conformerIdsAndFlags) {
      max = std::max(max, int64_t(confData.id));
    }
    id = max + 1;
  }
  newConfData.id = id;
  newConfData.is3D = is3D;

  return newConfData.id;
}

std::pair<uint32_t, double *> RDMol::addConformer(int32_t id, bool is3D) {
  uint32_t gotId = addConformer(nullptr, id, is3D);
  return {gotId, getConformerPositions(gotId)};
}

void RDMol::allocateConformers(size_t newNumConformers, size_t newNumAtoms) {
  size_t newConformerAtomCapacity = conformerAtomCapacity;
  if (conformerAtomCapacity < newNumAtoms) {
    newConformerAtomCapacity = std::max(2 * conformerAtomCapacity, newNumAtoms);
  }
  size_t numConformersCapacity =
      (conformerAtomCapacity != 0)
          ? (conformerPositionData.size() / (size_t(3) * conformerAtomCapacity))
          : 0;
  if (numConformersCapacity < newNumConformers) {
    numConformersCapacity =
        std::max(2 * numConformersCapacity, newNumConformers);
  }

  conformerPositionData.resize(size_t(3) * newConformerAtomCapacity *
                               numConformersCapacity);

  if (newConformerAtomCapacity != conformerAtomCapacity) {
    // This only works if we can't decrease the atom capacity
    assert(newConformerAtomCapacity > conformerAtomCapacity);

    // Copy the previous data to the new locations, with a backward loop and
    // memmove to avoid issues with overlap.
    size_t numConformersToCopy =
        (getNumAtoms() != 0) ? std::min(numConformers, newNumConformers) : 0;
    const size_t oldConformerStride = 3 * conformerAtomCapacity;
    const size_t newConformerStride = 3 * newConformerAtomCapacity;
    for (size_t i = numConformersToCopy; i > 0;) {
      --i;
      auto *dest = conformerPositionData.data() + i * newConformerStride;
      const auto *source =
          conformerPositionData.data() + i * oldConformerStride;
      // Move the existing data
      std::memmove(dest, source,
                   sizeof(conformerPositionData[0]) * 3 * getNumAtoms());
    }

    conformerAtomCapacity = newConformerAtomCapacity;
  }
}

}  // namespace RDKit::v2
