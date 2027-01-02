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
#include <GraphMol/RDMol.h>

#include <GraphMol/JointRing.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/RDMolAccess.h>
#include <RDGeneral/Exceptions.h>
#include <Query/EqualityQuery.h>

#include <boost/algorithm/string/join.hpp>
#include <boost/tokenizer.hpp>

#include <algorithm>
#include <array>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>

namespace RDKit {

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

namespace {

//! Erases the elements of \c values set in \c removed, keeping the order of
//! the others.
template <typename Container>
void eraseMarked(Container &values, const boost::dynamic_bitset<> &removed) {
  const size_t size = values.size();
  const size_t first = removed.find_first();
  if (first >= size) {
    return;
  }
  // Each run of kept elements after a removed one moves down as a block.
  auto out = values.begin() + first;
  for (size_t index = first; index < size;) {
    const size_t next = std::min(removed.find_next(index), size);
    out = std::move(values.begin() + index + 1, values.begin() + next, out);
    index = next;
  }
  values.erase(out, values.end());
}

//! Moves the element at each index in \c newOrder to that index's position in
//! it. \c newOrder holds the index of every element once.
template <typename Container>
void reorder(Container &values, const std::vector<uint32_t> &newOrder) {
  Container reordered;
  reordered.reserve(values.size());
  for (const uint32_t index : newOrder) {
    reordered.push_back(std::move(values[index]));
  }
  values = std::move(reordered);
}

//! Marks a removed element in the result of indicesAfterRemoving.
constexpr uint32_t removedElement = std::numeric_limits<uint32_t>::max();

//! Returns each element's index once those set in \c removed are gone, or
//! removedElement for a removed one, and sets \c removedIndices to the
//! removed ones in increasing order.
std::vector<uint32_t> indicesAfterRemoving(
    const boost::dynamic_bitset<> &removed,
    std::vector<uint32_t> &removedIndices) {
  std::vector<uint32_t> result(removed.size());
  removedIndices.clear();
  size_t start = 0;
  for (size_t index = removed.find_first();
       index != boost::dynamic_bitset<>::npos;
       index = removed.find_next(index)) {
    std::iota(result.begin() + start, result.begin() + index,
              static_cast<uint32_t>(start - removedIndices.size()));
    result[index] = removedElement;
    removedIndices.push_back(static_cast<uint32_t>(index));
    start = index + 1;
  }
  std::iota(result.begin() + start, result.end(),
            static_cast<uint32_t>(start - removedIndices.size()));
  return result;
}

//! Returns PropArray storage holding \c size default values of \c family's
//! type; \c Indices are those of every alternative.
template <size_t... Indices>
RDProperties::PropArray::Storage makeStorage(RDProperties::PropertyType family,
                                             uint32_t size,
                                             std::index_sequence<Indices...>) {
  RDProperties::PropArray::Storage storage;
  ((static_cast<size_t>(family) == Indices
        ? static_cast<void>(storage.emplace<Indices>(size))
        : static_cast<void>(0)),
   ...);
  return storage;
}

}  // namespace

RDProperties::PropArray::PropArray(uint32_t size, PropertyType family)
    : d_values(makeStorage(
          family, size,
          std::make_index_sequence<std::variant_size_v<Storage>>())),
      d_states(size, State::UNSET) {}

void RDProperties::PropArray::unset(uint32_t index) {
  if (!isSet(index)) {
    return;
  }
  d_states[index] = State::UNSET;
  --d_numSet;
  if (auto *values = valuesIf<OwnedRDValue>()) {
    (*values)[index] = OwnedRDValue();
  }
}

bool RDProperties::PropArray::allComputed() const {
  return d_numSet != 0 && std::find(d_states.begin(), d_states.end(),
                                    State::SET) == d_states.end();
}

void RDProperties::PropArray::unsetComputed() {
  for (uint32_t i = 0; i < size(); ++i) {
    if (isComputed(i)) {
      unset(i);
    }
  }
}

RDProperties::OwnedRDValue RDProperties::PropArray::toRDValue(
    uint32_t index) const {
  return std::visit(
      [index](const auto &values) { return OwnedRDValue(values[index]); },
      d_values);
}

void RDProperties::PropArray::copyElement(uint32_t index,
                                          const PropArray &source,
                                          uint32_t sourceIndex) {
  PRECONDITION(source.isSet(sourceIndex), "element is not set");
  const bool computed = source.isComputed(sourceIndex);
  std::visit(
      [this, index, sourceIndex](const auto &values) {
        using Stored = typename std::decay_t<decltype(values)>::value_type;
        if constexpr (std::is_same_v<Stored, OwnedRDValue>) {
          setValue(index, values[sourceIndex].get());
        } else {
          setValue(index, static_cast<Stored>(values[sourceIndex]));
        }
      },
      source.d_values);
  setComputed(index, computed);
}

void RDProperties::PropArray::appendElement() {
  std::visit([](auto &values) { values.emplace_back(); }, d_values);
  d_states.push_back(State::UNSET);
}

void RDProperties::PropArray::removeElements(
    const boost::dynamic_bitset<> &removed) {
  PRECONDITION(removed.size() == size(), "removal mask size mismatch");
  std::visit([&removed](auto &values) { eraseMarked(values, removed); },
             d_values);
  eraseMarked(d_states, removed);
  d_numSet = size() - static_cast<uint32_t>(std::count(
                          d_states.begin(), d_states.end(), State::UNSET));
}

void RDProperties::PropArray::reorderElements(
    const std::vector<uint32_t> &newOrder) {
  PRECONDITION(newOrder.size() == size(), "order size mismatch");
  std::visit([&newOrder](auto &values) { reorder(values, newOrder); },
             d_values);
  reorder(d_states, newOrder);
}

void RDProperties::PropArray::convertToRDValue() {
  if (family() == PropertyType::ANY) {
    return;
  }
  PropVector<OwnedRDValue> converted(size());
  for (uint32_t i = 0; i < size(); ++i) {
    if (isSet(i)) {
      converted[i] = toRDValue(i);
    }
  }
  d_values = std::move(converted);
}

namespace {
void checkForDuplicates(std::vector<uint32_t> indices, const char *typeName) {
  std::ranges::sort(indices);
  if (std::ranges::adjacent_find(indices) != indices.end()) {
    throw ValueErrorException(std::string("Duplicate ") + typeName +
                              " in StereoGroup");
  }
}
}  // namespace

void StereoGroups::addGroup(StereoGroupType type,
                            const std::vector<uint32_t> &atomIndices,
                            const std::vector<uint32_t> &bondIndices,
                            uint32_t readId) {
  checkForDuplicates(atomIndices, "atom");
  checkForDuplicates(bondIndices, "bond");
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

void StereoGroups::addGroup(const StereoGroups &source, uint32_t groupIndex) {
  const auto [atomsBegin, atomsEnd] = source.getAtoms(groupIndex);
  const auto [bondsBegin, bondsEnd] = source.getBonds(groupIndex);
  const uint32_t writeId = source.getWriteID(groupIndex);
  addGroup(source.getGroupType(groupIndex), {atomsBegin, atomsEnd},
           {bondsBegin, bondsEnd}, source.getReadID(groupIndex));
  writeIds.back() = writeId;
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

RDMol::RDMol() = default;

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
      using BondEqualsQuery =
          Queries::EqualityQuery<int, RDMol::ConstBondHandle, true>;
      for (auto child = query->beginChildren(); child != query->endChildren();
           ++child) {
        if ((*child)->getDescription() != "BondOrder" ||
            (*child)->getNegation()) {
          return true;
        }
        const auto *equals =
            dynamic_cast<const BondEqualsQuery *>(child->get());
        if (equals == nullptr || (equals->getVal() != Bond::SINGLE &&
                                  equals->getVal() != Bond::AROMATIC)) {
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
  // The elements ROMol's M query excludes, from Marvin Sketch's definition.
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

uint32_t RDMol::getTwiceBondValenceContrib(uint32_t bondIndex,
                                           atomindex_t atomIndex) const {
  return QueryOps::hasComplexBondTypeQuery(getBondQuery(bondIndex))
             ? 0
             : getBond(bondIndex).getTwiceValenceContrib(atomIndex);
}

int RDMol::calculateAtomExplicitValence(atomindex_t atomIndex, bool strict,
                                        bool checkIt) const {
  const AtomData &atom = getAtom(atomIndex);

  // FIX: contributions of bonds to valence are being done at best
  // approximately
  // A fixed hydrogen count joins the bonds in the sum below, so aromatic
  // rounding treats the two together, and is taken back out at the end.
  const uint32_t fixedHs = atom.implicitHsFixed ? atom.numImplicitHs : 0;
  uint32_t accumx2 = 2 * fixedHs;

  // this only makes sense for aromatic atoms: we use it to calculate
  // the minimum possible bond order for the atom, which is met when
  // all incoming aromatic bonds are considered to have a bond order
  // of 1.0 (i.e. when the mol is kekulized, they are kekulized to single bonds)
  uint32_t minAccumx2 = 2 * fixedHs;
  if (getNumBonds() > 0) {
    auto [atomBondBegin, atomBondEnd] = getAtomBonds(atomIndex);
    for (; atomBondBegin != atomBondEnd; ++atomBondBegin) {
      const uint32_t contrib =
          getTwiceBondValenceContrib(*atomBondBegin, atomIndex);
      accumx2 += contrib;
      minAccumx2 += getBond(*atomBondBegin).getIsAromatic() ? 2 : contrib;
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

    // first, check that the minimum possible valence for the aromatic
    // atom does not exceed the allowed valence for the element. Then,
    // if we're within 1.5 of the allowed valence, go ahead and take it.
    // this reflects things like the N in c1cccn1C, which starts with
    // accum of 4, but which can be kekulized to C1=CC=CN1C, where
    // the valence is 3 or the bridging N in c1ccn2cncc2c1, which starts
    // with a valence of 4.5, but can be happily kekulized down to a valence
    // of 3
    if (minAccumx2 <= uint32_t(2 * pval) && accumx2 - 2 * pval <= 3) {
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
  RDProperties::Property *permProp = findProp(
      common_properties::_chiralPermutation, RDProperties::Scope::ATOM);
  auto *perms = permProp == nullptr
                    ? nullptr
                    : permProp->d_arrayData.valuesIf<uint32_t>();
  if (perms == nullptr || !permProp->d_arrayData.isSet(atomIndex)) {
    return false;
  }

  uint32_t &storedPerm = (*perms)[atomIndex];
  uint32_t perm = storedPerm;
  switch (type) {
    case ChiralType::CHI_TETRAHEDRAL:
      if (perm == 1) {
        perm = 2;
      } else if (perm == 2) {
        perm = 1;
      } else {
        perm = 0;
      }
      storedPerm = perm;
      return perm != 0;
    case ChiralType::CHI_TRIGONALBIPYRAMIDAL:
      perm = (perm <= 20) ? trigonalbipyramidal_invert[perm] : 0;
      storedPerm = perm;
      return perm != 0;
    case ChiralType::CHI_OCTAHEDRAL:
      perm = (perm <= 30) ? octahedral_invert[perm] : 0;
      storedPerm = perm;
      return perm != 0;
    default:
      break;
  }
  return false;
}

void RDMol::clearComputedProps(bool includeRings) {
  if (includeRings) {
    ringInfo.reset();
  }
  isStereochemDone = false;
  for (auto it = properties.begin(); it != properties.end();) {
    bool erase = it->d_isComputed;
    if (it->d_scope != RDProperties::Scope::MOL) {
      // A property with no elements set stays unless its values were computed.
      RDProperties::PropArray &values = it->d_arrayData;
      const bool wasSet = values.numSet() != 0;
      values.unsetComputed();
      erase = wasSet && values.numSet() == 0;
    }
    it = erase ? properties.erase(it) : it + 1;
  }
}

std::vector<std::string> RDMol::getPropList(bool includePrivate,
                                            bool includeComputed,
                                            RDProperties::Scope scope,
                                            uint32_t index) const {
  if (scope != RDProperties::Scope::MOL &&
      index != RDProperties::PropIterator::anyIndexMarker) {
    checkElementIndex(scope, index);
  }
  std::vector<std::string> res;
  for (const auto &prop : properties) {
    if (prop.scope() != scope) {
      continue;
    }
    if (scope != RDProperties::Scope::MOL &&
        index != RDProperties::PropIterator::anyIndexMarker &&
        !prop.d_arrayData.isSet(index)) {
      continue;
    }
    if (!includeComputed && prop.isComputed(index)) {
      continue;
    }
    const std::string &name = prop.name();
    if (!includePrivate && name[0] == '_') {
      continue;
    }
    res.push_back(name);
  }
  return res;
}

void RDMol::clearProps() { properties.clear(); }

void RDMol::checkElementIndex(RDProperties::Scope scope, uint32_t index) const {
  PRECONDITION(scope != RDProperties::Scope::MOL,
               "molecule properties have no index");
  if (index >= numElements(scope)) {
    throw IndexErrorException(static_cast<int>(index));
  }
}

void RDMol::copyElementProps(RDProperties::Scope scope, uint32_t index,
                             const RDMol &other, uint32_t otherIndex) {
  // Adds no property when other is this molecule, so the loop stays valid.
  for (const RDProperties::Property &source : other.properties) {
    if (source.d_scope != scope || !source.d_arrayData.isSet(otherIndex)) {
      continue;
    }
    RDProperties::Property *prop = findProp(source.d_name, scope);
    if (prop == nullptr) {
      prop = &addEmptyProp(source.d_name, scope, source.d_arrayData.family());
    }
    prop->d_arrayData.copyElement(index, source.d_arrayData, otherIndex);
  }
}

void RDMol::updateBondProps(uint32_t bondIndex, const RDMol &other,
                            uint32_t otherIndex, bool preserveExisting) {
  URANGE_CHECK(bondIndex, getNumBonds());
  URANGE_CHECK(otherIndex, other.getNumBonds());
  if (&other == this && bondIndex == otherIndex) {
    return;
  }
  if (!preserveExisting) {
    clearSingleElementAllProps(RDProperties::Scope::BOND, bondIndex, false);
  }
  copyElementProps(RDProperties::Scope::BOND, bondIndex, other, otherIndex);
}

RDProperties::Property &RDMol::addEmptyProp(std::string_view name,
                                            RDProperties::Scope scope,
                                            RDProperties::PropertyType family) {
  if (name.empty()) {
    throw ValueErrorException("Cannot set value with empty key");
  }
  RDProperties::Property &prop = properties.emplace_back();
  prop.d_name = name;
  prop.d_scope = scope;
  if (scope != RDProperties::Scope::MOL) {
    prop.d_arrayData = RDProperties::PropArray(numElements(scope), family);
  }
  return prop;
}

void RDMol::clearPropIfPresent(std::string_view name,
                               RDProperties::Scope scope) {
  if (const RDProperties::Property *prop = findProp(name, scope)) {
    properties.erase(properties.begin() + (prop - properties.data()));
  }
}

void RDMol::clearSingleProp(std::string_view name, RDProperties::Scope scope,
                            uint32_t index) {
  checkElementIndex(scope, index);
  RDProperties::Property *prop = findProp(name, scope);
  if (prop == nullptr || !prop->d_arrayData.isSet(index)) {
    return;
  }
  prop->d_arrayData.unset(index);
  if (prop->d_arrayData.numSet() == 0) {
    properties.erase(properties.begin() + (prop - properties.data()));
  }
}

void RDMol::clearSingleElementAllProps(RDProperties::Scope scope,
                                       uint32_t index, bool onlyComputed) {
  checkElementIndex(scope, index);
  for (auto it = properties.begin(); it != properties.end();) {
    RDProperties::PropArray &values = it->d_arrayData;
    if (it->d_scope == scope && values.isSet(index) &&
        (!onlyComputed || values.isComputed(index))) {
      values.unset(index);
      if (values.numSet() == 0) {
        it = properties.erase(it);
        continue;
      }
    }
    ++it;
  }
}

bool RDMol::hasProp(std::string_view name) const {
  return findProp(name, RDProperties::Scope::MOL) != nullptr;
}

bool RDMol::hasElementProp(std::string_view name, RDProperties::Scope scope,
                           uint32_t index) const {
  checkElementIndex(scope, index);
  const RDProperties::Property *prop = findProp(name, scope);
  return prop != nullptr && prop->d_arrayData.isSet(index);
}

bool RDMol::hasAtomProp(std::string_view name,
                        const std::uint32_t index) const {
  return hasElementProp(name, RDProperties::Scope::ATOM, index);
}

bool RDMol::hasBondProp(std::string_view name,
                        const std::uint32_t index) const {
  return hasElementProp(name, RDProperties::Scope::BOND, index);
}

void RDMol::updatePropertyCache(bool strict) {
  for (uint32_t atomIndex = 0, numAtoms = getNumAtoms(); atomIndex < numAtoms;
       ++atomIndex) {
    updateAtomPropertyCache(atomIndex, strict);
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

bool RDMol::hasQuery() const {
  const auto isSet = [](const auto &query) { return query != nullptr; };
  return std::ranges::any_of(atomQueries, isSet) ||
         std::ranges::any_of(bondQueries, isSet);
}

void RDMol::clearPropertyCache() {
  for (uint32_t atomIndex = 0, numAtoms = getNumAtoms(); atomIndex < numAtoms;
       ++atomIndex) {
    getAtom(atomIndex).clearPropertyCache();
  }
}

namespace {

std::vector<uint32_t> offsetBy(std::vector<uint32_t> indices, uint32_t offset) {
  for (uint32_t &index : indices) {
    index += offset;
  }
  return indices;
}

//! Returns the largest joint ring ID that an atom's ring query refers to, or 0.
unsigned int maxJointRingId(const RDMol &mol) {
  unsigned int res = 0;
  for (atomindex_t atom = 0; atom < mol.getNumAtoms(); ++atom) {
    JointRingIds ids;
    if (mol.getAtomPropIfPresent(common_properties::_CXJointRingIDs, atom,
                                 ids)) {
      for (const auto &group : {ids.excluded, ids.joint}) {
        for (const auto id : group) {
          res = std::max(res, id);
        }
      }
    }
  }
  return res;
}

//! Updates the properties of an atom copied by RDMol::insertMol that refer to
//! other atoms by index, or to joint rings by ID.
void updateAtomReferences(RDMol &mol, atomindex_t atom, uint32_t atomOffset,
                          unsigned int jointRingOffset) {
  // The entries are one more than an atom index, negated when the two atoms'
  // chiral tags differ.
  std::vector<int> ringStereoAtoms;
  if (mol.getAtomPropIfPresent(common_properties::_ringStereoAtoms, atom,
                               ringStereoAtoms)) {
    for (int &entry : ringStereoAtoms) {
      entry += entry < 0 ? -int(atomOffset) : int(atomOffset);
    }
    mol.setSingleAtomProp(common_properties::_ringStereoAtoms, atom,
                          ringStereoAtoms, true);
  }
  unsigned int otherAtom = 0;
  if (mol.getAtomPropIfPresent(common_properties::_ringStereoOtherAtom, atom,
                               otherAtom)) {
    mol.setSingleAtomProp(common_properties::_ringStereoOtherAtom, atom,
                          otherAtom + atomOffset, true);
  }
  JointRingIds ids;
  if (mol.getAtomPropIfPresent(common_properties::_CXJointRingIDs, atom, ids)) {
    for (auto *group : {&ids.excluded, &ids.joint}) {
      for (auto &id : *group) {
        id += jointRingOffset;
      }
    }
    mol.setSingleAtomProp(common_properties::_CXJointRingIDs, atom, ids);
  }
}

//! Adds stereo groups to those of \c mol, whose absolute groups and the added
//! ones merge into one at the end.
void insertStereoGroups(RDMol &mol, const StereoGroups &added,
                        uint32_t atomOffset, uint32_t bondOffset) {
  auto res = std::make_unique<StereoGroups>();
  std::vector<uint32_t> absoluteAtoms;
  std::vector<uint32_t> absoluteBonds;
  auto append = [&](const StereoGroups &groups, uint32_t firstAtom,
                    uint32_t firstBond, bool keepWriteIds) {
    for (uint32_t i = 0; i < groups.getNumGroups(); ++i) {
      const auto [atomsBegin, atomsEnd] = groups.getAtoms(i);
      const auto [bondsBegin, bondsEnd] = groups.getBonds(i);
      const auto atoms = offsetBy({atomsBegin, atomsEnd}, firstAtom);
      const auto bonds = offsetBy({bondsBegin, bondsEnd}, firstBond);
      if (groups.getGroupType(i) == StereoGroupType::STEREO_ABSOLUTE) {
        absoluteAtoms.insert(absoluteAtoms.end(), atoms.begin(), atoms.end());
        absoluteBonds.insert(absoluteBonds.end(), bonds.begin(), bonds.end());
        continue;
      }
      res->addGroup(groups.getGroupType(i), atoms, bonds, groups.getReadID(i));
      if (keepWriteIds) {
        res->setWriteID(res->getNumGroups() - 1, groups.getWriteID(i));
      }
    }
  };
  if (const StereoGroups *groups = std::as_const(mol).getStereoGroups()) {
    append(*groups, 0, 0, true);
  }
  append(added, atomOffset, bondOffset, false);
  if (!absoluteAtoms.empty() || !absoluteBonds.empty()) {
    res->addGroup(StereoGroupType::STEREO_ABSOLUTE, absoluteAtoms,
                  absoluteBonds);
  }
  mol.setStereoGroups(std::move(res));
}

//! Renumbers the atoms in \c text, a list of numbers that holds
//! \c numLeading others and then atom indices plus one. Returns nothing if one
//! of the atoms is a removedElement in \c newIndices, and any other text as it
//! is.
std::optional<std::string> renumberedAtomList(
    const std::string &text, size_t numLeading,
    const std::vector<uint32_t> &newIndices) {
  std::istringstream numbers(text);
  std::string res;
  bool removed = false;
  size_t position = 0;
  for (uint32_t number = 0; numbers >> number; ++position) {
    if (position >= numLeading) {
      if (number == 0 || number > newIndices.size()) {
        return text;
      }
      number = newIndices[number - 1];
      removed = removed || number == removedElement;
      ++number;
    }
    res += (position ? " " : "") + std::to_string(number);
  }
  if (!numbers.eof()) {
    return text;
  }
  return removed ? std::nullopt : std::optional(res);
}

//! Renumbers the atoms in the _MolFileBondEndPts of the bonds from
//! \c firstBond on. None of the atoms can be a removed one.
void renumberBondEndPts(RDMol &mol, uint32_t firstBond,
                        const std::vector<uint32_t> &newIndices) {
  std::string text;
  for (uint32_t bond = firstBond, numBonds = mol.getNumBonds(); bond < numBonds;
       ++bond) {
    if (mol.getBondPropIfPresent(common_properties::_MolFileBondEndPts, bond,
                                 text) &&
        text.size() > 2 && text.front() == '(' && text.back() == ')') {
      const auto atoms =
          renumberedAtomList(text.substr(1, text.size() - 2), 1, newIndices);
      mol.setSingleBondProp(common_properties::_MolFileBondEndPts, bond,
                            "(" + atoms.value() + ")");
    }
  }
}

//! Renumbers the atoms in the molecule's link nodes and drops the nodes of
//! removed atoms.
void renumberLinkNodes(RDMol &mol, const std::vector<uint32_t> &newIndices) {
  std::string text;
  if (!mol.getMolPropIfPresent(common_properties::molFileLinkNodes, text)) {
    return;
  }
  // Each node has its two repeat counts and its number of bonds, then the
  // bonds' atoms.
  std::istringstream nodes(text);
  std::vector<std::string> kept;
  for (std::string node; std::getline(nodes, node, '|');) {
    if (auto renumbered = renumberedAtomList(node, 3, newIndices)) {
      kept.push_back(std::move(*renumbered));
    }
  }
  if (kept.empty() && !text.empty()) {
    mol.clearMolPropIfPresent(common_properties::molFileLinkNodes);
  } else {
    mol.setMolProp(common_properties::molFileLinkNodes,
                   boost::algorithm::join(kept, "|"));
  }
}

}  // namespace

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

atomindex_t RDMol::addAtom(const RDMol &other, atomindex_t atomIndex) {
  URANGE_CHECK(atomIndex, other.getNumAtoms());
  addAtom();
  const atomindex_t newIndex = getNumAtoms() - 1;
  replaceAtom(newIndex, other, atomIndex);
  return newIndex;
}

void RDMol::replaceAtom(atomindex_t atomIndex, const RDMol &other,
                        atomindex_t otherIndex, bool preserveProps) {
  URANGE_CHECK(atomIndex, getNumAtoms());
  URANGE_CHECK(otherIndex, other.getNumAtoms());
  if (&other == this && atomIndex == otherIndex) {
    return;
  }
  atomData[atomIndex] = other.atomData[otherIndex];

  if (!preserveProps) {
    clearSingleElementAllProps(RDProperties::Scope::ATOM, atomIndex, false);
  }
  copyElementProps(RDProperties::Scope::ATOM, atomIndex, other, otherIndex);

  const auto *query = other.getAtomQuery(otherIndex);
  if (query != nullptr || hasAtomQuery(atomIndex)) {
    setAtomQuery(atomIndex, std::unique_ptr<QUERYATOM_QUERY>(
                                query ? query->copy() : nullptr));
  }
  const auto *info = other.getAtomMonomerInfo(otherIndex);
  setAtomMonomerInfo(atomIndex, std::unique_ptr<AtomMonomerInfo>(
                                    info ? info->copy() : nullptr));
}

void RDMol::replaceBond(uint32_t bondIndex, const RDMol &other,
                        uint32_t otherIndex, bool preserveProps,
                        bool keepSubstanceGroups) {
  URANGE_CHECK(bondIndex, getNumBonds());
  URANGE_CHECK(otherIndex, other.getNumBonds());
  if (!keepSubstanceGroups) {
    removeSubstanceGroupsReferencingBonds(*this, {bondIndex});
  }
  if (&other == this && bondIndex == otherIndex) {
    return;
  }

  BondData &bond = bondData[bondIndex];
  const BondData old = bond;
  bond = other.bondData[otherIndex];
  bond.beginAtomIdx = old.beginAtomIdx;
  bond.endAtomIdx = old.endAtomIdx;
  auto isNeighbor = [this](atomindex_t atom, atomindex_t neighbor) {
    return neighbor < getNumAtoms() &&
           getBondIndexBetweenAtoms(atom, neighbor) !=
               std::numeric_limits<uint32_t>::max();
  };
  if (!isNeighbor(bond.beginAtomIdx, bond.stereoAtoms[0]) ||
      !isNeighbor(bond.endAtomIdx, bond.stereoAtoms[1])) {
    bond.clearStereoAtoms();
    if (bond.getStereo() == BondEnums::BondStereo::STEREOCIS ||
        bond.getStereo() == BondEnums::BondStereo::STEREOTRANS) {
      bond.setStereo(BondEnums::BondStereo::STEREONONE);
    }
  }

  const int twiceOrderIncrease = int(getTwiceBondType(bond.getBondType())) -
                                 int(getTwiceBondType(old.getBondType()));
  if (twiceOrderIncrease > 0) {
    for (atomindex_t atomIndex : {bond.beginAtomIdx, bond.endAtomIdx}) {
      AtomData &atom = atomData[atomIndex];
      if (atom.getImplicitHsFixed() && atom.getNumImplicitHs() > 0) {
        const int twiceHs = 2 * int(atom.getNumImplicitHs());
        atom.setNumImplicitHs(std::max(twiceHs - twiceOrderIncrease, 0) / 2);
      }
    }
  }

  if (!preserveProps) {
    clearSingleElementAllProps(RDProperties::Scope::BOND, bondIndex, false);
  }
  copyElementProps(RDProperties::Scope::BOND, bondIndex, other, otherIndex);

  const auto *query = other.getBondQuery(otherIndex);
  if (query != nullptr || hasBondQuery(bondIndex)) {
    setBondQuery(bondIndex, std::unique_ptr<QUERYBOND_QUERY>(
                                query ? query->copy() : nullptr));
  }
}

void RDMol::insertMol(const RDMol &other) {
  if (&other == this) {
    const RDMol copy(other);
    insertMol(copy);
    return;
  }
  const uint32_t atomOffset = getNumAtoms();
  const uint32_t bondOffset = getNumBonds();
  const uint32_t numConformersBefore = numConformers;
  const uint32_t numNewAtoms = other.getNumAtoms();
  const uint32_t numNewBonds = other.getNumBonds();
  const uint32_t jointRingOffset = maxJointRingId(*this) + 1;

  for (atomindex_t atom = 0; atom < numNewAtoms; ++atom) {
    addAtom(other, atom);
    updateAtomReferences(*this, atomOffset + atom, atomOffset, jointRingOffset);
  }

  // The added atoms have no bonds to the earlier ones, so their adjacency lists
  // follow those of the earlier atoms.
  for (uint32_t atom = 0; atom <= numNewAtoms; ++atom) {
    atomBondStarts[atomOffset + atom] =
        2 * bondOffset + other.atomBondStarts[atom];
  }
  for (const uint32_t atom : other.otherAtomIndices) {
    otherAtomIndices.push_back(atomOffset + atom);
  }
  for (const uint32_t bond : other.bondDataIndices) {
    bondDataIndices.push_back(bondOffset + bond);
  }
  for (const BondData &source : other.bondData) {
    BondData &bond = bondData.emplace_back(source);
    bond.beginAtomIdx += atomOffset;
    bond.endAtomIdx += atomOffset;
    if (bond.hasStereoAtoms()) {
      bond.stereoAtoms[0] += atomOffset;
      bond.stereoAtoms[1] += atomOffset;
    }
  }
  for (RDProperties::Property &property : properties) {
    if (property.scope() == RDProperties::Scope::BOND) {
      for (uint32_t bond = 0; bond < numNewBonds; ++bond) {
        property.d_arrayData.appendElement();
      }
    }
  }
  if (!bondQueries.empty()) {
    bondQueries.resize(getNumBonds());
  }
  for (uint32_t bond = 0; bond < numNewBonds; ++bond) {
    copyElementProps(RDProperties::Scope::BOND, bondOffset + bond, other, bond);
    if (const auto *query = other.getBondQuery(bond)) {
      setBondQuery(bondOffset + bond,
                   std::unique_ptr<QUERYBOND_QUERY>(query->copy()));
    }
  }
  if (other.findProp(common_properties::_MolFileBondEndPts,
                     RDProperties::Scope::BOND) != nullptr) {
    std::vector<uint32_t> newIndices(numNewAtoms);
    std::iota(newIndices.begin(), newIndices.end(), atomOffset);
    renumberBondEndPts(*this, bondOffset, newIndices);
  }

  // addAtom puts atoms at the origin.
  if (numConformersBefore == 0) {
    for (uint32_t i = 0; i < other.numConformers; ++i) {
      const uint32_t id = other.getConformerId(i);
      const std::vector<double> origin(3 * size_t(getNumAtoms()), 0.0);
      addConformer(origin.data(), id, other.is3DConformerByIndex(i));
    }
  }
  if (numConformers == other.numConformers) {
    for (uint32_t i = 0; i < numConformers; ++i) {
      const double *source = other.conformerPositionData.data() +
                             3 * other.conformerAtomCapacity * i;
      std::copy(source, source + 3 * size_t(numNewAtoms),
                conformerPositionData.data() +
                    3 * (conformerAtomCapacity * i + atomOffset));
    }
  }

  if (other.stereoGroups && other.stereoGroups->getNumGroups() > 0) {
    insertStereoGroups(*this, *other.stereoGroups, atomOffset, bondOffset);
  }
  for (const RDMolSubstanceGroup &source : other.substanceGroups) {
    RDMolSubstanceGroup group = source;
    group.setOwningMol(this);
    group.setAtoms(offsetBy(group.getAtoms(), atomOffset));
    group.setBonds(offsetBy(group.getBonds(), bondOffset));
    group.setParentAtoms(offsetBy(group.getParentAtoms(), atomOffset));
    for (auto &state : group.getCStates()) {
      state.bondIdx += bondOffset;
    }
    for (auto &point : group.getAttachPoints()) {
      point.aIdx += atomOffset;
      if (point.lvIdx != -1) {
        point.lvIdx += static_cast<int>(atomOffset);
      }
    }
    addSubstanceGroup(*this, std::move(group));
  }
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

//! Removes the indices in \c sortedIndices, sorted in increasing order, from
//! the bookmarks, renumbers the others, and erases the marks left with none.
void removeIndicesFromBookmarks(
    std::unordered_map<int, std::vector<int>> &bookmarks,
    const std::vector<uint32_t> &sortedIndices) {
  for (auto it = bookmarks.begin(); it != bookmarks.end();) {
    std::vector<int> &indices = it->second;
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
    it = indices.empty() ? bookmarks.erase(it) : std::next(it);
  }
}

//! Updates bond \c bondIndex's _MolFileBondEndPts, a V3000 list of 1-based
//! atom indices, for the removal of atom \c atomIndex: drops the atom,
//! renumbers the atoms after it, and clears the list and _MolFileBondAttach
//! once no atoms remain.
void adjustMolFileBondEndPts(RDMol &mol, uint32_t bondIndex,
                             uint32_t atomIndex) {
  std::string sprop;
  if (!mol.getBondPropIfPresent(common_properties::_MolFileBondEndPts,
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
    mol.clearSingleBondProp(common_properties::_MolFileBondEndPts, bondIndex);
    mol.clearSingleBondProp(common_properties::_MolFileBondAttach, bondIndex);
  } else {
    sprop = "(" + std::to_string(num_ats) + " ";
    for (auto &i : oats) {
      if (i > atomIndex + 1) {
        --i;
      }
      sprop += std::to_string(i) + " ";
    }
    sprop[sprop.length() - 1] = ')';
    mol.setSingleBondProp(common_properties::_MolFileBondEndPts, bondIndex,
                          sprop);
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

  boost::dynamic_bitset<> atoms(getNumAtoms());
  atoms.set(atomIndex);
  removeAtomsAndBonds(atoms, boost::dynamic_bitset<>(getNumBonds()),
                      clearProps);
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

  boost::dynamic_bitset<> bonds(getNumBonds());
  bonds.set(bondIndex);
  removeAtomsAndBonds(boost::dynamic_bitset<>(getNumAtoms()), std::move(bonds),
                      false);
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
  removeAtomsAndBonds(*removedAtoms, std::move(*removedBonds), true);
}

void RDMol::removeAtomsAndBonds(const boost::dynamic_bitset<> &atoms,
                                boost::dynamic_bitset<> bonds,
                                bool clearComputed) {
  // A removed atom's bonds go with it.
  for (size_t atom = atoms.find_first(); atom != boost::dynamic_bitset<>::npos;
       atom = atoms.find_next(atom)) {
    auto [begin, end] = getAtomBonds(atom);
    for (auto bondIterator = begin; bondIterator != end; ++bondIterator) {
      bonds.set(*bondIterator);
    }
  }

  if (bonds.any()) {
    batchRemoveBonds(bonds);
  }
  if (atoms.any()) {
    batchRemoveAtoms(atoms);
  }
  if (clearComputed && (atoms.any() || bonds.any())) {
    clearComputedProps(true);
  }
}

void RDMol::batchRemoveBonds(const boost::dynamic_bitset<> &removed) {
  const uint32_t numBondsOrig = getNumBonds();
  PRECONDITION(removed.size() == numBondsOrig, "removal mask size mismatch");
  std::vector<uint32_t> removedIndices;
  const std::vector<uint32_t> newIndices =
      indicesAfterRemoving(removed, removedIndices);

  // A remaining bond loses its stereo atoms, and the double bond stereo that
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
          if (stereo >= BondEnums::BondStereo::STEREOZ &&
              stereo <= BondEnums::BondStereo::STEREOTRANS) {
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
      const uint32_t newIndex = newIndices[bondDataIndices[i]];
      if (newIndex != removedElement) {
        bondDataIndices[kept] = newIndex;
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
  const std::vector<uint32_t> newIndices =
      indicesAfterRemoving(removed, removedIndices);
  for (uint32_t atom : removedIndices) {
    PRECONDITION(atomBondStarts[atom] == atomBondStarts[atom + 1],
                 "a removed atom still has bonds");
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

  // Each run of kept atoms after a removed one moves down as a block.
  const size_t conformerStride = conformerAtomCapacity * 3;
  for (size_t conformer = 0; conformer < numConformers; ++conformer) {
    double *positions = &conformerPositionData[conformer * conformerStride];
    double *out = positions + 3 * removedIndices.front();
    for (size_t i = 0; i < removedIndices.size(); ++i) {
      const size_t next =
          i + 1 < removedIndices.size() ? removedIndices[i + 1] : numAtomsOrig;
      out = std::copy(positions + 3 * (removedIndices[i] + 1),
                      positions + 3 * next, out);
    }
  }

  removeIndicesFromBookmarks(atomBookmarks, removedIndices);

  if (!monomerInfo.empty()) {
    // Information on an index past the last atom keeps its index.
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
  for (RDProperties::Property &property : properties) {
    if (property.scope() == RDProperties::Scope::ATOM) {
      property.d_arrayData.removeElements(removed);
    }
  }

  // Each removed atom visits only the bonds that have end points.
  if (findProp(common_properties::_MolFileBondEndPts,
               RDProperties::Scope::BOND) != nullptr) {
    std::vector<uint32_t> endPtsBonds;
    for (uint32_t bond = 0, numBonds = getNumBonds(); bond < numBonds; ++bond) {
      if (hasBondProp(common_properties::_MolFileBondEndPts, bond)) {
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

  renumberLinkNodes(*this, newIndices);

  eraseMarked(atomData, removed);
  // The removed atoms have no bonds, so the others' starts stay as they are,
  // and the final entry, past the mask, stays too.
  eraseMarked(atomBondStarts, removed);
  ringInfo.reset();
}

void RDMol::moveAtoms(const std::vector<uint32_t> &newOrder,
                      const std::vector<uint32_t> &newIndices) {
  const uint32_t numAtoms = getNumAtoms();
  PRECONDITION(newOrder.size() == numAtoms && newIndices.size() == numAtoms,
               "order size mismatch");
  const auto renumber = [&newIndices](auto &indices) {
    for (auto &index : indices) {
      index = newIndices[index];
    }
  };

  // Each atom's bonds keep their order, which chiral tags refer to.
  std::vector<uint32_t> newStarts;
  std::vector<uint32_t> newOtherAtoms;
  std::vector<uint32_t> newBondIndices;
  newStarts.reserve(numAtoms + 1);
  newOtherAtoms.reserve(otherAtomIndices.size());
  newBondIndices.reserve(bondDataIndices.size());
  for (const uint32_t atom : newOrder) {
    newStarts.push_back(newBondIndices.size());
    for (uint32_t i = atomBondStarts[atom]; i < atomBondStarts[atom + 1]; ++i) {
      newOtherAtoms.push_back(newIndices[otherAtomIndices[i]]);
      newBondIndices.push_back(bondDataIndices[i]);
    }
  }
  newStarts.push_back(newBondIndices.size());
  atomBondStarts = std::move(newStarts);
  otherAtomIndices = std::move(newOtherAtoms);
  bondDataIndices = std::move(newBondIndices);

  for (BondData &bond : bondData) {
    bond.beginAtomIdx = newIndices[bond.beginAtomIdx];
    bond.endAtomIdx = newIndices[bond.endAtomIdx];
    if (bond.hasStereoAtoms()) {
      renumber(bond.stereoAtoms);
    }
  }

  reorder(atomData, newOrder);
  if (!atomQueries.empty()) {
    reorder(atomQueries, newOrder);
  }
  for (RDProperties::Property &property : properties) {
    if (property.scope() == RDProperties::Scope::ATOM) {
      property.d_arrayData.reorderElements(newOrder);
    }
  }

  std::vector<double> newPositions(3 * size_t(numAtoms));
  for (size_t conformer = 0; conformer < numConformers; ++conformer) {
    double *positions =
        conformerPositionData.data() + 3 * conformer * conformerAtomCapacity;
    for (size_t atom = 0; atom < numAtoms; ++atom) {
      std::copy_n(positions + 3 * size_t(newOrder[atom]), 3,
                  newPositions.data() + 3 * atom);
    }
    std::ranges::copy(newPositions, positions);
  }

  for (auto &[mark, atoms] : atomBookmarks) {
    renumber(atoms);
  }
  if (!monomerInfo.empty()) {
    // Information on an index past the last atom keeps its index.
    std::unordered_map<int, std::unique_ptr<AtomMonomerInfo>> renumbered;
    for (auto &[index, info] : monomerInfo) {
      const bool isAtom = index >= 0 && static_cast<uint32_t>(index) < numAtoms;
      renumbered[isAtom ? static_cast<int>(newIndices[index]) : index] =
          std::move(info);
    }
    monomerInfo = std::move(renumbered);
  }
  if (stereoGroups != nullptr) {
    renumber(stereoGroups->atoms);
  }
  for (RDMolSubstanceGroup &group : substanceGroups) {
    auto atoms = group.getAtoms();
    renumber(atoms);
    group.setAtoms(std::move(atoms));
    auto parentAtoms = group.getParentAtoms();
    renumber(parentAtoms);
    group.setParentAtoms(std::move(parentAtoms));
    for (auto &point : group.getAttachPoints()) {
      point.aIdx = newIndices[point.aIdx];
      if (point.lvIdx != -1) {
        point.lvIdx = static_cast<int>(newIndices[point.lvIdx]);
      }
    }
  }
  renumberBondEndPts(*this, 0, newIndices);
  renumberLinkNodes(*this, newIndices);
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

std::vector<int> RDMol::getAllAtomsWithBookmarks(int mark) const {
  auto it = atomBookmarks.find(mark);
  PRECONDITION(it != atomBookmarks.end(), "Bookmark not found");
  return it->second;
}

int RDMol::getAtomWithBookmark(int mark) const {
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
  if (marks.empty()) {
    atomBookmarks.erase(it);
  }
}

void RDMol::clearAllAtomBookmarks() { atomBookmarks.clear(); }

bool RDMol::hasAtomBookmark(int mark) const {
  return atomBookmarks.find(mark) != atomBookmarks.end();
}

// -----------------------------
// Bond bookmarks
// -----------------------------

void RDMol::setBondBookmark(int bondIdx, int mark) {
  bondBookmarks[mark].push_back(bondIdx);
}

std::vector<int> RDMol::getAllBondsWithBookmarks(int mark) const {
  auto it = bondBookmarks.find(mark);
  PRECONDITION(it != bondBookmarks.end(), "Bookmark not found");
  return it->second;
}

int RDMol::getBondWithBookmark(int mark) const {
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
  if (marks.empty()) {
    bondBookmarks.erase(it);
  }
}

void RDMol::clearAllBondBookmarks() { bondBookmarks.clear(); }

bool RDMol::hasBondBookmark(int mark) const {
  return bondBookmarks.find(mark) != bondBookmarks.end();
}

void RDMol::setStereoGroups(std::unique_ptr<StereoGroups> &&groups) {
  if (!groups || std::ranges::count(groups->stereoTypes,
                                    StereoGroupType::STEREO_ABSOLUTE) <= 1) {
    stereoGroups = std::move(groups);
    return;
  }
  auto merged = std::make_unique<StereoGroups>();
  std::vector<uint32_t> absoluteAtoms;
  std::vector<uint32_t> absoluteBonds;
  for (uint32_t i = 0; i < groups->getNumGroups(); ++i) {
    if (groups->getGroupType(i) != StereoGroupType::STEREO_ABSOLUTE) {
      merged->addGroup(*groups, i);
      continue;
    }
    const auto [atomsBegin, atomsEnd] = groups->getAtoms(i);
    const auto [bondsBegin, bondsEnd] = groups->getBonds(i);
    absoluteAtoms.insert(absoluteAtoms.begin(), atomsBegin, atomsEnd);
    absoluteBonds.insert(absoluteBonds.begin(), bondsBegin, bondsEnd);
  }
  merged->addGroup(StereoGroupType::STEREO_ABSOLUTE, absoluteAtoms,
                   absoluteBonds);
  stereoGroups = std::move(merged);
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
  return getConformerPositionsByIndex(findConformerIndex(id));
}

double *RDMol::getConformerPositions(int32_t id) {
  return getConformerPositionsByIndex(findConformerIndex(id));
}

bool RDMol::is3DConformer(uint32_t id) const {
  return is3DConformerByIndex(findConformerIndex(id));
}

const double *RDMol::getConformerPositionsByIndex(uint32_t index) const {
  URANGE_CHECK(index, numConformers);
  CHECK_INVARIANT(conformerAtomCapacity >= getNumAtoms(),
                  "Conformer positions not allocated");
  return conformerPositionData.data() +
         size_t(3) * conformerAtomCapacity * index;
}

double *RDMol::getConformerPositionsByIndex(uint32_t index) {
  URANGE_CHECK(index, numConformers);
  CHECK_INVARIANT(conformerAtomCapacity >= getNumAtoms(),
                  "Conformer positions not allocated");
  return conformerPositionData.data() +
         size_t(3) * conformerAtomCapacity * index;
}

bool RDMol::is3DConformerByIndex(uint32_t index) const {
  URANGE_CHECK(index, numConformers);
  return conformerIdsAndFlags.empty() || conformerIdsAndFlags[index].is3D;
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

void RDMol::setConformerId(uint32_t index, uint32_t id) {
  URANGE_CHECK(index, numConformers);
  if (!std::in_range<int32_t>(id)) {
    throw ValueErrorException("conformer ID " + std::to_string(id) +
                              " does not fit in an RDMol");
  }
  if (conformerIdsAndFlags.empty()) {
    expandConformerIdsAndFlags(conformerIdsAndFlags, numConformers);
  }
  conformerIdsAndFlags[index].id = id;
}

void RDMol::setConformerIs3D(uint32_t index, bool is3D) {
  URANGE_CHECK(index, numConformers);
  if (conformerIdsAndFlags.empty()) {
    expandConformerIdsAndFlags(conformerIdsAndFlags, numConformers);
  }
  conformerIdsAndFlags[index].is3D = is3D;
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

  // The later conformers move down one place.
  const size_t stride = size_t(3) * conformerAtomCapacity;
  std::copy(conformerPositionData.begin() + stride * (index + 1),
            conformerPositionData.begin() + stride * numConformers,
            conformerPositionData.begin() + stride * index);
  if (conformerIdsAndFlags.empty() && index != numConformers - 1) {
    // The remaining IDs are no longer their indices.
    expandConformerIdsAndFlags(conformerIdsAndFlags, numConformers);
  }
  if (!conformerIdsAndFlags.empty()) {
    conformerIdsAndFlags.erase(conformerIdsAndFlags.begin() + index);
  }
  numConformers--;
}

uint32_t RDMol::addConformer(const double *positions, int32_t id, bool is3D) {
  const double *data = conformerPositionData.data();
  const bool isOwn =
      std::greater_equal<>()(positions, data) &&
      std::less<>()(positions, data + conformerPositionData.size());
  const size_t ownOffset = isOwn ? positions - data : 0;
  allocateConformers(numConformers + 1);
  if (isOwn) {
    // Allocating may have moved them.
    positions = conformerPositionData.data() + ownOffset;
  }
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
  return {gotId, getConformerPositionsByIndex(numConformers - 1)};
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

}  // namespace RDKit
