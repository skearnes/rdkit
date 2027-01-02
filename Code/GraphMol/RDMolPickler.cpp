//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// An RDMol's pickle is a header and a payload. Numbers are little-endian, and
// a count, an index, or an ID is a variable-length integer: seven bits to a
// byte, lowest first, with the eighth bit set in all but the last byte.
//
// The header holds MolPickler::rdmolId, the version of this format in one byte,
// the version of ROMol's pickles, whose format the queries, the monomer
// information, and the values of type RDValue share, and the payload's size in
// bytes.
//
// The payload holds the set of Parts that it has, the atoms, the bonds, those
// of the parts that have data, and the properties, in the order in which
// RDMolWriter::write writes them.
//
// A change to what this file writes needs a new formatVersion, and readers of
// the earlier ones.
#include <GraphMol/JointRing.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolQueries.h>
#include <RDGeneral/StreamOps.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <istream>
#include <limits>
#include <memory>
#include <ostream>
#include <span>
#include <sstream>
#include <streambuf>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit {

namespace {

using RDProperties::OwnedRDValue;
using RDProperties::PropArray;
using RDProperties::Property;
using RDProperties::PropertyType;
using RDProperties::Scope;

constexpr std::uint8_t formatVersion = 1;

//! What a payload holds besides its atoms, bonds, and properties.
namespace Part {
constexpr std::uint32_t stereochemDone = 1 << 0;  // has no data
constexpr std::uint32_t bondOrder = 1 << 1;
constexpr std::uint32_t stereoAtoms = 1 << 2;
constexpr std::uint32_t rings = 1 << 3;
constexpr std::uint32_t conformers = 1 << 4;
constexpr std::uint32_t atomQueries = 1 << 5;
constexpr std::uint32_t bondQueries = 1 << 6;
constexpr std::uint32_t monomerInfo = 1 << 7;
constexpr std::uint32_t stereoGroups = 1 << 8;
constexpr std::uint32_t substanceGroups = 1 << 9;
constexpr std::uint32_t end = 1 << 10;
}  // namespace Part

// The bits of an atom's, a bond's, and a conformer's flags.
constexpr std::uint8_t atomIsAromatic = 1;
constexpr std::uint8_t atomHasFixedHs = 2;
constexpr std::uint8_t bondIsAromatic = 1;
constexpr std::uint8_t bondIsConjugated = 2;
constexpr std::uint8_t conformerIs3D = 1;
constexpr std::uint8_t conformerHasId = 2;  // other than its index

//! An atom's or bond's entry in a property.
enum PropState : std::uint8_t {
  Unset,
  Set,
  Computed
};

[[noreturn]] void throwBadFormat(const std::string &what) {
  throw MolPicklerException("Bad pickle format: " + what);
}

//! Returns the flag that keeps the properties of \c scope.
unsigned int scopeFlag(Scope scope) {
  switch (scope) {
    case Scope::MOL:
      return PicklerOps::MolProps;
    case Scope::ATOM:
      return PicklerOps::AtomProps;
    case Scope::BOND:
      return PicklerOps::BondProps;
  }
  throw ValueErrorException("unknown property scope");
}

//! Whether pickles keep a property whatever the flags, as ROMol's do.
bool isAlwaysKept(Scope scope, std::string_view name) {
  switch (scope) {
    case Scope::ATOM:
      return name == common_properties::molAtomMapNumber ||
             name == common_properties::dummyLabel ||
             name == common_properties::_CXJointRingIDs;
    case Scope::BOND:
      return name == common_properties::_MolFileBondEndPts ||
             name == common_properties::_MolFileBondAttach;
    default:
      return false;
  }
}

//! Calls \c function with a value of the type that \c family stands for.
template <typename Function>
void withTypeOf(PropertyType family, Function function) {
  switch (family) {
    case PropertyType::CHAR:
      return function(char());
    case PropertyType::BOOL:
      return function(bool());
    case PropertyType::INT32:
      return function(std::int32_t());
    case PropertyType::UINT32:
      return function(std::uint32_t());
    case PropertyType::INT64:
      return function(std::int64_t());
    case PropertyType::UINT64:
      return function(std::uint64_t());
    case PropertyType::FLOAT:
      return function(float());
    case PropertyType::DOUBLE:
      return function(double());
    case PropertyType::ANY:
      return function(OwnedRDValue());
  }
  throw ValueErrorException("unknown property type");
}

//! Writes the joint ring IDs that CXSMARTS gives an atom.
class JointRingIdsHandler : public CustomPropHandler {
 public:
  const char *getPropName() const override { return "JointRingIds"; }
  bool canSerialize(const RDValue &value) const override {
    return rdvalue_is<JointRingIds>(value);
  }
  bool read(std::istream &ss, RDValue &value) const override {
    JointRingIds ids;
    streamReadVec(ss, ids.joint);
    streamReadVec(ss, ids.excluded);
    value = ids;
    return true;
  }
  bool write(std::ostream &ss, const RDValue &value) const override {
    const auto ids = rdvalue_cast<JointRingIds>(value);
    streamWriteVec(ss, ids.joint);
    streamWriteVec(ss, ids.excluded);
    return true;
  }
  CustomPropHandler *clone() const override {
    return new JointRingIdsHandler(*this);
  }
};

//! Returns the handlers of the property values that need one.
CustomPropHandlerVec propHandlers() {
  static const auto jointRingIds =
      std::make_shared<const JointRingIdsHandler>();
  CustomPropHandlerVec handlers = MolPickler::getCustomPropHandlers();
  handlers.push_back(jointRingIds);
  return handlers;
}

//! Appends what is written to a stream to a string.
class StringAppender : public std::streambuf {
 public:
  explicit StringAppender(std::string &out) : d_out(out) {}

 protected:
  int_type overflow(int_type c) override {
    if (!traits_type::eq_int_type(c, traits_type::eof())) {
      d_out.push_back(traits_type::to_char_type(c));
    }
    return traits_type::not_eof(c);
  }
  std::streamsize xsputn(const char *data, std::streamsize size) override {
    d_out.append(data, size);
    return size;
  }

 private:
  std::string &d_out;
};

//! Gives a stream the bytes of a string, which outlives it.
class StringSource : public std::streambuf {
 public:
  explicit StringSource(std::string &bytes) {
    setg(bytes.data(), bytes.data(), bytes.data() + bytes.size());
  }
  std::size_t remaining() const { return egptr() - gptr(); }
  //! Returns the next \c size bytes and moves past them.
  const char *take(std::size_t size) {
    if (size > remaining()) {
      throwBadFormat("unexpected end of the pickle");
    }
    const char *bytes = gptr();
    setg(eback(), gptr() + size, egptr());
    return bytes;
  }
};

}  // namespace

//! Writes an RDMol's pickle.
class MolPickler::RDMolWriter {
 public:
  RDMolWriter(const RDMol &mol, unsigned int propertyFlags)
      : d_mol(mol),
        d_flags(propertyFlags),
        d_handlers(propHandlers()),
        d_appender(d_out),
        d_stream(&d_appender) {}

  //! Returns the version of the format that ROMol's pickles share.
  static std::int32_t sharedVersion() {
    return 1000 * versionMajor + 10 * versionMinor + versionPatch;
  }

  //! Returns the pickle.
  std::string write();

 private:
  template <typename T>
  void writeNumber(T value) {
    value = EndianSwapBytes<HOST_ENDIAN_ORDER, LITTLE_ENDIAN_ORDER>(value);
    d_out.append(reinterpret_cast<const char *>(&value), sizeof(value));
  }
  void writeCount(std::uint64_t count) {
    for (; count > 0x7f; count >>= 7) {
      d_out.push_back(static_cast<char>((count & 0x7f) | 0x80));
    }
    d_out.push_back(static_cast<char>(count));
  }
  //! Writes the index of one of \c size elements.
  void writeIndex(std::uint32_t index, std::uint32_t size) {
    if (index >= size) {
      throw MolPicklerException(
          "cannot pickle a molecule that refers to an atom or bond it does not "
          "have");
    }
    writeCount(index);
  }
  //! Writes a count and the indices, each that of one of \c size elements.
  template <typename Indices>
  void writeIndices(const Indices &indices, std::uint32_t size) {
    writeCount(indices.size());
    for (const auto index : indices) {
      writeIndex(index, size);
    }
  }
  void writeString(std::string_view text) {
    writeCount(text.size());
    d_out.append(text);
  }
  void writePoint(const RDGeom::Point3D &point) {
    writeNumber(point.x);
    writeNumber(point.y);
    writeNumber(point.z);
  }
  void writeValue(const RDValue &value) {
    streamWriteProp(d_stream, Dict::Pair(std::string(), value), d_handlers);
  }
  //! Writes the numbers that \c value returns for the indices below \c size, or
  //! only the first if they are all equal.
  template <typename Value>
  void writeColumn(std::uint32_t size, Value value) {
    if (size == 0) {
      return;
    }
    const auto first = value(0);
    std::uint32_t index = 1;
    while (index < size && value(index) == first) {
      ++index;
    }
    const bool areEqual = index == size;
    writeNumber(static_cast<std::uint8_t>(areEqual));
    for (index = 0; index < (areEqual ? 1 : size); ++index) {
      writeNumber(value(index));
    }
  }

  std::uint32_t findParts() const;
  void writeAtoms();
  void writeBonds();
  void writeStereoAtoms();
  void writeRings();
  void writeConformers();
  template <typename Queries>
  void writeQueries(const Queries &queries);
  void writeMonomerInfo();
  void writeStereoGroups();
  void writeSubstanceGroups();
  void writeProperties();
  void writeElementProperty(const Property &property, bool keepsComputed);
  void startProperty(const Property &property) {
    writeCount(1 + static_cast<std::uint32_t>(property.scope()));
    writeString(property.name());
  }

  const RDMol &d_mol;
  unsigned int d_flags;
  CustomPropHandlerVec d_handlers;
  std::string d_out;
  // Appends to d_out.
  StringAppender d_appender;
  std::ostream d_stream;
};

std::string MolPickler::RDMolWriter::write() {
  writeNumber(rdmolId);
  writeNumber(formatVersion);
  writeNumber(sharedVersion());
  const std::size_t headerSize = d_out.size() + sizeof(std::uint64_t);
  d_out.resize(headerSize);

  const std::uint32_t parts = findParts();
  writeCount(parts);
  writeAtoms();
  writeBonds();
  if (parts & Part::bondOrder) {
    for (const auto bond : d_mol.bondDataIndices) {
      writeIndex(bond, d_mol.getNumBonds());
    }
  }
  if (parts & Part::stereoAtoms) {
    writeStereoAtoms();
  }
  if (parts & Part::rings) {
    writeRings();
  }
  if (parts & Part::conformers) {
    writeConformers();
  }
  if (parts & Part::atomQueries) {
    writeQueries(d_mol.atomQueries);
  }
  if (parts & Part::bondQueries) {
    writeQueries(d_mol.bondQueries);
  }
  if (parts & Part::monomerInfo) {
    writeMonomerInfo();
  }
  if (parts & Part::stereoGroups) {
    writeStereoGroups();
  }
  if (parts & Part::substanceGroups) {
    writeSubstanceGroups();
  }
  writeProperties();

  const auto payloadSize =
      EndianSwapBytes<HOST_ENDIAN_ORDER, LITTLE_ENDIAN_ORDER>(
          static_cast<std::uint64_t>(d_out.size() - headerSize));
  std::memcpy(d_out.data() + headerSize - sizeof(payloadSize), &payloadSize,
              sizeof(payloadSize));
  return std::move(d_out);
}

std::uint32_t MolPickler::RDMolWriter::findParts() const {
  std::uint32_t parts = 0;
  const auto addIf = [&parts](bool has, std::uint32_t part) {
    if (has) {
      parts |= part;
    }
  };
  addIf(d_mol.isStereochemDone, Part::stereochemDone);
  for (std::uint32_t atom = 0; atom < d_mol.getNumAtoms(); ++atom) {
    const auto [begin, end] = d_mol.getAtomBonds(atom);
    addIf(!std::is_sorted(begin, end), Part::bondOrder);
  }
  for (const BondData &bond : d_mol.bondData) {
    addIf(bond.hasStereoAtoms(), Part::stereoAtoms);
  }
  addIf(d_mol.ringInfo.isInitialized(), Part::rings);
  addIf(d_mol.numConformers > 0 && !(d_flags & PicklerOps::NoConformers),
        Part::conformers);
  const auto isSet = [](const auto &query) { return query != nullptr; };
  addIf(std::ranges::any_of(d_mol.atomQueries, isSet), Part::atomQueries);
  addIf(std::ranges::any_of(d_mol.bondQueries, isSet), Part::bondQueries);
  addIf(!d_mol.monomerInfo.empty(), Part::monomerInfo);
  addIf(d_mol.stereoGroups != nullptr, Part::stereoGroups);
  addIf(!d_mol.substanceGroups.empty(), Part::substanceGroups);
  return parts;
}

void MolPickler::RDMolWriter::writeAtoms() {
  const auto &atoms = d_mol.atomData;
  const std::uint32_t size = d_mol.getNumAtoms();
  writeCount(size);
  // Every atom has a byte here, so that a reader can check the number of atoms
  // against the size of the pickle.
  for (const AtomData &atom : atoms) {
    writeNumber(atom.atomicNum);
  }
  const auto write = [this, size, &atoms](auto field) {
    writeColumn(size, [&atoms, field](std::uint32_t index) {
      return field(atoms[index]);
    });
  };
  write([](const AtomData &atom) { return atom.explicitValence; });
  write([](const AtomData &atom) { return atom.numImplicitHs; });
  write([](const AtomData &atom) {
    return static_cast<std::uint8_t>(
        (atom.isAromatic ? atomIsAromatic : 0) |
        (atom.implicitHsFixed ? atomHasFixedHs : 0));
  });
  write([](const AtomData &atom) { return atom.formalCharge; });
  write([](const AtomData &atom) { return atom.chiralTag; });
  write([](const AtomData &atom) { return atom.numRadicalElectrons; });
  write([](const AtomData &atom) { return atom.hybridization; });
  write([](const AtomData &atom) { return atom.isotope; });
}

void MolPickler::RDMolWriter::writeBonds() {
  const auto &bonds = d_mol.bondData;
  const std::uint32_t size = d_mol.getNumBonds();
  writeCount(size);
  for (const BondData &bond : bonds) {
    writeIndex(bond.getBeginAtomIdx(), d_mol.getNumAtoms());
    writeIndex(bond.getEndAtomIdx(), d_mol.getNumAtoms());
  }
  const auto write = [this, size, &bonds](auto field) {
    writeColumn(size, [&bonds, field](std::uint32_t index) {
      return static_cast<std::uint8_t>(field(bonds[index]));
    });
  };
  write([](const BondData &bond) { return bond.getBondType(); });
  write([](const BondData &bond) {
    return (bond.getIsAromatic() ? bondIsAromatic : 0) |
           (bond.getIsConjugated() ? bondIsConjugated : 0);
  });
  write([](const BondData &bond) { return bond.getBondDir(); });
  write([](const BondData &bond) { return bond.getStereo(); });
}

void MolPickler::RDMolWriter::writeStereoAtoms() {
  const auto &bonds = d_mol.bondData;
  writeCount(std::ranges::count_if(
      bonds, [](const BondData &bond) { return bond.hasStereoAtoms(); }));
  for (std::uint32_t index = 0; index < bonds.size(); ++index) {
    if (bonds[index].hasStereoAtoms()) {
      writeCount(index);
      const atomindex_t *stereoAtoms = bonds[index].getStereoAtoms();
      writeIndex(stereoAtoms[0], d_mol.getNumAtoms());
      writeIndex(stereoAtoms[1], d_mol.getNumAtoms());
    }
  }
}

void MolPickler::RDMolWriter::writeRings() {
  const RingInfo &rings = d_mol.ringInfo;
  writeCount(rings.getRingType());
  writeCount(rings.numRings());
  for (unsigned int ring = 0; ring < rings.numRings(); ++ring) {
    const auto atoms = rings.atomRings()[ring];
    const auto bonds = rings.bondRings()[ring];
    writeIndices(atoms, d_mol.getNumAtoms());
    for (const auto bond : bonds) {
      writeIndex(bond, d_mol.getNumBonds());
    }
  }
}

void MolPickler::RDMolWriter::writeConformers() {
  const bool asDouble = d_flags & PicklerOps::CoordsAsDouble;
  writeNumber(static_cast<std::uint8_t>(asDouble));
  writeCount(d_mol.numConformers);
  const double *positions = d_mol.conformerPositionData.data();
  for (std::uint32_t index = 0; index < d_mol.numConformers; ++index) {
    const std::uint32_t id = d_mol.getConformerId(index);
    const bool is3D = d_mol.conformerIdsAndFlags.empty() ||
                      d_mol.conformerIdsAndFlags[index].is3D;
    writeNumber(static_cast<std::uint8_t>((is3D ? conformerIs3D : 0) |
                                          (id != index ? conformerHasId : 0)));
    if (id != index) {
      writeCount(id);
    }
    for (std::size_t i = 0; i < 3 * std::size_t(d_mol.getNumAtoms()); ++i) {
      if (asDouble) {
        writeNumber(positions[i]);
      } else {
        writeNumber(static_cast<float>(positions[i]));
      }
    }
    positions += 3 * d_mol.conformerAtomCapacity;
  }
}

template <typename Queries>
void MolPickler::RDMolWriter::writeQueries(const Queries &queries) {
  writeCount(std::ranges::count_if(
      queries, [](const auto &query) { return query != nullptr; }));
  for (std::uint32_t index = 0; index < queries.size(); ++index) {
    if (queries[index] != nullptr) {
      writeCount(index);
      _pickleQuery(d_stream, queries[index].get());
    }
  }
}

void MolPickler::RDMolWriter::writeMonomerInfo() {
  writeCount(d_mol.monomerInfo.size());
  for (std::uint32_t atom = 0; atom < d_mol.getNumAtoms(); ++atom) {
    if (const AtomMonomerInfo *info = d_mol.getAtomMonomerInfo(atom)) {
      writeCount(atom);
      _pickleMonomerInfo(d_stream, *info);
    }
  }
}

void MolPickler::RDMolWriter::writeStereoGroups() {
  const StereoGroups &groups = *d_mol.stereoGroups;
  writeCount(groups.getNumGroups());
  for (std::uint32_t group = 0; group < groups.getNumGroups(); ++group) {
    writeCount(static_cast<std::uint32_t>(groups.getGroupType(group)));
    writeCount(groups.getReadID(group));
    writeCount(groups.getWriteID(group));
    const auto [atoms, atomsEnd] = groups.getAtoms(group);
    writeIndices(std::span(atoms, atomsEnd), d_mol.getNumAtoms());
    const auto [bonds, bondsEnd] = groups.getBonds(group);
    writeIndices(std::span(bonds, bondsEnd), d_mol.getNumBonds());
  }
}

void MolPickler::RDMolWriter::writeSubstanceGroups() {
  writeCount(d_mol.substanceGroups.size());
  for (const RDMolSubstanceGroup &group : d_mol.substanceGroups) {
    writeNumber(static_cast<std::uint8_t>(group.getIsValid()));
    const Dict &properties = group.getDict();
    const auto canWrite = [this](const Dict::Pair &pair) {
      return isSerializable(pair, d_handlers);
    };
    writeCount(std::count_if(properties.begin(), properties.end(), canWrite));
    for (const Dict::Pair &pair : properties) {
      streamWriteProp(d_stream, pair, d_handlers);
    }
    writeIndices(group.getAtoms(), d_mol.getNumAtoms());
    writeIndices(group.getParentAtoms(), d_mol.getNumAtoms());
    writeIndices(group.getBonds(), d_mol.getNumBonds());
    writeCount(group.getBrackets().size());
    for (const auto &bracket : group.getBrackets()) {
      for (const RDGeom::Point3D &point : bracket) {
        writePoint(point);
      }
    }
    // RDMolSubstanceGroup lets these refer to any index.
    writeCount(group.getCStates().size());
    for (const auto &state : group.getCStates()) {
      writeNumber(state.bondIdx);
      writePoint(state.vector);
    }
    writeCount(group.getAttachPoints().size());
    for (const auto &point : group.getAttachPoints()) {
      writeNumber(point.aIdx);
      writeNumber(point.lvIdx);
      writeString(point.id);
    }
  }
}

void MolPickler::RDMolWriter::writeProperties() {
  for (const Property &property : d_mol.properties) {
    const Scope scope = property.scope();
    const bool always = isAlwaysKept(scope, property.name());
    if (!always && (!(d_flags & scopeFlag(scope)) ||
                    (property.name().starts_with('_') &&
                     !(d_flags & PicklerOps::PrivateProps)))) {
      continue;
    }
    const bool keepsComputed = always || (d_flags & PicklerOps::ComputedProps);
    if (scope != Scope::MOL) {
      writeElementProperty(property, keepsComputed);
    } else if ((keepsComputed || !property.d_isComputed) &&
               isSerializable(
                   Dict::Pair(std::string(), property.d_inPlaceData.get()),
                   d_handlers)) {
      startProperty(property);
      writeNumber(static_cast<std::uint8_t>(property.d_isComputed));
      writeValue(property.d_inPlaceData.get());
    }
  }
  writeCount(0);
}

void MolPickler::RDMolWriter::writeElementProperty(const Property &property,
                                                   bool keepsComputed) {
  const PropArray &array = property.d_arrayData;
  const auto *anyValues = array.valuesIf<OwnedRDValue>();
  std::vector<std::uint8_t> states(array.size(), Unset);
  for (std::uint32_t index = 0; index < array.size(); ++index) {
    if (!array.isSet(index) || (array.isComputed(index) && !keepsComputed) ||
        (anyValues != nullptr &&
         !isSerializable(Dict::Pair(std::string(), (*anyValues)[index].get()),
                         d_handlers))) {
      continue;
    }
    states[index] = array.isComputed(index) ? Computed : Set;
  }
  if (std::ranges::count(states, Unset) == std::ssize(states)) {
    return;
  }

  startProperty(property);
  writeNumber(static_cast<std::uint8_t>(array.family()));
  writeColumn(array.size(),
              [&states](std::uint32_t index) { return states[index]; });
  withTypeOf(array.family(), [this, &array, &states](const auto &zero) {
    using T = std::decay_t<decltype(zero)>;
    const auto &values = *array.valuesIf<T>();
    for (std::uint32_t index = 0; index < array.size(); ++index) {
      if (states[index] == Unset) {
        continue;
      }
      if constexpr (std::is_same_v<T, OwnedRDValue>) {
        writeValue(values[index].get());
      } else {
        writeNumber(values[index]);
      }
    }
  });
}

//! Reads an RDMol's payload.
class MolPickler::RDMolReader {
 public:
  //! \c version is that of the format that ROMol's pickles share.
  RDMolReader(std::string &payload, int version, unsigned int propertyFlags)
      : d_version(version),
        d_flags(propertyFlags),
        d_handlers(propHandlers()),
        d_source(payload),
        d_stream(&d_source) {}

  RDMol read();

 private:
  template <typename T>
  static T numberFrom(const char *bytes) {
    if constexpr (std::is_same_v<T, bool>) {
      return *bytes != 0;
    } else {
      T value;
      std::memcpy(&value, bytes, sizeof(value));
      return EndianSwapBytes<LITTLE_ENDIAN_ORDER, HOST_ENDIAN_ORDER>(value);
    }
  }
  template <typename T>
  T readNumber() {
    return numberFrom<T>(d_source.take(sizeof(T)));
  }
  std::uint64_t readCount() {
    std::uint64_t count = 0;
    for (unsigned int shift = 0; shift < 64; shift += 7) {
      const auto byte = readNumber<std::uint8_t>();
      count |= std::uint64_t(byte & 0x7f) << shift;
      if (!(byte & 0x80)) {
        return count;
      }
    }
    throwBadFormat("a count is too long");
  }
  //! Reads a count that is less than \c size, such as an element's index.
  std::uint32_t readIndex(std::uint64_t size) {
    const std::uint64_t index = readCount();
    if (index >= size) {
      throwBadFormat("an index is out of range");
    }
    return static_cast<std::uint32_t>(index);
  }
  //! Reads the number of elements that follow, each of which takes at least a
  //! byte.
  std::uint32_t readSize() {
    const std::uint64_t size = readCount();
    if (size > d_source.remaining() ||
        size >= std::numeric_limits<std::uint32_t>::max()) {
      throwBadFormat("a size is out of range");
    }
    return static_cast<std::uint32_t>(size);
  }
  std::uint32_t readId() { return readIndex(std::uint64_t(1) << 32); }
  //! Reads a byte that is at most \c last.
  std::uint8_t readByte(std::uint8_t last) {
    return checkByte(readNumber<std::uint8_t>(), last);
  }
  static std::uint8_t checkByte(std::uint8_t value, std::uint8_t last) {
    if (value > last) {
      throwBadFormat("a value is out of range");
    }
    return value;
  }
  template <typename T = std::uint32_t>
  std::vector<T> readIndices(std::uint32_t count, std::uint32_t size) {
    std::vector<T> indices(count);
    for (T &index : indices) {
      index = static_cast<T>(readIndex(size));
    }
    return indices;
  }
  std::string readString() {
    const std::uint32_t size = readSize();
    return std::string(d_source.take(size), size);
  }
  RDGeom::Point3D readPoint() {
    RDGeom::Point3D point;
    point.x = readNumber<double>();
    point.y = readNumber<double>();
    point.z = readNumber<double>();
    return point;
  }
  Dict::Pair readPair() {
    Dict::Pair pair;
    if (!streamReadProp(d_stream, pair, d_handlers)) {
      throwBadFormat("a property has an unknown type");
    }
    return pair;
  }
  OwnedRDValue readValue() { return OwnedRDValue::adopt(readPair().val); }
  //! Calls \c set with each index below \c size and its number.
  template <typename T, typename Set>
  void readColumn(std::uint32_t size, Set set) {
    if (size == 0) {
      return;
    }
    const bool areEqual = readByte(1);
    const char *bytes =
        d_source.take((areEqual ? 1 : std::size_t(size)) * sizeof(T));
    for (std::uint32_t index = 0; index < size; ++index) {
      set(index, numberFrom<T>(bytes));
      if (!areEqual) {
        bytes += sizeof(T);
      }
    }
  }

  void readAtoms();
  void readBonds();
  //! Fills the lists of each atom's bonds.
  void connectAtoms(bool hasOrder);
  void readStereoAtoms();
  void readRings();
  void readConformers();
  //! Calls \c read with the index of each of \c size elements that has data
  //! here.
  template <typename Read>
  void readSparse(std::uint32_t size, Read read);
  void readStereoGroups();
  void readSubstanceGroups();
  void readProperties();
  PropArray readPropArray(std::uint32_t size);

  RDMol d_mol;
  int d_version;
  unsigned int d_flags;
  CustomPropHandlerVec d_handlers;
  StringSource d_source;
  // Reads from d_source.
  std::istream d_stream;
};

RDMol MolPickler::RDMolReader::read() {
  const std::uint32_t parts = readIndex(Part::end);
  d_mol.isStereochemDone = parts & Part::stereochemDone;
  readAtoms();
  readBonds();
  connectAtoms(parts & Part::bondOrder);
  if (parts & Part::stereoAtoms) {
    readStereoAtoms();
  }
  if (parts & Part::rings) {
    readRings();
  }
  if (parts & Part::conformers) {
    readConformers();
  }
  if (parts & Part::atomQueries) {
    readSparse(d_mol.getNumAtoms(), [this](std::uint32_t atom) {
      d_mol.setAtomQuery(
          atom, _unpickleQuery<RDMol::ConstAtomHandle>(d_stream, d_version));
    });
  }
  if (parts & Part::bondQueries) {
    readSparse(d_mol.getNumBonds(), [this](std::uint32_t bond) {
      d_mol.setBondQuery(
          bond, _unpickleQuery<RDMol::ConstBondHandle>(d_stream, d_version));
    });
  }
  if (parts & Part::monomerInfo) {
    readSparse(d_mol.getNumAtoms(), [this](std::uint32_t atom) {
      d_mol.setAtomMonomerInfo(atom, _unpickleMonomerInfo(d_stream, d_version));
    });
  }
  if (parts & Part::stereoGroups) {
    readStereoGroups();
  }
  if (parts & Part::substanceGroups) {
    readSubstanceGroups();
  }
  readProperties();
  if (d_source.remaining() > 0) {
    throwBadFormat("data after the end of the molecule");
  }
  return std::move(d_mol);
}

void MolPickler::RDMolReader::readAtoms() {
  const std::uint32_t size = readSize();
  auto &atoms = d_mol.atomData;
  atoms.resize(size);
  const char *atomicNums = d_source.take(size);
  for (std::uint32_t index = 0; index < size; ++index) {
    atoms[index].atomicNum = numberFrom<std::uint8_t>(atomicNums + index);
  }
  const auto read = [this, size, &atoms](auto set) {
    readColumn<std::uint8_t>(
        size, [&atoms, set](std::uint32_t index, std::uint8_t value) {
          set(atoms[index], value);
        });
  };
  read(
      [](AtomData &atom, std::uint8_t value) { atom.explicitValence = value; });
  read([](AtomData &atom, std::uint8_t value) { atom.numImplicitHs = value; });
  read([](AtomData &atom, std::uint8_t value) {
    checkByte(value, atomIsAromatic | atomHasFixedHs);
    atom.isAromatic = value & atomIsAromatic;
    atom.implicitHsFixed = value & atomHasFixedHs;
    if (atom.implicitHsFixed &&
        atom.numImplicitHs == AtomData::unsetValenceVal) {
      throwBadFormat("an atom has a fixed number of hydrogens but no number");
    }
  });
  read([](AtomData &atom, std::uint8_t value) {
    atom.formalCharge = static_cast<std::int8_t>(value);
  });
  read([](AtomData &atom, std::uint8_t value) {
    atom.chiralTag = checkByte(value, AtomEnums::ChiralType::CHI_OCTAHEDRAL);
  });
  read([](AtomData &atom, std::uint8_t value) {
    atom.numRadicalElectrons = value;
  });
  read([](AtomData &atom, std::uint8_t value) {
    atom.hybridization = checkByte(value, AtomEnums::HybridizationType::OTHER);
  });
  readColumn<std::uint16_t>(size,
                            [&atoms](std::uint32_t index, std::uint16_t value) {
                              atoms[index].isotope = value;
                            });
}

void MolPickler::RDMolReader::readBonds() {
  const std::uint32_t size = readSize();
  auto &bonds = d_mol.bondData;
  bonds.resize(size);
  for (BondData &bond : bonds) {
    bond.setBeginAtomIdx(readIndex(d_mol.getNumAtoms()));
    bond.setEndAtomIdx(readIndex(d_mol.getNumAtoms()));
    if (bond.getBeginAtomIdx() == bond.getEndAtomIdx()) {
      throwBadFormat("a bond joins an atom to itself");
    }
  }
  const auto read = [this, size, &bonds](std::uint8_t last, auto set) {
    readColumn<std::uint8_t>(
        size, [&bonds, last, set](std::uint32_t index, std::uint8_t value) {
          set(bonds[index], checkByte(value, last));
        });
  };
  read(BondEnums::BondType::ZERO, [](BondData &bond, std::uint8_t value) {
    bond.setBondType(static_cast<BondEnums::BondType>(value));
  });
  read(bondIsAromatic | bondIsConjugated,
       [](BondData &bond, std::uint8_t value) {
         bond.setIsAromatic(value & bondIsAromatic);
         bond.setIsConjugated(value & bondIsConjugated);
       });
  read(BondEnums::BondDir::UNKNOWN, [](BondData &bond, std::uint8_t value) {
    bond.setBondDir(static_cast<BondEnums::BondDir>(value));
  });
  read(BondEnums::BondStereo::STEREOATROPCCW,
       [](BondData &bond, std::uint8_t value) {
         bond.setStereo(static_cast<BondEnums::BondStereo>(value));
       });
}

void MolPickler::RDMolReader::connectAtoms(bool hasOrder) {
  const std::uint32_t numAtoms = d_mol.getNumAtoms();
  const std::uint32_t numBonds = d_mol.getNumBonds();
  auto &starts = d_mol.atomBondStarts;
  auto &bondIndices = d_mol.bondDataIndices;
  auto &neighbors = d_mol.otherAtomIndices;

  starts.assign(std::size_t(numAtoms) + 1, 0);
  for (const BondData &bond : d_mol.bondData) {
    ++starts[bond.getBeginAtomIdx() + 1];
    ++starts[bond.getEndAtomIdx() + 1];
  }
  for (std::uint32_t atom = 0; atom < numAtoms; ++atom) {
    starts[atom + 1] += starts[atom];
  }

  if (hasOrder) {
    bondIndices = readIndices(starts.back(), numBonds);
  } else {
    bondIndices.resize(starts.back());
    std::vector<std::uint32_t> next(starts.begin(), starts.end() - 1);
    for (std::uint32_t index = 0; index < numBonds; ++index) {
      const BondData &bond = d_mol.bondData[index];
      bondIndices[next[bond.getBeginAtomIdx()]++] = index;
      bondIndices[next[bond.getEndAtomIdx()]++] = index;
    }
  }

  neighbors.resize(bondIndices.size());
  // The last atom that had each atom as a neighbor.
  std::vector<std::uint32_t> lastNeighbor(numAtoms, numAtoms);
  for (std::uint32_t atom = 0; atom < numAtoms; ++atom) {
    for (std::uint32_t i = starts[atom]; i < starts[atom + 1]; ++i) {
      const BondData &bond = d_mol.bondData[bondIndices[i]];
      if (bond.getBeginAtomIdx() != atom && bond.getEndAtomIdx() != atom) {
        throwBadFormat("an atom lists a bond of other atoms");
      }
      const atomindex_t other = bond.getOtherAtomIdx(atom);
      if (std::exchange(lastNeighbor[other], atom) == atom) {
        throwBadFormat("two bonds join the same atoms");
      }
      neighbors[i] = other;
    }
  }
}

template <typename Read>
void MolPickler::RDMolReader::readSparse(std::uint32_t size, Read read) {
  const std::uint32_t count = readSize();
  std::uint32_t next = 0;
  for (std::uint32_t i = 0; i < count; ++i) {
    const std::uint32_t index = readIndex(size);
    if (index < next) {
      throwBadFormat("indices are out of order");
    }
    next = index + 1;
    read(index);
  }
}

void MolPickler::RDMolReader::readStereoAtoms() {
  readSparse(d_mol.getNumBonds(), [this](std::uint32_t bond) {
    const std::uint32_t first = readIndex(d_mol.getNumAtoms());
    const std::uint32_t second = readIndex(d_mol.getNumAtoms());
    d_mol.setBondStereoAtoms(bond, first, second);
  });
}

void MolPickler::RDMolReader::readRings() {
  const auto type = static_cast<FIND_RING_TYPE>(
      readIndex(FIND_RING_TYPE_OTHER_OR_UNKNOWN + 1));
  const std::uint32_t numRings = readSize();
  VECT_INT_VECT atomRings(numRings);
  VECT_INT_VECT bondRings(numRings);
  for (std::uint32_t ring = 0; ring < numRings; ++ring) {
    const std::uint32_t size = readSize();
    atomRings[ring] = readIndices<int>(size, d_mol.getNumAtoms());
    bondRings[ring] = readIndices<int>(size, d_mol.getNumBonds());
  }
  d_mol.ringInfo.initialize(type);
  if (numRings > 0) {
    d_mol.ringInfo.addRings(atomRings, bondRings);
  }
}

void MolPickler::RDMolReader::readConformers() {
  const bool asDouble = readByte(1);
  const std::uint32_t count = readSize();
  const std::size_t numValues = 3 * std::size_t(d_mol.getNumAtoms());
  const std::size_t valuesSize =
      numValues * (asDouble ? sizeof(double) : sizeof(float));
  if (count > d_source.remaining() / (1 + valuesSize)) {
    throwBadFormat("a size is out of range");
  }
  const bool keeps = !(d_flags & PicklerOps::NoConformers);
  if (keeps) {
    d_mol.allocateConformers(count);
  }
  std::vector<double> positions(numValues);
  for (std::uint32_t index = 0; index < count; ++index) {
    const std::uint8_t flags = readByte(conformerIs3D | conformerHasId);
    const std::uint32_t id =
        flags & conformerHasId
            ? readIndex(std::uint64_t(1) +
                        std::numeric_limits<std::int32_t>::max())
            : index;
    const char *bytes = d_source.take(valuesSize);
    if (!keeps) {
      continue;
    }
    for (std::size_t i = 0; i < numValues; ++i) {
      positions[i] = asDouble ? numberFrom<double>(bytes + i * sizeof(double))
                              : numberFrom<float>(bytes + i * sizeof(float));
    }
    d_mol.addConformer(positions.data(), static_cast<std::int32_t>(id),
                       flags & conformerIs3D);
  }
}

void MolPickler::RDMolReader::readStereoGroups() {
  const std::uint32_t count = readSize();
  auto groups = std::make_unique<StereoGroups>();
  for (std::uint32_t group = 0; group < count; ++group) {
    const auto type = static_cast<StereoGroupType>(
        readIndex(static_cast<int>(StereoGroupType::STEREO_AND) + 1));
    const std::uint32_t readGroupId = readId();
    const std::uint32_t writeGroupId = readId();
    const auto atoms = readIndices(readSize(), d_mol.getNumAtoms());
    const auto bonds = readIndices(readSize(), d_mol.getNumBonds());
    groups->addGroup(type, atoms, bonds, readGroupId);
    groups->setWriteID(group, writeGroupId);
  }
  d_mol.setStereoGroups(std::move(groups));
}

void MolPickler::RDMolReader::readSubstanceGroups() {
  const std::uint32_t count = readSize();
  for (std::uint32_t i = 0; i < count; ++i) {
    RDMolSubstanceGroup &group =
        d_mol.substanceGroups.emplace_back(&d_mol, std::string());
    group.setIsValid(readByte(1));
    Dict &properties = group.getDict();
    properties.reset();
    const std::uint32_t numProperties = readSize();
    for (std::uint32_t property = 0; property < numProperties; ++property) {
      properties.insert(readPair());
    }
    group.setAtoms(readIndices(readSize(), d_mol.getNumAtoms()));
    group.setParentAtoms(readIndices(readSize(), d_mol.getNumAtoms()));
    group.setBonds(readIndices(readSize(), d_mol.getNumBonds()));
    const std::uint32_t numBrackets = readSize();
    for (std::uint32_t bracket = 0; bracket < numBrackets; ++bracket) {
      const RDGeom::Point3D first = readPoint();
      const RDGeom::Point3D second = readPoint();
      group.addBracket({first, second, readPoint()});
    }
    const std::uint32_t numStates = readSize();
    for (std::uint32_t state = 0; state < numStates; ++state) {
      const auto bond = readNumber<unsigned int>();
      group.getCStates().push_back({bond, readPoint()});
    }
    const std::uint32_t numPoints = readSize();
    for (std::uint32_t point = 0; point < numPoints; ++point) {
      const auto atom = readNumber<unsigned int>();
      const auto leaving = readNumber<int>();
      group.addAttachPoint(atom, leaving, readString());
    }
  }
}

void MolPickler::RDMolReader::readProperties() {
  while (const std::uint32_t scopeCode =
             readIndex(static_cast<int>(Scope::BOND) + 2)) {
    const auto scope = static_cast<Scope>(scopeCode - 1);
    const std::string name = readString();
    if (name.empty() || d_mol.findProp(name, scope) != nullptr) {
      throwBadFormat("a property has no name or another's");
    }
    Property property;
    property.d_name = name;
    property.d_scope = scope;
    if (scope == Scope::MOL) {
      property.d_isComputed = readByte(1);
      property.d_inPlaceData = readValue();
    } else {
      property.d_arrayData = readPropArray(d_mol.numElements(scope));
    }
    if ((d_flags & scopeFlag(scope)) || isAlwaysKept(scope, name)) {
      d_mol.properties.push_back(std::move(property));
    }
  }
}

PropArray MolPickler::RDMolReader::readPropArray(std::uint32_t size) {
  const auto family = static_cast<PropertyType>(
      readByte(static_cast<std::uint8_t>(PropertyType::ANY)));
  std::vector<std::uint8_t> states(size);
  readColumn<std::uint8_t>(size,
                           [&states](std::uint32_t index, std::uint8_t state) {
                             states[index] = checkByte(state, Computed);
                           });
  PropArray array(size, family);
  withTypeOf(family, [this, size, &states, &array](const auto &zero) {
    using T = std::decay_t<decltype(zero)>;
    for (std::uint32_t index = 0; index < size; ++index) {
      if (states[index] == Unset) {
        continue;
      }
      if constexpr (std::is_same_v<T, OwnedRDValue>) {
        array.setValue(index, readValue());
      } else {
        array.setValue(index, readNumber<T>());
      }
      array.setComputed(index, states[index] == Computed);
    }
  });
  if (array.numSet() == 0) {
    throwBadFormat("a property has no values");
  }
  return array;
}

void MolPickler::pickleMol(const RDMol &mol, std::string &res,
                           unsigned int propertyFlags) {
  res = RDMolWriter(mol, propertyFlags).write();
}

void MolPickler::pickleMol(const RDMol &mol, std::string &res) {
  pickleMol(mol, res, getDefaultPickleProperties());
}

void MolPickler::pickleMol(const RDMol &mol, std::ostream &ss,
                           unsigned int propertyFlags) {
  const std::string pickle = RDMolWriter(mol, propertyFlags).write();
  if (!ss.write(pickle.data(), static_cast<std::streamsize>(pickle.size()))) {
    throw MolPicklerException("failed to write the pickle to the stream");
  }
}

void MolPickler::pickleMol(const RDMol &mol, std::ostream &ss) {
  pickleMol(mol, ss, getDefaultPickleProperties());
}

void MolPickler::molFromPickle(std::istream &ss, RDMol &mol,
                               unsigned int propertyFlags) {
  try {
    std::int32_t id;
    streamRead(ss, id);
    if (id == endianId) {
      throw MolPicklerException(
          "the pickle holds an ROMol; read it into an ROMol, which toRDMol "
          "converts");
    }
    if (id != rdmolId) {
      throwBadFormat("not a molecule's pickle");
    }
    std::uint8_t format;
    streamRead(ss, format);
    std::int32_t version;
    streamRead(ss, version);
    if (format > formatVersion || version > RDMolWriter::sharedVersion()) {
      throw MolPicklerException(
          "the pickle was written by a later version of the RDKit");
    }
    if (format == 0) {
      throwBadFormat("the version is missing");
    }
    std::uint64_t size;
    streamRead(ss, size);
    std::string payload = streamReadBytes(ss, size);
    mol = RDMolReader(payload, version, propertyFlags).read();
  } catch (const MolPicklerException &) {
    throw;
  } catch (const std::exception &e) {
    throwBadFormat(e.what());
  }
}

void MolPickler::molFromPickle(const std::string &pickle, RDMol &mol,
                               unsigned int propertyFlags) {
  std::istringstream ss(pickle, std::ios_base::binary);
  molFromPickle(ss, mol, propertyFlags);
}

}  // namespace RDKit
