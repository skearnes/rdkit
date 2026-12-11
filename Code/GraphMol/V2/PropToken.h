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
/*! \file PropToken.h

  \brief Defines PropToken, a property name with a precomputed hash

  RDMol keys its properties by PropToken rather than by string.
*/
#include <RDGeneral/export.h>
#ifndef RD_PROPTOKEN_H
#define RD_PROPTOKEN_H

#include <RDGeneral/types.h>

#include <cstdint>
#include <cstring>
#include <memory>
#include <string>
#include <string_view>

namespace RDKit::v2 {

class PropToken {
  struct PropTokenImpl {
    uint64_t hash;
    std::string text;
    PropTokenImpl(uint64_t initHash, std::string initText)
        : hash(initHash), text(std::move(initText)) {}
    PropTokenImpl(uint64_t initHash, const std::string_view &initText)
        : hash(initHash), text(initText) {}
  };
  std::shared_ptr<PropTokenImpl> impl;

 public:
  static uint64_t computeHash(const char *text) {
    size_t length = strlen(text);
    uint64_t hash = 0;
    while (length >= 8) {
      // Copy the bytes: text need not be 8-byte aligned.
      uint64_t v;
      std::memcpy(&v, text, sizeof(v));
      // The large magic number is the golden ratio minus 1, times 2^64,
      // which is good for a simple low discrepancy sequence.
      // 12345 is arbitrary.
      hash = 12345 * hash + v + 0x9E3779B97F4A7C15;
      length -= 8;
      text += 8;
    }
    if (length != 0) {
      uint64_t v = 0;
      for (size_t i = 0; i < length; ++i) {
        v |= uint64_t(uint8_t(*text)) << (i * 8);
        ++text;
      }
      hash = 12345 * hash + v + 0x9E3779B97F4A7C15;
    }
    return hash;
  }

  constexpr PropToken() = default;
  explicit PropToken(const char *text)
      : impl(std::make_shared<PropTokenImpl>(computeHash(text),
                                             std::string(text))) {}
  explicit PropToken(const std::string &text)
      : impl(std::make_shared<PropTokenImpl>(computeHash(text.c_str()), text)) {}
  explicit PropToken(const std::string_view &text)
      : impl(nullptr) {
    std::string textString(text);
    auto hash = computeHash(textString.c_str());
    impl.reset(new PropTokenImpl(hash, std::move(textString)));
  }
  PropToken(const PropToken &) = default;
  PropToken(PropToken &&) = default;
  PropToken &operator=(const PropToken &) = default;
  PropToken &operator=(PropToken &&) = default;
  ~PropToken() = default;
  bool operator==(const PropToken &other)
          const {
    const PropTokenImpl *p0 = impl.get();
    const PropTokenImpl *p1 = other.impl.get();
    if (p0 == p1) {
      return true;
    }
    if (p0 == nullptr || p1 == nullptr) {
      return false;
    }
    if (p0->hash != p1->hash) {
      return false;
    }
    // For common tokens, this case should be relatively uncommon
    return (p0->text == p1->text);
  }
  bool operator!=(const PropToken &other) const {
    return !(*this == other);
  }
  bool operator==(const std::string &other) const {
    return impl != nullptr && impl->text == other;
  }
  bool operator!=(const std::string &other) const {
    return !(*this == other);
  }
  bool operator==(const char *other) const {
    return impl != nullptr && impl->text == other;
  }
  bool operator!=(const char *other) const {
    return !(*this == other);
  }
  //! The token's text, empty for a null token
  operator std::string_view() const {
    return impl == nullptr ? std::string_view() : std::string_view(impl->text);
  }
  const std::string &getString() const {
    return impl->text;
  }
  const char *getText() const {
    return impl->text.c_str();
  }
  bool isNull() const { return impl.get() == nullptr; }
  explicit operator bool() const { return impl.get() != nullptr; }
  bool operator!() const { return impl.get() == nullptr; }
};


namespace common_properties {
// Property names stay reachable as v2::common_properties::<name>.
using namespace RDKit::common_properties;

RDKIT_GRAPHMOLV2_EXPORT extern const PropToken _chiralPermutationToken;  // uint
RDKIT_GRAPHMOLV2_EXPORT extern const PropToken
    _MolFileBondEndPtsToken;  // string
RDKIT_GRAPHMOLV2_EXPORT extern const PropToken
    _MolFileBondAttachToken;  // string
RDKIT_GRAPHMOLV2_EXPORT extern const PropToken molAtomMapNumberToken;  // int
RDKIT_GRAPHMOLV2_EXPORT extern const PropToken _CIPCodeToken;  // string
RDKIT_GRAPHMOLV2_EXPORT extern const PropToken _CIPComputedToken;  // bool
}  // namespace common_properties

}  // namespace RDKit::v2

#endif
