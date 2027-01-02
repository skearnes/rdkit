//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_PYTHON_TEXT_H
#define RD_V2_PYTHON_TEXT_H

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>

#include <string>
#include <variant>

namespace RDKit::python {

//! An argument that holds text to parse, as a str or bytes.
using Text = std::variant<std::string, nanobind::bytes>;

//! Returns the text's characters, those of a str in UTF-8.
inline std::string toString(const Text &text) {
  if (const auto *str = std::get_if<std::string>(&text)) {
    return *str;
  }
  const auto &bytes = std::get<nanobind::bytes>(text);
  return {bytes.c_str(), bytes.size()};
}

}  // namespace RDKit::python

#endif
