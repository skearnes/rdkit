//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file V1Types.h

  \brief How a v2 module exports the v1 types that it shares.
*/
#ifndef RD_V2_PYTHON_V1TYPES_H
#define RD_V2_PYTHON_V1TYPES_H

#include <nanobind/nanobind.h>

#include <initializer_list>

namespace RDKit::python {

//! Imports a v1 module, which registers its types, and adds the ones named to
//! \c m, so that code that uses v2 can get them without importing v1.
/*!
  With an enum come the values that v1's module also exports by themselves, such
  as SANITIZE_ALL. \c m should be the v2 module of the same name, and \c types
  the enums, parameter classes, results, and exceptions that its functions take,
  return, and raise, and the functions that set their defaults.
*/
inline void addV1Types(nanobind::module_ &m, const char *v1Module,
                       std::initializer_list<const char *> types) {
  const auto v1 = nanobind::module_::import_(v1Module);
  for (const char *name : types) {
    const nanobind::object type = v1.attr(name);
    m.attr(name) = type;
    // Only enums have __members__.
    const nanobind::object members =
        nanobind::getattr(type, "__members__", nanobind::none());
    if (members.is_none()) {
      continue;
    }
    for (nanobind::handle member : members) {
      const nanobind::object value = members[member];
      if (nanobind::getattr(v1, member, nanobind::none()).is(value)) {
        nanobind::setattr(m, member, value);
      }
    }
  }
}

}  // namespace RDKit::python

#endif
