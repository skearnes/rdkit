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
  \c m should be the v2 module of the same name, and \c types the enums,
  parameter classes, results, and exceptions that its functions take, return,
  and raise, and the functions that set their defaults.
*/
inline void addV1Types(nanobind::module_ &m, const char *v1Module,
                       std::initializer_list<const char *> types) {
  const auto v1 = nanobind::module_::import_(v1Module);
  for (const char *type : types) {
    m.attr(type) = v1.attr(type);
  }
}

}  // namespace RDKit::python

#endif
