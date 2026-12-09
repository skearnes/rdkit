//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_PYTHON_ARRAYS_H
#define RD_V2_PYTHON_ARRAYS_H

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <array>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include "MolHolder.h"

namespace RDKit::v2::python {

//! A numpy array of \c N dimensions.
template <class T, std::size_t N>
using Array = nanobind::ndarray<nanobind::numpy, T, nanobind::ndim<N>>;

//! Returns a numpy array that owns \c values, in the given shape.
template <class T, std::size_t N>
Array<T, N> newArray(std::vector<T> values,
                     const std::array<std::size_t, N> &shape) {
  auto owned = std::make_unique<std::vector<T>>(std::move(values));
  T *data = owned->data();
  nanobind::capsule owner(owned.get(), [](void *p) noexcept {
    delete static_cast<std::vector<T> *>(p);
  });
  owned.release();
  return Array<T, N>(data, N, shape.data(), owner);
}

//! Adds the Mol methods that return numpy arrays.
void defineArrays(nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::v2::python

#endif
