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
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "MolHolder.h"

namespace RDKit::python {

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

//! Returns an (atoms, 3) numpy array that owns \c positions.
inline Array<double, 2> newPositionArray(std::vector<double> positions) {
  const std::size_t numAtoms = positions.size() / 3;
  return newArray<double, 2>(std::move(positions), {numAtoms, 3});
}

//! Returns a copy of the positions of the conformer at the given index.
inline std::vector<double> copyPositions(const RDMol &mol,
                                         std::uint32_t index) {
  const double *begin = mol.getConformerPositionsByIndex(index);
  return {begin, begin + 3 * std::size_t(mol.getNumAtoms())};
}

//! Adds the Mol methods that return numpy arrays.
void defineArrays(nanobind::class_<MolHolder> &mol);

}  // namespace RDKit::python

#endif
