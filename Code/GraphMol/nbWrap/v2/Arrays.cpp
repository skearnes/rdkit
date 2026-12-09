//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/tuple.h>

#include <GraphMol/V2/RDMol.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

#include "Arrays.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

// The views below point into the RDMol and are owned by the Python v2.Mol, so
// they stay valid for the molecule's life only because no binding adds or
// removes atoms, bonds, or conformers in place, and none writes the arrays
// they cover; the functions that add or remove atoms, such as RemoveHs, return
// a new molecule. That is also why a view needs no lock once it is made.

namespace RDKit::v2::python {
namespace {

template <class T, size_t N>
using View = nb::ndarray<nb::numpy, const T, nb::ndim<N>>;

template <class T, size_t N>
using Array = nb::ndarray<nb::numpy, T, nb::ndim<N>>;

using IndexView = View<uint32_t, 1>;

//! Returns a numpy array that owns \c values, in the given shape.
template <class T, size_t N>
Array<T, N> newArray(std::vector<T> values, const std::array<size_t, N> &shape) {
  auto owned = std::make_unique<std::vector<T>>(std::move(values));
  T *data = owned->data();
  nb::capsule owner(owned.get(), [](void *p) noexcept {
    delete static_cast<std::vector<T> *>(p);
  });
  owned.release();
  return Array<T, N>(data, N, shape.data(), owner);
}

std::tuple<IndexView, IndexView, IndexView> getAdjacency(MolHolder &holder) {
  struct Adjacency {
    const uint32_t *starts;
    const uint32_t *neighbors;
    const uint32_t *bonds;
    size_t numStarts;
    size_t numEntries;
  };
  const auto adjacency = readMol(
      holder,
      [](const RDMol &mol) {
        return Adjacency{mol.getAtomBondStarts(), mol.getOtherAtomIndices(),
                         mol.getBondDataIndices(),
                         mol.getAtomBondStartsVector().size(),
                         mol.getOtherAtomIndicesVector().size()};
      },
      false);
  const nb::object owner = ownerOf(holder);
  const size_t numStarts[1] = {adjacency.numStarts};
  const size_t numEntries[1] = {adjacency.numEntries};
  return {IndexView(adjacency.starts, 1, numStarts, owner),
          IndexView(adjacency.neighbors, 1, numEntries, owner),
          IndexView(adjacency.bonds, 1, numEntries, owner)};
}

View<double, 2> getConformerPositions(MolHolder &holder, int32_t confId) {
  const auto [positions, numAtoms] = readMol(
      holder,
      [confId](const RDMol &mol) {
        return std::pair(mol.getConformerPositions(confId),
                         size_t(mol.getNumAtoms()));
      },
      false);
  const size_t shape[2] = {numAtoms, 3};
  return View<double, 2>(positions, 2, shape, ownerOf(holder));
}

View<double, 3> getAllConformerPositions(MolHolder &holder) {
  struct Block {
    const double *positions;
    size_t numConformers;
    size_t numAtoms;
    size_t atomCapacity;
  };
  const auto block = readMol(
      holder,
      [](const RDMol &mol) {
        // Throws ConformerException, as v1 does, when there are none.
        const double *positions = mol.getConformerPositions();
        return Block{positions, mol.getNumConformers(), mol.getNumAtoms(),
                     mol.getConformerAtomCapacity()};
      },
      false);
  const size_t shape[3] = {block.numConformers, block.numAtoms, 3};
  const int64_t strides[3] = {static_cast<int64_t>(3 * block.atomCapacity), 3,
                              1};
  return View<double, 3>(block.positions, 3, shape, ownerOf(holder), strides);
}

// The copies loop over every atom or bond, so they release the GIL while they
// read; the views above take constant time and keep it.

Array<uint8_t, 1> getAtomicNums(MolHolder &holder) {
  auto values = readMol(holder, [](const RDMol &mol) {
    std::vector<uint8_t> res;
    res.reserve(mol.getNumAtoms());
    for (const AtomData &atom : mol.getAtomDataVector()) {
      res.push_back(static_cast<uint8_t>(atom.getAtomicNum()));
    }
    return res;
  });
  const size_t size = values.size();
  return newArray<uint8_t, 1>(std::move(values), {size});
}

Array<int8_t, 1> getFormalCharges(MolHolder &holder) {
  auto values = readMol(holder, [](const RDMol &mol) {
    std::vector<int8_t> res;
    res.reserve(mol.getNumAtoms());
    for (const AtomData &atom : mol.getAtomDataVector()) {
      res.push_back(atom.getFormalCharge());
    }
    return res;
  });
  const size_t size = values.size();
  return newArray<int8_t, 1>(std::move(values), {size});
}

Array<uint32_t, 2> getBondAtomIndices(MolHolder &holder) {
  auto values = readMol(holder, [](const RDMol &mol) {
    std::vector<uint32_t> res;
    res.reserve(2 * size_t(mol.getNumBonds()));
    for (const BondData &bond : mol.getBondDataVector()) {
      res.push_back(bond.getBeginAtomIdx());
      res.push_back(bond.getEndAtomIdx());
    }
    return res;
  });
  const size_t numBonds = values.size() / 2;
  return newArray<uint32_t, 2>(std::move(values), {numBonds, 2});
}

Array<uint8_t, 1> getBondTypes(MolHolder &holder) {
  auto values = readMol(holder, [](const RDMol &mol) {
    std::vector<uint8_t> res;
    res.reserve(mol.getNumBonds());
    for (const BondData &bond : mol.getBondDataVector()) {
      res.push_back(static_cast<uint8_t>(bond.getBondType()));
    }
    return res;
  });
  const size_t size = values.size();
  return newArray<uint8_t, 1>(std::move(values), {size});
}

}  // namespace

void defineArrays(nb::class_<MolHolder> &mol) {
  mol.def("GetAdjacency", &getAdjacency,
          "Returns read-only views of the molecule's adjacency, as (starts, "
          "neighbors, bonds) uint32 arrays.\n\n"
          "Atom i's neighbors are neighbors[starts[i]:starts[i + 1]], joined "
          "to it by the bonds at the same positions in bonds. The views keep "
          "the molecule alive.")
      .def("GetConformerPositions", &getConformerPositions, "confId"_a = -1,
           "Returns a read-only (numAtoms, 3) view of a conformer's positions, "
           "which keeps the molecule alive. The default confId gives the "
           "first conformer. Raises Chem.ConformerException without one.")
      .def("GetAllConformerPositions", &getAllConformerPositions,
           "Returns a read-only (numConformers, numAtoms, 3) view of every "
           "conformer's positions, in the order GetConformerId gives, which "
           "keeps the molecule alive. Raises Chem.ConformerException without "
           "conformers.")
      .def(
          "GetConformerId",
          [](MolHolder &holder, uint32_t index) {
            return readMol(
                holder,
                [index](const RDMol &rdmol) {
                  return rdmol.getConformerId(index);
                },
                false);
          },
          "index"_a, "Returns the ID of the conformer at index.")
      .def("GetAtomicNums", &getAtomicNums,
           "Returns a new uint8 array of the atoms' atomic numbers.")
      .def("GetFormalCharges", &getFormalCharges,
           "Returns a new int8 array of the atoms' formal charges.")
      .def("GetBondAtomIndices", &getBondAtomIndices,
           "Returns a new (numBonds, 2) uint32 array of each bond's begin and "
           "end atom indices.")
      .def("GetBondTypes", &getBondTypes,
           "Returns a new uint8 array of the bonds' types, as the values of "
           "Chem.BondType.");
}

}  // namespace RDKit::v2::python
