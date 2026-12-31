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

#include <cstddef>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

#include "Arrays.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

// Every array is a copy, since adding or removing an atom or bond can move the
// molecule's storage.

namespace RDKit::v2::python {
namespace {

using IndexArray = Array<uint32_t, 1>;

IndexArray newIndexArray(std::vector<uint32_t> &&values) {
  const size_t size = values.size();
  return newArray<uint32_t, 1>(std::move(values), {size});
}

std::tuple<IndexArray, IndexArray, IndexArray> getAdjacency(MolHolder &holder) {
  auto [starts, neighbors, bonds] = readMol(holder, [](const RDMol &mol) {
    return std::tuple(mol.getAtomBondStartsVector(),
                      mol.getOtherAtomIndicesVector(),
                      mol.getBondDataIndicesVector());
  });
  return {newIndexArray(std::move(starts)), newIndexArray(std::move(neighbors)),
          newIndexArray(std::move(bonds))};
}

Array<double, 2> getConformerPositions(MolHolder &holder, int32_t confId) {
  auto positions = readMol(holder, [confId](const RDMol &mol) {
    const double *begin = mol.getConformerPositions(confId);
    return std::vector<double>(begin, begin + 3 * size_t(mol.getNumAtoms()));
  });
  const size_t numAtoms = positions.size() / 3;
  return newArray<double, 2>(std::move(positions), {numAtoms, 3});
}

Array<double, 3> getAllConformerPositions(MolHolder &holder) {
  auto [positions, numConformers, numAtoms] =
      readMol(holder, [](const RDMol &mol) {
        // Throws ConformerException, as v1 does, when there are none.
        const double *begin = mol.getConformerPositions();
        const size_t rowSize = 3 * size_t(mol.getNumAtoms());
        const size_t stride = 3 * mol.getConformerAtomCapacity();
        const size_t numRows = mol.getNumConformers();
        std::vector<double> res;
        res.reserve(numRows * rowSize);
        for (size_t row = 0; row < numRows; ++row, begin += stride) {
          res.insert(res.end(), begin, begin + rowSize);
        }
        return std::tuple(std::move(res), numRows, size_t(mol.getNumAtoms()));
      });
  return newArray<double, 3>(std::move(positions),
                             {numConformers, numAtoms, 3});
}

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
          "Returns the molecule's adjacency as new (starts, neighbors, bonds) "
          "uint32 arrays.\n\n"
          "Atom i's neighbors are neighbors[starts[i]:starts[i + 1]], joined "
          "to it by the bonds at the same positions in bonds.")
      .def("GetConformerPositions", &getConformerPositions, "confId"_a = -1,
           "Returns a new (numAtoms, 3) array of a conformer's positions. The "
           "default confId gives the first conformer. Raises "
           "Chem.ConformerException without one.")
      .def("GetAllConformerPositions", &getAllConformerPositions,
           "Returns a new (numConformers, numAtoms, 3) array of every "
           "conformer's positions, in the order GetConformerId gives. Raises "
           "Chem.ConformerException without conformers.")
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
