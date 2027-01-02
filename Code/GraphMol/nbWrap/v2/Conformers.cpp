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
#include <nanobind/stl/vector.h>

#include <Geometry/point.h>
#include <GraphMol/RDMol.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "Arrays.h"
#include "Conformers.h"
#include "Handles.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using Position = std::array<double, 3>;

//! Returns a molecule whose only conformer has the positions given, three for
//! each of its atoms.
RDMol makeConformerMol(const std::vector<double> &positions, int32_t id,
                       bool is3D) {
  RDMol res;
  for (size_t i = 0; i < positions.size() / 3; ++i) {
    res.addAtom();
  }
  res.addConformer(positions.data(), id, is3D);
  return res;
}

//! Makes \c self the only conformer of a new v2 Mol.
void initConformer(ConformerHandle *self, RDMol &&mol) {
  new (self) ConformerHandle{makeOwner(std::move(mol)), 0, {}, true};
}

Array<double, 2> getPositions(ConformerHandle &conf) {
  return newPositionArray(readHandle(conf, &copyPositions));
}

Position getAtomPosition(ConformerHandle &conf, uint32_t aid) {
  return readHandle(conf, [aid](const RDMol &mol, uint32_t index) {
    URANGE_CHECK(aid, mol.getNumAtoms());
    const double *position =
        mol.getConformerPositionsByIndex(index) + 3 * size_t(aid);
    return Position{position[0], position[1], position[2]};
  });
}

void setPositions(ConformerHandle &conf,
                  const nb::ndarray<nb::numpy, const double, nb::shape<-1, -1>,
                                    nb::c_contig> &positions) {
  const size_t numRows = positions.shape(0);
  const size_t width = positions.shape(1);
  // A copy, since other threads can change the array while this one waits for
  // the molecule.
  const std::vector<double> values(positions.data(),
                                   positions.data() + numRows * width);
  writeHandle(conf, [&](RDMol &mol, uint32_t index) {
    if (numRows != mol.getNumAtoms()) {
      throw ValueErrorException(
          "Position array shape doesn't equal the number of atoms in the "
          "conformer");
    }
    if (width < 2 || width > 3) {
      throw ValueErrorException(
          "Position array point dimension must be 2 or 3 (2d or 3d)");
    }
    double *target = mol.getConformerPositionsByIndex(index);
    for (size_t row = 0; row < numRows; ++row) {
      const double *source = values.data() + row * width;
      target[3 * row] = source[0];
      target[3 * row + 1] = source[1];
      target[3 * row + 2] = width == 3 ? source[2] : 0.0;
    }
  });
}

void setAtomPosition(ConformerHandle &conf, uint32_t aid,
                     const Position &position) {
  if (aid == std::numeric_limits<uint32_t>::max()) {
    throw ValueErrorException("atom index overflow");
  }
  writeHandle(conf, [&, aid](RDMol &mol, uint32_t index) {
    while (conf.standalone && mol.getNumAtoms() <= aid) {
      mol.addAtom();
    }
    URANGE_CHECK(aid, mol.getNumAtoms());
    std::ranges::copy(
        position, mol.getConformerPositionsByIndex(index) + 3 * size_t(aid));
  });
}

void setAtomPositionFromSequence(ConformerHandle &conf, uint32_t aid,
                                 const nb::object &loc) {
  std::vector<double> coords;
  try {
    for (nb::handle item : loc) {
      coords.push_back(nb::cast<double>(item));
    }
  } catch (const nb::cast_error &) {
    throw ValueErrorException(
        "Could not convert position coordinates to doubles");
  }
  if (coords.size() != 3) {
    throw ValueErrorException("Atom position must have 3 coordinates");
  }
  setAtomPosition(conf, aid, {coords[0], coords[1], coords[2]});
}

const char *conformerDoc =
    R"DOC(A conformer of a v2 Mol, which it keeps alive.

Constructed from a number of atoms, or from another conformer, which is copied,
it belongs to a molecule of its own, for Mol.AddConformer to copy. Setting the
position of an atom that such a conformer does not have adds the atom. Using a
conformer raises RuntimeError once conformers have been removed from its
molecule, since that changes the indices of others.)DOC";

void defineConformer(nb::module_ &m) {
  nb::class_<ConformerHandle>(m, "Conformer", conformerDoc)
      .def(
          "__init__",
          [](ConformerHandle *self, uint32_t numAtoms) {
            initConformer(
                self, makeConformerMol(
                          std::vector<double>(3 * size_t(numAtoms)), 0, true));
          },
          "numAtoms"_a = 0,
          "Makes a 3D conformer with ID 0 and every atom at the origin.")
      .def(
          "__init__",
          [](ConformerHandle *self, ConformerHandle &other) {
            initConformer(
                self, readHandle(other, [](const RDMol &mol, uint32_t index) {
                  return makeConformerMol(
                      copyPositions(mol, index),
                      static_cast<int32_t>(mol.getConformerId(index)),
                      mol.is3DConformerByIndex(index));
                }));
          },
          "other"_a, "Copies a conformer.")
      .def("__eq__", &sameHandle<ConformerHandle>, nb::is_operator())
      .def("__hash__", &hashHandle<ConformerHandle>)
      .def(
          "GetOwningMol", [](ConformerHandle &conf) { return conf.owner; },
          "Returns the molecule the conformer belongs to.")
      .def(
          "GetNumAtoms",
          [](ConformerHandle &conf) {
            return readHandle(conf, [](const RDMol &mol, uint32_t) {
              return mol.getNumAtoms();
            });
          },
          "Returns the number of atoms in the conformer.")
      .def(
          "GetId",
          [](ConformerHandle &conf) {
            return readHandle(conf, [](const RDMol &mol, uint32_t index) {
              return mol.getConformerId(index);
            });
          },
          "Returns the conformer's ID.")
      .def(
          "SetId",
          [](ConformerHandle &conf, uint32_t id) {
            writeHandle(conf, [id](RDMol &mol, uint32_t index) {
              mol.setConformerId(index, id);
            });
          },
          "id"_a,
          "Sets the conformer's ID, which other conformers may have too.")
      .def(
          "Is3D",
          [](ConformerHandle &conf) {
            return readHandle(conf, [](const RDMol &mol, uint32_t index) {
              return mol.is3DConformerByIndex(index);
            });
          },
          "Returns whether the conformer is 3D.")
      .def(
          "Set3D",
          [](ConformerHandle &conf, bool v) {
            writeHandle(conf, [v](RDMol &mol, uint32_t index) {
              mol.setConformerIs3D(index, v);
            });
          },
          "v"_a, "Sets whether the conformer is 3D.")
      .def("GetPositions", &getPositions,
           "Returns a new (numAtoms, 3) array of the atoms' positions.")
      .def("SetPositions", &setPositions, "positions"_a,
           "Sets the atoms' positions from a (numAtoms, 3) array, or from a "
           "(numAtoms, 2) array and z coordinates of 0.")
      .def(
          "GetAtomPosition",
          [](ConformerHandle &conf, uint32_t aid) {
            const auto [x, y, z] = getAtomPosition(conf, aid);
            return RDGeom::Point3D(x, y, z);
          },
          "aid"_a, "Returns an atom's position.")
      .def("SetAtomPosition", &setAtomPositionFromSequence, "aid"_a, "loc"_a,
           "Sets an atom's position from a sequence of three coordinates.")
      .def(
          "SetAtomPosition",
          [](ConformerHandle &conf, uint32_t aid,
             const RDGeom::Point3D &position) {
            setAtomPosition(conf, aid, {position.x, position.y, position.z});
          },
          "atomId"_a, "position"_a, "Sets an atom's position.");
}

ConformerHandle getConformer(MolHolder &self, int32_t id) {
  const auto [index, removals] = readMol(
      self,
      [&self, id](const RDMol &mol) {
        return std::pair(mol.findConformerIndex(id), self.removals);
      },
      false);
  return {ownerOf(self), index, removals};
}

std::vector<ConformerHandle> getConformers(MolHolder &self) {
  const auto [numConformers, removals] = readMol(
      self,
      [&self](const RDMol &mol) {
        return std::pair(mol.getNumConformers(), self.removals);
      },
      false);
  std::vector<ConformerHandle> res;
  res.reserve(numConformers);
  for (uint32_t index = 0; index < numConformers; ++index) {
    res.push_back({ownerOf(self), index, removals});
  }
  return res;
}

uint32_t addConformer(MolHolder &self, ConformerHandle &conf, bool assignId) {
  return writeFromHandle(
      self, conf, [assignId](RDMol &mol, const RDMol &source, uint32_t index) {
        PRECONDITION(source.getNumAtoms() == mol.getNumAtoms(),
                     "Number of atom mismatch");
        // A copy, since the source may be the molecule itself, whose positions
        // move as it grows.
        const auto positions = copyPositions(source, index);
        const int32_t id =
            assignId ? -1 : static_cast<int32_t>(source.getConformerId(index));
        return mol.addConformer(positions.data(), id,
                                source.is3DConformerByIndex(index));
      });
}

}  // namespace

void defineConformers(nb::module_ &m, nb::class_<MolHolder> &mol) {
  defineConformer(m);
  mol.def("GetConformer", &getConformer, "id"_a = -1,
          "Returns the first conformer with an ID, or the first of all for a "
          "negative one. Raises ConformerException without one.")
      .def("GetConformers", &getConformers,
           "Returns the molecule's conformers.")
      .def("AddConformer", &addConformer, "conf"_a, "assignId"_a = false,
           "Adds a copy of a conformer and returns its ID. With assignId the "
           "ID is one more than the highest so far, and otherwise the "
           "conformer's own, which others may have too.")
      .def(
          "RemoveConformer",
          [](MolHolder &self, uint32_t id) {
            writeMol(
                self, [id](RDMol &rdmol) { rdmol.removeConformer(id); }, false);
          },
          "id"_a,
          "Removes the first conformer with an ID, if there is one. The "
          "conformers obtained from the molecule before then raise "
          "RuntimeError when used.")
      .def(
          "RemoveAllConformers",
          [](MolHolder &self) {
            writeMol(
                self, [](RDMol &rdmol) { rdmol.clearConformers(); }, false);
          },
          "Removes the molecule's conformers.");
}

}  // namespace RDKit::python
