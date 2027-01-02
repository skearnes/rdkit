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

#include <GraphMol/MolTransforms/MolTransforms.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConformer.h>
#include <Geometry/Transform3D.h>
#include <Geometry/point.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include "Arrays.h"
#include "Handles.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using ConstConformer = RDMolConformer<const RDMol>;
using MutableConformer = RDMolConformer<RDMol>;

//! Calls \c measure with the conformer as readHandle does.
template <class F>
auto readConformer(ConformerHandle &conf, F &&measure) {
  return readHandle(conf, [&](const RDMol &mol, uint32_t index) {
    return measure(ConstConformer::byIndex(mol, index));
  });
}

//! Calls \c change with the conformer as writeHandle does.
template <class F>
void writeConformer(ConformerHandle &conf, F &&change) {
  writeHandle(conf, [&](RDMol &mol, uint32_t index) {
    change(MutableConformer::byIndex(mol, index));
  });
}

std::optional<std::vector<double>> toWeights(const nb::object &weights) {
  if (weights.is_none()) {
    return std::nullopt;
  }
  std::vector<double> res;
  for (nb::handle weight : weights) {
    res.push_back(nb::cast<double>(weight));
  }
  return res;
}

template <class T>
const T *pointerTo(const std::optional<T> &value) {
  return value ? &*value : nullptr;
}

RDGeom::Point3D computeCentroid(ConformerHandle &conf, bool ignoreHs,
                                const nb::object &weights) {
  const auto values = toWeights(weights);
  return readConformer(conf, [&](const auto &conformer) {
    return MolTransforms::computeCentroid(conformer, ignoreHs,
                                          pointerTo(values));
  });
}

Array<double, 2> computeCanonicalTransform(ConformerHandle &conf,
                                           const RDGeom::Point3D *center,
                                           bool normalizeCovar, bool ignoreHs) {
  // a copy, since other threads can change the point
  const auto origin = center ? std::optional(*center) : std::nullopt;
  const auto trans = readConformer(conf, [&](const auto &conformer) {
    return MolTransforms::computeCanonicalTransform(
        conformer, pointerTo(origin), normalizeCovar, ignoreHs);
  });
  return newArray<double, 2>(
      {trans->getData(), trans->getData() + trans->getDataSize()}, {4, 4});
}

#ifdef RDK_HAS_EIGEN3
using ComputeAxes = bool (*)(const ConstConformer &, Eigen::Matrix3d &,
                             Eigen::Vector3d &, bool,
                             const std::vector<double> *);

template <ComputeAxes compute>
nb::tuple computePrincipalAxes(ConformerHandle &conf, bool ignoreHs,
                               const nb::object &weights) {
  const auto values = toWeights(weights);
  Eigen::Matrix3d axes;
  Eigen::Vector3d moments;
  const bool succeeded = readConformer(conf, [&](const auto &conformer) {
    if (values && values->size() != conformer.getNumAtoms()) {
      throw ValueErrorException(
          "The Python container must have length equal to conf.GetNumAtoms()");
    }
    return compute(conformer, axes, moments, ignoreHs, pointerTo(values));
  });
  if (!succeeded) {
    return nb::make_tuple(nb::none(), nb::none());
  }
  std::vector<double> rows;
  for (int row = 0; row < 3; ++row) {
    for (int column = 0; column < 3; ++column) {
      rows.push_back(axes(row, column));
    }
  }
  return nb::make_tuple(
      newArray<double, 2>(std::move(rows), {3, 3}),
      newArray<double, 1>({moments(0), moments(1), moments(2)}, {3}));
}
#endif

void transformConformer(
    ConformerHandle &conf,
    const nb::ndarray<nb::numpy, const double, nb::shape<4, 4>, nb::c_contig>
        &trans) {
  // a copy, since other threads can change the array
  RDGeom::Transform3D transform;
  std::copy_n(trans.data(), trans.size(), transform.getData());
  writeConformer(conf, [&](const auto &conformer) {
    MolTransforms::transformConformer(conformer, transform);
  });
}

void canonicalizeConformer(ConformerHandle &conf, const RDGeom::Point3D *center,
                           bool normalizeCovar, bool ignoreHs) {
  const auto origin = center ? std::optional(*center) : std::nullopt;
  writeConformer(conf, [&](const auto &conformer) {
    MolTransforms::canonicalizeConformer(conformer, pointerTo(origin),
                                         normalizeCovar, ignoreHs);
  });
}

void canonicalizeMol(MolHolder &holder, bool normalizeCovar, bool ignoreHs) {
  writeMol(holder, [&](RDMol &mol) {
    MolTransforms::canonicalizeMol(mol, normalizeCovar, ignoreHs);
  });
}

//! A binding of one of MolTransforms' functions that measure a conformer.
template <class... Args>
auto measureWith(double (*measure)(const ConstConformer &, Args...)) {
  return [measure](ConformerHandle &conf, Args... args) {
    return readConformer(conf, [&](const ConstConformer &conformer) {
      return measure(conformer, args...);
    });
  };
}

//! A binding of one of MolTransforms' functions that change a conformer.
template <class... Args>
auto changeWith(void (*change)(const MutableConformer &, Args...)) {
  return [change](ConformerHandle &conf, Args... args) {
    writeConformer(conf, [&](const MutableConformer &conformer) {
      change(conformer, args...);
    });
  };
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdMolTransforms, m) {
  using namespace RDKit::python;
  m.doc() =
      "Measures and moves the conformers of RDKit v2's molecules, with v1's "
      "Python names.";
  // registers v2's Mol and Conformer
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  // registers Point3D
  nb::module_::import_("rdkit.Geometry");

  m.def("ComputeCentroid", &computeCentroid, "conf"_a, "ignoreHs"_a = true,
        "weights"_a = nb::none(),
        R"DOC(Returns the mean position of a conformer's atoms.

Args:
    conf: the conformer.
    ignoreHs: leave hydrogens out.
    weights: a weight for each atom, which otherwise count the same.)DOC");

  m.def(
      "ComputeCanonicalTransform", &computeCanonicalTransform, "conf"_a,
      "center"_a = nb::none(), "normalizeCovar"_a = false, "ignoreHs"_a = true,
      R"DOC(Returns the transform that aligns a conformer's principal axes with x, y, and z.

The transform is a 4x4 array for TransformConformer, and the conformer stays
where it is.

Args:
    conf: the conformer.
    center: the Point3D that the axes go through, or None for the centroid.
    normalizeCovar: divide the covariance matrix by the number of atoms.
    ignoreHs: leave hydrogens out.)DOC");

#ifdef RDK_HAS_EIGEN3
  m.def(
      "ComputePrincipalAxesAndMoments",
      &computePrincipalAxes<&MolTransforms::computePrincipalAxesAndMoments>,
      "conf"_a, "ignoreHs"_a = true, "weights"_a = nb::none(),
      R"DOC(Returns the principal axes and moments of a conformer's inertia tensor.

They are a 3x3 array and an array of 3, or two Nones if the computation fails.
Each call computes them, since a v2 Mol does not store them.

Args:
    conf: the conformer.
    ignoreHs: leave hydrogens out.
    weights: a weight for each atom, which otherwise count the same.

Raises:
    ValueError: if the number of weights is not that of the atoms.)DOC");

  m.def("ComputePrincipalAxesAndMomentsFromGyrationMatrix",
        &computePrincipalAxes<
            &MolTransforms::computePrincipalAxesAndMomentsFromGyrationMatrix>,
        "conf"_a, "ignoreHs"_a = true, "weights"_a = nb::none(),
        "Returns the principal axes and moments of a conformer's gyration "
        "matrix, as ComputePrincipalAxesAndMoments does those of the inertia "
        "tensor.");
#endif

  m.def("TransformConformer", &transformConformer, "conf"_a, "trans"_a,
        "Applies a transform, which is a 4x4 array, to a conformer's "
        "positions.");

  m.def("CanonicalizeConformer", &canonicalizeConformer, "conf"_a,
        "center"_a = nb::none(), "normalizeCovar"_a = false,
        "ignoreHs"_a = true,
        "Applies the transform that ComputeCanonicalTransform returns to a "
        "conformer.");

  m.def("CanonicalizeMol", &canonicalizeMol, "mol"_a,
        "normalizeCovar"_a = false, "ignoreHs"_a = true,
        "Calls CanonicalizeConformer with each of a v2 Mol's conformers. Other "
        "Python threads run while it works.");

  m.def("GetBondLength", measureWith(&MolTransforms::getBondLength), "conf"_a,
        "iAtomId"_a, "jAtomId"_a,
        "Returns the distance between two atoms, which need no bond.");
  m.def("SetBondLength", changeWith(&MolTransforms::setBondLength), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "value"_a,
        R"DOC(Sets the length of the bond between atoms i and j.

Moves atom j and the atoms behind it.

Raises:
    ValueError: if the atoms have no bond, it is in a ring, or they are at the
        same place.)DOC");

  m.def("GetAngleRad", measureWith(&MolTransforms::getAngleRad), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a,
        "Returns the angle at atom j between atoms i and k, in radians. Raises "
        "ValueError if j is at the same place as another.");
  m.def("GetAngleDeg", measureWith(&MolTransforms::getAngleDeg), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a,
        "Returns GetAngleRad's angle in degrees.");
  m.def("SetAngleRad", changeWith(&MolTransforms::setAngleRad), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a, "value"_a,
        R"DOC(Sets the angle at atom j between atoms i and k, in radians.

Moves atom k and the atoms behind it.

Raises:
    ValueError: if i and j or j and k have no bond, both bonds are in rings, or
        j is at the same place as another.)DOC");
  m.def("SetAngleDeg", changeWith(&MolTransforms::setAngleDeg), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a, "value"_a,
        "Sets SetAngleRad's angle in degrees.");

  m.def(
      "GetDihedralRad", measureWith(&MolTransforms::getDihedralRad), "conf"_a,
      "iAtomId"_a, "jAtomId"_a, "kAtomId"_a, "lAtomId"_a,
      "Returns the dihedral angle of atoms i, j, k, and l, in radians. Raises "
      "ValueError if one is at the same place as the next.");
  m.def("GetDihedralDeg", measureWith(&MolTransforms::getDihedralDeg), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a, "lAtomId"_a,
        "Returns GetDihedralRad's angle in degrees.");
  m.def("SetDihedralRad", changeWith(&MolTransforms::setDihedralRad), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a, "lAtomId"_a, "value"_a,
        R"DOC(Sets the dihedral angle of atoms i, j, k, and l, in radians.

Moves the atoms on k's side of the bond between j and k.

Raises:
    ValueError: if j and k have no bond, it is in a ring, or an atom is at the
        same place as the next.)DOC");
  m.def("SetDihedralDeg", changeWith(&MolTransforms::setDihedralDeg), "conf"_a,
        "iAtomId"_a, "jAtomId"_a, "kAtomId"_a, "lAtomId"_a, "value"_a,
        "Sets SetDihedralRad's angle in degrees.");
}
