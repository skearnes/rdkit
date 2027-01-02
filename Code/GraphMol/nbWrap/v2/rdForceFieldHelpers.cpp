//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/stl/vector.h>

#include <ForceField/AngleConstraint.h>
#include <ForceField/DistanceConstraint.h>
#include <ForceField/ForceField.h>
#include <ForceField/PositionConstraint.h>
#include <ForceField/TorsionConstraint.h>
#include <ForceField/UFF/Params.h>
#include <Geometry/point.h>
#include <GraphMol/ForceFieldHelpers/FFConvenience.h>
#include <GraphMol/ForceFieldHelpers/UFF/AtomTyper.h>
#include <GraphMol/ForceFieldHelpers/UFF/Builder.h>
#include <GraphMol/ForceFieldHelpers/UFF/UFF.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/Trajectory/Snapshot.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "MolForceField.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

nb::tuple toTuple(const std::vector<double> &values) {
  nb::list res;
  for (const auto value : values) {
    res.append(value);
  }
  return nb::tuple(res);
}

//! Calls \c compute with the field and the coordinates in \c pos, or a null
//! pointer without any.
template <class F>
auto computeAt(MolForceField &self, const nb::object &pos, F &&compute) {
  std::optional<std::vector<double>> coordinates;
  if (!pos.is_none()) {
    coordinates.emplace();
    for (nb::handle value : pos) {
      coordinates->push_back(nb::cast<double>(value));
    }
  }
  return self.read([&](ForceFields::ForceField &field) {
    if (coordinates &&
        coordinates->size() != field.dimension() * field.numPoints()) {
      throw ValueErrorException(
          "The Python container must have length equal to Dimension() * "
          "NumPoints()");
    }
    return compute(field, coordinates ? coordinates->data() : nullptr);
  });
}

double calcEnergy(MolForceField &self, const nb::object &pos) {
  return computeAt(
      self, pos, [](ForceFields::ForceField &field, double *coordinates) {
        return coordinates ? field.calcEnergy(coordinates) : field.calcEnergy();
      });
}

nb::tuple calcGrad(MolForceField &self, const nb::object &pos) {
  return toTuple(computeAt(
      self, pos, [](ForceFields::ForceField &field, double *coordinates) {
        std::vector<double> res(field.dimension() * field.numPoints());
        if (coordinates) {
          field.calcGrad(coordinates, res.data());
        } else {
          field.calcGrad(res.data());
        }
        return res;
      }));
}

nb::tuple positions(MolForceField &self) {
  return toTuple(self.read([](const ForceFields::ForceField &field) {
    std::vector<double> res;
    for (const auto *point : field.positions()) {
      res.insert(res.end(), {(*point)[0], (*point)[1], (*point)[2]});
    }
    return res;
  }));
}

nb::tuple minimizeTrajectory(MolForceField &self, unsigned int snapshotFreq,
                             unsigned int maxIts, double forceTol,
                             double energyTol) {
  SnapshotVect snapshots;
  const int needsMore = self.move([&](ForceFields::ForceField &field) {
    return field.minimize(snapshotFreq, &snapshots, maxIts, forceTol,
                          energyTol);
  });
  nb::list items;
  for (const auto &snapshot : snapshots) {
    items.append(nb::cast(snapshot, nb::rv_policy::copy));
  }
  return nb::make_tuple(needsMore, items);
}

//! Adds a contribution, whose constructor takes the field and the arguments.
template <class Contrib, class... Args>
void addContrib(MolForceField &self, Args... args) {
  self.read([&](ForceFields::ForceField &field) {
    field.contribs().push_back(std::make_unique<Contrib>(&field, args...));
  });
}

//! Binds a function that adds a constraint under both of v1's names for it.
template <class Function, class... Extra>
void defineConstraint(nb::class_<MolForceField> &cls, const std::string &name,
                      Function add, const Extra &...extra) {
  for (const std::string field : {"UFF", "MMFF"}) {
    cls.def((field + name).c_str(), add, extra...);
  }
}

void defineForceField(nb::module_ &m) {
  using ForceFields::AngleConstraintContrib;
  using ForceFields::DistanceConstraintContrib;
  using ForceFields::PositionConstraintContrib;
  using ForceFields::TorsionConstraintContrib;

  nb::class_<MolForceField> cls(m, "ForceField",
                                R"DOC(A force field for a conformer of a v2 Mol.

It is always where the conformer is, and minimizing the energy moves the
conformer. It keeps the molecule alive.

Its methods raise RuntimeError once the molecule has gained or lost atoms, or
lost conformers.)DOC");
  cls.def(
         "CalcEnergy", &calcEnergy, "pos"_a = nb::none(),
         "Returns the energy, in kcal/mol. pos is a list of coordinates to use "
         "in place of the conformer's, with three values for each point.")
      .def("CalcGrad", &calcGrad, "pos"_a = nb::none(),
           "Returns the gradient of the energy, a tuple with three values for "
           "each point. pos is as for CalcEnergy.")
      .def("Positions", &positions,
           "Returns the coordinates of the points, a tuple with three values "
           "for each.")
      .def(
          "Dimension",
          [](MolForceField &self) {
            return self.read(
                [](const auto &field) { return field.dimension(); });
          },
          "Returns the number of coordinates of a point.")
      .def(
          "NumPoints",
          [](MolForceField &self) {
            return self.read(
                [](const auto &field) { return field.numPoints(); });
          },
          "Returns the number of points: the atoms, and then the extra points.")
      .def(
          "Minimize",
          [](MolForceField &self, unsigned int maxIts, double forceTol,
             double energyTol) {
            return self.move([&](auto &field) {
              return field.minimize(maxIts, forceTol, energyTol);
            });
          },
          "maxIts"_a = 200, "forceTol"_a = 1e-4, "energyTol"_a = 1e-6,
          "Minimizes the energy, which moves the conformer. Returns 0 if it "
          "converged, and 1 if it needs more than maxIts iterations.")
      .def(
          "MinimizeTrajectory", &minimizeTrajectory, "snapshotFreq"_a,
          "maxIts"_a = 200, "forceTol"_a = 1e-4, "energyTol"_a = 1e-6,
          "Minimizes the energy as Minimize does. Returns what it returns, and "
          "a list with a Snapshot of every snapshotFreq-th iteration.")
      .def(
          "Initialize",
          [](MolForceField &self) {
            self.read([](auto &field) { field.initialize(); });
          },
          "Has no effect, since every call starts from the conformer's "
          "positions. v1 needs it once they or the extra points change.")
      .def(
          "AddFixedPoint",
          [](MolForceField &self, unsigned int idx) {
            self.read([&](auto &field) {
              URANGE_CHECK(idx, field.positions().size());
              field.fixedPoints().push_back(idx);
            });
          },
          "idx"_a, "Keeps a point where it is when the energy is minimized.")
      .def(
          "AddExtraPoint",
          [](MolForceField &self, double x, double y, double z, bool fixed) {
            return self.addExtraPoint({x, y, z}, fixed);
          },
          "x"_a, "y"_a, "z"_a, "fixed"_a = true,
          R"DOC(Adds a point that is not an atom, for constraints to refer to.

As in v1, it returns the number of points, which is one more than the new
point's index.)DOC")
      .def(
          "GetExtraPointPos",
          [](MolForceField &self, unsigned int idx) {
            const auto point = self.getExtraPoint(idx);
            return nb::make_tuple(point.x, point.y, point.z);
          },
          "idx"_a,
          "Returns the coordinates of an extra point. idx counts the extra "
          "points alone.")
      .def("AddDistanceConstraint",
           &addContrib<DistanceConstraintContrib, unsigned int, unsigned int,
                       double, double, double>,
           "idx1"_a, "idx2"_a, "minLen"_a, "maxLen"_a, "forceConstant"_a,
           "Deprecated. UFFAddDistanceConstraint with relative=False does the "
           "same.");
  defineConstraint(
      cls, "AddDistanceConstraint",
      &addContrib<DistanceConstraintContrib, unsigned int, unsigned int, bool,
                  double, double, double>,
      "idx1"_a, "idx2"_a, "relative"_a, "minLen"_a, "maxLen"_a,
      "forceConstant"_a,
      "Adds energy when the distance of two points is not between minLen and "
      "maxLen. With relative, they are added to the distance that the points "
      "have here.");
  defineConstraint(
      cls, "AddAngleConstraint",
      &addContrib<AngleConstraintContrib, unsigned int, unsigned int,
                  unsigned int, bool, double, double, double>,
      "idx1"_a, "idx2"_a, "idx3"_a, "relative"_a, "minAngleDeg"_a,
      "maxAngleDeg"_a, "forceConstant"_a,
      "Adds energy when the angle of three points is not between minAngleDeg "
      "and maxAngleDeg. With relative, they are added to the angle that the "
      "points have here.");
  defineConstraint(
      cls, "AddTorsionConstraint",
      &addContrib<TorsionConstraintContrib, unsigned int, unsigned int,
                  unsigned int, unsigned int, bool, double, double, double>,
      "idx1"_a, "idx2"_a, "idx3"_a, "idx4"_a, "relative"_a, "minDihedralDeg"_a,
      "maxDihedralDeg"_a, "forceConstant"_a,
      "Adds energy when the dihedral angle of four points is not between "
      "minDihedralDeg and maxDihedralDeg. With relative, they are added to the "
      "dihedral angle that the points have here.");
  defineConstraint(
      cls, "AddPositionConstraint",
      &addContrib<PositionConstraintContrib, unsigned int, double, double>,
      "idx"_a, "maxDispl"_a, "forceConstant"_a,
      "Adds energy when a point is more than maxDispl from where it is now.");
}

//! Calls \c getParams with the molecule and the parameters to fill, as readMol
//! does, and returns what \c convert makes of them, or nothing if it finds
//! none.
template <class Params, class GetParams, class Convert>
auto findParams(MolHolder &holder, GetParams &&getParams, Convert &&convert) {
  return readMol(
      holder,
      [&](const RDMol &mol) -> std::optional<decltype(convert(Params()))> {
        Params params;
        if (!getParams(mol, params)) {
          return std::nullopt;
        }
        return convert(params);
      },
      false);
}

void defineUFF(nb::module_ &m) {
  m.def(
      "UFFOptimizeMolecule",
      [](MolHolder &holder, int maxIters, double vdwThresh, int confId,
         bool ignoreInterfragInteractions) {
        return writeMol(holder, [&](RDMol &mol) {
          return UFF::UFFOptimizeMolecule(mol, maxIters, vdwThresh, confId,
                                          ignoreInterfragInteractions)
              .first;
        });
      },
      "mol"_a, "maxIters"_a = 200, "vdwThresh"_a = 10.0, "confId"_a = -1,
      "ignoreInterfragInteractions"_a = true,
      R"DOC(Optimizes a conformer with UFF.

Args:
    mol: the v2 Mol.
    maxIters: how many iterations the minimization may take.
    vdwThresh: leaves out the van der Waals interactions of atoms that are
        farther apart than this many times their ideal distance.
    confId: the conformer's ID, or -1 for the first one.
    ignoreInterfragInteractions: leaves out the van der Waals interactions
        between fragments.

Returns:
    0 if the optimization converged, and 1 if it needs more iterations.

Raises:
    ConformerException: if the molecule has no conformer with the ID.)DOC");

  m.def(
      "UFFOptimizeMoleculeConfs",
      [](MolHolder &holder, int numThreads, int maxIters, double vdwThresh,
         bool ignoreInterfragInteractions) {
        return writeMol(holder, [&](RDMol &mol) {
          std::vector<std::pair<int, double>> res;
          UFF::UFFOptimizeMoleculeConfs(mol, res, numThreads, maxIters,
                                        vdwThresh, ignoreInterfragInteractions);
          return res;
        });
      },
      "mol"_a, "numThreads"_a = 1, "maxIters"_a = 200, "vdwThresh"_a = 10.0,
      "ignoreInterfragInteractions"_a = true,
      R"DOC(Optimizes each of a molecule's conformers with UFF.

Args:
    mol: the v2 Mol.
    numThreads: how many threads to use, or 0 for as many as the system has.
    maxIters, vdwThresh, ignoreInterfragInteractions: as for
        UFFOptimizeMolecule. The first conformer decides which atoms are within
        vdwThresh.

Returns:
    A tuple for each conformer, with what UFFOptimizeMolecule returns and the
    energy in kcal/mol.)DOC");

  m.def(
      "UFFGetMoleculeForceField",
      [](MolHolder &holder, double vdwThresh, int confId,
         bool ignoreInterfragInteractions) {
        return std::make_unique<MolForceField>(
            holder, confId, [&](const RDMol &mol, auto &points) {
              return UFF::constructForceField(mol, points, vdwThresh, confId,
                                              ignoreInterfragInteractions);
            });
      },
      "mol"_a, "vdwThresh"_a = 10.0, "confId"_a = -1,
      "ignoreInterfragInteractions"_a = true,
      "Returns the UFF ForceField of a conformer. The arguments are those of "
      "UFFOptimizeMolecule.");

  m.def(
      "UFFHasAllMoleculeParams",
      [](MolHolder &holder) {
        return readMol(holder, [](const RDMol &mol) {
          return UFF::getAtomTypes(mol).second;
        });
      },
      "mol"_a, "Returns whether UFF has parameters for all of the atoms.");

  m.def(
      "GetUFFBondStretchParams",
      [](MolHolder &holder, unsigned int idx1, unsigned int idx2) {
        return findParams<ForceFields::UFF::UFFBond>(
            holder,
            [&](const auto &mol, auto &params) {
              return UFF::getUFFBondStretchParams(mol, idx1, idx2, params);
            },
            [](const auto &params) { return std::pair(params.kb, params.r0); });
      },
      "mol"_a, "idx1"_a, "idx2"_a,
      "Returns the force constant kb and length r0 of a bond, or None without a "
      "bond or parameters.");
  m.def(
      "GetUFFAngleBendParams",
      [](MolHolder &holder, unsigned int idx1, unsigned int idx2,
         unsigned int idx3) {
        return findParams<ForceFields::UFF::UFFAngle>(
            holder,
            [&](const auto &mol, auto &params) {
              return UFF::getUFFAngleBendParams(mol, idx1, idx2, idx3, params);
            },
            [](const auto &params) {
              return std::pair(params.ka, params.theta0);
            });
      },
      "mol"_a, "idx1"_a, "idx2"_a, "idx3"_a,
      "Returns the force constant ka and the angle theta0, in degrees, of two "
      "bonds, or None without the bonds or parameters.");
  m.def(
      "GetUFFTorsionParams",
      [](MolHolder &holder, unsigned int idx1, unsigned int idx2,
         unsigned int idx3, unsigned int idx4) {
        return findParams<ForceFields::UFF::UFFTor>(
            holder,
            [&](const auto &mol, auto &params) {
              return UFF::getUFFTorsionParams(mol, idx1, idx2, idx3, idx4,
                                              params);
            },
            [](const auto &params) { return params.V; });
      },
      "mol"_a, "idx1"_a, "idx2"_a, "idx3"_a, "idx4"_a,
      "Returns the force constant V of a torsion, or None without its bonds or "
      "parameters.");
  m.def(
      "GetUFFInversionParams",
      [](MolHolder &holder, unsigned int idx1, unsigned int idx2,
         unsigned int idx3, unsigned int idx4) {
        return findParams<ForceFields::UFF::UFFInv>(
            holder,
            [&](const auto &mol, auto &params) {
              return UFF::getUFFInversionParams(mol, idx1, idx2, idx3, idx4,
                                                params);
            },
            [](const auto &params) { return params.K; });
      },
      "mol"_a, "idx1"_a, "idx2"_a, "idx3"_a, "idx4"_a,
      "Returns the force constant K of the inversion of the atom idx2, which "
      "has bonds to the others, or None without the bonds or parameters.");
  m.def(
      "GetUFFVdWParams",
      [](MolHolder &holder, unsigned int idx1, unsigned int idx2) {
        return findParams<ForceFields::UFF::UFFVdW>(
            holder,
            [&](const auto &mol, auto &params) {
              return UFF::getUFFVdWParams(mol, idx1, idx2, params);
            },
            [](const auto &params) {
              return std::pair(params.x_ij, params.D_ij);
            });
      },
      "mol"_a, "idx1"_a, "idx2"_a,
      "Returns the distance x_ij and depth D_ij of the minimum of the van der "
      "Waals energy of two atoms, or None without parameters.");
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdForceFieldHelpers, m) {
  using namespace RDKit::python;
  m.doc() =
      "RDKit v2's force fields, with v1's Python names. The functions take v2 "
      "molecules, and give what v1's give.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  // registers Snapshot, which MinimizeTrajectory returns
  nb::module_::import_("rdkit.ForceField.rdForceField");

  defineForceField(m);
  defineUFF(m);

  m.def(
      "CreateEmptyForceFieldForMol",
      [](MolHolder &holder, int confId) {
        return std::make_unique<MolForceField>(
            holder, confId, [&](const RDKit::RDMol &mol, auto &points) {
              return RDKit::ForceFieldsHelper::createEmptyForceFieldForMol(
                  mol, points, confId);
            });
      },
      "mol"_a, "confId"_a = -1,
      "Returns a ForceField of a conformer without contributions, to add "
      "constraints to.");
  m.def(
      "OptimizeMolecule",
      [](MolForceField &ff, int maxIters) {
        return ff.move([&](auto &field) {
          return RDKit::ForceFieldsHelper::OptimizeMolecule(field, maxIters)
              .first;
        });
      },
      "ff"_a, "maxIters"_a = 200,
      "Optimizes the conformer of a force field, as its Minimize does.");
  m.def(
      "OptimizeMoleculeConfs",
      [](MolHolder &mol, MolForceField &ff, int numThreads, int maxIters) {
        return ff.optimizeConformers(mol, numThreads, maxIters);
      },
      "mol"_a, "ff"_a, "numThreads"_a = 1, "maxIters"_a = 200,
      R"DOC(Optimizes each of a molecule's conformers with a force field.

Args:
    mol: the v2 Mol.
    ff: the ForceField of one of the conformers, or of a molecule with the same
        atoms.
    numThreads: how many threads to use, or 0 for as many as the system has.
    maxIters: how many iterations each minimization may take.

Returns:
    A tuple for each conformer: 0 if the optimization converged or 1 if it needs
    more iterations, and the energy in kcal/mol.

Raises:
    ValueError: if the molecule has another number of atoms than the force
        field's.)DOC");
}
