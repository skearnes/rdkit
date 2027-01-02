//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file MolForceField.h

  \brief The force field of a conformer of a Python v2 Mol.
*/
#ifndef RD_V2_PYTHON_MOLFORCEFIELD_H
#define RD_V2_PYTHON_MOLFORCEFIELD_H

#include <ForceField/ForceField.h>
#include <Geometry/point.h>
#include <GraphMol/ForceFieldHelpers/FFConvenience.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConformer.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <utility>
#include <vector>

#include "Handles.h"
#include "MolHolder.h"

namespace RDKit::python {

//! A force field for a conformer of a v2 Mol, which it keeps alive.
/*!
  As in v1, the field is always where the conformer is, and minimizing the
  energy moves the conformer. Its points are copies, which each call takes from
  the molecule under its lock, so that other threads may change the molecule
  between the calls.

  A mutex guards the field itself. It is always taken after the molecule's lock,
  with the GIL released.
*/
class MolForceField {
 public:
  //! Needs the GIL.
  /*!
    \param build  takes the molecule and the vector for the conformer's
                  positions, and returns the field that refers to them. It is
                  called as readMol calls its function.
  */
  template <class Build>
  MolForceField(MolHolder &holder, int confId, Build &&build)
      : d_conformer{ownerOf(holder), 0, {}} {
    readMol(holder, [&](const RDMol &mol) {
      d_conformer.index = RDMolConformer(mol, confId).getIndex();
      d_conformer.removals = holder.removals;
      d_field = build(mol, d_positions);
    });
  }

  //! Calls \c use with the field as readMol does.
  template <class F>
  auto read(F &&use) {
    auto &holder = holderOf(d_conformer);
    return readMol(holder, [&](const RDMol &mol) {
      const std::lock_guard guard(d_mutex);
      takePositions(mol, holder);
      return use(*d_field);
    });
  }

  //! Calls \c use with the field as writeMol does, and then moves the conformer
  //! to where the field's points are.
  template <class F>
  auto move(F &&use) {
    auto &holder = holderOf(d_conformer);
    return writeMol(holder, [&](RDMol &mol) {
      const std::lock_guard guard(d_mutex);
      takePositions(mol, holder);
      auto res = use(*d_field);
      RDMolConformer<RDMol>::byIndex(mol, d_conformer.index)
          .setPositions(d_positions);
      return res;
    });
  }

  //! Optimizes each conformer of a molecule, which can be another one.
  std::vector<std::pair<int, double>> optimizeConformers(MolHolder &holder,
                                                         int numThreads,
                                                         int maxIters) {
    return writeMol(holder, [&](RDMol &mol) {
      const std::lock_guard guard(d_mutex);
      if (mol.getNumAtoms() != d_positions.size()) {
        throw ValueErrorException(
            "The force field is for a molecule with another number of atoms");
      }
      std::vector<std::pair<int, double>> res;
      ForceFieldsHelper::OptimizeMoleculeConfs(mol, *d_field, res, numThreads,
                                               maxIters);
      return res;
    });
  }

  //! Adds a point that is not an atom, and returns the number of points.
  std::size_t addExtraPoint(const RDGeom::Point3D &point, bool fixed) {
    return read([&](ForceFields::ForceField &field) {
      d_extraPoints.push_back(std::make_unique<RDGeom::Point3D>(point));
      auto &points = field.positions();
      points.push_back(d_extraPoints.back().get());
      if (fixed) {
        field.fixedPoints().push_back(points.size() - 1);
      }
      return points.size();
    });
  }

  RDGeom::Point3D getExtraPoint(unsigned int idx) {
    return read([&](const ForceFields::ForceField &) {
      if (idx >= d_extraPoints.size()) {
        throw IndexErrorException(idx);
      }
      return *d_extraPoints[idx];
    });
  }

 private:
  void takePositions(const RDMol &mol, const MolHolder &holder) {
    checkCurrent(d_conformer, holder);
    if (d_conformer.removals.atoms != holder.removals.atoms ||
        mol.getNumAtoms() != d_positions.size()) {
      throw std::runtime_error(
          "Atoms have been added to or removed from the molecule since the "
          "force field was created, so its contributions may be for other "
          "atoms. Create it again.");
    }
    std::ranges::copy(
        RDMolConformer<const RDMol>::byIndex(mol, d_conformer.index)
            .copyPositions(),
        d_positions.begin());
    // drops the distances of the earlier positions, and counts extra points
    d_field->initialize();
  }

  ConformerHandle d_conformer;
  //! Keeps its size, since the field refers to its items.
  RDGeom::POINT3D_VECT d_positions;
  std::vector<std::unique_ptr<RDGeom::Point3D>> d_extraPoints;
  std::unique_ptr<ForceFields::ForceField> d_field;
  std::mutex d_mutex;
};

}  // namespace RDKit::python

#endif
