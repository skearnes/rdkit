//
//  Copyright (C) 2019 Paolo Tosco
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#ifndef RD_FFCONVENIENCE_H
#define RD_FFCONVENIENCE_H
#include <GraphMol/RDMolConformer.h>
#include <GraphMol/ROMol.h>
#include <ForceField/ForceField.h>
#include <Geometry/point.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDThreads.h>

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit {
class ROMol;
namespace ForceFieldsHelper {
inline std::pair<int, double> OptimizeMolecule(ForceFields::ForceField &ff,
                                               int maxIters);

namespace detail {
//! Calls \c use with each conformer, to change, and its index.
template <class Function>
void forEachConformer(ROMol &mol, Function use) {
  unsigned int i = 0;
  for (auto cit = mol.beginConformers(); cit != mol.endConformers();
       ++cit, ++i) {
    use(**cit, i);
  }
}
template <class Function>
void forEachConformer(RDMol &mol, Function use) {
  for (unsigned int i = 0; i < mol.getNumConformers(); ++i) {
    use(RDMolConformer<RDMol>::byIndex(mol, i), i);
  }
}

//! Optimizes a conformer, which the force field has to have points for.
inline std::pair<int, double> optimizeConformer(ForceFields::ForceField &ff,
                                                Conformer &conf, int maxIters) {
  for (unsigned int aidx = 0; aidx < conf.getNumAtoms(); ++aidx) {
    ff.positions()[aidx] = &conf.getAtomPos(aidx);
  }
  return OptimizeMolecule(ff, maxIters);
}
//! \overload
//! Changes the points that the force field refers to.
inline std::pair<int, double> optimizeConformer(
    ForceFields::ForceField &ff, const RDMolConformer<RDMol> &conf,
    int maxIters) {
  const auto numAtoms = conf.getNumAtoms();
  for (unsigned int aidx = 0; aidx < numAtoms; ++aidx) {
    const auto pos = conf.getAtomPos(aidx);
    for (unsigned int i = 0; i < 3; ++i) {
      (*ff.positions()[aidx])[i] = pos[i];
    }
  }
  const auto res = OptimizeMolecule(ff, maxIters);
  for (unsigned int aidx = 0; aidx < numAtoms; ++aidx) {
    const auto &pos = *ff.positions()[aidx];
    conf.setAtomPos(aidx, RDGeom::Point3D(pos[0], pos[1], pos[2]));
  }
  return res;
}

#ifdef RDK_BUILD_THREADSAFE_SSS
//! \param points  the force field's points
template <class Mol>
void OptimizeMoleculeConfsHelper_(ForceFields::ForceField ff,
                                  RDGeom::POINT3D_VECT points, Mol *mol,
                                  std::vector<std::pair<int, double>> *res,
                                  unsigned int threadIdx,
                                  unsigned int numThreads, int maxIters) {
  PRECONDITION(mol, "mol must not be nullptr");
  PRECONDITION(res, "res must not be nullptr");
  PRECONDITION(res->size() >= mol->getNumConformers(),
               "res->size() must be >= mol->getNumConformers()");
  for (auto &point : points) {
    ff.positions().push_back(&point);
  }
  forEachConformer(*mol, [&](auto &&conf, unsigned int i) {
    if (i % numThreads == threadIdx) {
      (*res)[i] = optimizeConformer(ff, conf, maxIters);
    }
  });
}

template <class Mol>
void OptimizeMoleculeConfsMT(Mol &mol, const ForceFields::ForceField &ff,
                             std::vector<std::pair<int, double>> &res,
                             int numThreads, int maxIters) {
  // A copy of the force field has its own contributions, but no points. Those
  // of the atoms come from each conformer. The force field's may be in a
  // molecule that is gone, so only the extra points are read.
  RDGeom::POINT3D_VECT points(mol.getNumAtoms());
  for (std::size_t i = points.size(); i < ff.positions().size(); ++i) {
    const auto &point = *ff.positions()[i];
    points.emplace_back(point[0], point[1], point[2]);
  }
  std::vector<std::thread> tg;
  for (int ti = 0; ti < numThreads; ++ti) {
    tg.emplace_back(std::thread(detail::OptimizeMoleculeConfsHelper_<Mol>, ff,
                                points, &mol, &res, ti, numThreads, maxIters));
  }
  for (auto &thread : tg) {
    if (thread.joinable()) {
      thread.join();
    }
  }
}
#endif

template <class Mol>
void OptimizeMoleculeConfsST(Mol &mol, ForceFields::ForceField &ff,
                             std::vector<std::pair<int, double>> &res,
                             int maxIters) {
  PRECONDITION(res.size() >= mol.getNumConformers(),
               "res.size() must be >= mol.getNumConformers()");
  forEachConformer(mol, [&](auto &&conf, unsigned int i) {
    res[i] = optimizeConformer(ff, conf, maxIters);
  });
}

template <class Mol>
void OptimizeMoleculeConfs(Mol &mol, ForceFields::ForceField &ff,
                           std::vector<std::pair<int, double>> &res,
                           int numThreads, int maxIters) {
  res.resize(mol.getNumConformers());
  numThreads = getNumThreadsToUse(numThreads);
  if (numThreads == 1) {
    detail::OptimizeMoleculeConfsST(mol, ff, res, maxIters);
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  else {
    detail::OptimizeMoleculeConfsMT(mol, ff, res, numThreads, maxIters);
  }
#endif
}
}  // namespace detail

//! Convenience function for optimizing a molecule using a pre-generated
//! force-field
/*
  \param ff         the force-field
  \param res        vector of (needsMore,energy) pairs
  \param maxIters   the maximum number of force-field iterations

  \return a pair with:
     first: -1 if parameters were missing, 0 if the optimization converged, 1 if
  more iterations are required.
     second: the energy
*/
inline std::pair<int, double> OptimizeMolecule(ForceFields::ForceField &ff,
                                               int maxIters = 1000) {
  ff.initialize();
  int res = ff.minimize(maxIters);
  double e = ff.calcEnergy();
  return std::make_pair(res, e);
}

//! Convenience function for optimizing all of a molecule's conformations using
/// a pre-generated force-field
/*
  \param mol        the molecule to use
  \param ff         the force-field
  \param res        vector of (needsMore,energy) pairs
  \param numThreads the number of simultaneous threads to use (only has an
                    effect if the RDKit is compiled with thread support).
                    If set to zero, the max supported by the system will be
  used.
  \param maxIters   the maximum number of force-field iterations

*/
inline void OptimizeMoleculeConfs(ROMol &mol, ForceFields::ForceField &ff,
                                  std::vector<std::pair<int, double>> &res,
                                  int numThreads = 1, int maxIters = 1000) {
  detail::OptimizeMoleculeConfs(mol, ff, res, numThreads, maxIters);
}
//! \overload
//! Changes the points that the force field refers to.
inline void OptimizeMoleculeConfs(RDMol &mol, ForceFields::ForceField &ff,
                                  std::vector<std::pair<int, double>> &res,
                                  int numThreads = 1, int maxIters = 1000) {
  PRECONDITION(
      !mol.getNumConformers() || ff.positions().size() >= mol.getNumAtoms(),
      "the force field has too few points");
  detail::OptimizeMoleculeConfs(mol, ff, res, numThreads, maxIters);
}

//! Convenience Function for generating an empty force Field with just
/// the molecules' atoms position.
/*
  \param mol  The molecule which positions should be added to the force field.
  \param confId Id of the conformer which positions are used in the force field.

*/
inline std::unique_ptr<ForceFields::ForceField> createEmptyForceFieldForMol(
    ROMol &mol, int confId = -1) {
  auto res = std::make_unique<ForceFields::ForceField>();
  auto &conf = mol.getConformer(confId);
  for (auto &pt : conf.getPositions()) {
    res->positions().push_back(&pt);
  }
  return res;
}
//! \overload
/*!
  \param positions  gets the positions of the conformer. The force field refers
                    to them, so they have to outlive it and stay where they
                    are.
*/
inline std::unique_ptr<ForceFields::ForceField> createEmptyForceFieldForMol(
    const RDMol &mol, RDGeom::POINT3D_VECT &positions, int confId = -1) {
  auto res = std::make_unique<ForceFields::ForceField>();
  positions = RDMolConformer(mol, confId).copyPositions();
  for (auto &pt : positions) {
    res->positions().push_back(&pt);
  }
  return res;
}
}  // end of namespace ForceFieldsHelper
}  // end of namespace RDKit
#endif
