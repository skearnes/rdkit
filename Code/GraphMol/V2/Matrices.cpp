//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/Matrices.h>
#include <Geometry/point.h>

#include <cstddef>
#include <vector>

namespace RDKit::v2::MolOps {
std::vector<double> getDistanceMat(const RDMol &mol, bool useBO,
                                   bool useAtomWts) {
  const std::size_t numAtoms = mol.getNumAtoms();
  std::vector<double> distances(numAtoms * numAtoms);
  // The search fills a path matrix too, which v2 does not keep.
  std::vector<int> paths(numAtoms * numAtoms);
  RDKit::Shared::Matrices::getDistanceMat(mol, useBO, useAtomWts,
                                          distances.data(), paths.data());
  return distances;
}

std::vector<double> get3DDistanceMat(const RDMol &mol, int confId,
                                     bool useAtomWts) {
  const double *positions = mol.getConformerPositions(confId);
  const std::size_t numAtoms = mol.getNumAtoms();
  std::vector<double> distances(numAtoms * numAtoms);
  RDKit::Shared::Matrices::get3DDistanceMat(
      mol,
      [positions](unsigned int i) {
        return RDGeom::Point3D(positions[3 * i], positions[3 * i + 1],
                               positions[3 * i + 2]);
      },
      useAtomWts, distances.data());
  return distances;
}
}  // namespace RDKit::v2::MolOps
