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

#include <GraphMol/Depictor/DepictUtils.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/RDMol.h>
#include <Geometry/point.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <cstddef>

#include "MolHolder.h"
#include "RandomSeed.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

//! Calls \c compute with the molecule and returns its result. Counts the
//! conformers that it replaces, if \c clearConfs is set, as removed.
template <class F>
unsigned int addCoordinates(MolHolder &holder, bool clearConfs,
                            double bondLength, F &&compute) {
  return writeMol(holder, [&](RDMol &mol) {
    const bool replaces = clearConfs && mol.getNumConformers() > 0;
    const RDDepict::ScopedBondLength scope(bondLength);
    const auto res = compute(mol);
    holder.removals.conformers += replaces;
    return res;
  });
}

RDGeom::INT_POINT2D_MAP toPoints(const nb::dict &coordMap) {
  RDGeom::INT_POINT2D_MAP res;
  for (const auto &[key, value] : coordMap) {
    int index = 0;
    RDGeom::Point2D point;
    if (!nb::try_cast(key, index) || !nb::try_cast(value, point)) {
      throw nb::type_error("coordMap must map atom indices to Point2Ds");
    }
    res[index] = point;
  }
  return res;
}

unsigned int compute2DCoords(MolHolder &holder, bool canonOrient,
                             bool clearConfs, const nb::dict &coordMap,
                             unsigned int nFlipsPerSample, unsigned int nSample,
                             int sampleSeed, bool permuteDeg4Nodes,
                             double bondLength, bool forceRDKit,
                             bool useRingTemplates,
                             bool usePathAngleExpansion) {
  const auto points = toPoints(coordMap);
  const RDDepict::Compute2DCoordParameters params{
      .coordMap = points.empty() ? nullptr : &points,
      .canonOrient = canonOrient,
      .clearConfs = clearConfs,
      .nFlipsPerSample = nFlipsPerSample,
      .nSamples = nSample,
      .sampleSeed = nSample ? toSeed(sampleSeed) : sampleSeed,
      .permuteDeg4Nodes = permuteDeg4Nodes,
      .forceRDKit = forceRDKit,
      .useRingTemplates = useRingTemplates,
      .usePathAngleExpansion = usePathAngleExpansion};
  return addCoordinates(holder, clearConfs, bondLength, [&](RDMol &mol) {
    for (const auto &[index, point] : points) {
      if (index < 0 || static_cast<unsigned int>(index) >= mol.getNumAtoms()) {
        throw ValueErrorException("atom index out of range");
      }
    }
    return RDDepict::compute2DCoords(mol, params);
  });
}

unsigned int compute2DCoordsMimicDistmat(
    MolHolder &holder,
    const nb::ndarray<nb::numpy, const double, nb::ndim<1>, nb::c_contig>
        &distMat,
    bool canonOrient, bool clearConfs, double weightDistMat,
    unsigned int nFlipsPerSample, unsigned int nSample, int sampleSeed,
    bool permuteDeg4Nodes, double bondLength, bool forceRDKit) {
  const std::size_t size = distMat.size();
  const RDDepict::DOUBLE_SMART_PTR distances(new double[size]);
  std::copy_n(distMat.data(), size, distances.get());
  const int seed = toSeed(sampleSeed);
  return addCoordinates(holder, clearConfs, bondLength, [&](RDMol &mol) {
    const std::size_t numAtoms = mol.getNumAtoms();
    if (size != (numAtoms ? numAtoms * (numAtoms - 1) / 2 : 0)) {
      throw ValueErrorException(
          "The array size does not match the number of atoms in the molecule");
    }
    return RDDepict::compute2DCoordsMimicDistMat(
        mol, &distances, canonOrient, clearConfs, weightDistMat,
        nFlipsPerSample, nSample, seed, permuteDeg4Nodes, forceRDKit);
  });
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdDepictor, m) {
  m.doc() =
      "Computes 2D coordinates for RDKit v2's molecules, with v1's Python "
      "names.\n\n"
      "v1's rdDepictor and this module share the ring system templates. "
      "CoordGen does not draw v2's molecules.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  RDKit::python::addV1Types(
      m, "rdkit.Chem.rdDepictor",
      {"DepictException", "SetRingSystemTemplates", "AddRingSystemTemplates",
       "LoadDefaultRingSystemTemplates"});

  m.def(
      "Compute2DCoords", &RDKit::python::compute2DCoords, "mol"_a,
      "canonOrient"_a = true, "clearConfs"_a = true, "coordMap"_a = nb::dict(),
      "nFlipsPerSample"_a = 0, "nSample"_a = 0, "sampleSeed"_a = 0,
      "permuteDeg4Nodes"_a = false, "bondLength"_a = -1.0,
      "forceRDKit"_a = false, "useRingTemplates"_a = false,
      "usePathAngleExpansion"_a = true,
      R"DOC(Adds a conformer with 2D coordinates to a v2 Mol, and returns its ID.

Takes v1's Compute2DCoords arguments, and gives v1's coordinates. Other
Python threads run while it works.

Args:
    mol: the v2 Mol to draw.
    canonOrient: put the molecule's long axis along the x axis.
    clearConfs: remove the molecule's conformers first.
    coordMap: a dictionary from atom indices to the Point2Ds where those
        atoms should be.
    nFlipsPerSample: how many rotatable bonds each random sample flips.
    nSample: how many random samples to draw.
    sampleSeed: the seed for the samples. Without a positive one, each call
        draws its own seed from RDKit's random numbers.
    permuteDeg4Nodes: let samples also permute the bonds of atoms with four
        neighbors.
    bondLength: the bond length, or a number that is not positive for the
        default. It applies to this call only.
    forceRDKit: has no effect, since RDKit always draws v2's molecules.
    useRingTemplates: draw complex ring systems from the templates.
    usePathAngleExpansion: widen angles to resolve clashes and crossings.

Raises:
    DepictException: if the molecule cannot be drawn.
    ValueError: for a coordMap index past the molecule's atoms.)DOC");

  m.def(
      "Compute2DCoordsMimicDistmat",
      &RDKit::python::compute2DCoordsMimicDistmat, "mol"_a, "distMat"_a,
      "canonOrient"_a = false, "clearConfs"_a = true, "weightDistMat"_a = 0.5,
      "nFlipsPerSample"_a = 3, "nSample"_a = 100, "sampleSeed"_a = 100,
      "permuteDeg4Nodes"_a = true, "bondLength"_a = -1.0,
      "forceRDKit"_a = false,
      R"DOC(Adds a conformer whose 2D distances mimic the given ones to a v2 Mol.

Takes v1's Compute2DCoordsMimicDistmat arguments, and returns the
conformer's ID. Other Python threads run while it works.

Args:
    mol: the v2 Mol to draw.
    distMat: a one-dimensional array with the distances between atoms i and
        j < i at i * (i - 1) / 2 + j. Negative ones are ignored.
    weightDistMat: how much the distances count, from 0 to 1. The rest of
        the weight goes to spreading the atoms out.
    canonOrient, clearConfs, nFlipsPerSample, nSample, sampleSeed,
    permuteDeg4Nodes, bondLength, forceRDKit: as for Compute2DCoords.

Raises:
    DepictException: if the molecule cannot be drawn.
    ValueError: if the array's size does not fit the molecule.)DOC");
}
