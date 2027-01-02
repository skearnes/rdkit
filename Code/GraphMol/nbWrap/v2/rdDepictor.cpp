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
#include <nanobind/stl/optional.h>

#include <GraphMol/Depictor/DepictUtils.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/MolAlign/nbWrap/BestAlignmentParams.h>
#include <GraphMol/RDMol.h>
#include <Geometry/point.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <vector>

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

using RDDepict::ConstrainedDepictionParams;

//! Calls \c draw with the molecule to draw, the reference, and the pattern,
//! which can be null. One Mol can be several of them. \c draw returns whether
//! it replaced the conformers that the molecule had, which counts as a removal.
template <class F>
void drawToMatch(MolHolder &holder, MolHolder &reference, MolHolder *pattern,
                 F &&draw) {
  std::vector<MolHolder *> sources{&reference};
  if (pattern) {
    sources.push_back(pattern);
  }
  writeMols({&holder}, sources,
            [&](const std::vector<RDMol *> &targets,
                const std::vector<const RDMol *> &mols) {
              RDMol &mol = *targets.front();
              const bool hadConformers = mol.getNumConformers() > 0;
              const bool replaced =
                  draw(mol, *mols.front(), pattern ? mols.back() : nullptr);
              holder.removals.conformers += hadConformers && replaced;
            });
}

nb::tuple matchPattern(MolHolder &holder, MolHolder &reference, int confId,
                       MolHolder *pattern,
                       const ConstrainedDepictionParams &params) {
  MatchVectType match;
  drawToMatch(holder, reference, pattern,
              [&](RDMol &mol, const RDMol &ref, const RDMol *query) {
                match = RDDepict::generateDepictionMatching2DStructure(
                    mol, ref, confId, query, params);
                return !params.alignOnly || match.empty();
              });
  nb::list res;
  for (const auto &[referenceAtom, atom] : match) {
    res.append(nb::make_tuple(referenceAtom, atom));
  }
  return nb::tuple(res);
}

void matchAtomMap(MolHolder &holder, MolHolder &reference,
                  const nb::object &atomMap, int confId,
                  const ConstrainedDepictionParams &params) {
  const auto match = nbTranslateAtomMap(atomMap);
  if (params.alignOnly && match.empty()) {
    throw ValueErrorException("alignOnly needs an atomMap with some atoms");
  }
  drawToMatch(holder, reference, nullptr,
              [&](RDMol &mol, const RDMol &ref, const RDMol *) {
                const auto isIn = [](const RDMol &owner, int atom) {
                  return atom >= 0 &&
                         static_cast<unsigned int>(atom) < owner.getNumAtoms();
                };
                for (const auto &[referenceAtom, atom] : match) {
                  if (!isIn(ref, referenceAtom) || !isIn(mol, atom)) {
                    throw ValueErrorException("atom index out of range");
                  }
                }
                RDDepict::generateDepictionMatching2DStructure(mol, ref, match,
                                                               confId, params);
                return !params.alignOnly;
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
  RDKit::python::addV1Types(m, "rdkit.Chem.rdDepictor",
                            {"ConstrainedDepictionParams", "DepictException",
                             "SetRingSystemTemplates", "AddRingSystemTemplates",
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

  using RDDepict::ConstrainedDepictionParams;
  using OptionalParams = std::optional<ConstrainedDepictionParams>;
  using RDKit::python::MolHolder;
  m.def(
      "GenerateDepictionMatching2DStructure",
      [](MolHolder &mol, MolHolder &reference, int confId, MolHolder *refPatt,
         const OptionalParams params) {
        return RDKit::python::matchPattern(
            mol, reference, confId, refPatt,
            params.value_or(ConstrainedDepictionParams()));
      },
      "mol"_a, "reference"_a, "confId"_a = -1, "refPatt"_a = nb::none(),
      "params"_a = nb::none(),
      R"DOC(Draws a v2 Mol with a part of it placed as in a reference.

Leaves the Mol with one conformer, and returns a tuple of (reference atom,
molecule atom) pairs for the part that they share. Other Python threads run
while it works.

Args:
    mol: the v2 Mol to draw.
    reference: a v2 Mol with 2D coordinates. It can be mol.
    confId: the ID of the reference's conformer, or -1 for the first.
    refPatt: a query for the part that they share. Without one, the whole
        reference is the query.
    params: a ConstrainedDepictionParams. By default, the part gets the
        reference's coordinates, and the rest is drawn around it. With
        alignOnly, the molecule keeps its drawing, if it has one, which is
        turned and moved onto the reference.

Raises:
    DepictException: if there is no match, unless params.acceptFailure is set,
        which draws the molecule on its own, or if the molecule cannot be
        drawn.
    ConformerException: if the reference has no conformer with the ID.)DOC");
  m.def(
      "GenerateDepictionMatching2DStructure",
      [](MolHolder &mol, MolHolder &reference, int confId, MolHolder *refPatt,
         bool acceptFailure, bool, bool allowRGroups) {
        ConstrainedDepictionParams params;
        params.acceptFailure = acceptFailure;
        params.allowRGroups = allowRGroups;
        return RDKit::python::matchPattern(mol, reference, confId, refPatt,
                                           params);
      },
      "mol"_a, "reference"_a, "confId"_a = -1, "refPatt"_a = nb::none(),
      "acceptFailure"_a = false, "forceRDKit"_a = false,
      "allowRGroups"_a = false,
      "Takes some of the attributes of ConstrainedDepictionParams as "
      "arguments.");
  m.def(
      "GenerateDepictionMatching2DStructure",
      [](MolHolder &mol, MolHolder &reference, const nb::object &atomMap,
         int confId, const OptionalParams params) {
        RDKit::python::matchAtomMap(
            mol, reference, atomMap, confId,
            params.value_or(ConstrainedDepictionParams()));
      },
      "mol"_a, "reference"_a, "atomMap"_a, "confId"_a = -1,
      "params"_a = nb::none(),
      "Takes the (reference atom, molecule atom) pairs in place of finding "
      "them, and returns None.");
  m.def(
      "GenerateDepictionMatching2DStructure",
      [](MolHolder &mol, MolHolder &reference, const nb::object &atomMap,
         int confId, bool) {
        RDKit::python::matchAtomMap(mol, reference, atomMap, confId,
                                    ConstrainedDepictionParams());
      },
      "mol"_a, "reference"_a, "atomMap"_a, "confId"_a, "forceRDKit"_a,
      "Takes the pairs as well as forceRDKit, which has no effect.");

  m.def(
      "GenerateDepictionMatching3DStructure",
      [](MolHolder &mol, MolHolder &reference, int confId, MolHolder *refPatt,
         bool acceptFailure, bool forceRDKit) {
        RDKit::python::drawToMatch(
            mol, reference, refPatt,
            [=](RDKit::RDMol &target, const RDKit::RDMol &ref,
                const RDKit::RDMol *query) {
              RDDepict::generateDepictionMatching3DStructure(
                  target, ref, confId, query, acceptFailure, forceRDKit);
              return true;
            });
      },
      "mol"_a, "reference"_a, "confId"_a = -1, "refPatt"_a = nb::none(),
      "acceptFailure"_a = false, "forceRDKit"_a = false,
      R"DOC(Draws a v2 Mol with 2D distances that mimic a reference's in 3D.

Leaves the Mol with one conformer. Other Python threads run while it works.

Args:
    mol: the v2 Mol to draw.
    reference: a v2 Mol with 3D coordinates, by default of the same atoms in
        the same order. It can be mol.
    confId: the ID of the reference's conformer, or -1 for the first.
    refPatt: a query for the atoms whose distances count.
    acceptFailure: draw the molecule on its own if it does not match.
    forceRDKit: has no effect, as for Compute2DCoords.

Raises:
    DepictException: if the molecule does not match, unless acceptFailure is
        set.
    ConformerException: if the reference has no conformer with the ID.)DOC");

  m.def(
      "StraightenDepiction",
      [](MolHolder &holder, int confId, bool minimizeRotation) {
        RDKit::python::writeMol(holder, [=](RDKit::RDMol &mol) {
          RDDepict::straightenDepiction(mol, confId, minimizeRotation);
        });
      },
      "mol"_a, "confId"_a = -1, "minimizeRotation"_a = false,
      "Turns a v2 Mol's drawing in place, so that most bonds are at 30 or 90 "
      "degrees from the x axis, as v1's StraightenDepiction does.\n\n"
      "With minimizeRotation, turns it as little as puts most bonds at a "
      "multiple of 30 degrees.");
  m.def(
      "NormalizeDepiction",
      [](MolHolder &holder, int confId, int canonicalize, double scaleFactor) {
        return RDKit::python::writeMol(holder, [=](RDKit::RDMol &mol) {
          return RDDepict::normalizeDepiction(mol, confId, canonicalize,
                                              scaleFactor);
        });
      },
      "mol"_a, "confId"_a = -1, "canonicalize"_a = 1, "scaleFactor"_a = -1.0,
      "Centers and scales a v2 Mol's drawing in place, and returns the scale "
      "factor, as v1's NormalizeDepiction does.\n\n"
      "canonicalize puts the long axis along x if it is positive, along y if "
      "it is negative, and leaves it if it is 0. A negative scaleFactor gives "
      "the most common bond length RDKit's.");
}
