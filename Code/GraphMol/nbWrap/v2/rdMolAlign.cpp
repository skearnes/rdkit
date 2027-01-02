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

#include <GraphMol/MolAlign/AlignMolecules.h>
#include <GraphMol/MolAlign/nbWrap/BestAlignmentParams.h>
#include <GraphMol/RDMol.h>
#include <Geometry/Transform3D.h>
#include <Numerics/Vector.h>
#include <RDGeneral/Exceptions.h>

#include <memory>
#include <vector>

#include "Arrays.h"
#include "MolHolder.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

//! Calls \c align with the molecules as readMols does.
template <class F>
auto readPair(MolHolder &probe, MolHolder &reference, F &&align) {
  return readMols({&probe, &reference},
                  [&](const std::vector<const RDMol *> &mols) {
                    return align(*mols[0], *mols[1]);
                  });
}

Array<double, 2> toArray(const RDGeom::Transform3D &trans) {
  return newArray<double, 2>(
      {trans.getData(), trans.getData() + trans.getDataSize()}, {4, 4});
}

nb::list toPairs(const MatchVectType &match) {
  nb::list res;
  for (const auto &[probeAtom, referenceAtom] : match) {
    res.append(nb::make_tuple(probeAtom, referenceAtom));
  }
  return res;
}

nb::tuple toTuple(const std::vector<double> &values) {
  nb::list res;
  for (const auto value : values) {
    res.append(value);
  }
  return nb::tuple(res);
}

//! The atom map and weights of an alignment that keeps the atoms' order.
struct AtomMap {
  AtomMap(const nb::object &atomMap, const nb::object &weights)
      : map(nbTranslateAtomMap(atomMap)), weights(makeDoubleVector(weights)) {}

  const MatchVectType *getMap() const { return map.empty() ? nullptr : &map; }
  //! Returns the weights, or throws if there is not one for each pair of atoms.
  const RDNumeric::DoubleVector *getWeights(const RDMol &probe) const {
    if (weights &&
        weights->size() != (map.empty() ? probe.getNumAtoms() : map.size())) {
      throw ValueErrorException("Incorrect number of weights specified");
    }
    return weights.get();
  }

  MatchVectType map;
  std::unique_ptr<RDNumeric::DoubleVector> weights;
};

nb::tuple getAlignmentTransform(MolHolder &probe, MolHolder &reference,
                                int prbCid, int refCid,
                                const nb::object &atomMap,
                                const nb::object &weights, bool reflect,
                                unsigned int maxIters) {
  const AtomMap map(atomMap, weights);
  RDGeom::Transform3D trans;
  const double rmsd =
      readPair(probe, reference, [&](const RDMol &prbMol, const RDMol &refMol) {
        return MolAlign::getAlignmentTransform(
            prbMol, refMol, trans, prbCid, refCid, map.getMap(),
            map.getWeights(prbMol), reflect, maxIters);
      });
  return nb::make_tuple(rmsd, toArray(trans));
}

double alignMol(MolHolder &probe, MolHolder &reference, int prbCid, int refCid,
                const nb::object &atomMap, const nb::object &weights,
                bool reflect, unsigned int maxIters) {
  const AtomMap map(atomMap, weights);
  return writeMolFrom(
      probe, reference, [&](RDMol &prbMol, const RDMol &refMol) {
        return MolAlign::alignMol(prbMol, refMol, prbCid, refCid, map.getMap(),
                                  map.getWeights(prbMol), reflect, maxIters);
      });
}

//! Returns parameters with v1's separate arguments.
NbBestAlignmentParams makeParams(const nb::object &map, int maxMatches,
                                 bool symmetrizeConjugatedTerminalGroups,
                                 const nb::object &weights, int numThreads,
                                 bool ignoreHs = false) {
  return {maxMatches,
          symmetrizeConjugatedTerminalGroups,
          ignoreHs,
          numThreads,
          nbTranslateAtomMapSeq(map),
          nbTranslateDoubleVec(weights)};
}

nb::tuple getBestAlignmentTransform(MolHolder &probe, MolHolder &reference,
                                    const NbBestAlignmentParams &params,
                                    int prbCid, int refCid, bool reflect,
                                    unsigned int maxIters) {
  const auto [native, weights] = params.toNative();
  RDGeom::Transform3D trans;
  MatchVectType match;
  const double rmsd =
      readPair(probe, reference, [&](const RDMol &prbMol, const RDMol &refMol) {
        return MolAlign::getBestAlignmentTransform(prbMol, refMol, trans, match,
                                                   native, prbCid, refCid,
                                                   reflect, maxIters);
      });
  return nb::make_tuple(rmsd, toArray(trans), toPairs(match));
}

double getBestRMS(MolHolder &probe, MolHolder &reference,
                  const NbBestAlignmentParams &params, int prbId, int refId) {
  const auto [native, weights] = params.toNative();
  return writeMolFrom(
      probe, reference, [&](RDMol &prbMol, const RDMol &refMol) {
        return MolAlign::getBestRMS(prbMol, refMol, native, prbId, refId);
      });
}

nb::tuple getAllConformerBestRMS(MolHolder &holder,
                                 const NbBestAlignmentParams &params) {
  const auto [native, weights] = params.toNative();
  return toTuple(readMol(holder, [&](const RDMol &mol) {
    return MolAlign::getAllConformerBestRMS(mol, native);
  }));
}

nb::tuple getAllConformerBestRMSToRef(MolHolder &probe, MolHolder &reference,
                                      const NbBestAlignmentParams *params) {
  const auto [native, weights] =
      (params ? *params : NbBestAlignmentParams()).toNative();
  return toTuple(
      readPair(probe, reference, [&](const RDMol &prbMol, const RDMol &refMol) {
        return MolAlign::getAllConformerBestRMSToRef(prbMol, refMol, native);
      }));
}

double calcRMS(MolHolder &probe, MolHolder &reference, int prbId, int refId,
               const nb::object &map, int maxMatches,
               bool symmetrizeConjugatedTerminalGroups,
               const nb::object &weights) {
  const auto maps = nbTranslateAtomMapSeq(map);
  const auto values = makeDoubleVector(weights);
  return readPair(
      probe, reference, [&](const RDMol &prbMol, const RDMol &refMol) {
        return MolAlign::CalcRMS(prbMol, refMol, prbId, refId, maps, maxMatches,
                                 symmetrizeConjugatedTerminalGroups,
                                 values.get());
      });
}

void alignMolConformers(MolHolder &holder, const nb::object &atomIds,
                        const nb::object &confIds, const nb::object &weights,
                        bool reflect, unsigned int maxIters,
                        const nb::object &rmsList) {
  const auto atoms = nbTranslateUIntVec(atomIds);
  const auto conformers = nbTranslateUIntVec(confIds);
  const auto values = makeDoubleVector(weights);
  std::vector<double> rmsds;
  writeMol(holder, [&](RDMol &mol) {
    MolAlign::alignMolConformers(mol, atoms.empty() ? nullptr : &atoms,
                                 conformers.empty() ? nullptr : &conformers,
                                 values.get(), reflect, maxIters, &rmsds);
  });
  if (!rmsList.is_none()) {
    for (const auto rmsd : rmsds) {
      rmsList.attr("append")(rmsd);
    }
  }
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdMolAlign, m) {
  using namespace RDKit::python;
  using RDKit::NbBestAlignmentParams;
  m.doc() =
      "Aligns the conformers of RDKit v2's molecules, with v1's Python "
      "names.\n\n"
      "The functions work on molecules while other Python threads run. A map "
      "pairs atoms of the probe with atoms of the reference, as tuples of "
      "their indices.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  addV1Types(m, "rdkit.Chem.rdMolAlign", {"BestAlignmentParams"});

  m.def(
      "GetAlignmentTransform", &getAlignmentTransform, "prbMol"_a, "refMol"_a,
      "prbCid"_a = -1, "refCid"_a = -1, "atomMap"_a = nb::none(),
      "weights"_a = nb::none(), "reflect"_a = false, "maxIters"_a = 50,
      R"DOC(Returns the RMSD and the transform that align a probe with a reference.

The transform is a 4x4 array, which leaves the smallest root mean squared
distance between the paired atoms. The probe stays where it is.

Args:
    prbMol: the v2 Mol to align.
    refMol: the v2 Mol to align it with.
    prbCid: the ID of the probe's conformer, or -1 for its first.
    refCid: the ID of the reference's conformer, or -1 for its first.
    atomMap: the map. Without one, a substructure search finds it.
    weights: a weight for each pair of atoms.
    reflect: reflect the probe's conformer.
    maxIters: how many iterations the minimization may take.

Raises:
    ConformerException: if a molecule has no conformer with the ID.
    RuntimeError: if there is no map, and the search finds no match.
    ValueError: if the number of weights is not that of the pairs.)DOC");

  m.def("AlignMol", &alignMol, "prbMol"_a, "refMol"_a, "prbCid"_a = -1,
        "refCid"_a = -1, "atomMap"_a = nb::none(), "weights"_a = nb::none(),
        "reflect"_a = false, "maxIters"_a = 50,
        "Applies the transform that GetAlignmentTransform returns to the "
        "probe's conformer, and returns the RMSD.");

  m.def(
      "GetBestAlignmentTransform",
      [](MolHolder &probe, MolHolder &reference, int prbCid, int refCid,
         const nb::object &map, int maxMatches, bool symmetrize,
         const nb::object &weights, bool reflect, unsigned int maxIters,
         int numThreads) {
        return getBestAlignmentTransform(
            probe, reference,
            makeParams(map, maxMatches, symmetrize, weights, numThreads),
            prbCid, refCid, reflect, maxIters);
      },
      "prbMol"_a, "refMol"_a, "prbCid"_a = -1, "refCid"_a = -1,
      "map"_a = nb::none(), "maxMatches"_a = 1000000,
      "symmetrizeConjugatedTerminalGroups"_a = true, "weights"_a = nb::none(),
      "reflect"_a = false, "maxIters"_a = 50, "numThreads"_a = 1,
      R"DOC(Returns the RMSD, transform, and map that align two molecules best.

It tries each map, so it takes symmetry into account. A molecule may have very
many, above all with hydrogens. The probe stays where it is.

Args:
    prbMol, refMol, prbCid, refCid, reflect, maxIters: as for
        GetAlignmentTransform.
    map: a list of the maps to try. Without one, a substructure search finds
        them.
    maxMatches: the most matches that the search returns.
    symmetrizeConjugatedTerminalGroups: let the search match the ends of groups
        such as nitro and carboxylate in either order.
    weights: a weight for each pair of atoms.
    numThreads: how many threads to use.

Raises:
    ConformerException: if a molecule has no conformer with the ID.
    RuntimeError: if there is no map, and the search finds no match.)DOC");
  m.def("GetBestAlignmentTransform", &getBestAlignmentTransform, "prbMol"_a,
        "refMol"_a, "params"_a, "prbCid"_a = -1, "refCid"_a = -1,
        "reflect"_a = false, "maxIters"_a = 50,
        "Takes a BestAlignmentParams in place of the arguments with the names "
        "of its attributes.");

  m.def(
      "GetBestRMS",
      [](MolHolder &probe, MolHolder &reference, int prbId, int refId,
         const nb::object &map, int maxMatches, bool symmetrize,
         const nb::object &weights, int numThreads) {
        return getBestRMS(
            probe, reference,
            makeParams(map, maxMatches, symmetrize, weights, numThreads), prbId,
            refId);
      },
      "prbMol"_a, "refMol"_a, "prbId"_a = -1, "refId"_a = -1,
      "map"_a = nb::none(), "maxMatches"_a = 1000000,
      "symmetrizeConjugatedTerminalGroups"_a = true, "weights"_a = nb::none(),
      "numThreads"_a = 1,
      "Applies the transform that GetBestAlignmentTransform returns to the "
      "probe's conformer, and returns the RMSD.");
  m.def("GetBestRMS", &getBestRMS, "prbMol"_a, "refMol"_a, "params"_a,
        "prbId"_a = -1, "refId"_a = -1,
        "Takes a BestAlignmentParams in place of the arguments with the names "
        "of its attributes.");

  m.def(
      "GetAllConformerBestRMS",
      [](MolHolder &mol, int numThreads, const nb::object &map, int maxMatches,
         bool symmetrize, const nb::object &weights) {
        const bool ignoreHs = true;
        return getAllConformerBestRMS(
            mol, makeParams(map, maxMatches, symmetrize, weights, numThreads,
                            ignoreHs));
      },
      "mol"_a, "numThreads"_a = 1, "map"_a = nb::none(),
      "maxMatches"_a = 1000000, "symmetrizeConjugatedTerminalGroups"_a = true,
      "weights"_a = nb::none(),
      R"DOC(Returns the best RMSD between each two of a molecule's conformers.

The tuple is the lower triangle of the distance matrix, in the order (1, 0),
(2, 0), (2, 1), (3, 0), and so on. Unlike GetBestRMS, it leaves hydrogens out.

Args:
    mol: the v2 Mol.
    numThreads, map, maxMatches, symmetrizeConjugatedTerminalGroups, weights:
        as for GetBestAlignmentTransform.)DOC");
  m.def("GetAllConformerBestRMS", &getAllConformerBestRMS, "mol"_a, "params"_a,
        "Takes a BestAlignmentParams in place of the arguments with the names "
        "of its attributes.");

  m.def(
      "GetAllConformerBestRMSToRef", &getAllConformerBestRMSToRef, "prbMol"_a,
      "refMol"_a, "params"_a = nb::none(),
      R"DOC(Returns the best RMSD between each of the conformers of two molecules.

The tuple has the probe's conformers for the reference's first, then those for
its second, and so on.

Args:
    prbMol: the v2 Mol to align.
    refMol: the v2 Mol to align it with.
    params: a BestAlignmentParams, or None for the defaults.)DOC");

  m.def("CalcRMS", &calcRMS, "prbMol"_a, "refMol"_a, "prbId"_a = -1,
        "refId"_a = -1, "map"_a = nb::none(), "maxMatches"_a = 1000000,
        "symmetrizeConjugatedTerminalGroups"_a = true, "weights"_a = nb::none(),
        R"DOC(Returns the smallest RMSD of two molecules where they are.

It takes symmetry into account as GetBestRMS does, but aligns nothing, which
suits docking poses and the ligand of a crystal structure.

Args:
    prbMol, refMol, prbId, refId, map, maxMatches,
    symmetrizeConjugatedTerminalGroups, weights: as for GetBestRMS.)DOC");

  m.def("AlignMolConformers", &alignMolConformers, "mol"_a,
        "atomIds"_a = nb::none(), "confIds"_a = nb::none(),
        "weights"_a = nb::none(), "reflect"_a = false, "maxIters"_a = 50,
        "RMSlist"_a = nb::none(),
        R"DOC(Aligns a molecule's conformers with the first of them.

Args:
    mol: the v2 Mol.
    atomIds: the atoms to align, or None for all.
    confIds: the IDs of the conformers to align, or None for all.
    weights: a weight for each atom that is aligned.
    reflect: reflect the conformers.
    maxIters: how many iterations each minimization may take.
    RMSlist: a list that gets the RMSD of each conformer but the first.)DOC");
}
