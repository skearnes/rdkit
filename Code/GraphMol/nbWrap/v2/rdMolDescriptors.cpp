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
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/RDMol.h>
#include <RDGeneral/Exceptions.h>

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "MolHolder.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

//! Binds the RDMol overload of a descriptor under \c name, and its \c version
//! under the name that v1 gives it. \c extra has the arguments after the
//! molecule, and the docstring.
template <class Result, class... Args, class... Extra>
void define(nb::module_ &m, const std::string &name,
            Result (*func)(const RDMol &, Args...), const std::string &version,
            const Extra &...extra) {
  m.def(
      name.c_str(),
      [func](MolHolder &holder, Args... args) {
        return readMol(holder,
                       [&](const RDMol &mol) { return func(mol, args...); });
      },
      "mol"_a, extra...);
  m.attr(("_" + name + "_version").c_str()) = version;
}

//! Binds a function that returns a count of atoms, and adds their indices to
//! Python's list \c atoms if it has one.
template <unsigned int (*count)(const RDMol &, std::vector<unsigned int> *)>
unsigned int countAtoms(MolHolder &holder, std::optional<nb::list> atoms) {
  std::vector<unsigned int> indices;
  const auto res = readMol(
      holder, [&indices](const RDMol &mol) { return count(mol, &indices); });
  if (atoms) {
    for (const auto index : indices) {
      atoms->append(index);
    }
  }
  return res;
}

//! Whether to fill the caller's list \c values, which has to be as long as the
//! molecule has atoms. As in v1, an empty list counts as not given.
bool wantsValues(const std::optional<nb::list> &values, std::size_t numAtoms,
                 const char *name) {
  if (!values || !nb::len(*values)) {
    return false;
  }
  if (nb::len(*values) != numAtoms) {
    throw ValueErrorException(
        "if " + std::string(name) +
        " vector is provided, it must be as long as the number of atoms");
  }
  return true;
}

std::vector<std::pair<double, double>> crippenContribs(
    MolHolder &holder, bool force, std::optional<nb::list> atomTypes,
    std::optional<nb::list> atomTypeLabels) {
  std::vector<double> logp;
  std::vector<double> mr;
  std::vector<unsigned int> types;
  std::vector<std::string> labels;
  readMol(holder, [&](const RDMol &mol) {
    const auto numAtoms = mol.getNumAtoms();
    logp.resize(numAtoms);
    mr.resize(numAtoms);
    types.resize(numAtoms);
    labels.resize(numAtoms);
    Descriptors::getCrippenAtomContribs(mol, logp, mr, force, &types, &labels);
  });
  const bool wantsTypes = wantsValues(atomTypes, types.size(), "atomTypes");
  const bool wantsLabels =
      wantsValues(atomTypeLabels, labels.size(), "atomTypeLabels");
  std::vector<std::pair<double, double>> res;
  res.reserve(logp.size());
  for (std::size_t idx = 0; idx < logp.size(); ++idx) {
    res.emplace_back(logp[idx], mr[idx]);
    if (wantsTypes) {
      (*atomTypes)[idx] = types[idx];
    }
    if (wantsLabels) {
      (*atomTypeLabels)[idx] = labels[idx];
    }
  }
  return res;
}

std::pair<double, double> crippenDescriptors(MolHolder &holder, bool includeHs,
                                             bool force) {
  std::pair<double, double> res;
  readMol(holder, [&](const RDMol &mol) {
    Descriptors::calcCrippenDescriptors(mol, res.first, res.second, includeHs,
                                        force);
  });
  return res;
}

std::pair<std::vector<double>, double> labuteASAContribs(MolHolder &holder,
                                                         bool includeHs,
                                                         bool force) {
  std::pair<std::vector<double>, double> res;
  readMol(holder, [&](const RDMol &mol) {
    res.first.resize(mol.getNumAtoms());
    Descriptors::getLabuteAtomContribs(mol, res.first, res.second, includeHs,
                                       force);
  });
  return res;
}

std::vector<double> tpsaContribs(MolHolder &holder, bool force,
                                 bool includeSandP) {
  std::vector<double> res;
  readMol(holder, [&](const RDMol &mol) {
    res.resize(mol.getNumAtoms());
    Descriptors::getTPSAAtomContribs(mol, res, force, includeSandP);
  });
  return res;
}

void defineMassDescriptors(nb::module_ &m) {
  define(m, "_CalcMolWt", Descriptors::calcAMW, "1.0.0", "onlyHeavy"_a = false,
         "Returns the molecule's average molecular weight.");
  define(m, "CalcExactMolWt", Descriptors::calcExactMW, "1.0.0",
         "onlyHeavy"_a = false,
         "Returns the molecule's exact molecular weight.");
  define(m, "CalcMolFormula", Descriptors::calcMolFormula, "1.3.0",
         "separateIsotopes"_a = false, "abbreviateHIsotopes"_a = true,
         "Returns the molecule's formula.\n\n"
         "With separateIsotopes, atoms with isotopes are listed apart, such "
         "as [13C]. abbreviateHIsotopes writes [2H] and [3H] as D and T.");
}

void defineCounts(nb::module_ &m) {
  using namespace Descriptors;
  define(m, "CalcNumAtoms", calcNumAtoms, NumAtomsVersion,
         "Returns the number of atoms, with implicit Hs.");
  define(m, "CalcNumHeavyAtoms", calcNumHeavyAtoms, NumHeavyAtomsVersion,
         "Returns the number of heavy atoms.");
  define(m, "CalcNumHeteroatoms", calcNumHeteroatoms, NumHeteroatomsVersion,
         "Returns the number of heteroatoms.");
  define(m, "CalcNumLipinskiHBD", calcLipinskiHBD, lipinskiHBDVersion,
         "Returns the number of Lipinski H-bond donors.");
  define(m, "CalcNumLipinskiHBA", calcLipinskiHBA, lipinskiHBAVersion,
         "Returns the number of Lipinski H-bond acceptors.");
  define(m, "CalcNumHBD", calcNumHBD, NumHBDVersion,
         "Returns the number of H-bond donors.");
  define(m, "CalcNumHBA", calcNumHBA, NumHBAVersion,
         "Returns the number of H-bond acceptors.");
  define(m, "CalcNumAmideBonds", calcNumAmideBonds, NumAmideBondsVersion,
         "Returns the number of amide bonds.");
  define(m, "CalcFractionCSP3", calcFractionCSP3, FractionCSP3Version,
         "Returns the fraction of the carbon atoms that are SP3 hybridized.");

  const char *rotatableBondsDoc =
      "Returns the number of rotatable bonds.\n\n"
      "strict is a NumRotatableBondsOptions, as for v1's function of the same "
      "name, or whether to use NumRotatableBondsOptions.Strict rather than "
      "NumRotatableBondsOptions.NonStrict.";
  define(
      m, "CalcNumRotatableBonds",
      static_cast<unsigned int (*)(const RDMol &, bool)>(calcNumRotatableBonds),
      NumRotatableBondsVersion, "strict"_a, rotatableBondsDoc);
  define(m, "CalcNumRotatableBonds",
         static_cast<unsigned int (*)(const RDMol &, NumRotatableBondsOptions)>(
             calcNumRotatableBonds),
         NumRotatableBondsVersion, "strict"_a = Default, rotatableBondsDoc);

  define(m, "CalcNumAtomStereoCenters", numAtomStereoCenters,
         NumAtomStereoCentersVersion,
         "Returns the number of atomic stereocenters, specified or not. "
         "Perceives stereochemistry on a copy if the molecule has none.");
  define(m, "CalcNumUnspecifiedAtomStereoCenters",
         numUnspecifiedAtomStereoCenters,
         NumUnspecifiedAtomStereoCentersVersion,
         "Returns the number of unspecified atomic stereocenters. Perceives "
         "stereochemistry on a copy if the molecule has none.");
}

void defineRingCounts(nb::module_ &m) {
  using namespace Descriptors;
  define(m, "CalcNumRings", calcNumRings, NumRingsVersion,
         "Returns the number of rings.");
  define(m, "CalcNumAromaticRings", calcNumAromaticRings,
         NumAromaticRingsVersion, "Returns the number of aromatic rings.");
  define(m, "CalcNumSaturatedRings", calcNumSaturatedRings,
         NumSaturatedRingsVersion, "Returns the number of saturated rings.");
  define(m, "CalcNumHeterocycles", calcNumHeterocycles, NumHeterocyclesVersion,
         "Returns the number of heterocycles.");
  define(m, "CalcNumAromaticHeterocycles", calcNumAromaticHeterocycles,
         NumAromaticHeterocyclesVersion,
         "Returns the number of aromatic heterocycles.");
  define(m, "CalcNumAromaticCarbocycles", calcNumAromaticCarbocycles,
         NumAromaticCarbocyclesVersion,
         "Returns the number of aromatic carbocycles.");
  define(m, "CalcNumSaturatedHeterocycles", calcNumSaturatedHeterocycles,
         NumSaturatedHeterocyclesVersion,
         "Returns the number of saturated heterocycles.");
  define(m, "CalcNumSaturatedCarbocycles", calcNumSaturatedCarbocycles,
         NumSaturatedCarbocyclesVersion,
         "Returns the number of saturated carbocycles.");
  define(m, "CalcNumAliphaticRings", calcNumAliphaticRings,
         NumAliphaticRingsVersion,
         "Returns the number of aliphatic rings, those with at least one bond "
         "that is not aromatic.");
  define(m, "CalcNumAliphaticHeterocycles", calcNumAliphaticHeterocycles,
         NumAliphaticHeterocyclesVersion,
         "Returns the number of aliphatic heterocycles, those with at least "
         "one bond that is not aromatic.");
  define(m, "CalcNumAliphaticCarbocycles", calcNumAliphaticCarbocycles,
         NumAliphaticCarbocyclesVersion,
         "Returns the number of aliphatic carbocycles, those with at least "
         "one bond that is not aromatic.");

  m.def("CalcNumSpiroAtoms", countAtoms<calcNumSpiroAtoms>, "mol"_a,
        "atoms"_a = nb::none(),
        "Returns the number of spiro atoms, those shared by rings that share "
        "no other atom. Adds the atoms' indices to the list atoms, if given.");
  m.attr("_CalcNumSpiroAtoms_version") = NumSpiroAtomsVersion;
  m.def("CalcNumBridgeheadAtoms", countAtoms<calcNumBridgeheadAtoms>, "mol"_a,
        "atoms"_a = nb::none(),
        "Returns the number of bridgehead atoms, those shared by rings that "
        "share at least two bonds. Adds the atoms' indices to the list atoms, "
        "if given.");
  m.attr("_CalcNumBridgeheadAtoms_version") = NumBridgeheadAtomsVersion;
}

void defineSurfaceDescriptors(nb::module_ &m) {
  using namespace Descriptors;
  define(m, "CalcLabuteASA", calcLabuteASA, labuteASAVersion,
         "includeHs"_a = true, "force"_a = false,
         "Returns Labute's approximate surface area. force has no effect.");
  m.def("_CalcLabuteASAContribs", labuteASAContribs, "mol"_a,
        "includeHs"_a = true, "force"_a = false,
        "Returns each atom's contribution to Labute's approximate surface "
        "area, and the implicit Hs' contribution. force has no effect.");
  define(m, "CalcTPSA", calcTPSA, tpsaVersion, "force"_a = false,
         "includeSandP"_a = false,
         "Returns the topological polar surface area, with S's and P's "
         "contributions if includeSandP is set. force has no effect.");
  m.def("_CalcTPSAContribs", tpsaContribs, "mol"_a, "force"_a = false,
        "includeSandP"_a = false,
        "Returns each atom's contribution to the topological polar surface "
        "area. force has no effect.");

  m.def("CalcCrippenDescriptors", crippenDescriptors, "mol"_a,
        "includeHs"_a = true, "force"_a = false,
        "Returns the Wildman-Crippen logP and molar refractivity. includeHs "
        "counts implicit Hs. force has no effect.");
  m.attr("_CalcCrippenDescriptors_version") = crippenVersion;
  m.def("_CalcCrippenContribs", crippenContribs, "mol"_a, "force"_a = false,
        "atomTypes"_a = nb::none(), "atomTypeLabels"_a = nb::none(),
        "Returns each atom's contributions to the Wildman-Crippen logP and "
        "molar refractivity, a pair for each atom.\n\n"
        "atomTypes and atomTypeLabels are lists with an item for each atom, "
        "which the atoms' types and their labels replace. force has no "
        "effect.");
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdMolDescriptors, m) {
  m.doc() =
      "RDKit v2's molecular descriptors, with v1's Python names. They take v2 "
      "molecules, give the values that v1's give, and store nothing on the "
      "molecule.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  RDKit::python::addV1Types(m, "rdkit.Chem.rdMolDescriptors",
                            {"NumRotatableBondsOptions"});

  RDKit::python::defineMassDescriptors(m);
  RDKit::python::defineCounts(m);
  RDKit::python::defineRingCounts(m);
  RDKit::python::defineSurfaceDescriptors(m);
}
