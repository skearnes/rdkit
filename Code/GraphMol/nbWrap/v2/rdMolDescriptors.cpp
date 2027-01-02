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
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/Descriptors/EState.h>
#include <GraphMol/Descriptors/GraphDescriptors.h>
#include <GraphMol/Descriptors/MiscDescriptors.h>
#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/Descriptors/OxidationNumbers.h>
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

//! Fills Python's list \c atomContribs, if given, with each atom's
//! contribution.
double hallKierAlpha(MolHolder &holder, std::optional<nb::list> atomContribs) {
  std::vector<double> contribs;
  const auto res = readMol(holder, [&contribs](const RDMol &mol) {
    contribs.resize(mol.getNumAtoms());
    return Descriptors::calcHallKierAlpha(mol, &contribs);
  });
  if (atomContribs) {
    if (nb::len(*atomContribs) != contribs.size()) {
      throw ValueErrorException(
          "length of atomContribs list != number of atoms");
    }
    for (std::size_t idx = 0; idx < contribs.size(); ++idx) {
      (*atomContribs)[idx] = contribs[idx];
    }
  }
  return res;
}

using Bins = std::optional<std::vector<double>>;
using BinnedAreas = std::vector<double> (*)(const RDMol &,
                                            const std::vector<double> *, bool);

//! Binds a function that bins the atoms' surface areas. As in v1, an empty list
//! of bins counts as not given.
template <BinnedAreas calculate>
std::vector<double> binnedAreas(MolHolder &holder, const Bins &bins,
                                bool force) {
  return readMol(holder, [&](const RDMol &mol) {
    return calculate(mol, bins && !bins->empty() ? &*bins : nullptr, force);
  });
}

//! Binds a function that bins by or sums EState indices.
template <std::vector<double> (*calculate)(const RDMol &,
                                           const std::vector<double> *)>
std::vector<double> binnedEStates(MolHolder &holder, const Bins &bins) {
  return readMol(holder, [&](const RDMol &mol) {
    return calculate(mol, bins ? &*bins : nullptr);
  });
}

using DistanceArray =
    nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

//! Calls \c calculate with the molecule and the distances in \c dMat, or a null
//! pointer without one.
template <class F>
double withDistances(MolHolder &holder,
                     const std::optional<DistanceArray> &dMat, F &&calculate) {
  // a copy, since other threads can change the array
  std::vector<double> distances;
  if (dMat) {
    distances.assign(dMat->data(), dMat->data() + dMat->size());
  }
  return readMol(holder, [&](const RDMol &mol) {
    if (dMat && (dMat->shape(0) != mol.getNumAtoms() ||
                 dMat->shape(1) != mol.getNumAtoms())) {
      throw ValueErrorException(
          "the distance matrix must have shape (nAtoms, nAtoms)");
    }
    return calculate(mol, dMat ? distances.data() : nullptr);
  });
}

void defineMassDescriptors(nb::module_ &m) {
  define(m, "_CalcMolWt", Descriptors::calcAMW, "1.0.0", "onlyHeavy"_a = false,
         "Returns the molecule's average molecular weight.");
  define(m, "CalcExactMolWt", Descriptors::calcExactMW, "1.0.0",
         "onlyHeavy"_a = false,
         "Returns the molecule's exact molecular weight.");
  define(m, "CalcHeavyAtomMolWt", Descriptors::calcHeavyAtomMolWt,
         Descriptors::HeavyAtomMolWtVersion,
         "Returns the average molecular weight without hydrogens.");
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

  const std::string binsDoc =
      " bins has the upper bounds of every bin but the last, in increasing "
      "order. force has no effect.";
  m.def("SlogP_VSA_", binnedAreas<calcSlogP_VSA>, "mol"_a,
        "bins"_a = nb::none(), "force"_a = false,
        ("Returns the surface areas of the atoms, binned by contribution to "
         "the Wildman-Crippen logP." +
         binsDoc)
            .c_str());
  m.def("SMR_VSA_", binnedAreas<calcSMR_VSA>, "mol"_a, "bins"_a = nb::none(),
        "force"_a = false,
        ("Returns the surface areas of the atoms, binned by contribution to "
         "the Wildman-Crippen molar refractivity." +
         binsDoc)
            .c_str());
  m.def("PEOE_VSA_", binnedAreas<calcPEOE_VSA>, "mol"_a, "bins"_a = nb::none(),
        "force"_a = false,
        ("Returns the surface areas of the atoms, binned by Gasteiger "
         "charge." +
         binsDoc)
            .c_str());
  m.def(
      "CustomProp_VSA_",
      [](MolHolder &holder, const std::string &customPropName,
         const std::vector<double> &bins, bool force) {
        return readMol(holder, [&](const RDMol &mol) {
          return calcCustomProp_VSA(mol, customPropName, bins, force);
        });
      },
      "mol"_a, "customPropName"_a, "bins"_a, "force"_a = false,
      ("Returns the surface areas of the atoms, binned by the atom property "
       "customPropName, a float. Atoms without it count as 1." +
       binsDoc)
          .c_str());
}

void defineTopologicalDescriptors(nb::module_ &m) {
  using namespace Descriptors;
  const std::string reference = "Rev. Comp. Chem. vol 2, 367-422 (1991)";
  const std::string chivDoc = "From equations (5), (9), and (10) of " +
                              reference + ". force has no effect.";
  const std::string chinDoc =
      "Like the function whose name ends in v, with the number of valence "
      "electrons rather than the valence, which matters for atoms past the "
      "first row. force has no effect.";
  const auto defineChi =
      [&m](const char *name, double (*func)(const RDMol &, bool),
           const std::string &version, const std::string &doc) {
        define(m, name, func, version, "force"_a = false, doc.c_str());
      };
  defineChi("CalcChi0v", calcChi0v, chi0vVersion, chivDoc);
  defineChi("CalcChi1v", calcChi1v, chi1vVersion, chivDoc);
  defineChi("CalcChi2v", calcChi2v, chi2vVersion, chivDoc);
  defineChi("CalcChi3v", calcChi3v, chi3vVersion, chivDoc);
  defineChi("CalcChi4v", calcChi4v, chi4vVersion, chivDoc);
  define(m, "CalcChiNv", calcChiNv, chiNvVersion, "n"_a, "force"_a = false,
         chivDoc.c_str());
  defineChi("CalcChi0n", calcChi0n, chi0nVersion, chinDoc);
  defineChi("CalcChi1n", calcChi1n, chi1nVersion, chinDoc);
  defineChi("CalcChi2n", calcChi2n, chi2nVersion, chinDoc);
  defineChi("CalcChi3n", calcChi3n, chi3nVersion, chinDoc);
  defineChi("CalcChi4n", calcChi4n, chi4nVersion, chinDoc);
  define(m, "CalcChiNn", calcChiNn, chiNnVersion, "n"_a, "force"_a = false,
         chinDoc.c_str());
  define(m, "CalcChi0", calcChi0, chi0Version,
         ("From equations (1), (9), and (10) of " + reference + ".").c_str());
  define(m, "CalcChi1", calcChi1, chi1Version,
         ("From equations (1), (11), and (12) of " + reference + ".").c_str());

  const std::string hybridizationDoc =
      " It depends on the atoms' hybridization, so other implementations can "
      "give other values.";
  m.def("CalcHallKierAlpha", hallKierAlpha, "mol"_a,
        "atomContribs"_a = nb::none(),
        ("Returns the Hall-Kier alpha, from equation (58) of " + reference +
         "." + hybridizationDoc +
         "\n\natomContribs is a list with an item for each atom, which the "
         "atoms' contributions replace.")
            .c_str());
  m.attr("_CalcHallKierAlpha_version") = hallKierAlphaVersion;
  define(
      m, "CalcKappa1", calcKappa1, kappa1Version,
      ("From equations (58) and (59) of " + reference + "." + hybridizationDoc)
          .c_str());
  define(
      m, "CalcKappa2", calcKappa2, kappa2Version,
      ("From equations (58) and (60) of " + reference + "." + hybridizationDoc)
          .c_str());
  define(m, "CalcKappa3", calcKappa3, kappa3Version,
         ("From equations (58), (61), and (62) of " + reference + "." +
          hybridizationDoc)
             .c_str());
  define(m, "CalcPhi", calcPhi, PhiVersion,
         ("Returns the Kier Phi, from Quantitative Structure-Activity "
          "Relationships 8, 221-224 (1989)." +
          hybridizationDoc)
             .c_str());

  m.def(
      "CalcBalabanJ",
      [](MolHolder &holder, const std::optional<DistanceArray> &dMat) {
        return withDistances(holder, dMat,
                             [](const RDMol &mol, const double *distances) {
                               return calcBalabanJ(mol, distances);
                             });
      },
      "mol"_a, "dMat"_a = nb::none(),
      "Returns Balaban's J (Chem. Phys. Lett. vol 89, 399-404 (1982)). dMat "
      "is an (atoms, atoms) distance matrix to use in place of the one "
      "weighted by bond order.");
  m.attr("_CalcBalabanJ_version") = balabanJVersion;
  m.def(
      "CalcBertzCT",
      [](MolHolder &holder, unsigned int cutoff,
         const std::optional<DistanceArray> &dMat) {
        return withDistances(
            holder, dMat, [cutoff](const RDMol &mol, const double *distances) {
              return calcBertzCT(mol, cutoff, distances);
            });
      },
      "mol"_a, "cutoff"_a = 100, "dMat"_a = nb::none(),
      "Returns Bertz's complexity index (J. Am. Chem. Soc. vol 103, 3599-3601 "
      "(1981)). dMat is an (atoms, atoms) distance matrix to assign the "
      "symmetry classes from, in place of the one weighted by bond order.");
  m.attr("_CalcBertzCT_version") = bertzCTVersion;
#ifdef RDK_HAS_EIGEN3
  m.def(
      "CalcIpc",
      [](MolHolder &holder, bool avg,
         const std::optional<DistanceArray> &dMat) {
        return withDistances(holder, dMat,
                             [avg](const RDMol &mol, const double *distances) {
                               return calcIpc(mol, avg, distances);
                             });
      },
      "mol"_a, "avg"_a = false, "dMat"_a = nb::none(),
      "Returns the information content of the coefficients of the "
      "characteristic polynomial of the adjacency matrix (equation 6 of "
      "Bonchev and Trinajstic, J. Chem. Phys. vol 67, 4517-4533 (1977)), "
      "divided by the total population if avg is set. dMat is an (atoms, "
      "atoms) distance matrix whose entries equal to 1 give the adjacency "
      "matrix.");
  m.attr("_CalcIpc_version") = ipcVersion;
  m.def(
      "CalcAvgIpc",
      [](MolHolder &holder, const std::optional<DistanceArray> &dMat) {
        return withDistances(holder, dMat,
                             [](const RDMol &mol, const double *distances) {
                               return calcAvgIpc(mol, distances);
                             });
      },
      "mol"_a, "dMat"_a = nb::none(), "Returns CalcIpc with avg set.");
  m.attr("_CalcAvgIpc_version") = avgIpcVersion;
#endif

  m.def(
      "MQNs_",
      [](MolHolder &holder, bool force) {
        return readMol(
            holder, [force](const RDMol &mol) { return calcMQNs(mol, force); });
      },
      "mol"_a, "force"_a = false,
      "Returns the molecular quantum numbers (ChemMedChem vol 4, 1803-1805 "
      "(2009)). force has no effect.");
  define(m, "CalcFpDensityMorgan", calcFpDensityMorgan, FpDensityMorganVersion,
         "radius"_a,
         "Returns the number of distinct elements of the Morgan count "
         "fingerprint per heavy atom.");
}

void defineElectronicDescriptors(nb::module_ &m) {
  using namespace Descriptors;
  const std::string reference =
      " (Hall, Mohney, and Kier, J. Chem. Inf. Comput. Sci. vol 31, 76-81 "
      "(1991)).";
  define(m, "CalcEStateIndices", calcEStateIndices, EStateIndicesVersion,
         ("Returns the atoms' EState indices" + reference).c_str());
  m.def(
      "CalcEStates",
      [](MolHolder &holder) {
        return readMol(holder,
                       [](const RDMol &mol) { return calcEStates(mol); });
      },
      "mol"_a,
      ("Returns an EStates with the extremes of the atoms' EState indices" +
       reference)
          .c_str());
  define(m, "CalcMaxEStateIndex", calcMaxEStateIndex, MaxEStateIndexVersion,
         "Returns the largest EState index.");
  define(m, "CalcMinEStateIndex", calcMinEStateIndex, MinEStateIndexVersion,
         "Returns the smallest EState index.");
  define(m, "CalcMaxAbsEStateIndex", calcMaxAbsEStateIndex,
         MaxAbsEStateIndexVersion,
         "Returns the largest absolute EState index.");
  define(m, "CalcMinAbsEStateIndex", calcMinAbsEStateIndex,
         MinAbsEStateIndexVersion,
         "Returns the smallest absolute EState index.");
  m.def("CalcEState_VSA", binnedEStates<calcEState_VSA>, "mol"_a,
        "bins"_a = nb::none(),
        "Returns the surface areas of the atoms, binned by EState index.");
  m.attr("_CalcEState_VSA_version") = EState_VSAVersion;
  m.def("CalcVSA_EState", binnedEStates<calcVSA_EState>, "mol"_a,
        "bins"_a = nb::none(),
        "Returns the EState indices of the atoms, binned by surface area.");
  m.attr("_CalcVSA_EState_version") = VSA_EStateVersion;

  define(m, "CalcNumValenceElectrons", calcNumValenceElectrons,
         NumValenceElectronsVersion,
         "Returns the number of valence electrons.");
  define(m, "CalcNumRadicalElectrons", calcNumRadicalElectrons,
         NumRadicalElectronsVersion,
         "Returns the number of radical electrons.");
  const std::string emptyDoc =
      " A molecule without atoms has a maximum of -500 and a minimum of 500.";
  m.def(
      "CalcPartialCharges",
      [](MolHolder &holder) {
        return readMol(
            holder, [](const RDMol &mol) { return calcPartialCharges(mol); });
      },
      "mol"_a,
      ("Returns a PartialCharges with the extremes of the atoms' Gasteiger "
       "charges." +
       emptyDoc)
          .c_str());
  define(m, "CalcMaxPartialCharge", calcMaxPartialCharge,
         MaxPartialChargeVersion,
         ("Returns the largest Gasteiger charge." + emptyDoc).c_str());
  define(m, "CalcMinPartialCharge", calcMinPartialCharge,
         MinPartialChargeVersion,
         ("Returns the smallest Gasteiger charge." + emptyDoc).c_str());
  define(m, "CalcMaxAbsPartialCharge", calcMaxAbsPartialCharge,
         MaxAbsPartialChargeVersion,
         "Returns the larger absolute value of the extremes of the atoms' "
         "Gasteiger charges.");
  define(m, "CalcMinAbsPartialCharge", calcMinAbsPartialCharge,
         MinAbsPartialChargeVersion,
         "Returns the smaller absolute value of the extremes of the atoms' "
         "Gasteiger charges.");
  m.def(
      "CalcOxidationNumbers",
      [](MolHolder &holder) {
        writeMol(holder, [](RDMol &mol) { calcOxidationNumbers(mol); });
      },
      "mol"_a,
      "Sets each atom's property OxidationNumber to its oxidation number, from "
      "Pauling electronegativities.");
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdMolDescriptors, m) {
  m.doc() =
      "RDKit v2's molecular descriptors, with v1's Python names. They take v2 "
      "molecules, give the values that v1's give, and store nothing on the "
      "molecule, except for CalcOxidationNumbers.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  RDKit::python::addV1Types(
      m, "rdkit.Chem.rdMolDescriptors",
      {"NumRotatableBondsOptions", "EStates", "PartialCharges"});

  RDKit::python::defineMassDescriptors(m);
  RDKit::python::defineCounts(m);
  RDKit::python::defineRingCounts(m);
  RDKit::python::defineSurfaceDescriptors(m);
  RDKit::python::defineTopologicalDescriptors(m);
  RDKit::python::defineElectronicDescriptors(m);
}
