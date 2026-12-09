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

#include <GraphMol/CIPLabeler/V2/CIPLabeler.h>
#include <GraphMol/V2/RDMol.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::v2::python {
namespace {

using Selection = std::optional<std::vector<std::size_t>>;

//! The indices in \c values, or nothing for None. Needs the GIL.
Selection toSelection(nb::handle values, const char *name) {
  if (values.is_none()) {
    return std::nullopt;
  }
  std::vector<std::size_t> result;
  for (nb::handle item : nb::iter(values)) {
    std::size_t value = 0;
    if (!nb::try_cast(item, value)) {
      throw nb::type_error(
          (std::string(name) + " must hold non-negative integers").c_str());
    }
    result.push_back(value);
  }
  return result;
}

//! A bit for each of the molecule's \c size atoms or bonds, set for those
//! the selection holds.
boost::dynamic_bitset<> toBitset(const Selection &selection, std::size_t size,
                                 const char *name, const char *items) {
  boost::dynamic_bitset<> bits(size);
  if (!selection) {
    return bits;
  }
  for (const auto index : *selection) {
    if (index >= size) {
      throw nb::index_error((std::string(name) + " holds " +
                             std::to_string(index) + ", but the molecule has " +
                             std::to_string(size) + " " + items)
                                .c_str());
    }
    bits.set(index);
  }
  return bits;
}

void assignCIPLabels(MolHolder &holder, nb::handle atomsToLabel,
                     nb::handle bondsToLabel,
                     unsigned int maxRecursiveIterations) {
  const auto atoms = toSelection(atomsToLabel, "atomsToLabel");
  const auto bonds = toSelection(bondsToLabel, "bondsToLabel");
  writeMol(holder, [&](RDMol &mol) {
    if (!atoms && !bonds) {
      CIPLabeler::assignCIPLabels(mol, maxRecursiveIterations);
      return;
    }
    CIPLabeler::assignCIPLabels(
        mol, toBitset(atoms, mol.getNumAtoms(), "atomsToLabel", "atoms"),
        toBitset(bonds, mol.getNumBonds(), "bondsToLabel", "bonds"),
        maxRecursiveIterations);
  });
}

}  // namespace
}  // namespace RDKit::v2::python

NB_MODULE(rdCIPLabeler, m) {
  m.doc() =
      "RDKit v2's CIP labeler, with v1's Python names. It assigns the labels "
      "rdCIPLabeler does, to v2 molecules.";
  // v2.Mol, and v1's MaxIterationsExceeded, which v2 raises.
  nb::module_::import_("rdkit.Chem.v2.rdchem");
  m.attr("MaxIterationsExceeded") =
      nb::module_::import_("rdkit.Chem.rdCIPLabeler")
          .attr("MaxIterationsExceeded");

  m.def("AssignCIPLabels", &RDKit::v2::python::assignCIPLabels, "mol"_a,
        "atomsToLabel"_a = nb::none(), "bondsToLabel"_a = nb::none(),
        "maxRecursiveIterations"_a = 0u,
        "Assigns CIP labels to the molecule's stereocenters and stereo "
        "bonds, as rdCIPLabeler.AssignCIPLabels does, releasing the GIL.\n\n"
        "Each labeled atom and bond gets a _CIPCode property, and the "
        "molecule gets _CIPComputed when every atom and bond is labeled.\n\n"
        "Args:\n"
        "    mol: the v2.Mol to label, in place.\n"
        "    atomsToLabel: indices of the atoms to label. With bondsToLabel "
        "also None, every atom and bond is labeled; otherwise None selects "
        "no atoms.\n"
        "    bondsToLabel: indices of the bonds to label, as for "
        "atomsToLabel.\n"
        "    maxRecursiveIterations: the most recursive comparisons the "
        "labeling may make, or 0 for no limit. Highly symmetric molecules "
        "need the most.\n\n"
        "Raises:\n"
        "    MaxIterationsExceeded: past maxRecursiveIterations.\n"
        "    IndexError: for an index past the molecule's atoms or bonds.\n"
        "    TypeError: for a selection that holds anything but non-negative "
        "integers.");
}
