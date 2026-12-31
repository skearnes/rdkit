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
#include <nanobind/stl/string.h>

#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <RDGeneral/types.h>

#include <string>

#include "Arrays.h"
#include "AtomBond.h"
#include "MolHolder.h"
#include "Properties.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::v2::python {
namespace {

const char *molDoc = R"DOC(A molecule stored as RDKit v2's flat arrays.

Constructed from a v1 Chem.Mol, which is converted, or from another v2.Mol,
which is copied. Calls that only read a molecule may run on it from several
threads at once; a call that changes it waits for them.)DOC";

RDMol copyOf(MolHolder &holder) {
  return readMol(holder, [](const RDMol &mol) { return RDMol(mol); });
}

nb::class_<MolHolder> defineMol(nb::module_ &m) {
  return nb::class_<MolHolder>(m, "Mol", molDoc)
      .def(
          "__init__",
          // v1's bindings hold the GIL while they change a molecule, so the
          // conversion keeps it to read the v1 molecule safely.
          [](MolHolder *self, const ROMol &mol) {
            new (self) MolHolder(toRDMol(mol));
          },
          "mol"_a, "Converts a v1 Chem.Mol.")
      .def(
          "__init__",
          [](MolHolder *self, MolHolder &other) {
            new (self) MolHolder(copyOf(other));
          },
          "mol"_a, "Copies a v2.Mol.")
      .def(
          "__copy__",
          [](MolHolder &self) { return new MolHolder(copyOf(self)); },
          nb::rv_policy::take_ownership)
      .def(
          "__deepcopy__",
          [](MolHolder &self, nb::dict) { return new MolHolder(copyOf(self)); },
          "memo"_a, nb::rv_policy::take_ownership)
      .def(
          "ToV1",
          [](MolHolder &self) -> ROMol * {
            return new RWMol(
                readMol(self, [](const RDMol &mol) { return toRWMol(mol); }));
          },
          nb::rv_policy::take_ownership,
          "Returns a v1 Chem.Mol converted from this molecule.")
      .def(
          "GetNumAtoms",
          [](MolHolder &self, bool onlyExplicit) {
            return readMol(
                self,
                [onlyExplicit](const RDMol &mol) {
                  return mol.getNumAtoms(onlyExplicit);
                },
                false);
          },
          "onlyExplicit"_a = true,
          "Returns the number of atoms, counting implicit hydrogens unless "
          "onlyExplicit is True.")
      .def(
          "GetNumHeavyAtoms",
          [](MolHolder &self) {
            return readMol(
                self, [](const RDMol &mol) { return mol.getNumHeavyAtoms(); },
                false);
          },
          "Returns the number of atoms with an atomic number above 1, which "
          "counts neither hydrogens nor dummy atoms.")
      .def(
          "GetNumBonds",
          [](MolHolder &self, bool onlyHeavy) {
            return readMol(
                self,
                [onlyHeavy](const RDMol &mol) {
                  return mol.getNumBonds(onlyHeavy);
                },
                false);
          },
          "onlyHeavy"_a = true,
          "Returns the number of bonds, counting bonds to implicit hydrogens "
          "unless onlyHeavy is True.")
      .def(
          "GetNumConformers",
          [](MolHolder &self) {
            return readMol(
                self, [](const RDMol &mol) { return mol.getNumConformers(); },
                false);
          },
          "Returns the number of conformers.")
      .def(
          "SetName",
          [](MolHolder &self, const std::string &name) {
            setProperty(self, std::string(common_properties::_Name), name,
                        false);
          },
          "name"_a, "Sets the molecule's name, its _Name property.")
      .def(
          "GetName",
          [](MolHolder &self) {
            return readMol(
                self,
                [](const RDMol &mol) {
                  std::string name;
                  mol.getMolPropIfPresent(common_properties::_Name, name);
                  return name;
                },
                false);
          },
          "Returns the molecule's name, or an empty string without one.")
      .def(
          "ClearComputedProps",
          [](MolHolder &self, bool includeRings) {
            writeMol(self, [includeRings](RDMol &mol) {
              mol.clearComputedProps(includeRings);
            });
          },
          "includeRings"_a = true,
          "Removes the computed properties, and the rings found if "
          "includeRings is True.");
}

}  // namespace
}  // namespace RDKit::v2::python

NB_MODULE(rdchem, m) {
  m.doc() = "RDKit v2's molecule, with v1's Python names.";
  // Registers the v1 types these bindings take and return (Mol, RingInfo,
  // and the atom and bond enums) and v1's exception translators, which v2's
  // shared C++ exceptions go through.
  nb::module_::import_("rdkit.Chem.rdchem");
  auto mol = RDKit::v2::python::defineMol(m);
  RDKit::v2::python::defineAtomsAndBonds(m, mol);
  RDKit::v2::python::defineArrays(mol);
  RDKit::v2::python::defineProperties(mol);
}
