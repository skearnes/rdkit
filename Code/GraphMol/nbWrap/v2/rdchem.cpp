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
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>

#include <GraphMol/MolPickler.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <RDGeneral/types.h>

#include <string>
#include <utility>

#include "Arrays.h"
#include "AtomBond.h"
#include "Conformers.h"
#include "MolHolder.h"
#include "Properties.h"
#include "StereoGroups.h"
#include "SubstanceGroups.h"
#include "Substruct.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

const char *molDoc = R"DOC(A molecule stored as RDKit v2's flat arrays.

Constructed empty, from a v1 Mol, which is converted, from another v2 Mol,
which is copied, or from the bytes that ToBinary returns. It has the methods of v1's RWMol that add and
remove atoms and bonds. As a context manager, it makes the removals in the
block together when the block ends, or none of them if it raises. Calls that
only read a molecule may run on it from several threads at once; a call that
changes it waits for them.)DOC";

RDMol copyOf(MolHolder &holder) {
  return readMol(holder, [](const RDMol &mol) { return RDMol(mol); });
}

RDMol fromBinary(const nb::bytes &pickle, unsigned int propertyFlags) {
  const std::string bytes(pickle.c_str(), pickle.size());
  const nb::gil_scoped_release release;
  RDMol mol;
  MolPickler::molFromPickle(bytes, mol, propertyFlags);
  return mol;
}

nb::bytes toBinary(MolHolder &holder, unsigned int propertyFlags) {
  const std::string pickle = readMol(holder, [propertyFlags](const RDMol &mol) {
    std::string result;
    MolPickler::pickleMol(mol, result, propertyFlags);
    return result;
  });
  return nb::bytes(pickle.data(), pickle.size());
}

void commitBatchEdit(MolHolder &holder) {
  writeMol(holder, [](RDMol &mol) { mol.commitBatchEdit(); });
}

void rollbackBatchEdit(MolHolder &holder) {
  writeMol(holder, [](RDMol &mol) { mol.rollbackBatchEdit(); }, false);
}

nb::class_<MolHolder> defineMol(nb::module_ &m) {
  return nb::class_<MolHolder>(m, "Mol", molDoc)
      .def(
          "__init__", [](MolHolder *self) { new (self) MolHolder(RDMol()); },
          "Makes a molecule without atoms.")
      .def(
          "__init__",
          // v1's bindings hold the GIL while they change a molecule, so the
          // conversion keeps it to read the v1 molecule safely.
          [](MolHolder *self, const ROMol &mol) {
            new (self) MolHolder(toRDMol(mol));
          },
          "mol"_a, "Converts a v1 Mol.")
      .def(
          "__init__",
          [](MolHolder *self, MolHolder &other) {
            new (self) MolHolder(copyOf(other));
          },
          "mol"_a, "Copies a v2 Mol.")
      .def(
          "__init__",
          [](MolHolder *self, const nb::bytes &pickle) {
            new (self) MolHolder(fromBinary(pickle, PicklerOps::AllProps));
          },
          "pklString"_a,
          "Reads the bytes that a v2 Mol's ToBinary returns. Those of a v1 "
          "Mol raise RuntimeError.")
      .def(
          "__init__",
          [](MolHolder *self, const nb::bytes &pickle,
             unsigned int propertyFlags) {
            new (self) MolHolder(fromBinary(pickle, propertyFlags));
          },
          "pklString"_a, "propertyFlags"_a,
          "Reads the bytes that a v2 Mol's ToBinary returns, with the "
          "properties that propertyFlags, a combination of "
          "PropertyPickleOptions, names.")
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
          "Returns a v1 Mol converted from this molecule.")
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

void definePickling(nb::class_<MolHolder> &mol) {
  mol.def(
         "ToBinary",
         [](MolHolder &self) {
           return toBinary(self, MolPickler::getDefaultPickleProperties());
         },
         "Returns the molecule as bytes, from which Mol makes a copy, with the "
         "properties that GetDefaultPickleProperties names.")
      .def(
          "ToBinary",
          [](MolHolder &self, unsigned int propertyFlags) {
            return toBinary(self, propertyFlags);
          },
          "propertyFlags"_a,
          "Returns the molecule as bytes, with the properties that "
          "propertyFlags, a combination of PropertyPickleOptions, names.")
      .def("__getstate__",
           [](nb::handle_t<MolHolder> self) {
             return nb::make_tuple(
                 toBinary(nb::cast<MolHolder &>(self),
                          MolPickler::getDefaultPickleProperties()),
                 nb::getattr(self, "__dict__", nb::dict()));
           })
      .def("__setstate__", [](MolHolder &self,
                              const std::pair<nb::bytes, nb::dict> &state) {
        new (&self) MolHolder(fromBinary(state.first, PicklerOps::AllProps));
        // Only a subclass's instances have attributes.
        if (state.second.size() > 0) {
          nb::cast<nb::dict>(ownerOf(self).attr("__dict__"))
              .update(state.second);
        }
      });
}

// v1's RWMol methods. A short call holds the GIL, as in MolHolder.h.
void defineEditing(nb::class_<MolHolder> &mol) {
  mol.def(
         "AddBond",
         [](MolHolder &self, uint32_t beginAtomIdx, uint32_t endAtomIdx,
            Bond::BondType order) {
           return writeMol(
               self,
               [=](RDMol &rdmol) {
                 rdmol.addBond(beginAtomIdx, endAtomIdx, order);
                 rdmol.getAtom(beginAtomIdx).clearPropertyCache();
                 rdmol.getAtom(endAtomIdx).clearPropertyCache();
                 return rdmol.getNumBonds();
               },
               false);
         },
         "beginAtomIdx"_a, "endAtomIdx"_a, "order"_a = Bond::UNSPECIFIED,
         "Adds a bond and returns the new number of bonds. An aromatic bond "
         "makes its atoms aromatic. Clears the atoms' computed valences.")
      .def(
          "RemoveAtom",
          [](MolHolder &self, uint32_t idx) {
            writeMol(
                self, [idx](RDMol &rdmol) { rdmol.removeAtom(idx); }, false);
          },
          "idx"_a,
          "Removes an atom and its bonds. The atoms and bonds obtained from "
          "the molecule before then raise RuntimeError when used.")
      .def(
          "RemoveBond",
          [](MolHolder &self, uint32_t idx1, uint32_t idx2) {
            writeMol(
                self,
                [idx1, idx2](RDMol &rdmol) {
                  // removeBond ignores the index that stands for no bond.
                  rdmol.removeBond(rdmol.getBondIndexBetweenAtoms(idx1, idx2));
                },
                false);
          },
          "idx1"_a, "idx2"_a,
          "Removes the bond between two atoms, if there is one. The bonds "
          "obtained from the molecule before then raise RuntimeError when "
          "used.")
      .def(
          "InsertMol",
          [](MolHolder &self, MolHolder &other) {
            writeMolFrom(self, other,
                         [&self](RDMol &rdmol, const RDMol &source) {
                           // Inserting stereo groups can reorder the molecule's
                           // own.
                           const auto *added = source.getStereoGroups();
                           self.removals.stereoGroups +=
                               added && added->getNumGroups() > 0;
                           rdmol.insertMol(source);
                         });
          },
          "mol"_a,
          "Adds copies of another molecule's atoms, bonds, stereo groups, and "
          "substance groups. A molecule without conformers takes the other's; "
          "one with as many as the other takes the added atoms' positions.")
      .def(
          "BeginBatchEdit",
          [](MolHolder &self) {
            writeMol(self, [](RDMol &rdmol) { rdmol.beginBatchEdit(); }, false);
          },
          "Begins a batch edit: RemoveAtom and RemoveBond take effect at "
          "CommitBatchEdit, so indices stay as they are until then.")
      .def("CommitBatchEdit", &commitBatchEdit,
           "Ends a batch edit and makes its removals.")
      .def("RollbackBatchEdit", &rollbackBatchEdit,
           "Ends a batch edit without its removals. Atoms and bonds added "
           "during it stay.")
      .def(
          "__enter__",
          [](nb::handle_t<MolHolder> self) {
            writeMol(
                nb::cast<MolHolder &>(self),
                [](RDMol &rdmol) { rdmol.beginBatchEdit(); }, false);
            return nb::borrow(self);
          },
          "Begins a batch edit.")
      .def(
          "__exit__",
          [](MolHolder &self, nb::object excType, nb::object, nb::object) {
            if (excType.is_none()) {
              commitBatchEdit(self);
            } else {
              rollbackBatchEdit(self);
            }
            return false;
          },
          "excType"_a = nb::none(), "excValue"_a = nb::none(),
          "traceback"_a = nb::none(),
          "Ends the batch edit, without its removals if the block raised.")
      .def(
          "UpdatePropertyCache",
          [](MolHolder &self, bool strict) {
            writeMol(self, [strict](RDMol &rdmol) {
              rdmol.updatePropertyCache(strict);
            });
          },
          "strict"_a = true,
          "Computes the atoms' valences and implicit hydrogens. With strict, "
          "a valence that is not allowed raises AtomValenceException.")
      .def(
          "NeedsUpdatePropertyCache",
          [](MolHolder &self) {
            return readMol(self, [](const RDMol &rdmol) {
              return rdmol.needsUpdatePropertyCache();
            });
          },
          "Returns whether any atom's valences are yet to be computed.")
      .def(
          "ClearPropertyCache",
          [](MolHolder &self) {
            writeMol(self, [](RDMol &rdmol) { rdmol.clearPropertyCache(); });
          },
          "Clears the atoms' computed valences and implicit hydrogens.");
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdchem, m) {
  m.doc() = "RDKit v2's molecule, with v1's Python names.";
  // This also registers v1's Mol, which v2's converts to and from, and v1's
  // exception translators, which v2's shared C++ exceptions go through.
  RDKit::python::addV1Types(m, "rdkit.Chem.rdchem",
                            {"AtomKekulizeException",
                             "AtomMonomerInfo",
                             "AtomMonomerType",
                             "AtomPDBResidueInfo",
                             "AtomSanitizeException",
                             "AtomValenceException",
                             "BondDir",
                             "BondStereo",
                             "BondType",
                             "ChiralType",
                             "ConformerException",
                             "GetDefaultPickleProperties",
                             "HybridizationType",
                             "KekulizeException",
                             "MolSanitizeException",
                             "PropertyPickleOptions",
                             "RingInfo",
                             "SetDefaultPickleProperties",
                             "StereoDescriptor",
                             "StereoGroupType",
                             "StereoInfo",
                             "StereoSpecified",
                             "StereoType",
                             "SubstructMatchParameters"});
  auto mol = RDKit::python::defineMol(m);
  RDKit::python::defineAtomsAndBonds(m, mol);
  RDKit::python::defineConformers(m, mol);
  RDKit::python::defineStereoGroups(m, mol);
  RDKit::python::defineSubstanceGroups(m);
  RDKit::python::definePickling(mol);
  RDKit::python::defineEditing(mol);
  RDKit::python::defineArrays(mol);
  RDKit::python::defineProperties(mol);
  RDKit::python::defineSubstructureSearch(mol);
}
