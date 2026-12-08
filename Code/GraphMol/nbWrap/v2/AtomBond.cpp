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
#include <nanobind/stl/vector.h>

#include <GraphMol/GraphMolEnums.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RingInfo.h>

#include <cstdint>
#include <limits>
#include <vector>

#include "AtomBond.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::v2::python {
namespace {

using AtomEnums::NeighborType;

//! An atom of a v2.Mol: the Python molecule, which it keeps alive, and the
//! atom's index. It holds no pointer into the molecule's arrays.
struct AtomHandle {
  nb::object owner;
  uint32_t index;
};

//! A bond of a v2.Mol, held as AtomHandle holds an atom.
struct BondHandle {
  nb::object owner;
  uint32_t index;
};

template <class Handle, class F>
auto readHandle(Handle &handle, F &&f) {
  auto &holder = nb::cast<MolHolder &>(handle.owner);
  return readMol(
      holder,
      [&f, index = handle.index](const RDMol &mol) { return f(mol, index); },
      false);
}

template <class Handle, class F>
auto writeHandle(Handle &handle, F &&f) {
  auto &holder = nb::cast<MolHolder &>(handle.owner);
  return writeMol(
      holder, [&f, index = handle.index](RDMol &mol) { return f(mol, index); },
      false);
}

template <auto Getter>
auto atomField(AtomHandle &atom) {
  return readHandle(atom, [](const RDMol &mol, uint32_t index) {
    return (mol.getAtom(index).*Getter)();
  });
}

template <auto Getter>
auto bondField(BondHandle &bond) {
  return readHandle(bond, [](const RDMol &mol, uint32_t index) {
    return (mol.getBond(index).*Getter)();
  });
}

nb::object ownerOf(MolHolder &holder) { return nb::find(&holder); }

std::vector<AtomHandle> atomHandles(const nb::object &owner,
                                    const std::vector<uint32_t> &indices) {
  std::vector<AtomHandle> res;
  res.reserve(indices.size());
  for (auto index : indices) {
    res.push_back({owner, index});
  }
  return res;
}

std::vector<BondHandle> bondHandles(const nb::object &owner,
                                    const std::vector<uint32_t> &indices) {
  std::vector<BondHandle> res;
  res.reserve(indices.size());
  for (auto index : indices) {
    res.push_back({owner, index});
  }
  return res;
}

std::vector<uint32_t> range(uint32_t count) {
  std::vector<uint32_t> res(count);
  for (uint32_t i = 0; i < count; ++i) {
    res[i] = i;
  }
  return res;
}

void defineEnums(nb::module_ &m) {
  nb::enum_<AtomEnums::HybridizationType>(m, "HybridizationType")
      .value("UNSPECIFIED", AtomEnums::UNSPECIFIED)
      .value("S", AtomEnums::S)
      .value("SP", AtomEnums::SP)
      .value("SP2", AtomEnums::SP2)
      .value("SP3", AtomEnums::SP3)
      .value("SP2D", AtomEnums::SP2D)
      .value("SP3D", AtomEnums::SP3D)
      .value("SP3D2", AtomEnums::SP3D2)
      .value("OTHER", AtomEnums::OTHER);
  nb::enum_<AtomEnums::ChiralType>(m, "ChiralType")
      .value("CHI_UNSPECIFIED", AtomEnums::CHI_UNSPECIFIED)
      .value("CHI_TETRAHEDRAL_CW", AtomEnums::CHI_TETRAHEDRAL_CW)
      .value("CHI_TETRAHEDRAL_CCW", AtomEnums::CHI_TETRAHEDRAL_CCW)
      .value("CHI_OTHER", AtomEnums::CHI_OTHER)
      .value("CHI_TETRAHEDRAL", AtomEnums::CHI_TETRAHEDRAL)
      .value("CHI_ALLENE", AtomEnums::CHI_ALLENE)
      .value("CHI_SQUAREPLANAR", AtomEnums::CHI_SQUAREPLANAR)
      .value("CHI_TRIGONALBIPYRAMIDAL", AtomEnums::CHI_TRIGONALBIPYRAMIDAL)
      .value("CHI_OCTAHEDRAL", AtomEnums::CHI_OCTAHEDRAL);
  nb::enum_<BondEnums::BondType>(m, "BondType")
      .value("UNSPECIFIED", BondEnums::UNSPECIFIED)
      .value("SINGLE", BondEnums::SINGLE)
      .value("DOUBLE", BondEnums::DOUBLE)
      .value("TRIPLE", BondEnums::TRIPLE)
      .value("QUADRUPLE", BondEnums::QUADRUPLE)
      .value("QUINTUPLE", BondEnums::QUINTUPLE)
      .value("HEXTUPLE", BondEnums::HEXTUPLE)
      .value("ONEANDAHALF", BondEnums::ONEANDAHALF)
      .value("TWOANDAHALF", BondEnums::TWOANDAHALF)
      .value("THREEANDAHALF", BondEnums::THREEANDAHALF)
      .value("FOURANDAHALF", BondEnums::FOURANDAHALF)
      .value("FIVEANDAHALF", BondEnums::FIVEANDAHALF)
      .value("AROMATIC", BondEnums::AROMATIC)
      .value("IONIC", BondEnums::IONIC)
      .value("HYDROGEN", BondEnums::HYDROGEN)
      .value("THREECENTER", BondEnums::THREECENTER)
      .value("DATIVEONE", BondEnums::DATIVEONE)
      .value("DATIVE", BondEnums::DATIVE)
      .value("DATIVEL", BondEnums::DATIVEL)
      .value("DATIVER", BondEnums::DATIVER)
      .value("OTHER", BondEnums::OTHER)
      .value("ZERO", BondEnums::ZERO);
  nb::enum_<BondEnums::BondDir>(m, "BondDir")
      .value("NONE", BondEnums::NONE)
      .value("BEGINWEDGE", BondEnums::BEGINWEDGE)
      .value("BEGINDASH", BondEnums::BEGINDASH)
      .value("ENDDOWNRIGHT", BondEnums::ENDDOWNRIGHT)
      .value("ENDUPRIGHT", BondEnums::ENDUPRIGHT)
      .value("EITHERDOUBLE", BondEnums::EITHERDOUBLE)
      .value("UNKNOWN", BondEnums::UNKNOWN);
  nb::enum_<BondEnums::BondStereo>(m, "BondStereo")
      .value("STEREONONE", BondEnums::STEREONONE)
      .value("STEREOANY", BondEnums::STEREOANY)
      .value("STEREOZ", BondEnums::STEREOZ)
      .value("STEREOE", BondEnums::STEREOE)
      .value("STEREOCIS", BondEnums::STEREOCIS)
      .value("STEREOTRANS", BondEnums::STEREOTRANS)
      .value("STEREOATROPCW", BondEnums::STEREOATROPCW)
      .value("STEREOATROPCCW", BondEnums::STEREOATROPCCW);
}

const char *atomDoc = R"DOC(An atom of a v2.Mol, which it keeps alive.

Hydrogens not in the graph are implicit hydrogens: their count is either
computed from the valence model or fixed. GetNumImplicitHs counts all of
them, so it includes what v1 calls explicit hydrogens, and v1's
GetNoImplicit and GetNumExplicitHs have no counterpart.)DOC";

void defineAtom(nb::module_ &m) {
  nb::class_<AtomHandle>(m, "Atom", atomDoc)
      .def("GetIdx", [](AtomHandle &atom) { return atom.index; })
      .def("GetAtomicNum", &atomField<&AtomData::getAtomicNum>)
      .def("GetFormalCharge",
           [](AtomHandle &atom) {
             return int(atomField<&AtomData::getFormalCharge>(atom));
           })
      .def("GetIsAromatic", &atomField<&AtomData::getIsAromatic>)
      .def("GetIsotope", &atomField<&AtomData::getIsotope>)
      .def("GetNumRadicalElectrons",
           &atomField<&AtomData::getNumRadicalElectrons>)
      .def("GetHybridization", &atomField<&AtomData::getHybridization>)
      .def("GetChiralTag", &atomField<&AtomData::getChiralTag>)
      .def("GetNumImplicitHs", &atomField<&AtomData::getNumImplicitHs>,
           "Returns the number of hydrogens on this atom that are not in the "
           "graph. Raises if the count is computed and has not been computed.")
      .def(
          "SetNumImplicitHs",
          [](AtomHandle &atom, uint32_t num) {
            writeHandle(atom, [num](RDMol &mol, uint32_t index) {
              mol.getAtom(index).setNumImplicitHs(num);
            });
          },
          "num"_a, "Fixes the number of implicit hydrogens at num.")
      .def("GetImplicitHsFixed", &atomField<&AtomData::getImplicitHsFixed>,
           "Returns whether the number of implicit hydrogens is fixed rather "
           "than computed from the valence model.")
      .def(
          "SetImplicitHsFixed",
          [](AtomHandle &atom, bool fixed) {
            writeHandle(atom, [fixed](RDMol &mol, uint32_t index) {
              mol.getAtom(index).setImplicitHsFixed(fixed);
            });
          },
          "fixed"_a,
          "Fixes the number of implicit hydrogens at its current value, or "
          "makes it computed again.")
      .def(
          "GetDegree",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return mol.getAtomDegree(index, NeighborType::EXPLICIT);
            });
          },
          "Returns the number of neighbors in the graph.")
      .def(
          "GetTotalDegree",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return mol.getAtomDegree(index, NeighborType::ALL);
            });
          },
          "Returns the number of neighbors, counting implicit hydrogens.")
      .def(
          "GetTotalNumHs",
          [](AtomHandle &atom, bool includeNeighbors) {
            return readHandle(
                atom, [includeNeighbors](const RDMol &mol, uint32_t index) {
                  return mol.getAtomNumHs(index, includeNeighbors
                                                     ? NeighborType::ALL
                                                     : NeighborType::IMPLICIT);
                });
          },
          "includeNeighbors"_a = false,
          "Returns the number of implicit hydrogens, plus hydrogen neighbors "
          "if includeNeighbors is True.")
      .def(
          "GetNeighbors",
          [](AtomHandle &atom) {
            auto indices =
                readHandle(atom, [](const RDMol &mol, uint32_t index) {
                  auto [begin, end] = mol.getAtomNeighbors(index);
                  return std::vector<uint32_t>(begin, end);
                });
            return atomHandles(atom.owner, indices);
          },
          "Returns the atom's neighbors.")
      .def(
          "GetBonds",
          [](AtomHandle &atom) {
            auto indices =
                readHandle(atom, [](const RDMol &mol, uint32_t index) {
                  auto [begin, end] = mol.getAtomBonds(index);
                  return std::vector<uint32_t>(begin, end);
                });
            return bondHandles(atom.owner, indices);
          },
          "Returns the atom's bonds.");
}

void defineBond(nb::module_ &m) {
  nb::class_<BondHandle>(m, "Bond", "A bond of a v2.Mol, which it keeps alive.")
      .def("GetIdx", [](BondHandle &bond) { return bond.index; })
      .def("GetBeginAtomIdx", &bondField<&BondData::getBeginAtomIdx>)
      .def("GetEndAtomIdx", &bondField<&BondData::getEndAtomIdx>)
      .def("GetBondType", &bondField<&BondData::getBondType>)
      .def("GetBondDir", &bondField<&BondData::getBondDir>)
      .def("GetStereo", &bondField<&BondData::getStereo>)
      .def("GetIsAromatic", &bondField<&BondData::getIsAromatic>)
      .def("GetIsConjugated", &bondField<&BondData::getIsConjugated>)
      .def(
          "GetBeginAtom",
          [](BondHandle &bond) {
            return AtomHandle{bond.owner,
                              bondField<&BondData::getBeginAtomIdx>(bond)};
          },
          "Returns the bond's first atom.")
      .def(
          "GetEndAtom",
          [](BondHandle &bond) {
            return AtomHandle{bond.owner,
                              bondField<&BondData::getEndAtomIdx>(bond)};
          },
          "Returns the bond's second atom.");
}

void defineMolMethods(nb::class_<MolHolder> &mol) {
  mol.def(
         "GetAtomWithIdx",
         [](MolHolder &self, uint32_t idx) {
           readMol(
               self, [idx](const RDMol &rdmol) { (void)rdmol.getAtom(idx); },
               false);
           return AtomHandle{ownerOf(self), idx};
         },
         "idx"_a, "Returns the atom with index idx.")
      .def(
          "GetBondWithIdx",
          [](MolHolder &self, uint32_t idx) {
            readMol(
                self, [idx](const RDMol &rdmol) { (void)rdmol.getBond(idx); },
                false);
            return BondHandle{ownerOf(self), idx};
          },
          "idx"_a, "Returns the bond with index idx.")
      .def(
          "GetBondBetweenAtoms",
          [](MolHolder &self, uint32_t idx1, uint32_t idx2) -> nb::object {
            auto index = readMol(
                self,
                [idx1, idx2](const RDMol &rdmol) {
                  return rdmol.getBondIndexBetweenAtoms(idx1, idx2);
                },
                false);
            if (index == std::numeric_limits<uint32_t>::max()) {
              return nb::none();
            }
            return nb::cast(BondHandle{ownerOf(self), index});
          },
          "idx1"_a, "idx2"_a,
          "Returns the bond between two atoms, or None if they are not "
          "bonded.")
      .def(
          "GetAtoms",
          [](MolHolder &self) {
            auto count = readMol(
                self, [](const RDMol &rdmol) { return rdmol.getNumAtoms(); },
                false);
            return atomHandles(ownerOf(self), range(count));
          },
          "Returns the molecule's atoms.")
      .def(
          "GetBonds",
          [](MolHolder &self) {
            auto count = readMol(
                self, [](const RDMol &rdmol) { return rdmol.getNumBonds(); },
                false);
            return bondHandles(ownerOf(self), range(count));
          },
          "Returns the molecule's bonds.")
      .def(
          "GetRingInfo",
          [](MolHolder &self) {
            return readMol(
                self, [](const RDMol &rdmol) { return rdmol.getRingInfo(); },
                false);
          },
          "Returns a copy of the molecule's ring information, as a v1 "
          "Chem.RingInfo, so it stays valid when rings are found again.");
}

}  // namespace

void defineAtomsAndBonds(nb::module_ &m, nb::class_<MolHolder> &mol) {
  defineEnums(m);
  defineAtom(m);
  defineBond(m);
  defineMolMethods(mol);
}

}  // namespace RDKit::v2::python
