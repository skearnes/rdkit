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
#include <nanobind/stl/vector.h>

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/V2/GraphMolEnums.h>
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/RingInfo.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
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

// Two handles are equal when they name the same index of the same Python
// molecule, as v1's atoms and bonds are equal when they are the same object.
template <class Handle>
bool sameHandle(const Handle &handle, const Handle &other) {
  return handle.owner.is(other.owner) && handle.index == other.index;
}

template <class Handle>
std::size_t hashHandle(const Handle &handle) {
  return std::hash<const void *>{}(handle.owner.ptr()) ^ handle.index;
}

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

// The enum getters return v1's Python enums. RDMolConversion.cpp asserts that
// the v2 enums have v1's values.
template <class V1Enum, auto Getter>
V1Enum atomEnum(AtomHandle &atom) {
  return static_cast<V1Enum>(atomField<Getter>(atom));
}

template <class V1Enum, auto Getter>
V1Enum bondEnum(BondHandle &bond) {
  return static_cast<V1Enum>(bondField<Getter>(bond));
}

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

const char *atomDoc = R"DOC(An atom of a v2.Mol, which it keeps alive.

Hydrogens not in the graph are implicit hydrogens: their count is either
computed from the valence model or fixed. GetNumImplicitHs counts all of
them, so it includes what v1 calls explicit hydrogens, and v1's
GetNoImplicit and GetNumExplicitHs have no counterpart.)DOC";

void defineAtom(nb::module_ &m) {
  nb::class_<AtomHandle>(m, "Atom", atomDoc)
      .def("__eq__", &sameHandle<AtomHandle>, nb::is_operator())
      .def("__hash__", &hashHandle<AtomHandle>)
      .def("GetIdx", [](AtomHandle &atom) { return atom.index; })
      .def(
          "GetOwningMol", [](AtomHandle &atom) { return atom.owner; },
          "Returns the molecule the atom belongs to.")
      .def("GetAtomicNum", &atomField<&AtomData::getAtomicNum>)
      .def(
          "GetSymbol",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return Shared::AtomHandle<const RDMol>(mol, index).getSymbol();
            });
          },
          "Returns the element symbol, or a dummy atom's label.")
      .def(
          "GetAtomMapNum",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return mol.getAtomMapNum(index);
            });
          },
          "Returns the atom map number, or 0 for none.")
      .def("GetFormalCharge",
           [](AtomHandle &atom) {
             return int(atomField<&AtomData::getFormalCharge>(atom));
           })
      .def("GetIsAromatic", &atomField<&AtomData::getIsAromatic>)
      .def("GetIsotope", &atomField<&AtomData::getIsotope>)
      .def("GetNumRadicalElectrons",
           &atomField<&AtomData::getNumRadicalElectrons>)
      .def("GetHybridization",
           &atomEnum<Atom::HybridizationType, &AtomData::getHybridization>)
      .def("GetChiralTag", &atomEnum<Atom::ChiralType, &AtomData::getChiralTag>)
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
          "GetTotalValence",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return Shared::AtomHandle<const RDMol>(mol, index)
                  .getTotalValence();
            });
          },
          "Returns the valence, counting implicit hydrogens.")
      .def(
          "IsInRing",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return mol.getRingInfo().numAtomRings(index) != 0;
            });
          },
          "Returns whether the atom is in a ring of those found already. "
          "Raises RuntimeError if none have been found.")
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
      .def("__eq__", &sameHandle<BondHandle>, nb::is_operator())
      .def("__hash__", &hashHandle<BondHandle>)
      .def("GetIdx", [](BondHandle &bond) { return bond.index; })
      .def(
          "GetOwningMol", [](BondHandle &bond) { return bond.owner; },
          "Returns the molecule the bond belongs to.")
      .def("GetBeginAtomIdx", &bondField<&BondData::getBeginAtomIdx>)
      .def("GetEndAtomIdx", &bondField<&BondData::getEndAtomIdx>)
      .def("GetBondType", &bondEnum<Bond::BondType, &BondData::getBondType>)
      .def("GetBondDir", &bondEnum<Bond::BondDir, &BondData::getBondDir>)
      .def("GetStereo", &bondEnum<Bond::BondStereo, &BondData::getStereo>)
      .def("GetIsAromatic", &bondField<&BondData::getIsAromatic>)
      .def("GetIsConjugated", &bondField<&BondData::getIsConjugated>)
      .def(
          "IsInRing",
          [](BondHandle &bond) {
            return readHandle(bond, [](const RDMol &mol, uint32_t index) {
              return mol.getRingInfo().numBondRings(index) != 0;
            });
          },
          "Returns whether the bond is in a ring of those found already. "
          "Raises RuntimeError if none have been found.")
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
  defineAtom(m);
  defineBond(m);
  defineMolMethods(mol);
}

}  // namespace RDKit::v2::python
