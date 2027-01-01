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
#include <GraphMol/RDMolEnums.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RingInfo.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <memory>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

#include "AtomBond.h"
#include "Handles.h"
#include "MolHolder.h"
#include "Properties.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using AtomEnums::NeighborType;

// Two handles are equal when they name the same index of the same Python
// molecule, as v1's atoms and bonds are equal when they are the same object. A
// stale handle does not equal a current one.
template <class Handle>
bool sameHandle(const Handle &handle, const Handle &other) {
  return handle.owner.is(other.owner) && handle.index == other.index &&
         handle.isCurrent(other.removals);
}

template <class Handle>
std::size_t hashHandle(const Handle &handle) {
  return std::hash<const void *>{}(handle.owner.ptr()) ^ handle.index;
}

template <class Handle>
uint32_t handleIndex(Handle &handle) {
  return readHandle(handle,
                    [](const RDMol &, uint32_t index) { return index; });
}

//! Sets a field through its AtomData or BondData setter. \c Value has the
//! field's width, so that a value out of its range raises TypeError.
template <class Value, auto Setter, class Handle>
void setField(Handle &handle, Value value) {
  writeHandle(handle, [value](RDMol &mol, uint32_t index) {
    if constexpr (std::is_same_v<Handle, AtomHandle>) {
      (mol.getAtom(index).*Setter)(value);
    } else {
      (mol.getBond(index).*Setter)(value);
    }
  });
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

template <template <class> class Access, class Handle>
bool hasQuery(Handle &handle) {
  return readHandle(handle, [](const RDMol &mol, uint32_t index) {
    return Access<const RDMol>(mol, index).hasQuery();
  });
}

template <template <class> class Access, class Handle>
bool matches(Handle &handle, Handle &other) {
  return readHandles(
      handle, other,
      [](const RDMol &mol, uint32_t index, const RDMol &otherMol,
         uint32_t otherIndex) {
        return Access<const RDMol>(mol, index).Match({otherMol, otherIndex});
      });
}

//! The indices of atoms or bonds, and the molecule's removals when they were
//! read, which a handle needs from under the same lock.
struct Indices {
  std::vector<uint32_t> values;
  Removals removals;
};

template <class Handle>
std::vector<Handle> makeHandles(const nb::object &owner,
                                const Indices &indices) {
  std::vector<Handle> res;
  res.reserve(indices.values.size());
  for (auto index : indices.values) {
    res.push_back({owner, index, indices.removals});
  }
  return res;
}

std::vector<uint32_t> range(uint32_t count) {
  std::vector<uint32_t> res(count);
  std::iota(res.begin(), res.end(), 0);
  return res;
}

//! Returns the atom at one end of the bond.
template <auto Getter>
AtomHandle bondAtom(BondHandle &bond) {
  // An atom's removal makes the bond stale, so its count holds for the atom.
  return {bond.owner, bondField<Getter>(bond), bond.removals};
}

//! Returns a molecule that holds only a copy of the atom.
RDMol copyAtom(AtomHandle &atom) {
  return readHandle(atom, [](const RDMol &mol, uint32_t index) {
    RDMol res;
    res.addAtom(mol, index);
    return res;
  });
}

//! Makes \c self the only atom of a new v2.Mol.
void initAtom(AtomHandle *self, RDMol &&mol) {
  auto holder = std::make_unique<MolHolder>(std::move(mol));
  auto owner = nb::cast(holder.get(), nb::rv_policy::take_ownership);
  holder.release();
  new (self) AtomHandle{std::move(owner), 0, {}};
}

void initAtomFromNumber(AtomHandle *self, uint8_t num) {
  RDMol mol;
  mol.addAtom().setAtomicNum(num);
  initAtom(self, std::move(mol));
}

const char *atomDoc = R"DOC(An atom of a v2.Mol, which it keeps alive.

Constructed from an atomic number, an element symbol, or another atom, which
is copied, it is the only atom of a molecule of its own, for v2.Mol.AddAtom to
copy. Using an atom raises RuntimeError once atoms have been removed from its
molecule, since that changes the indices of others.

Hydrogens not in the graph are implicit hydrogens: their count is either
computed from the valence model or fixed. GetNumImplicitHs counts all of
them, so it includes what v1 calls explicit hydrogens, and v1's
GetNoImplicit and GetNumExplicitHs have no counterpart.)DOC";

void defineAtom(nb::module_ &m) {
  nb::class_<AtomHandle> atomClass(m, "Atom", atomDoc);
  atomClass
      .def(
          "__init__",
          [](AtomHandle *self, const std::string &what) {
            initAtomFromNumber(
                self, static_cast<uint8_t>(
                          PeriodicTable::getTable()->getAtomicNumber(what)));
          },
          "what"_a, "Makes an atom of the element with a symbol.")
      .def(
          "__init__",
          [](AtomHandle *self, AtomHandle &other) {
            initAtom(self, copyAtom(other));
          },
          "other"_a, "Copies an atom.")
      .def("__init__", &initAtomFromNumber, "num"_a,
           "Makes an atom with an atomic number.")
      .def("__eq__", &sameHandle<AtomHandle>, nb::is_operator())
      .def("__hash__", &hashHandle<AtomHandle>)
      .def("GetIdx", &handleIndex<AtomHandle>)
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
            const auto &holder = holderOf(atom);
            auto indices =
                readHandle(atom, [&holder](const RDMol &mol, uint32_t index) {
                  auto [begin, end] = mol.getAtomNeighbors(index);
                  return Indices{{begin, end}, holder.removals};
                });
            return makeHandles<AtomHandle>(atom.owner, indices);
          },
          "Returns the atom's neighbors.")
      .def(
          "GetBonds",
          [](AtomHandle &atom) {
            const auto &holder = holderOf(atom);
            auto indices =
                readHandle(atom, [&holder](const RDMol &mol, uint32_t index) {
                  auto [begin, end] = mol.getAtomBonds(index);
                  return Indices{{begin, end}, holder.removals};
                });
            return makeHandles<BondHandle>(atom.owner, indices);
          },
          "Returns the atom's bonds.")
      .def("HasQuery", &hasQuery<Shared::AtomHandle, AtomHandle>,
           "Returns whether the atom has a query.")
      .def("Match", &matches<Shared::AtomHandle, AtomHandle>, "other"_a,
           "Returns whether another atom matches this atom's query, or this "
           "atom if it has no query. A recursive query raises ValueError, "
           "since only a substructure search finds its matches.")
      .def("SetAtomicNum",
           &setField<uint8_t, &AtomData::setAtomicNum, AtomHandle>, "newNum"_a)
      .def("SetFormalCharge",
           &setField<int8_t, &AtomData::setFormalCharge, AtomHandle>, "what"_a)
      .def("SetIsotope", &setField<uint16_t, &AtomData::setIsotope, AtomHandle>,
           "what"_a)
      .def("SetNumRadicalElectrons",
           &setField<uint8_t, &AtomData::setNumRadicalElectrons, AtomHandle>,
           "num"_a)
      .def("SetIsAromatic",
           &setField<bool, &AtomData::setIsAromatic, AtomHandle>, "what"_a)
      .def("SetChiralTag",
           &setField<Atom::ChiralType, &AtomData::setChiralTag, AtomHandle>,
           "what"_a)
      .def("SetHybridization",
           &setField<Atom::HybridizationType, &AtomData::setHybridization,
                     AtomHandle>,
           "what"_a)
      .def(
          "InvertChirality",
          [](AtomHandle &atom) {
            return writeHandle(atom, [](RDMol &mol, uint32_t index) {
              return mol.invertAtomChirality(index);
            });
          },
          "Inverts the atom's chiral tag and returns whether it changed.")
      .def(
          "SetAtomMapNum",
          [](AtomHandle &atom, int mapno, bool strict) {
            PRECONDITION(!strict || (mapno >= 0 && mapno < 1000),
                         "atom map number out of range [0..1000], use "
                         "strict=false to override");
            writeHandle(atom, [mapno](RDMol &mol, uint32_t index) {
              Shared::AtomHandle<RDMol>(mol, index).setAtomMapNum(mapno);
            });
          },
          "mapno"_a, "strict"_a = false,
          "Sets the atom's map number, or clears it for 0. With strict, a "
          "number outside 0 to 999 raises RuntimeError.")
      .def(
          "UpdatePropertyCache",
          [](AtomHandle &atom, bool strict) {
            writeHandle(atom, [strict](RDMol &mol, uint32_t index) {
              mol.updateAtomPropertyCache(index, strict);
            });
          },
          "strict"_a = true,
          "Computes the atom's valences and implicit hydrogens. With strict, "
          "a valence that is not allowed raises AtomValenceException.")
      .def("NeedsUpdatePropertyCache",
           &atomField<&AtomData::needsUpdatePropertyCache>,
           "Returns whether the atom's valences are yet to be computed.")
      .def(
          "ClearPropertyCache",
          [](AtomHandle &atom) {
            writeHandle(atom, [](RDMol &mol, uint32_t index) {
              mol.getAtom(index).clearPropertyCache();
            });
          },
          "Clears the atom's computed valences and implicit hydrogens.");
  defineProperties(atomClass);
  defineBitVectProperties(atomClass);
}

const char *bondDoc = R"DOC(A bond of a v2.Mol, which it keeps alive.

Using a bond raises RuntimeError once atoms or bonds have been removed from
its molecule, since that changes the indices of others.)DOC";

void setBondStereo(BondHandle &bond, Bond::BondStereo what) {
  writeHandle(bond, [what](RDMol &mol, uint32_t index) {
    PRECONDITION((what != Bond::STEREOCIS && what != Bond::STEREOTRANS) ||
                     mol.hasBondStereoAtoms(index),
                 "Stereo atoms should be specified before specifying CIS/TRANS "
                 "bond stereochemistry");
    mol.getBond(index).setStereo(what);
  });
}

void setBondStereoAtoms(BondHandle &bond, uint32_t bgnIdx, uint32_t endIdx) {
  writeHandle(bond, [bgnIdx, endIdx](RDMol &mol, uint32_t index) {
    const auto &data = mol.getBond(index);
    constexpr auto noBond = std::numeric_limits<uint32_t>::max();
    PRECONDITION(
        mol.getBondIndexBetweenAtoms(data.getBeginAtomIdx(), bgnIdx) != noBond,
        "bgnIdx not connected to begin atom of bond");
    PRECONDITION(
        mol.getBondIndexBetweenAtoms(data.getEndAtomIdx(), endIdx) != noBond,
        "endIdx not connected to end atom of bond");
    mol.setBondStereoAtoms(index, bgnIdx, endIdx);
  });
}

void defineBond(nb::module_ &m) {
  nb::class_<BondHandle> bondClass(m, "Bond", bondDoc);
  bondClass.def("__eq__", &sameHandle<BondHandle>, nb::is_operator())
      .def("__hash__", &hashHandle<BondHandle>)
      .def("GetIdx", &handleIndex<BondHandle>)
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
      .def("GetBeginAtom", &bondAtom<&BondData::getBeginAtomIdx>,
           "Returns the bond's first atom.")
      .def("GetEndAtom", &bondAtom<&BondData::getEndAtomIdx>,
           "Returns the bond's second atom.")
      .def("SetBondType",
           &setField<Bond::BondType, &BondData::setBondType, BondHandle>,
           "bT"_a)
      .def("SetBondDir",
           &setField<Bond::BondDir, &BondData::setBondDir, BondHandle>,
           "what"_a)
      .def("SetIsAromatic",
           &setField<bool, &BondData::setIsAromatic, BondHandle>, "what"_a)
      .def("SetIsConjugated",
           &setField<bool, &BondData::setIsConjugated, BondHandle>, "what"_a)
      .def("SetStereo", &setBondStereo, "what"_a,
           "Sets the bond's stereo. STEREOCIS and STEREOTRANS need the stereo "
           "atoms to be set first.")
      .def("SetStereoAtoms", &setBondStereoAtoms, "bgnIdx"_a, "endIdx"_a,
           "Sets the neighbors of the bond's first and second atoms that its "
           "stereo refers to.")
      .def(
          "GetStereoAtoms",
          [](BondHandle &bond) {
            return readHandle(bond, [](const RDMol &mol, uint32_t index) {
              std::vector<uint32_t> res;
              if (mol.hasBondStereoAtoms(index)) {
                const auto *atoms = mol.getBondStereoAtoms(index);
                res.assign(atoms, atoms + 2);
              }
              return res;
            });
          },
          "Returns the indices of the atoms that the bond's stereo refers to, "
          "or an empty list without them.")
      .def("HasQuery", &hasQuery<Shared::BondHandle, BondHandle>,
           "Returns whether the bond has a query.")
      .def("Match", &matches<Shared::BondHandle, BondHandle>, "what"_a,
           "Returns whether another bond matches this bond's query, or this "
           "bond if it has no query.");
  defineProperties(bondClass);
}

void defineMolMethods(nb::class_<MolHolder> &mol) {
  mol.def(
         "GetAtomWithIdx",
         [](MolHolder &self, uint32_t idx) {
           const auto removals = readMol(
               self,
               [&self, idx](const RDMol &rdmol) {
                 (void)rdmol.getAtom(idx);
                 return self.removals;
               },
               false);
           return AtomHandle{ownerOf(self), idx, removals};
         },
         "idx"_a, "Returns the atom with index idx.")
      .def(
          "GetBondWithIdx",
          [](MolHolder &self, uint32_t idx) {
            const auto removals = readMol(
                self,
                [&self, idx](const RDMol &rdmol) {
                  (void)rdmol.getBond(idx);
                  return self.removals;
                },
                false);
            return BondHandle{ownerOf(self), idx, removals};
          },
          "idx"_a, "Returns the bond with index idx.")
      .def(
          "GetBondBetweenAtoms",
          [](MolHolder &self, uint32_t idx1, uint32_t idx2) -> nb::object {
            const auto [index, removals] = readMol(
                self,
                [&self, idx1, idx2](const RDMol &rdmol) {
                  return std::pair(rdmol.getBondIndexBetweenAtoms(idx1, idx2),
                                   self.removals);
                },
                false);
            if (index == std::numeric_limits<uint32_t>::max()) {
              return nb::none();
            }
            return nb::cast(BondHandle{ownerOf(self), index, removals});
          },
          "idx1"_a, "idx2"_a,
          "Returns the bond between two atoms, or None if they are not "
          "bonded.")
      .def(
          "GetAtoms",
          [](MolHolder &self) {
            const auto indices = readMol(
                self,
                [&self](const RDMol &rdmol) {
                  return Indices{range(rdmol.getNumAtoms()), self.removals};
                },
                false);
            return makeHandles<AtomHandle>(ownerOf(self), indices);
          },
          "Returns the molecule's atoms.")
      .def(
          "GetBonds",
          [](MolHolder &self) {
            const auto indices = readMol(
                self,
                [&self](const RDMol &rdmol) {
                  return Indices{range(rdmol.getNumBonds()), self.removals};
                },
                false);
            return makeHandles<BondHandle>(ownerOf(self), indices);
          },
          "Returns the molecule's bonds.")
      .def(
          "AddAtom",
          [](MolHolder &self, AtomHandle &atom) {
            return writeFromHandle(
                self, atom,
                [](RDMol &rdmol, const RDMol &source, uint32_t index) {
                  return rdmol.addAtom(source, index);
                });
          },
          "atom"_a,
          "Adds a copy of an atom, without its bonds, and returns the new "
          "atom's index.")
      .def(
          "ReplaceAtom",
          [](MolHolder &self, uint32_t index, AtomHandle &newAtom, bool,
             bool preserveProps) {
            writeFromHandle(
                self, newAtom,
                [&](RDMol &rdmol, const RDMol &source, uint32_t newIndex) {
                  rdmol.replaceAtom(index, source, newIndex, preserveProps);
                });
          },
          "index"_a, "newAtom"_a, "updateLabel"_a = false,
          "preserveProps"_a = false,
          "Replaces an atom with a copy of another, keeping its index, bonds, "
          "and coordinates. With preserveProps it keeps the properties that "
          "newAtom does not have. updateLabel has no effect, as in v1.")
      .def(
          "ReplaceBond",
          [](MolHolder &self, uint32_t index, BondHandle &newBond,
             bool preserveProps, bool keepSGroups) {
            writeFromHandle(
                self, newBond,
                [&](RDMol &rdmol, const RDMol &source, uint32_t newIndex) {
                  rdmol.replaceBond(index, source, newIndex, preserveProps,
                                    keepSGroups);
                });
          },
          "index"_a, "newBond"_a, "preserveProps"_a = false,
          "keepSGroups"_a = true,
          "Replaces a bond with a copy of another, keeping its index and "
          "atoms. A higher bond order takes hydrogens from atoms with a fixed "
          "count of them. With preserveProps the bond keeps the properties "
          "that newBond does not have. Without keepSGroups, the substance "
          "groups that refer to it are removed.")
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

}  // namespace RDKit::python
