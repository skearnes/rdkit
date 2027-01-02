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
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/RDMolEnums.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/Exceptions.h>

#include <cstdint>
#include <limits>
#include <string>
#include <memory>
#include <numeric>
#include <string>
#include <type_traits>
#include <utility>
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

// RDKit's description of a query, or an empty string without one.
std::string describeAtomQuery(AtomHandle &atom) {
  return readHandle(atom, [](const RDMol &mol, uint32_t index) {
    return RDKit::detail::qhelper(mol.getAtomQuery(index), 0);
  });
}

std::string describeBondQuery(BondHandle &bond) {
  return readHandle(bond, [](const RDMol &mol, uint32_t index) {
    return RDKit::detail::qhelper(mol.getBondQuery(index), 0);
  });
}

//! The SMARTS of the atom's query, or its SMILES if it has none. As in v1,
//! only the SMILES reads the other arguments.
std::string atomSmarts(AtomHandle &atom, bool doKekule, bool allHsExplicit,
                       bool isomericSmiles) {
  SmilesWriteParams params;
  params.doKekule = doKekule;
  params.allHsExplicit = allHsExplicit;
  params.doIsomericSmiles = isomericSmiles;
  return readHandle(atom, [&params](const RDMol &mol, uint32_t index) {
    return mol.hasAtomQuery(index)
               ? SmartsWrite::GetAtomSmarts(mol, index)
               : SmilesWrite::GetAtomSmiles(mol, index, params);
  });
}

//! The SMARTS of the bond's query, or its SMILES if it has none. Only the
//! SMILES reads allBondsExplicit.
std::string bondSmarts(BondHandle &bond, bool allBondsExplicit) {
  SmilesWriteParams params;
  params.doIsomericSmiles = false;
  params.allBondsExplicit = allBondsExplicit;
  return readHandle(bond, [&params](const RDMol &mol, uint32_t index) {
    return mol.hasBondQuery(index)
               ? SmartsWrite::GetBondSmarts(mol, index, params)
               : SmilesWrite::GetBondSmiles(mol, index, params);
  });
}

//! Returns the rings found already, or throws if their sizes are not those of
//! the smallest rings.
const RingInfo &smallestRings(const RDMol &mol) {
  PRECONDITION(mol.getRingInfo().isSssrOrBetter(),
               "ring sizes need the smallest set of smallest rings: call "
               "GetSSSR or GetSymmSSSR first");
  return mol.getRingInfo();
}

std::unique_ptr<AtomMonomerInfo> getMonomerInfo(AtomHandle &atom) {
  return readHandle(atom, [](const RDMol &mol, uint32_t index) {
    const auto *info = mol.getAtomMonomerInfo(index);
    return std::unique_ptr<AtomMonomerInfo>(info ? info->copy() : nullptr);
  });
}

void checkIsPDBResidue(const AtomMonomerInfo *info) {
  if (info && info->getMonomerType() != AtomMonomerInfo::PDBRESIDUE) {
    throw ValueErrorException("MonomerInfo is not a PDB Residue");
  }
}

void setMonomerInfo(AtomHandle &atom, const AtomMonomerInfo *info) {
  std::unique_ptr<AtomMonomerInfo> copy(info ? info->copy() : nullptr);
  writeHandle(atom, [&copy](RDMol &mol, uint32_t index) {
    mol.setAtomMonomerInfo(index, std::move(copy));
  });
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

//! Makes \c self the only atom of a new v2 Mol.
void initAtom(AtomHandle *self, RDMol &&mol) {
  new (self) AtomHandle{makeOwner(std::move(mol)), 0, {}};
}

void initAtomFromNumber(AtomHandle *self, uint8_t num) {
  RDMol mol;
  mol.addAtom().setAtomicNum(num);
  initAtom(self, std::move(mol));
}

const char *atomDoc = R"DOC(An atom of a v2 Mol, which it keeps alive.

Constructed from an atomic number, an element symbol, or another atom, which
is copied, it is the only atom of a molecule of its own, for Mol.AddAtom to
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
      .def("GetMass", &atomField<&AtomData::getMass>)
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
          "HasValenceViolation",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              return mol.hasAtomValenceViolation(index);
            });
          },
          "Returns whether the atom's valence or charge is not allowed.")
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
          "IsInRingSize",
          [](AtomHandle &atom, uint32_t size) {
            return readHandle(atom, [size](const RDMol &mol, uint32_t index) {
              return smallestRings(mol).isAtomInRingOfSize(index, size);
            });
          },
          "size"_a,
          "Returns whether the atom is in a ring of a size. Raises "
          "RuntimeError unless GetSSSR, GetSymmSSSR, or sanitization has found "
          "the rings.")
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
      .def("GetMonomerInfo", &getMonomerInfo,
           "Returns a copy of the atom's monomer information, or None. Changes "
           "to the copy take effect with SetMonomerInfo.")
      .def(
          "GetPDBResidueInfo",
          [](AtomHandle &atom) {
            auto info = getMonomerInfo(atom);
            checkIsPDBResidue(info.get());
            return info;
          },
          "Returns a copy of the atom's PDB residue information, or None. "
          "Changes to the copy take effect with SetPDBResidueInfo. Raises "
          "ValueError for other monomer information.")
      .def("SetMonomerInfo", &setMonomerInfo, "info"_a.none(),
           "Gives the atom a copy of monomer information, or removes it for "
           "None.")
      .def(
          "SetPDBResidueInfo",
          [](AtomHandle &atom, const AtomMonomerInfo *info) {
            checkIsPDBResidue(info);
            setMonomerInfo(atom, info);
          },
          "info"_a.none(),
          "Gives the atom a copy of PDB residue information, or removes it for "
          "None. Raises ValueError for other monomer information.")
      .def("HasQuery", &hasQuery<Shared::AtomHandle, AtomHandle>,
           "Returns whether the atom has a query.")
      .def("DescribeQuery", &describeAtomQuery,
           "Returns a description of the atom's query for debugging, or an "
           "empty string without one.")
      .def("GetSmarts", &atomSmarts, "doKekule"_a = false,
           "allHsExplicit"_a = false, "isomericSmiles"_a = true,
           "Returns the SMARTS of the atom's query, or the atom's SMILES "
           "without one. The arguments apply to the SMILES.")
      .def(
          "GetQueryType",
          [](AtomHandle &atom) {
            return readHandle(atom, [](const RDMol &mol, uint32_t index) {
              const auto *query = mol.getAtomQuery(index);
              return query ? query->getTypeLabel() : std::string();
            });
          },
          "Returns the type of the atom's query, or an empty string without "
          "one.")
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

const char *bondDoc = R"DOC(A bond of a v2 Mol, which it keeps alive.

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
          "GetBondTypeAsDouble",
          [](BondHandle &bond) {
            return readHandle(bond, [](const RDMol &mol, uint32_t index) {
              return Shared::BondHandle<const RDMol>(mol, index)
                  .getBondTypeAsDouble();
            });
          },
          "Returns the bond's order, such as 1.5 for an aromatic bond.")
      .def(
          "GetValenceContrib",
          [](BondHandle &bond, AtomHandle &at) {
            return readHandles(
                bond, at,
                [](const RDMol &mol, uint32_t index, const RDMol &atomMol,
                   uint32_t atom) {
                  return &mol == &atomMol
                             ? 0.5 * mol.getTwiceBondValenceContrib(index, atom)
                             : 0.0;
                });
          },
          "at"_a,
          "Returns what the bond adds to an atom's valence, which is 0 for an "
          "atom that it does not join.")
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
          "IsInRingSize",
          [](BondHandle &bond, uint32_t size) {
            return readHandle(bond, [size](const RDMol &mol, uint32_t index) {
              return smallestRings(mol).isBondInRingOfSize(index, size);
            });
          },
          "size"_a,
          "Returns whether the bond is in a ring of a size. Raises "
          "RuntimeError unless GetSSSR, GetSymmSSSR, or sanitization has found "
          "the rings.")
      .def("GetBeginAtom", &bondAtom<&BondData::getBeginAtomIdx>,
           "Returns the bond's first atom.")
      .def("GetEndAtom", &bondAtom<&BondData::getEndAtomIdx>,
           "Returns the bond's second atom.")
      .def(
          "GetOtherAtomIdx",
          [](BondHandle &bond, uint32_t thisIdx) {
            return readHandle(
                bond, [thisIdx](const RDMol &mol, uint32_t index) {
                  return mol.getBond(index).getOtherAtomIdx(thisIdx);
                });
          },
          "thisIdx"_a,
          "Returns the index of one of the bond's atoms, given the other's.")
      .def(
          "GetOtherAtom",
          [](BondHandle &bond, AtomHandle &what) {
            const uint32_t other =
                readHandles(bond, what,
                            [](const RDMol &mol, uint32_t index, const RDMol &,
                               uint32_t atom) {
                              return mol.getBond(index).getOtherAtomIdx(atom);
                            });
            return AtomHandle{bond.owner, other, bond.removals};
          },
          "what"_a, "Returns one of the bond's atoms, given the other.")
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
      .def(
          "InvertChirality",
          [](BondHandle &bond) {
            return writeHandle(bond, [](RDMol &mol, uint32_t index) {
              const Shared::BondHandle<RDMol> inverted(mol, index);
              const auto before = inverted.getStereo();
              inverted.invertChirality();
              return inverted.getStereo() != before;
            });
          },
          "Swaps an atropisomer bond's two configurations and returns whether "
          "the bond has one.")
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
      .def("DescribeQuery", &describeBondQuery,
           "Returns a description of the bond's query for debugging, or an "
           "empty string without one.")
      .def("GetSmarts", &bondSmarts, "allBondsExplicit"_a = false,
           "Returns the SMARTS of the bond's query, or the bond's SMILES "
           "without one. The argument applies to the SMILES.")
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
          "GetAromaticAtoms",
          [](MolHolder &self) {
            const auto indices = readMol(
                self,
                [&self](const RDMol &rdmol) {
                  Indices res{{}, self.removals};
                  for (uint32_t i = 0; i < rdmol.getNumAtoms(); ++i) {
                    if (rdmol.getAtom(i).getIsAromatic()) {
                      res.values.push_back(i);
                    }
                  }
                  return res;
                },
                false);
            return makeHandles<AtomHandle>(ownerOf(self), indices);
          },
          "Returns the molecule's aromatic atoms.")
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
          "HasQuery",
          [](MolHolder &self) {
            return readMol(
                self, [](const RDMol &rdmol) { return rdmol.hasQuery(); },
                false);
          },
          "Returns whether any of the molecule's atoms or bonds has a query.")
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
  m.def(
      "GetNumPiElectrons",
      [](AtomHandle &atom) {
        return readHandle(atom, [](const RDMol &rdmol, uint32_t index) {
          return numPiElectrons(rdmol, index);
        });
      },
      "atom"_a,
      "Returns the number of electrons the atom is using for pi bonding.");
}

}  // namespace RDKit::python
