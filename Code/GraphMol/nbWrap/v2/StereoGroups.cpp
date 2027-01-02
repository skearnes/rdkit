//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/RDMol.h>
#include <GraphMol/StereoGroup.h>
#include <RDBoost/Wrap_nb.h>
#include <RDGeneral/Exceptions.h>

#include <cstdint>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

#include "Handles.h"
#include "MolHolder.h"
#include "StereoGroups.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

//! Returns the stereo groups that the handle's index refers to.
const StereoGroups &groupsOf(const StereoGroupHandle &group, const RDMol &mol) {
  return group.created ? *group.created : *mol.getStereoGroups();
}
StereoGroups &groupsOf(StereoGroupHandle &group, RDMol &mol) {
  return group.created ? *group.created : *mol.getStereoGroups();
}

//! Returns a value of the group, read by one of StereoGroups' getters.
template <auto Getter>
auto groupField(StereoGroupHandle &group) {
  return readHandle(group, [&group](const RDMol &mol, uint32_t index) {
    return (groupsOf(group, mol).*Getter)(index);
  });
}

//! Returns a tuple of handles to the group's atoms or bonds.
template <class Handle, class F>
nb::tuple groupMembers(StereoGroupHandle &group, F &&getMembers) {
  const auto indices = readHandle(group, [&](const RDMol &mol, uint32_t index) {
    const auto [begin, end] = getMembers(groupsOf(group, mol), index);
    return Indices{{begin, end}, holderOf(group).removals};
  });
  return nb::tuple(nb::cast(makeHandles<Handle>(group.owner, indices)));
}

nb::tuple groupAtoms(StereoGroupHandle &group) {
  return groupMembers<AtomHandle>(
      group, [](const StereoGroups &groups, uint32_t index) {
        return groups.getAtoms(index);
      });
}

nb::tuple groupBonds(StereoGroupHandle &group) {
  return groupMembers<BondHandle>(
      group, [](const StereoGroups &groups, uint32_t index) {
        return groups.getBonds(index);
      });
}

void setWriteId(StereoGroupHandle &group, uint32_t id) {
  writeHandle(group, [&group, id](RDMol &mol, uint32_t index) {
    groupsOf(group, mol).setWriteID(index, id);
  });
}

//! Returns whether two handles name the same group of the same Python molecule.
//! A created group equals only itself.
bool sameGroup(const StereoGroupHandle &group, const StereoGroupHandle &other) {
  if (group.created || other.created) {
    return &group == &other;
  }
  return sameHandle(group, other);
}

std::vector<StereoGroupHandle> getStereoGroups(MolHolder &self) {
  const auto [numGroups, removals] = readMol(
      self,
      [&self](const RDMol &mol) {
        const auto *groups = mol.getStereoGroups();
        return std::pair(groups ? groups->getNumGroups() : 0, self.removals);
      },
      false);
  std::vector<StereoGroupHandle> res;
  res.reserve(numGroups);
  for (uint32_t index = 0; index < numGroups; ++index) {
    res.push_back({ownerOf(self), index, removals});
  }
  return res;
}

void setStereoGroups(MolHolder &self,
                     const std::vector<StereoGroupHandle> &groups) {
  for (const auto &group : groups) {
    if (&holderOf(group) != &self) {
      throw ValueErrorException(
          "StereoGroup does not belong to this molecule.");
    }
  }
  writeMol(
      self,
      [&](RDMol &mol) {
        auto replacement = std::make_unique<StereoGroups>();
        for (const auto &group : groups) {
          checkCurrent(group, self);
          replacement->addGroup(groupsOf(group, std::as_const(mol)),
                                group.index);
        }
        mol.setStereoGroups(std::move(replacement));
        ++self.removals.stereoGroups;
      },
      false);
}

StereoGroupHandle createStereoGroup(StereoGroupType type, MolHolder &mol,
                                    const nb::object &atomIds,
                                    const nb::object &bondIds,
                                    uint32_t readId) {
  const auto [numAtoms, numBonds, removals] = readMol(
      mol,
      [&mol](const RDMol &rdmol) {
        return std::tuple(rdmol.getNumAtoms(), rdmol.getNumBonds(),
                          mol.removals);
      },
      false);
  const auto atoms = pythonObjectToVect<uint32_t>(atomIds, numAtoms);
  const auto bonds = pythonObjectToVect<uint32_t>(bondIds, numBonds);
  if (atoms->empty() && bonds->empty()) {
    throw ValueErrorException(
        "New StereoGroup must contain at least one atom or bond.");
  }
  StereoGroups created;
  created.addGroup(type, *atoms, *bonds, readId);
  return {ownerOf(mol), 0, removals, std::move(created)};
}

void forwardStereoGroupIds(MolHolder &mol) {
  writeMol(
      mol,
      [](RDMol &rdmol) {
        if (auto *groups = rdmol.getStereoGroups()) {
          groups->forwardStereoGroupIds();
        }
      },
      false);
}

const char *stereoGroupDoc =
    R"DOC(Atoms and bonds whose stereochemistry is known only relative to each
other, or is absolute.

Comes from Mol.GetStereoGroups, and then SetWriteId changes the molecule, or
from CreateStereoGroup, for Mol.SetStereoGroups to copy. Keeps its molecule
alive. Using a group of a molecule raises RuntimeError once the molecule's
groups have been replaced or one has been removed, and using a created group
does once atoms or bonds have been removed from its molecule.)DOC";

}  // namespace

void defineStereoGroups(nb::module_ &m, nb::class_<MolHolder> &mol) {
  nb::class_<StereoGroupHandle>(m, "StereoGroup", stereoGroupDoc)
      .def("__eq__", &sameGroup, nb::is_operator())
      .def("__hash__", &hashHandle<StereoGroupHandle>)
      .def("GetGroupType", &groupField<&StereoGroups::getGroupType>,
           "Returns whether the group is absolute, AND, or OR.")
      .def("GetAtoms", &groupAtoms, "Returns a tuple of the group's atoms.")
      .def("GetBonds", &groupBonds, "Returns a tuple of the group's bonds.")
      .def("GetReadId", &groupField<&StereoGroups::getReadID>,
           "Returns the ID that the group was read with, or 0 without one. "
           "Only AND and OR groups have IDs.")
      .def("GetWriteId", &groupField<&StereoGroups::getWriteID>,
           "Returns the ID that the group will be written with, or 0 if the "
           "writers are to choose one.")
      .def("SetWriteId", &setWriteId, "id"_a,
           "Sets the ID that the group will be written with. With 0, the "
           "writers choose one.");
  m.def("CreateStereoGroup", &createStereoGroup, "stereoGroupType"_a, "mol"_a,
        "atomIds"_a = nb::list(), "bondIds"_a = nb::list(), "readId"_a = 0,
        "Returns a new stereo group of some of a molecule's atoms and bonds, "
        "given by index. It is not part of the molecule until "
        "Mol.SetStereoGroups copies it.");
  m.def("ForwardStereoGroupIds", &forwardStereoGroupIds, "mol"_a,
        "Makes the writers use the IDs that the stereo groups were read with.");
  mol.def("GetStereoGroups", &getStereoGroups,
          "Returns the molecule's stereo groups.")
      .def("SetStereoGroups", &setStereoGroups, "stereo_groups"_a,
           "Replaces the molecule's stereo groups with copies of others, which "
           "have to belong to the molecule or have been created for it, and "
           "merges absolute groups into one. The groups obtained from the "
           "molecule before then raise RuntimeError when used.");
}

}  // namespace RDKit::python
