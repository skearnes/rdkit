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
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <Geometry/point.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolSubstanceGroup.h>
#include <RDBoost/Wrap_nb.h>
#include <RDGeneral/Exceptions.h>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "Handles.h"
#include "MolHolder.h"
#include "Properties.h"
#include "SubstanceGroups.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using Group = RDMolSubstanceGroup;

//! Returns a copy of what Getter returns for the group.
template <auto Getter>
auto groupField(SubstanceGroupHandle &group) {
  return readSubstanceGroup(
      group, [](const Group &sgroup) { return std::invoke(Getter, sgroup); });
}

//! Calls one of the group's methods that change it.
template <auto Method, class... Args>
void changeGroup(SubstanceGroupHandle &group, const Args &...args) {
  writeSubstanceGroup(group, [&](Group &sgroup) { (sgroup.*Method)(args...); });
}

//! Calls one of the group's methods that take the indices of atoms or bonds.
template <auto Method>
void setIndices(SubstanceGroupHandle &group, const nb::object &iterable) {
  std::vector<unsigned int> indices;
  pythonObjectToVect(iterable, indices);
  changeGroup<Method>(group, indices);
}

void addBracket(SubstanceGroupHandle &group, const nb::object &pts) {
  const auto size = nb::len(pts);
  if (size != 2 && size != 3) {
    throw ValueErrorException("pts object have a length of 2 or 3");
  }
  const auto points = pythonObjectToVect<RDGeom::Point3D>(pts);
  if (points->size() != size) {
    throw ValueErrorException(
        "could not interpret pts as a sequence of 3D points");
  }
  Group::Bracket bracket;
  std::ranges::copy(*points, bracket.begin());
  changeGroup<&Group::addBracket>(group, bracket);
}

nb::tuple getBrackets(SubstanceGroupHandle &group) {
  const auto brackets =
      groupField<[](const Group &sgroup) { return sgroup.getBrackets(); }>(
          group);
  nb::list res;
  for (const auto &bracket : brackets) {
    res.append(nb::make_tuple(bracket[0], bracket[1], bracket[2]));
  }
  return nb::tuple(res);
}

nb::tuple getCStates(SubstanceGroupHandle &group) {
  return nb::tuple(nb::cast(
      groupField<[](const Group &sgroup) { return sgroup.getCStates(); }>(
          group)));
}

nb::tuple getAttachPoints(SubstanceGroupHandle &group) {
  return nb::tuple(nb::cast(
      groupField<[](const Group &sgroup) { return sgroup.getAttachPoints(); }>(
          group)));
}

std::vector<SubstanceGroupHandle> getMolSubstanceGroups(MolHolder &mol) {
  auto groups = readMol(
      mol, [](const RDMol &rdmol) { return rdmol.getSubstanceGroups(); },
      false);
  std::vector<SubstanceGroupHandle> res;
  res.reserve(groups.size());
  for (auto &group : groups) {
    res.push_back({ownerOf(mol), 0, {}, std::move(group)});
  }
  return res;
}

SubstanceGroupHandle getMolSubstanceGroupWithIdx(MolHolder &mol,
                                                 unsigned int idx) {
  const auto [numGroups, removals] = readMol(
      mol,
      [&mol](const RDMol &rdmol) {
        return std::pair(rdmol.getSubstanceGroups().size(), mol.removals);
      },
      false);
  if (idx >= numGroups) {
    throw nb::index_error(
        ("SubstanceGroup index out of range: " + std::to_string(idx)).c_str());
  }
  return {ownerOf(mol), idx, removals};
}

SubstanceGroupHandle createMolSubstanceGroup(MolHolder &mol,
                                             const std::string &type) {
  const auto [index, removals] = writeMol(
      mol,
      [&](RDMol &rdmol) {
        return std::pair(addSubstanceGroup(rdmol, Group(&rdmol, type)),
                         mol.removals);
      },
      false);
  return {ownerOf(mol), index, removals};
}

SubstanceGroupHandle createMolDataSubstanceGroup(MolHolder &mol,
                                                 const std::string &fieldName,
                                                 const std::string &value) {
  const auto [index, removals] = writeMol(
      mol,
      [&](RDMol &rdmol) {
        Group group(&rdmol, "DAT");
        group.setProp("FIELDNAME", fieldName);
        group.setProp("DATAFIELDS", STR_VECT{value});
        return std::pair(addSubstanceGroup(rdmol, std::move(group)),
                         mol.removals);
      },
      false);
  return {ownerOf(mol), index, removals};
}

SubstanceGroupHandle addMolSubstanceGroup(MolHolder &mol,
                                          SubstanceGroupHandle &group) {
  const auto [index, removals] = writeFromHandle(
      mol, group, [&](RDMol &rdmol, const RDMol &source, uint32_t sourceIndex) {
        return std::pair(
            addSubstanceGroup(rdmol,
                              substanceGroupOf(group, source, sourceIndex)),
            mol.removals);
      });
  return {ownerOf(mol), index, removals};
}

const char *substanceGroupDoc =
    R"DOC(Atoms and bonds with a meaning as a group, such as a polymer's
repeating unit or the atoms that a data field describes, and its properties.

A group from GetMolSubstanceGroups is a copy, and changing it leaves the
molecule as it is. The other functions return a group of the molecule. Using
one raises RuntimeError once any substance group has been removed from the
molecule. Either kind keeps its molecule alive.)DOC";

}  // namespace

void defineSubstanceGroups(nb::module_ &m) {
  nb::class_<Group::CState>(
      m, "SubstanceGroupCState",
      "The vector of a bond that leaves a substance group.")
      .def(nb::init<>())
      .def_ro("bondIdx", &Group::CState::bondIdx, "The bond's index.")
      .def_ro("vector", &Group::CState::vector, "The bond's vector.");
  nb::class_<Group::AttachPoint>(m, "SubstanceGroupAttach",
                                 "An attachment point of a substance group.")
      .def(nb::init<>())
      .def_ro("aIdx", &Group::AttachPoint::aIdx,
              "The index of the atom to attach to.")
      .def_ro("lvIdx", &Group::AttachPoint::lvIdx,
              "The index of the leaving atom, or -1 without one.")
      .def_ro("id", &Group::AttachPoint::id, "The attachment point's ID.");

  nb::class_<SubstanceGroupHandle> group(m, "SubstanceGroup",
                                         substanceGroupDoc);
  group.def("__eq__", &sameHandle<SubstanceGroupHandle>, nb::is_operator())
      .def("__hash__", &hashHandle<SubstanceGroupHandle>)
      .def(
          "GetOwningMol",
          [](const SubstanceGroupHandle &self) { return self.owner; },
          "Returns the molecule that the group is part of, or a copy of a "
          "group of.")
      .def("GetIndexInMol", &groupField<&Group::getIndexInMol>,
           "Returns the group's index in its molecule. Raises RuntimeError for "
           "a copy.")
      .def("GetAtoms", &groupField<&Group::getAtoms>,
           "Returns the indices of the group's atoms.")
      .def("GetParentAtoms", &groupField<&Group::getParentAtoms>,
           "Returns the indices of the group's parent atoms, which a multiple "
           "group repeats.")
      .def("GetBonds", &groupField<&Group::getBonds>,
           "Returns the indices of the group's bonds.")
      .def("SetAtoms", &setIndices<&Group::setAtoms>, "iterable"_a,
           "Sets the indices of the group's atoms. Leaves its properties, "
           "CStates, and attachment points as they are.")
      .def("SetParentAtoms", &setIndices<&Group::setParentAtoms>, "iterable"_a,
           "Sets the indices of the group's parent atoms. Leaves its "
           "properties, CStates, and attachment points as they are.")
      .def("SetBonds", &setIndices<&Group::setBonds>, "iterable"_a,
           "Sets the indices of the group's bonds. Leaves its properties, "
           "CStates, and attachment points as they are.")
      .def("AddAtomWithIdx", &changeGroup<&Group::addAtomWithIdx, unsigned int>,
           "idx"_a, "Adds an atom to the group.")
      .def("AddBondWithIdx", &changeGroup<&Group::addBondWithIdx, unsigned int>,
           "idx"_a, "Adds a bond to the group.")
      .def("AddParentAtomWithIdx",
           &changeGroup<&Group::addParentAtomWithIdx, unsigned int>, "idx"_a,
           "Adds one of the group's atoms to its parent atoms.")
      .def("AddAtomWithBookmark",
           &changeGroup<&Group::addAtomWithBookmark, int>, "mark"_a,
           "Adds the atom with a bookmark to the group.")
      .def("AddParentAtomWithBookmark",
           &changeGroup<&Group::addParentAtomWithBookmark, int>, "mark"_a,
           "Adds the atom with a bookmark, which has to be one of the group's, "
           "to its parent atoms.")
      .def("AddBondWithBookmark",
           &changeGroup<&Group::addBondWithBookmark, int>, "mark"_a,
           "Adds the bond with a bookmark to the group.")
      .def("AddCState",
           &changeGroup<&Group::addCState, unsigned int, RDGeom::Point3D>,
           "bondIdx"_a, "vector"_a,
           "Adds the vector of one of the group's bonds, which has to have one "
           "atom outside the group.")
      .def("GetCStates", &getCStates,
           "Returns a tuple of copies of the group's CStates.")
      .def("ClearCStates", &changeGroup<&Group::clearCStates>,
           "Removes the group's CStates.")
      .def("AddAttachPoint",
           &changeGroup<&Group::addAttachPoint, unsigned int, int, std::string>,
           "aIdx"_a, "lvIdx"_a, "idStr"_a,
           "Adds an attachment point, from the index of the atom to attach to, "
           "the index of the leaving atom or -1, and an ID.")
      .def("GetAttachPoints", &getAttachPoints,
           "Returns a tuple of copies of the group's attachment points.")
      .def("ClearAttachPoints", &changeGroup<&Group::clearAttachPoints>,
           "Removes the group's attachment points.")
      .def("AddBracket", &addBracket, "pts"_a,
           "Adds a bracket, from a sequence of 2 or 3 points.")
      .def("GetBrackets", &getBrackets,
           "Returns a tuple of the group's brackets, each a tuple of 3 points.")
      .def("ClearBrackets", &changeGroup<&Group::clearBrackets>,
           "Removes the group's brackets.");
  defineProperties(group);
  defineTypedGetter<std::vector<unsigned int>>(group, "UnsignedVectProp",
                                               "a list of unsigned integers");
  defineTypedGetter<STR_VECT>(group, "StringVectProp", "a list of strings");

  m.def("GetMolSubstanceGroups", &getMolSubstanceGroups, "mol"_a,
        "Returns copies of the molecule's substance groups.");
  m.def("GetMolSubstanceGroupWithIdx", &getMolSubstanceGroupWithIdx, "mol"_a,
        "idx"_a, "Returns one of the molecule's substance groups.");
  m.def(
      "ClearMolSubstanceGroups",
      [](MolHolder &mol) {
        writeMol(
            mol, [](RDMol &rdmol) { rdmol.getSubstanceGroups().clear(); },
            false);
      },
      "mol"_a,
      "Removes the molecule's substance groups. The groups obtained from it "
      "before then raise RuntimeError when used, except for copies.");
  m.def("CreateMolSubstanceGroup", &createMolSubstanceGroup, "mol"_a, "type"_a,
        "Adds an empty substance group to the molecule and returns it. The "
        "type is one from the V3000 mol file format, such as SRU.");
  m.def("CreateMolDataSubstanceGroup", &createMolDataSubstanceGroup, "mol"_a,
        "fieldName"_a, "value"_a,
        "Adds a data substance group without atoms to the molecule and returns "
        "it.");
  m.def("AddMolSubstanceGroup", &addMolSubstanceGroup, "mol"_a, "sgroup"_a,
        "Adds a copy of a substance group to the molecule and returns it. The "
        "group can come from another molecule. Raises ValueError if it has "
        "atoms or bonds that the molecule does not.");
}

}  // namespace RDKit::python
