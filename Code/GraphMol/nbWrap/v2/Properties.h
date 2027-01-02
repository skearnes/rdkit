//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file Properties.h

  \brief The property methods of v2's Mol, Atom, Bond, and SubstanceGroup.

  Each read copies what it needs under the molecule's lock, into a PropertyCopy
  or another substance group, and v1's functions in props.hpp convert the copy
  to Python with the GIL held. Values and errors are then the ones v1 gives.
*/
#ifndef RD_V2_PYTHON_PROPERTIES_H
#define RD_V2_PYTHON_PROPERTIES_H

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <DataStructs/ExplicitBitVect.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolSubstanceGroup.h>
#include <RDGeneral/Dict.h>

#include <cstdint>
#include <string>
#include <type_traits>
#include <utility>

#include "../props.hpp"
#include "Handles.h"
#include "MolHolder.h"

namespace RDKit::python {

//! Copies of some of the properties of a molecule, an atom, or a bond, with
//! the members of RDProps that props.hpp calls.
class PropertyCopy {
 public:
  //! Copies property \c key, or with a null \c key each property that the
  //! flags include.
  PropertyCopy(const RDMol &mol, RDProperties::Scope scope, uint32_t index,
               const std::string *key, bool includePrivate = true,
               bool includeComputed = true) {
    for (auto it = mol.beginProps(true, scope, index); it != mol.endProps();
         ++it) {
      const auto &name = it->name();
      if (key ? name != *key
              : ((!includePrivate && name.starts_with('_')) ||
                 (!includeComputed && it->isComputed(index)))) {
        continue;
      }
      d_dict.insert(Dict::Pair(name, it->getValueAsRDValue(index).release()));
    }
  }

  const Dict &getDict() const { return d_dict; }
  //! The names of the copied properties. The constructor has applied the flags.
  STR_VECT getPropList(bool, bool) const { return d_dict.keys(); }
  bool hasProp(const std::string &key) const { return d_dict.hasVal(key); }
  template <class T>
  void getProp(const std::string &key, T &res) const {
    d_dict.getVal(key, res);
  }
  template <class T>
  bool getPropIfPresent(const std::string &key, T &res) const {
    return d_dict.getValIfPresent(key, res);
  }

 private:
  Dict d_dict;
};

template <class Self>
constexpr auto propertyScope =
    std::is_same_v<Self, AtomHandle>   ? RDProperties::Scope::ATOM
    : std::is_same_v<Self, BondHandle> ? RDProperties::Scope::BOND
                                       : RDProperties::Scope::MOL;

//! Calls \c f with the molecule under the shared lock, and the index of the
//! atom or bond, or the marker for any index for a molecule.
template <class Self, class F>
auto readProperties(Self &self, F &&f) {
  if constexpr (std::is_same_v<Self, MolHolder>) {
    return readMol(
        self,
        [&f](const RDMol &mol) {
          return f(mol, RDProperties::PropIterator::anyIndexMarker);
        },
        false);
  } else {
    return readHandle(self, std::forward<F>(f));
  }
}

//! Whether \c Self holds its properties itself, rather than in the molecule's
//! property arrays.
template <class Self>
constexpr bool isSubstanceGroup = std::is_same_v<Self, SubstanceGroupHandle>;

//! Returns a copy that holds property \c key, or with a null \c key each
//! property that the flags include.
template <class Self>
auto copyProperties(Self &self, const std::string *key,
                    bool includePrivate = true, bool includeComputed = true) {
  if constexpr (isSubstanceGroup<Self>) {
    return readSubstanceGroup(
        self, [](const RDMolSubstanceGroup &group) { return group; });
  } else {
    return readProperties(self, [&](const RDMol &mol, uint32_t index) {
      return PropertyCopy(mol, propertyScope<Self>, index, key, includePrivate,
                          includeComputed);
    });
  }
}

template <class T, class Self>
void setProperty(Self &self, const std::string &key, const T &val,
                 bool computed) {
  if constexpr (std::is_same_v<Self, MolHolder>) {
    writeMol(
        self, [&](RDMol &mol) { mol.setMolProp(key, val, computed); }, false);
  } else if constexpr (isSubstanceGroup<Self>) {
    writeSubstanceGroup(self, [&](RDMolSubstanceGroup &group) {
      group.setProp(key, val, computed);
    });
  } else {
    writeHandle(self, [&](RDMol &mol, uint32_t index) {
      if constexpr (std::is_same_v<Self, AtomHandle>) {
        mol.setSingleAtomProp(key, index, val, computed);
      } else {
        mol.setSingleBondProp(key, index, val, computed);
      }
    });
  }
}

template <class Self>
void clearProperty(Self &self, const std::string &key) {
  if constexpr (std::is_same_v<Self, MolHolder>) {
    writeMol(
        self, [&key](RDMol &mol) { mol.clearMolPropIfPresent(key); }, false);
  } else if constexpr (isSubstanceGroup<Self>) {
    writeSubstanceGroup(
        self, [&key](RDMolSubstanceGroup &group) { group.clearProp(key); });
  } else {
    writeHandle(self, [&key](RDMol &mol, uint32_t index) {
      if constexpr (std::is_same_v<Self, AtomHandle>) {
        mol.clearSingleAtomProp(key, index);
      } else {
        mol.clearSingleBondProp(key, index);
      }
    });
  }
}

//! Whether v1's setters for \c Self take a \c computed argument, and what the
//! argument does.
template <class Self>
constexpr bool hasComputedArgument =
    std::is_same_v<Self, MolHolder> || isSubstanceGroup<Self>;
template <class Self>
constexpr const char *computedDoc =
    std::is_same_v<Self, MolHolder>
        ? " A computed property is removed by ClearComputedProps."
        : " GetPropNames leaves out a computed property by default.";

//! Binds Get<name> for properties of type \c T, without a default.
template <class T, class Self>
void defineTypedGetter(nanobind::class_<Self> &cls, const std::string &name,
                       const std::string &type) {
  using namespace nanobind::literals;
  cls.def(("Get" + name).c_str(),
          [](Self &self, const std::string &key) {
            const auto copy = copyProperties(self, &key);
            return GetProp<std::remove_const_t<decltype(copy)>, T>(&copy, key);
          },
          "key"_a,
          ("Returns property key as " + type +
           ". Raises KeyError if it is not set, and ValueError if it cannot be "
           "converted.")
              .c_str());
}

//! Binds Set<name>, and Get<name> with and without a default, for properties
//! of type \c T.
template <class T, class Self>
void defineTypedProperty(nanobind::class_<Self> &cls, const std::string &name,
                         const std::string &type) {
  namespace nb = nanobind;
  using namespace nb::literals;
  const auto setter = "Set" + name;
  const auto getter = "Get" + name;
  const auto setDoc = "Sets property key to " + type + ".";
  const auto getOrDefaultDoc =
      "Returns property key as " + type +
      ", or default if it is not set. Raises ValueError if it cannot be "
      "converted.";
  if constexpr (hasComputedArgument<Self>) {
    cls.def(
        setter.c_str(),
        [](Self &self, const std::string &key, const T &val, bool computed) {
          setProperty(self, key, val, computed);
        },
        "key"_a, "val"_a, "computed"_a = false,
        (setDoc + computedDoc<Self>).c_str());
  } else {
    cls.def(
        setter.c_str(),
        [](Self &self, const std::string &key, const T &val) {
          setProperty(self, key, val, false);
        },
        "key"_a, "val"_a, setDoc.c_str());
  }
  defineTypedGetter<T>(cls, name, type);
  cls.def(
      getter.c_str(),
      [](Self &self, const std::string &key, nb::object defaultValue) {
        const auto copy = copyProperties(self, &key);
        return GetPropOrDefault<std::remove_const_t<decltype(copy)>, T>(
            &copy, key, std::move(defaultValue));
      },
      "key"_a, "default"_a, getOrDefaultDoc.c_str());
}

//! Binds v1's property methods, with v1's arguments and defaults.
template <class Self>
void defineProperties(nanobind::class_<Self> &cls) {
  namespace nb = nanobind;
  using namespace nb::literals;
  constexpr bool isMol = std::is_same_v<Self, MolHolder>;
  if constexpr (hasComputedArgument<Self>) {
    cls.def(
        "SetProp",
        [](Self &self, const std::string &key, const std::string &val,
           bool computed) { setProperty(self, key, val, computed); },
        "key"_a, "val"_a, "computed"_a = false,
        (std::string("Sets property key to a string.") + computedDoc<Self>)
            .c_str());
  } else {
    cls.def(
        "SetProp",
        [](Self &self, const std::string &key, const std::string &val) {
          setProperty(self, key, val, false);
        },
        "key"_a, "val"_a, "Sets property key to a string.");
  }
  cls.def(
         "GetProp",
         [](Self &self, const std::string &key, bool autoConvert) {
           const auto copy = copyProperties(self, &key);
           return GetPyProp(&copy, key, autoConvert);
         },
         "key"_a, "autoConvert"_a = false,
         "Returns property key as a string, or with autoConvert as the Python "
         "type of its value. Raises KeyError if it is not set.")
      .def(
          "GetProp",
          [](Self &self, const std::string &key, bool autoConvert,
             nb::object defaultValue) {
            const auto copy = copyProperties(self, &key);
            return GetPyPropOrDefault(&copy, key, autoConvert,
                                      std::move(defaultValue));
          },
          "key"_a, "autoConvert"_a = false, "default"_a = nb::none(),
          "Returns property key as a string, or with autoConvert as the Python "
          "type of its value, or default if it is not set.");
  defineTypedProperty<int>(cls, "IntProp", "an integer");
  defineTypedProperty<unsigned int>(cls, "UnsignedProp", "an unsigned integer");
  defineTypedProperty<double>(cls, "DoubleProp", "a float");
  defineTypedProperty<bool>(cls, "BoolProp", "a bool");
  cls.def(
         "HasProp",
         [](Self &self, const std::string &key) {
           if constexpr (isSubstanceGroup<Self>) {
             return readSubstanceGroup(
                 self, [&key](const RDMolSubstanceGroup &group) {
                   return group.hasProp(key);
                 });
           } else {
             return readProperties(
                 self,
                 [&key](const RDMol &mol, [[maybe_unused]] uint32_t index) {
                   if constexpr (isMol) {
                     return mol.hasProp(key);
                   } else if constexpr (std::is_same_v<Self, AtomHandle>) {
                     return mol.hasAtomProp(key, index);
                   } else {
                     return mol.hasBondProp(key, index);
                   }
                 });
           }
         },
         "key"_a, "Returns whether property key is set.")
      .def("ClearProp", &clearProperty<Self>, "key"_a,
           "Removes property key, if it is set.")
      .def(
          "GetPropNames",
          [](Self &self, bool includePrivate, bool includeComputed) {
            if constexpr (isSubstanceGroup<Self>) {
              return readSubstanceGroup(
                  self, [&](const RDMolSubstanceGroup &group) {
                    return group.getPropList(includePrivate, includeComputed);
                  });
            } else {
              return readProperties(
                  self, [&](const RDMol &mol, uint32_t index) {
                    return mol.getPropList(includePrivate, includeComputed,
                                           propertyScope<Self>, index);
                  });
            }
          },
          "includePrivate"_a = false, "includeComputed"_a = false,
          "Returns the names of the properties that are set. Private names "
          "start with an underscore.")
      .def(
          "GetPropsAsDict",
          [](Self &self, bool includePrivate, bool includeComputed,
             bool autoConvertStrings) {
            const auto copy =
                copyProperties(self, nullptr, includePrivate, includeComputed);
            return GetPropsAsDict(copy, includePrivate, includeComputed,
                                  autoConvertStrings);
          },
          "includePrivate"_a = !isMol, "includeComputed"_a = !isMol,
          "autoConvertStrings"_a = true,
          "Returns the properties that are set as a dictionary, which leaves "
          "out values without a Python type. With autoConvertStrings, a string "
          "that reads as a number becomes one.");
}

//! Binds an atom's bit vector properties, which v1's molecules and bonds lack.
inline void defineBitVectProperties(nanobind::class_<AtomHandle> &cls) {
  using namespace nanobind::literals;
  cls.def(
      "SetExplicitBitVectProp",
      [](AtomHandle &self, const std::string &key, const ExplicitBitVect &val) {
        setProperty(self, key, val, false);
      },
      "key"_a, "val"_a, "Sets property key to an ExplicitBitVect.");
  defineTypedGetter<ExplicitBitVect>(cls, "ExplicitBitVectProp",
                                     "an ExplicitBitVect");
}

}  // namespace RDKit::python

#endif
