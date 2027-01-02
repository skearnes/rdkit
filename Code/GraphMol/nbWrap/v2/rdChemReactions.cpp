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
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/ChemReactions/Reaction.h>
#include <GraphMol/ChemReactions/ReactionParser.h>
#include <GraphMol/ChemReactions/ReactionRunner.h>
#include <GraphMol/ChemReactions/ReactionUtils.h>
#include <GraphMol/Depictor/DepictUtils.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "../props.hpp"
#include "MolHolder.h"
#include "RandomSeed.h"
#include "Substruct.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

//! The deleter of a reaction's template, which is the molecule of a Python Mol.
struct TemplateOwner {
  MolHolder &holder;
  //! Keeps the holder alive.
  nb::object mol;

  void operator()(RDMol *) {
    const nb::gil_scoped_acquire gil;
    mol.reset();
  }
};

//! Returns the Mol's molecule as a template, so that the reaction and Python
//! share it. Needs the GIL.
std::shared_ptr<RDMol> toTemplate(MolHolder &holder) {
  return {&holder.mol, TemplateOwner{holder, ownerOf(holder)}};
}

const TemplateOwner &ownerOf(const std::shared_ptr<RDMol> &templ) {
  return *std::get_deleter<TemplateOwner>(templ);
}

//! The reaction behind a Python v2 ChemicalReaction.
/*!
  Its templates are the molecules of Python Mols, made by toTemplate. The GIL
  guards the members, and each Mol's lock guards its molecule. So a binding that
  uses the templates copies the reaction with share, and releases the GIL to
  work on the copy under the templates' locks.
*/
struct ReactionHolder {
  RDMolReaction rxn;
  //! The parameters that Python sees, which \c rxn's own do not follow.
  SubstructMatchParameters substructParams;
  //! Counts the changes to \c rxn.
  std::uint64_t numChanges = 0;
};

//! Returns the reaction to change. Needs the GIL.
RDMolReaction &toChange(ReactionHolder &self) {
  ++self.numChanges;
  return self.rxn;
}

//! Copies the reaction but not its templates. Needs the GIL.
RDMolReaction share(const ReactionHolder &self) {
  return self.rxn.withTemplates([](const auto &mol) { return mol; });
}

//! Copies the reaction as share does, with the parameters that Python sees.
//! \throws ValueErrorException if the parameters have a Python function.
RDMolReaction shareToMatch(const ReactionHolder &self) {
  auto res = share(self);
  res.getSubstructParams() = toRDMolParameters(self.substructParams);
  return res;
}

//! Returns the reaction for Python, with its molecules moved to new Mols. Needs
//! the GIL.
ReactionHolder toHolder(RDMolReaction &&rxn) {
  ReactionHolder res;
  res.rxn = rxn.withTemplates([](const auto &mol) {
    const auto owner = makeOwner(std::move(*mol));
    return toTemplate(nb::cast<MolHolder &>(owner));
  });
  return res;
}

void addHolders(const RDMolReaction::Templates &templates,
                std::vector<MolHolder *> &holders) {
  for (const auto &templ : templates) {
    holders.push_back(&ownerOf(templ).holder);
  }
}

//! Returns the holders of the reaction's reactants, products, and agents.
std::vector<MolHolder *> holdersOf(const RDMolReaction &rxn) {
  std::vector<MolHolder *> res;
  addHolders(rxn.getReactants(), res);
  addHolders(rxn.getProducts(), res);
  addHolders(rxn.getAgents(), res);
  return res;
}

//! Calls \c f with a copy of the reaction whose templates no thread writes
//! meanwhile, and returns its result.
template <class F>
auto readReaction(const ReactionHolder &self, F &&f) {
  const auto rxn = share(self);
  return readMols(holdersOf(rxn),
                  [&](const std::vector<const RDMol *> &) { return f(rxn); });
}

//! Calls \c f with a copy of the reaction whose templates no other thread uses
//! meanwhile.
template <class F>
void writeTemplates(const ReactionHolder &self, F &&f) {
  auto rxn = share(self);
  writeMols(holdersOf(rxn), {},
            [&](const std::vector<RDMol *> &,
                const std::vector<const RDMol *> &) { f(rxn); });
}

//! Calls \c f with a copy of the reaction as writeTemplates does, and keeps the
//! copy. If another thread changes the reaction meanwhile, starts again with
//! what it left, so \c f may be called several times.
template <class F>
void changeReaction(ReactionHolder &self, F &&f) {
  while (true) {
    const auto numChanges = self.numChanges;
    // Keeps the templates that f removes until their locks are released.
    const auto before = share(self);
    auto rxn = share(self);
    writeMols(holdersOf(before), {},
              [&](const std::vector<RDMol *> &,
                  const std::vector<const RDMol *> &) { f(rxn); });
    if (self.numChanges == numChanges) {
      // Swapped, so that the old templates are let go once self is whole.
      std::swap(toChange(self), rxn);
      return;
    }
  }
}

void compute2DCoords(const ReactionHolder &self, double spacing,
                     bool updateProps, bool canonOrient,
                     unsigned int nFlipsPerSample, unsigned int nSample,
                     int sampleSeed, bool permuteDeg4Nodes, double bondLength) {
  const int seed = nSample ? toSeed(sampleSeed) : sampleSeed;
  writeTemplates(self, [&](RDMolReaction &rxn) {
    std::vector<MolHolder *> holders;
    addHolders(rxn.getReactants(), holders);
    addHolders(rxn.getProducts(), holders);
    // writeMols misses a conformer that is removed where another is added.
    std::erase_if(holders, [](const MolHolder *holder) {
      return !holder->mol.getNumConformers();
    });
    const RDDepict::ScopedBondLength scope(bondLength);
    RDDepict::compute2DCoordsForReaction(rxn, spacing, updateProps, canonOrient,
                                         nFlipsPerSample, nSample, seed,
                                         permuteDeg4Nodes);
    for (MolHolder *holder : holders) {
      ++holder->removals.conformers;
    }
  });
}

void initialize(ReactionHolder &self, bool silent) {
  changeReaction(
      self, [silent](RDMolReaction &rxn) { rxn.initReactantMatchers(silent); });
}

//! Initializes the reaction if it has not been, and returns what shareToMatch
//! does.
RDMolReaction shareToRun(ReactionHolder &self) {
  if (!self.rxn.isInitialized()) {
    initialize(self, false);
  }
  return shareToMatch(self);
}

//! Returns new Python Mols for the products.
nb::tuple toPython(std::vector<RDMolReaction::Templates> &&products) {
  nb::list res;
  for (const auto &set : products) {
    nb::list mols;
    for (const auto &mol : set) {
      mols.append(makeOwner(std::move(*mol)));
    }
    res.append(nb::tuple(mols));
  }
  return nb::tuple(res);
}

nb::tuple runReactants(ReactionHolder &self, const nb::object &reactants,
                       unsigned int maxProducts) {
  // Holds the Mols, which reactants may make only as it is read.
  std::vector<nb::object> mols;
  std::vector<MolHolder *> holders;
  for (std::size_t i = 0; i < nb::len(reactants); ++i) {
    const auto &mol = mols.emplace_back(reactants[i]);
    if (mol.is_none()) {
      throw nb::value_error("reaction called with None reactants");
    }
    if (!nb::try_cast(mol, holders.emplace_back())) {
      throw nb::type_error("reaction called with a reactant that is not a Mol");
    }
  }
  const auto numReactants = holders.size();
  const auto rxn = shareToRun(self);
  for (MolHolder *holder : holdersOf(rxn)) {
    holders.push_back(holder);
  }
  return toPython(
      readMols(holders, [&](const std::vector<const RDMol *> &pointers) {
        return rxn.runReactants(
            {pointers.begin(), pointers.begin() + numReactants}, maxProducts);
      }));
}

nb::tuple runReactant(ReactionHolder &self, MolHolder &reactant,
                      unsigned int reactionIdx) {
  const auto rxn = shareToRun(self);
  auto holders = holdersOf(rxn);
  holders.push_back(&reactant);
  return toPython(
      readMols(holders, [&](const std::vector<const RDMol *> &pointers) {
        return rxn.runReactant(pointers.back(), reactionIdx);
      }));
}

//! Returns the atoms of each bond.
std::vector<std::pair<std::uint32_t, std::uint32_t>> bondAtoms(
    const RDMol &mol) {
  std::vector<std::pair<std::uint32_t, std::uint32_t>> res;
  for (std::uint32_t i = 0; i < mol.getNumBonds(); ++i) {
    const auto &bond = mol.getBond(i);
    res.emplace_back(bond.getBeginAtomIdx(), bond.getEndAtomIdx());
  }
  return res;
}

bool runReactantInPlace(ReactionHolder &self, MolHolder &reactant,
                        bool removeUnmatchedAtoms) {
  const auto rxn = shareToRun(self);
  return writeMols(
      {&reactant}, holdersOf(rxn),
      [&](const std::vector<RDMol *> &mols,
          const std::vector<const RDMol *> &) {
        RDMol &mol = *mols[0];
        const auto before = bondAtoms(mol);
        const bool res = rxn.runReactant(mol, removeUnmatchedAtoms);
        // writeMols misses a bond that is removed where another is added.
        const auto after = bondAtoms(mol);
        if (after.size() >= before.size() &&
            !std::equal(before.begin(), before.end(), after.begin())) {
          ++reactant.removals.bonds;
        }
        return res;
      });
}

using TemplateGetter =
    const RDMolReaction::Templates &(RDMolReaction::*)() const;

//! Returns the Mols of the reactants, products, or agents.
template <TemplateGetter get>
nb::list getTemplates(const ReactionHolder &self) {
  nb::list res;
  for (const auto &templ : (self.rxn.*get)()) {
    res.append(ownerOf(templ).mol);
  }
  return res;
}

template <TemplateGetter get>
nb::object getTemplate(const ReactionHolder &self, unsigned int which) {
  const auto &templates = (self.rxn.*get)();
  if (which >= templates.size()) {
    throw nb::value_error("requested template index too high");
  }
  return ownerOf(templates[which]).mol;
}

template <unsigned int (RDMolReaction::*add)(std::shared_ptr<RDMol>)>
unsigned int addTemplate(ReactionHolder &self, MolHolder &mol) {
  return (toChange(self).*add)(toTemplate(mol));
}

//! Calls \c remove with the reaction and a vector for the templates it removes,
//! and adds their Mols to \c targetList, if given.
template <class F>
void removeTemplates(ReactionHolder &self, std::optional<nb::list> targetList,
                     F &&remove) {
  RDMolReaction::Templates removed;
  changeReaction(self, [&](RDMolReaction &rxn) {
    removed.clear();
    remove(rxn, targetList ? &removed : nullptr);
  });
  for (const auto &templ : removed) {
    targetList->append(ownerOf(templ).mol);
  }
}

template <void (RDMolReaction::*remove)(double, bool,
                                        RDMolReaction::Templates *)>
void removeUnmappedTemplates(ReactionHolder &self,
                             double thresholdUnmappedAtoms,
                             bool moveToAgentTemplates,
                             std::optional<nb::list> targetList) {
  removeTemplates(self, std::move(targetList),
                  [=](RDMolReaction &rxn, RDMolReaction::Templates *removed) {
                    (rxn.*remove)(thresholdUnmappedAtoms, moveToAgentTemplates,
                                  removed);
                  });
}

//! Whether a molecule matches one of the reaction's templates of a kind.
template <bool (*matches)(const RDMolReaction &, const RDMol &)>
bool isMoleculeOfReaction(const ReactionHolder &self, MolHolder &mol) {
  const auto rxn = shareToMatch(self);
  auto holders = holdersOf(rxn);
  holders.push_back(&mol);
  return readMols(holders, [&](const std::vector<const RDMol *> &mols) {
    return matches(rxn, *mols.back());
  });
}

//! Returns the result of \c f for the two reactions, which search the first for
//! the second with the first's parameters.
template <class F>
bool compareReactions(const ReactionHolder &reaction,
                      const ReactionHolder &queryReaction, F &&f) {
  const auto rxn = shareToMatch(reaction);
  const auto query = share(queryReaction);
  auto holders = holdersOf(rxn);
  for (MolHolder *holder : holdersOf(query)) {
    holders.push_back(holder);
  }
  return readMols(holders, [&](const std::vector<const RDMol *> &) {
    return f(rxn, query);
  });
}

using ReactionComparison = bool (*)(const RDMolReaction &,
                                    const RDMolReaction &);

template <ReactionComparison f>
bool hasTemplateSubstructMatch(const ReactionHolder &reaction,
                               const ReactionHolder &queryReaction) {
  return compareReactions(reaction, queryReaction, f);
}

//! Calls a reader without the GIL. Returns null, which is None in Python, if it
//! does.
template <class F>
ReactionHolder *read(F &&reader) {
  std::unique_ptr<RDMolReaction> rxn;
  {
    const nb::gil_scoped_release release;
    rxn = reader();
  }
  return rxn ? new ReactionHolder(toHolder(std::move(*rxn))) : nullptr;
}

ReactionHolder *readText(const std::string &text,
                         std::map<std::string, std::string> replacements,
                         bool useSmiles) {
  v2::ReactionParser::ReactionSmartsParserParams params;
  params.replacements = std::move(replacements);
  return read([&] {
    return useSmiles ? RDMolReactionFromSmiles(text, params)
                     : RDMolReactionFromSmarts(text, params);
  });
}

v2::FileParsers::MolFileParserParams molFileParams(bool sanitize, bool removeHs,
                                                   bool strictParsing) {
  v2::FileParsers::MolFileParserParams res;
  res.sanitize = sanitize;
  res.removeHs = removeHs;
  res.strictParsing = strictParsing;
  return res;
}

//! Binds Set<name> and Get<name> for properties of type \c T.
template <class T>
void defineProperty(nb::class_<ReactionHolder> &cls, const std::string &name,
                    const std::string &type) {
  cls.def(("Set" + name).c_str(),
          [](ReactionHolder &self, const std::string &key, const T &val,
             bool computed) { toChange(self).setProp(key, val, computed); },
          "key"_a, "val"_a, "computed"_a = false,
          ("Sets property key to " + type +
           ". A computed property is removed by ClearComputedProps.")
              .c_str());
  cls.def(("Get" + name).c_str(),
          [](const ReactionHolder &self, const std::string &key) {
            return GetProp<RDMolReaction, T>(&self.rxn, key);
          },
          "key"_a,
          ("Returns property key as " + type +
           ". Raises KeyError if it is not set, and ValueError if it cannot be "
           "converted.")
              .c_str());
}

void defineProperties(nb::class_<ReactionHolder> &cls) {
  defineProperty<std::string>(cls, "Prop", "a string");
  defineProperty<int>(cls, "IntProp", "an integer");
  defineProperty<unsigned int>(cls, "UnsignedProp", "an unsigned integer");
  defineProperty<double>(cls, "DoubleProp", "a float");
  defineProperty<bool>(cls, "BoolProp", "a bool");
  cls.def(
         "HasProp",
         [](const ReactionHolder &self, const std::string &key) {
           return self.rxn.hasProp(key);
         },
         "key"_a, "Returns whether property key is set.")
      .def(
          "ClearProp",
          [](ReactionHolder &self, const std::string &key) {
            toChange(self).clearProp(key);
          },
          "key"_a, "Removes property key, if it is set.")
      .def(
          "ClearComputedProps",
          [](ReactionHolder &self) { toChange(self).clearComputedProps(); },
          "Removes the computed properties.")
      .def(
          "GetPropNames",
          [](const ReactionHolder &self, bool includePrivate,
             bool includeComputed) {
            return self.rxn.getPropList(includePrivate, includeComputed);
          },
          "includePrivate"_a = false, "includeComputed"_a = false,
          "Returns the names of the properties that are set. Private names "
          "start with an underscore.")
      .def(
          "GetPropsAsDict",
          [](const ReactionHolder &self, bool includePrivate,
             bool includeComputed, bool autoConvertStrings) {
            return GetPropsAsDict(self.rxn, includePrivate, includeComputed,
                                  autoConvertStrings);
          },
          "includePrivate"_a = false, "includeComputed"_a = false,
          "autoConvertStrings"_a = true,
          "Returns the properties that are set as a dictionary, which leaves "
          "out values without a Python type. With autoConvertStrings, a string "
          "that reads as a number becomes one.");
}

const char *reactionDoc =
    R"DOC(A chemical reaction: templates for its reactants, products, and agents.

The reaction and Python share the templates, so a change to a Mol that was
added to a reaction, or that it returned, changes the reaction.

  >>> from rdkit.V2 import Chem as ChemV2
  >>> from rdkit.V2.Chem import rdChemReactions
  >>> rxn = rdChemReactions.ReactionFromSmarts(
  ...     '[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]')
  >>> reactants = [ChemV2.MolFromSmiles('C(=O)O'), ChemV2.MolFromSmiles('CNC')]
  >>> products = rxn.RunReactants(reactants)
  >>> ChemV2.MolToSmiles(products[0][0])
  'CN(C)C=O'
)DOC";

std::string removeUnmappedDoc(const std::string &kind) {
  return "Removes the " + kind + R"DOC( templates with too few mapped atoms.

A template stays if at least the fraction thresholdUnmappedAtoms of its heavy
atoms have a map number. With moveToAgentTemplates the others become agents.
They are added to targetList if it is given.)DOC";
}

void defineReaction(nb::module_ &m) {
  nb::class_<ReactionHolder> cls(m, "ChemicalReaction", reactionDoc);
  cls.def(nb::init<>(), "Makes a reaction without templates.")
      .def(
          "__init__",
          [](ReactionHolder *self, const ReactionHolder &other) {
            auto copy =
                toHolder(readReaction(other, [](const RDMolReaction &rxn) {
                  return RDMolReaction(rxn);
                }));
            copy.substructParams = other.substructParams;
            new (self) ReactionHolder(std::move(copy));
          },
          "other"_a, "Copies a reaction and its templates.")
      .def(
          "__init__",
          [](ReactionHolder *self, const ChemicalReaction &v1Reaction) {
            auto converted = toHolder(toRDMolReaction(v1Reaction));
            converted.substructParams = v1Reaction.getSubstructParams();
            new (self) ReactionHolder(std::move(converted));
          },
          "v1Reaction"_a, "Converts a v1 reaction.")
      .def(
          "GetNumReactantTemplates",
          [](const ReactionHolder &self) {
            return self.rxn.getNumReactantTemplates();
          },
          "Returns the number of reactants the reaction takes.")
      .def(
          "GetNumProductTemplates",
          [](const ReactionHolder &self) {
            return self.rxn.getNumProductTemplates();
          },
          "Returns the number of products the reaction makes.")
      .def(
          "GetNumAgentTemplates",
          [](const ReactionHolder &self) {
            return self.rxn.getNumAgentTemplates();
          },
          "Returns the number of agents the reaction has.")
      .def("AddReactantTemplate",
           &addTemplate<&RDMolReaction::addReactantTemplate>, "mol"_a,
           "Adds a reactant, and returns how many there are.")
      .def("AddProductTemplate",
           &addTemplate<&RDMolReaction::addProductTemplate>, "mol"_a,
           "Adds a product, and returns how many there are.")
      .def("AddAgentTemplate", &addTemplate<&RDMolReaction::addAgentTemplate>,
           "mol"_a, "Adds an agent, and returns how many there are.")
      .def("GetReactantTemplate", &getTemplate<&RDMolReaction::getReactants>,
           "which"_a,
           "Returns a reactant. Raises ValueError if the index is too high.")
      .def("GetProductTemplate", &getTemplate<&RDMolReaction::getProducts>,
           "which"_a,
           "Returns a product. Raises ValueError if the index is too high.")
      .def("GetAgentTemplate", &getTemplate<&RDMolReaction::getAgents>,
           "which"_a,
           "Returns an agent. Raises ValueError if the index is too high.")
      .def("GetReactants", &getTemplates<&RDMolReaction::getReactants>,
           "Returns a list of the reactants.")
      .def("GetProducts", &getTemplates<&RDMolReaction::getProducts>,
           "Returns a list of the products.")
      .def("GetAgents", &getTemplates<&RDMolReaction::getAgents>,
           "Returns a list of the agents.")
      .def("RemoveUnmappedReactantTemplates",
           &removeUnmappedTemplates<
               &RDMolReaction::removeUnmappedReactantTemplates>,
           "thresholdUnmappedAtoms"_a = 0.2, "moveToAgentTemplates"_a = true,
           "targetList"_a = nb::none(), removeUnmappedDoc("reactant").c_str())
      .def("RemoveUnmappedProductTemplates",
           &removeUnmappedTemplates<
               &RDMolReaction::removeUnmappedProductTemplates>,
           "thresholdUnmappedAtoms"_a = 0.2, "moveToAgentTemplates"_a = true,
           "targetList"_a = nb::none(), removeUnmappedDoc("product").c_str())
      .def(
          "RemoveAgentTemplates",
          [](ReactionHolder &self, std::optional<nb::list> targetList) {
            removeTemplates(
                self, std::move(targetList),
                [](RDMolReaction &rxn, RDMolReaction::Templates *removed) {
                  rxn.removeAgentTemplates(removed);
                });
          },
          "targetList"_a = nb::none(),
          "Removes the agents, adding them to targetList if it is given.")
      .def("Initialize", &initialize, "silent"_a = false,
           "Validates the reaction, and prepares its product templates. The "
           "methods that run a reaction do this if it has not been done.")
      .def(
          "IsInitialized",
          [](const ReactionHolder &self) { return self.rxn.isInitialized(); },
          "Returns whether the reaction is valid and ready to run.")
      .def(
          "Validate",
          [](const ReactionHolder &self, bool silent) {
            return readReaction(self, [silent](const RDMolReaction &rxn) {
              std::pair<unsigned int, unsigned int> res;
              rxn.validate(res.first, res.second, silent);
              return res;
            });
          },
          "silent"_a = false,
          "Returns the numbers of warnings and errors in the reaction, which "
          "are logged unless silent is set.")
      .def(
          "RunReactants", &runReactants, "reactants"_a, "maxProducts"_a = 1000,
          R"DOC(Runs the reaction on a sequence of Mols, one for each reactant template.

Returns a tuple with a tuple of products for each way the reactants match.
Stops after maxProducts of them unless maxProducts is 0. The products are not
sanitized.)DOC")
      .def("RunReactant", &runReactant, "reactant"_a, "reactionIdx"_a,
           "Runs the reaction on the reactant for template reactionIdx alone. "
           "Returns the parts of the products that come from it, as "
           "RunReactants does.")
      .def(
          "RunReactantInPlace", &runReactantInPlace, "reactant"_a,
          "removeUnmatchedAtoms"_a = true,
          R"DOC(Changes the reactant into the product, and returns whether it changed.

The reaction must have one reactant and one product, and cannot add atoms. With
removeUnmatchedAtoms, atoms of the reactant that are not connected to the
product are removed.)DOC")
      .def("IsMoleculeReactant",
           &isMoleculeOfReaction<&isMoleculeReactantOfReaction>, "mol"_a,
           "Returns whether the molecule matches a reactant template.")
      .def("IsMoleculeProduct",
           &isMoleculeOfReaction<&isMoleculeProductOfReaction>, "mol"_a,
           "Returns whether the molecule matches a product template.")
      .def("IsMoleculeAgent", &isMoleculeOfReaction<&isMoleculeAgentOfReaction>,
           "mol"_a, "Returns whether the molecule is one of the agents.")
      .def(
          "GetReactingAtoms",
          [](const ReactionHolder &self, bool mappedAtomsOnly) {
            nb::list res;
            for (const auto &atoms : readReaction(
                     self, [mappedAtomsOnly](const RDMolReaction &rxn) {
                       return getReactingAtoms(rxn, mappedAtomsOnly);
                     })) {
              res.append(nb::tuple(nb::cast(atoms)));
            }
            return nb::tuple(res);
          },
          "mappedAtomsOnly"_a = false,
          "Returns a tuple for each reactant template with the indices of its "
          "atoms that the reaction changes.")
      .def(
          "GetSubstructParams",
          [](ReactionHolder &self) -> SubstructMatchParameters & {
            return self.substructParams;
          },
          nb::rv_policy::reference_internal,
          "Returns the Chem.SubstructMatchParameters that the reaction matches "
          "molecules to its templates with. Changing them changes the "
          "reaction. Matching raises ValueError if they have a Python "
          "function.")
      .def(
          "_getImplicitPropertiesFlag",
          [](const ReactionHolder &self) {
            return self.rxn.getImplicitPropertiesFlag();
          },
          "Returns whether the reaction can have implicit properties.")
      .def(
          "_setImplicitPropertiesFlag",
          [](ReactionHolder &self, bool val) {
            toChange(self).setImplicitPropertiesFlag(val);
          },
          "val"_a, "Sets whether the reaction can have implicit properties.");
  defineProperties(cls);
}

void defineReaders(nb::module_ &m) {
  using Replacements = std::map<std::string, std::string>;
  m.def(
      "ReactionFromSmarts", &readText, "SMARTS"_a,
      "replacements"_a = Replacements(), "useSmiles"_a = false,
      R"DOC(Returns a reaction from a reaction SMARTS, which can have CX extensions.

With useSmiles the templates are read as SMILES. replacements is used as
MolFromSmiles uses it. Raises ValueError if the text cannot be parsed.)DOC");
  m.def(
      "ReactionFromSmiles",
      [](const std::string &smiles, Replacements replacements) {
        return readText(smiles, std::move(replacements), true);
      },
      "SMILES"_a, "replacements"_a = Replacements(),
      "Returns a reaction from a reaction SMILES, as ReactionFromSmarts does "
      "with useSmiles.");
  m.def(
      "ReactionFromRxnFile",
      [](const std::string &filename, bool sanitize, bool removeHs,
         bool strictParsing) {
        return read([&] {
          return RDMolReactionFromRxnFile(
              filename, molFileParams(sanitize, removeHs, strictParsing));
        });
      },
      "filename"_a, "sanitize"_a = false, "removeHs"_a = false,
      "strictParsing"_a = true,
      "Returns a reaction from an MDL RXN file, or None if the file cannot be "
      "opened or is empty.");
  m.def(
      "ReactionFromRxnBlock",
      [](const std::string &rxnblock, bool sanitize, bool removeHs,
         bool strictParsing) {
        return read([&] {
          return RDMolReactionFromRxnBlock(
              rxnblock, molFileParams(sanitize, removeHs, strictParsing));
        });
      },
      "rxnblock"_a, "sanitize"_a = false, "removeHs"_a = false,
      "strictParsing"_a = true,
      "Returns a reaction from the text of an MDL RXN file.");
  m.def(
      "ReactionFromMolecule",
      [](MolHolder &mol) {
        return toHolder(std::move(*readMol(mol, [](const RDMol &rdmol) {
          return RxnMolToChemicalReaction(rdmol);
        })));
      },
      "mol"_a,
      "Returns a reaction from a molecule whose atoms have their role in the "
      "reaction as a property, such as one from ReactionToMolecule.");
}

//! Calls \c write with the reaction, and returns its text.
/*!
  Random SMILES draw from the generator that v1's writers share, which is not
  thread-safe, so they are written from a copy with the GIL held, as v1's
  bindings write them.
*/
template <class F>
std::string writeText(const ReactionHolder &self, bool doRandom, F &&write) {
  if (!doRandom) {
    return readReaction(self, write);
  }
  const auto copy = readReaction(
      self, [](const RDMolReaction &rxn) { return RDMolReaction(rxn); });
  return write(copy);
}

//! Binds a SMILES or SMARTS writer: \c write takes the reaction and the
//! parameters.
template <class F>
void defineTextWriter(nb::module_ &m, const char *name, F write,
                      const char *doc) {
  // The parameters are taken by value, so that another thread cannot change
  // them while the reaction is written.
  m.def(
      name,
      [write](const ReactionHolder &reaction, SmilesWriteParams params) {
        return writeText(
            reaction, params.doRandom,
            [&](const RDMolReaction &rxn) { return write(rxn, params); });
      },
      "reaction"_a, "params"_a, doc);
}

//! Binds a CXSMILES or CXSMARTS writer: \c write takes the reaction, the
//! parameters, and the extensions to write.
template <class F>
void defineCXTextWriter(nb::module_ &m, const char *name, F write,
                        const char *doc) {
  m.def(
      name,
      [write](const ReactionHolder &reaction, SmilesWriteParams params,
              std::uint32_t flags) {
        return writeText(reaction, params.doRandom,
                         [&](const RDMolReaction &rxn) {
                           return write(rxn, params, flags);
                         });
      },
      "reaction"_a, "params"_a, "flags"_a = SmilesWrite::CXSmilesFields::CX_ALL,
      doc);
}

//! Returns \c write's text for the reaction, with v1's default parameters apart
//! from \c canonical.
template <class F>
std::string writeWithDefaults(const ReactionHolder &reaction, bool canonical,
                              F &&write) {
  SmilesWriteParams params;
  params.canonical = canonical;
  return readReaction(
      reaction, [&](const RDMolReaction &rxn) { return write(rxn, params); });
}

const char *toSmartsDoc =
    "Returns a reaction SMARTS. params is a Chem.SmilesWriteParams, and the "
    "order of the templates and atoms is kept without it.";
const char *toSmilesDoc =
    "Returns a reaction SMILES. Takes canonical, or a Chem.SmilesWriteParams.";
const char *toCXSmartsDoc =
    "Returns a reaction SMARTS with CX extensions. flags has the extensions to "
    "write (Chem.CXSmilesFields).";
const char *toCXSmilesDoc =
    "Returns a reaction SMILES with CX extensions. flags has the extensions to "
    "write (Chem.CXSmilesFields).";

void defineWriters(nb::module_ &m) {
  const auto toSmarts = [](const RDMolReaction &rxn,
                           const SmilesWriteParams &params) {
    return ChemicalReactionToRxnSmarts(rxn, params);
  };
  const auto toSmiles = [](const RDMolReaction &rxn,
                           const SmilesWriteParams &params) {
    return ChemicalReactionToRxnSmiles(rxn, params);
  };
  const auto toCXSmarts =
      [](const RDMolReaction &rxn, const SmilesWriteParams &params,
         std::uint32_t flags = SmilesWrite::CXSmilesFields::CX_ALL) {
        return ChemicalReactionToCXRxnSmarts(rxn, params, flags);
      };
  const auto toCXSmiles =
      [](const RDMolReaction &rxn, const SmilesWriteParams &params,
         std::uint32_t flags = SmilesWrite::CXSmilesFields::CX_ALL) {
        return ChemicalReactionToCXRxnSmiles(rxn, params, flags);
      };
  m.def(
      "ReactionToSmarts",
      [toSmarts](const ReactionHolder &reaction) {
        return writeWithDefaults(reaction, false, toSmarts);
      },
      "reaction"_a, toSmartsDoc);
  defineTextWriter(m, "ReactionToSmarts", toSmarts, toSmartsDoc);
  m.def(
      "ReactionToSmiles",
      [toSmiles](const ReactionHolder &reaction, bool canonical) {
        return writeWithDefaults(reaction, canonical, toSmiles);
      },
      "reaction"_a, "canonical"_a = true, toSmilesDoc);
  defineTextWriter(m, "ReactionToSmiles", toSmiles, toSmilesDoc);
  m.def(
      "ReactionToCXSmarts",
      [toCXSmarts](const ReactionHolder &reaction) {
        return writeWithDefaults(reaction, false, toCXSmarts);
      },
      "reaction"_a, toCXSmartsDoc);
  defineCXTextWriter(m, "ReactionToCXSmarts", toCXSmarts, toCXSmartsDoc);
  m.def(
      "ReactionToCXSmiles",
      [toCXSmiles](const ReactionHolder &reaction, bool canonical) {
        return writeWithDefaults(reaction, canonical, toCXSmiles);
      },
      "reaction"_a, "canonical"_a = true, toCXSmilesDoc);
  defineCXTextWriter(m, "ReactionToCXSmiles", toCXSmiles, toCXSmilesDoc);

  m.def(
      "ReactionToRxnBlock",
      [](const ReactionHolder &reaction, bool separateAgents, bool forceV3000) {
        return readReaction(reaction, [=](const RDMolReaction &rxn) {
          return ChemicalReactionToRxnBlock(rxn, separateAgents, forceV3000);
        });
      },
      "reaction"_a, "separateAgents"_a = false, "forceV3000"_a = false,
      R"DOC(Returns the text of an MDL RXN file, V2000 unless forceV3000 is set.

Agents are written as reactants unless separateAgents is set. In V2000, a
template without a conformer is written with 2D coordinates.)DOC");
  m.def(
      "ReactionToV3KRxnBlock",
      [](const ReactionHolder &reaction, bool separateAgents) {
        return readReaction(reaction, [=](const RDMolReaction &rxn) {
          return ChemicalReactionToV3KRxnBlock(rxn, separateAgents);
        });
      },
      "reaction"_a, "separateAgents"_a = false,
      "Returns the text of a V3000 MDL RXN file. Agents are written as "
      "reactants unless separateAgents is set.");
  m.def(
      "ReactionToMolecule",
      [](const ReactionHolder &reaction) {
        return makeOwner(
            std::move(*readReaction(reaction, [](const RDMolReaction &rxn) {
              return ChemicalReactionToRxnMol(rxn);
            })));
      },
      "reaction"_a,
      "Returns a molecule with all of the templates, whose atoms have their "
      "role in the reaction as a property. ReactionFromMolecule reads it.");
}

void defineFunctions(nb::module_ &m) {
  m.def(
      "IsReactionTemplateMoleculeAgent",
      [](MolHolder &molecule, double agentThreshold) {
        return readMol(molecule, [agentThreshold](const RDMol &mol) {
          return isReactionTemplateMoleculeAgent(mol, agentThreshold);
        });
      },
      "molecule"_a, "agentThreshold"_a,
      "Returns whether less than the fraction agentThreshold of the molecule's "
      "heavy atoms have a map number, as in an agent.");
  m.def(
      "HasReactionAtomMapping",
      [](const ReactionHolder &rxn) {
        return readReaction(rxn, [](const RDMolReaction &shared) {
          return hasReactionAtomMapping(shared);
        });
      },
      "rxn"_a, "Returns whether an atom of the reaction has a map number.");
  m.def(
      "HasReactionSubstructMatch",
      [](const ReactionHolder &reaction, const ReactionHolder &queryReaction,
         bool includeAgents) {
        return compareReactions(
            reaction, queryReaction,
            [=](const RDMolReaction &rxn, const RDMolReaction &query) {
              return hasReactionSubstructMatch(rxn, query, includeAgents);
            });
      },
      "reaction"_a, "queryReaction"_a, "includeAgents"_a = false,
      "Returns whether each template of queryReaction is a substructure of one "
      "of the reaction's.");
  m.def(
      "Compute2DCoordsForReaction", &compute2DCoords, "reaction"_a,
      "spacing"_a = 1.0, "updateProps"_a = true, "canonOrient"_a = true,
      "nFlipsPerSample"_a = 0, "nSample"_a = 0, "sampleSeed"_a = 0,
      "permuteDeg4Nodes"_a = false, "bondLength"_a = -1.0,
      R"DOC(Gives the reactant and product templates 2D coordinates, side by side.

Replaces their conformers. Other Python threads run while it works.

Args:
    reaction: the v2 ChemicalReaction to draw.
    spacing: how much space to leave between the templates.
    updateProps: first find each template's conjugation and hybridization,
        which gives better drawings but fails for some templates.
    canonOrient, nFlipsPerSample, nSample, sampleSeed, permuteDeg4Nodes,
    bondLength: as for rdDepictor.Compute2DCoords.)DOC");
  m.def("HasReactantTemplateSubstructMatch",
        &hasTemplateSubstructMatch<&hasReactantTemplateSubstructMatch>,
        "reaction"_a, "queryReaction"_a,
        "Returns whether each reactant of queryReaction is a substructure of "
        "one of the reaction's.");
  m.def("HasProductTemplateSubstructMatch",
        &hasTemplateSubstructMatch<&hasProductTemplateSubstructMatch>,
        "reaction"_a, "queryReaction"_a,
        "Returns whether each product of queryReaction is a substructure of "
        "one of the reaction's.");
  m.def("HasAgentTemplateSubstructMatch",
        &hasTemplateSubstructMatch<&hasAgentTemplateSubstructMatch>,
        "reaction"_a, "queryReaction"_a,
        "Returns whether each agent of queryReaction is a substructure of one "
        "of the reaction's.");
  m.def(
      "UpdateProductsStereochemistry",
      [](const ReactionHolder &reaction) {
        writeTemplates(reaction, [](RDMolReaction &rxn) {
          updateProductsStereochem(rxn);
        });
      },
      "reaction"_a,
      R"DOC(Sets the molInversionFlag property of the product templates' atoms.

It says whether the reaction inverts, retains, removes, or makes each
stereocenter. The readers call this, so only a reaction made in another way
needs it.)DOC");
  m.def(
      "RemoveMappingNumbersFromReactions",
      [](const ReactionHolder &reaction) {
        writeTemplates(reaction, [](RDMolReaction &rxn) {
          removeMappingNumbersFromReactions(rxn);
        });
      },
      "reaction"_a, "Removes the map numbers from the templates' atoms.");
  m.def(
      "ReduceProductToSideChains",
      [](MolHolder &product, bool addDummyAtoms) {
        return makeOwner(
            std::move(*readMol(product, [addDummyAtoms](const RDMol &mol) {
              return reduceProductToSideChains(mol, addDummyAtoms);
            })));
      },
      "product"_a, "addDummyAtoms"_a = true,
      R"DOC(Returns the parts of a product that come from outside the templates.

With addDummyAtoms, a dummy atom marks where each was attached, with the map
number of the product template's atom there.)DOC");
}
}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdChemReactions, m) {
  m.doc() =
      "RDKit v2's chemical reactions, with v1's Python names. They take and "
      "return v2 molecules.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  RDKit::python::addV1Types(
      m, "rdkit.Chem.rdChemReactions",
      {"ChemicalReactionException", "ChemicalReactionParserException"});

  RDKit::python::defineReaction(m);
  RDKit::python::defineReaders(m);
  RDKit::python::defineWriters(m);
  RDKit::python::defineFunctions(m);
}
