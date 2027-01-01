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
#include <nanobind/stl/optional.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/RDMol.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/nbWrap/substructmethods.h>
#include <RDGeneral/Exceptions.h>

#include <optional>
#include <utility>
#include <vector>

#include "MolHolder.h"
#include "Substruct.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using OptionalParams = std::optional<SubstructMatchParameters>;

//! Returns the matches as lists of the molecule's atom indices in the order
//! of the query's atoms, with the GIL released for the search.
/*!
  \throws ValueErrorException if \c params has a Python function.
*/
std::vector<std::vector<int>> findMatches(
    MolHolder &mol, MolHolder &query, const SubstructMatchParameters &params) {
  if (params.extraFinalCheck || params.extraAtomCheck ||
      params.extraBondCheck) {
    throw ValueErrorException(
        "The functions set by setExtraFinalCheck, setExtraAtomCheckFunc, and "
        "setExtraBondCheckFunc take v1 molecules, atoms, and bonds, so a "
        "search of a v2.Mol cannot call them. Search ToV1() instead.");
  }
  const RDMolSubstructMatchParameters rdmolParams(params);
  return readMols({&mol, &query}, [&rdmolParams](
                                      const std::vector<const RDMol *> &mols) {
    std::vector<std::vector<int>> res;
    for (const auto &match : SubstructMatch(*mols[0], *mols[1], rdmolParams)) {
      res.push_back(convertMatch(match));
    }
    return res;
  });
}

//! Returns the first match, or nothing without one.
std::vector<int> findMatch(MolHolder &mol, MolHolder &query,
                           SubstructMatchParameters params) {
  params.maxMatches = 1;
  auto matches = findMatches(mol, query, params);
  return matches.empty() ? std::vector<int>() : std::move(matches.front());
}

const char *hasMatchDoc =
    R"DOC(Returns whether the molecule contains the query.

Takes Chem.Mol.HasSubstructMatch's arguments: a Chem.SubstructMatchParameters,
or its fields recursionPossible, useChirality, and useQueryQueryMatches.
Parameters with a Python function raise ValueError.)DOC";

const char *getMatchDoc =
    R"DOC(Returns the indices of the atoms that match the query's, in the query's order.

Returns an empty list if there is no match. Takes Chem.Mol.GetSubstructMatch's
arguments: a Chem.SubstructMatchParameters, or its fields useChirality and
useQueryQueryMatches. Parameters with a Python function raise ValueError.)DOC";

const char *getMatchesDoc =
    R"DOC(Returns a list of the matches, each as GetSubstructMatch returns it.

Takes Chem.Mol.GetSubstructMatches's arguments: a
Chem.SubstructMatchParameters, or its fields uniquify, useChirality,
useQueryQueryMatches, and maxMatches. Parameters with a Python function raise
ValueError.)DOC";

}  // namespace

void defineSubstructureSearch(nb::class_<MolHolder> &mol) {
  // The overloads with params come first, since a bool argument accepts any
  // object and so would take a SubstructMatchParameters.
  mol.def(
         "HasSubstructMatch",
         [](MolHolder &self, MolHolder &query, const OptionalParams &params) {
           return !findMatch(self, query,
                             params.value_or(SubstructMatchParameters()))
                       .empty();
         },
         "query"_a, "params"_a = nb::none(), hasMatchDoc)
      .def(
          "GetSubstructMatch",
          [](MolHolder &self, MolHolder &query, const OptionalParams &params) {
            return findMatch(self, query,
                             params.value_or(SubstructMatchParameters()));
          },
          "query"_a, "params"_a = nb::none(), getMatchDoc)
      .def(
          "GetSubstructMatches",
          [](MolHolder &self, MolHolder &query, const OptionalParams &params) {
            return findMatches(self, query,
                               params.value_or(SubstructMatchParameters()));
          },
          "query"_a, "params"_a = nb::none(), getMatchesDoc)
      .def(
          "HasSubstructMatch",
          [](MolHolder &self, MolHolder &query, bool recursionPossible,
             bool useChirality, bool useQueryQueryMatches) {
            SubstructMatchParameters params;
            params.recursionPossible = recursionPossible;
            params.useChirality = useChirality;
            params.useQueryQueryMatches = useQueryQueryMatches;
            return !findMatch(self, query, params).empty();
          },
          "query"_a, "recursionPossible"_a = true, "useChirality"_a = false,
          "useQueryQueryMatches"_a = false, hasMatchDoc)
      .def(
          "GetSubstructMatch",
          [](MolHolder &self, MolHolder &query, bool useChirality,
             bool useQueryQueryMatches) {
            SubstructMatchParameters params;
            params.useChirality = useChirality;
            params.useQueryQueryMatches = useQueryQueryMatches;
            return findMatch(self, query, params);
          },
          "query"_a, "useChirality"_a = false, "useQueryQueryMatches"_a = false,
          getMatchDoc)
      .def(
          "GetSubstructMatches",
          [](MolHolder &self, MolHolder &query, bool uniquify,
             bool useChirality, bool useQueryQueryMatches,
             unsigned int maxMatches) {
            SubstructMatchParameters params;
            params.uniquify = uniquify;
            params.useChirality = useChirality;
            params.useQueryQueryMatches = useQueryQueryMatches;
            params.maxMatches = maxMatches;
            return findMatches(self, query, params);
          },
          "query"_a, "uniquify"_a = true, "useChirality"_a = false,
          "useQueryQueryMatches"_a = false, "maxMatches"_a = 1000,
          getMatchesDoc);
}

}  // namespace RDKit::python
