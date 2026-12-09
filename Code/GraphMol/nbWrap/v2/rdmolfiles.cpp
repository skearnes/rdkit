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
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>

#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>

#include <map>
#include <memory>
#include <string>

#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::v2::python {
namespace {

using Replacements = std::map<std::string, std::string>;

//! Parses \c smiles with v1's parser and converts the molecule, or returns
//! null where v1's Python MolFromSmiles returns None.
/*!
  v1's binding returns None whenever the parse fails or raises. Converting
  is outside that, so a molecule with queries raises ValueErrorException.
  This repeats RDMolFromSmiles to keep the two failures apart, since v1's
  parse can itself throw ValueErrorException for a CXSMILES error.
*/
MolHolder *molFromSmiles(const std::string &smiles,
                         const SmilesParse::SmilesParserParams &params) {
  nb::gil_scoped_release release;
  std::unique_ptr<RWMol> mol;
  try {
    mol = SmilesParse::MolFromSmiles(smiles, params);
  } catch (...) {
    return nullptr;
  }
  if (!mol) {
    return nullptr;
  }
  return new MolHolder(toRDMol(*mol));
}

//! v1's Python SmilesParserParams as the parameters MolFromSmiles takes.
SmilesParse::SmilesParserParams fromV1(
    const RDKit::v1::SmilesParserParams &v1Params) {
  SmilesParse::SmilesParserParams params;
  params.debugParse = v1Params.debugParse;
  params.sanitize = v1Params.sanitize;
  if (v1Params.replacements) {
    params.replacements = *v1Params.replacements;
  }
  params.allowCXSMILES = v1Params.allowCXSMILES;
  params.strictCXSMILES = v1Params.strictCXSMILES;
  params.parseName = v1Params.parseName;
  params.removeHs = v1Params.removeHs;
  params.skipCleanup = v1Params.skipCleanup;
  return params;
}

const char *molFromSmilesDoc =
    R"DOC(Returns a v2.Mol parsed from a SMILES, or None on failure.

Takes Chem.MolFromSmiles's arguments: sanitize and replacements, or a
Chem.SmilesParserParams. The SMILES is parsed as Chem.MolFromSmiles parses it
and converted, so the result is None wherever v1's is. A molecule with query
atoms or bonds, such as one with a ~ bond, raises ValueErrorException, since
v2.Mol cannot hold it.)DOC";

void defineSmiles(nb::module_ &m) {
  m.def(
      "MolFromSmiles",
      [](const std::string &smiles,
         const RDKit::v1::SmilesParserParams &params) {
        return molFromSmiles(smiles, fromV1(params));
      },
      "SMILES"_a, "params"_a, nb::rv_policy::take_ownership,
      molFromSmilesDoc);
  m.def(
      "MolFromSmiles",
      [](const std::string &smiles, bool sanitize,
         const Replacements &replacements) {
        // As for v1, sanitize also decides whether hydrogens are removed.
        SmilesParse::SmilesParserParams params;
        params.sanitize = sanitize;
        params.removeHs = sanitize;
        params.replacements = replacements;
        return molFromSmiles(smiles, params);
      },
      "SMILES"_a, "sanitize"_a = true, "replacements"_a = Replacements(),
      nb::rv_policy::take_ownership, molFromSmilesDoc);
}

}  // namespace
}  // namespace RDKit::v2::python

NB_MODULE(rdmolfiles, m) {
  m.doc() = "RDKit v2's molecule parsers, with v1's Python names.";
  // v2.Mol, and v1's SmilesParserParams.
  nb::module_::import_("rdkit.Chem.v2.rdchem");
  nb::module_::import_("rdkit.Chem.rdmolfiles");
  RDKit::v2::python::defineSmiles(m);
}
