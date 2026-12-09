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
#include <nanobind/stl/vector.h>

#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/V2/new_canon.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <RDGeneral/Exceptions.h>

#include <boost/dynamic_bitset.hpp>

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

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

//! Returns the items of \c obj as indices, or none for None.
std::vector<int> readIndices(const nb::object &obj) {
  std::vector<int> res;
  if (!obj.is_none()) {
    for (nb::handle item : obj) {
      res.push_back(nb::cast<int>(item));
    }
  }
  return res;
}

//! Returns a bitset of \c count bits with \c indices set.
/*!
  Throws ValueErrorException for an index outside [0, count), with v1's
  message for one past the end.
*/
boost::dynamic_bitset<> toBitset(const std::vector<int> &indices,
                                 unsigned int count) {
  boost::dynamic_bitset<> res(count);
  for (int idx : indices) {
    if (idx < 0) {
      throw ValueErrorException("list element is negative");
    }
    if (static_cast<unsigned int>(idx) >= count) {
      throw ValueErrorException("list element larger than allowed value");
    }
    res.set(idx);
  }
  return res;
}

std::vector<int> canonicalRankAtomsInFragment(
    MolHolder &holder, const nb::object &atomsToUse,
    const nb::object &bondsToUse, const nb::object &atomSymbols, bool breakTies,
    bool includeChirality, bool includeIsotopes, bool includeAtomMaps,
    bool includeChiralPresence) {
  const std::vector<int> atoms = readIndices(atomsToUse);
  const std::vector<int> bonds = readIndices(bondsToUse);
  std::optional<std::vector<std::string>> symbols;
  if (!atomSymbols.is_none()) {
    symbols.emplace();
    for (nb::handle item : atomSymbols) {
      symbols->push_back(nb::cast<std::string>(item));
    }
  }
  return readMol(holder, [&](const RDMol &mol) {
    // v1's checks, in v1's order.
    const auto atomsInPlay = toBitset(atoms, mol.getNumAtoms());
    if (atoms.empty()) {
      throw ValueErrorException("atomsToUse must not be empty");
    }
    const auto bondsInPlay = toBitset(bonds, mol.getNumBonds());
    if (symbols && symbols->size() != mol.getNumAtoms()) {
      throw ValueErrorException(
          "length of atom symbol list != number of atoms");
    }
    std::vector<unsigned int> ranks(mol.getNumAtoms());
    Canon::rankFragmentAtoms(mol, ranks, atomsInPlay, bondsInPlay,
                             symbols ? &*symbols : nullptr, breakTies,
                             includeChirality, includeIsotopes, includeAtomMaps,
                             includeChiralPresence);
    std::vector<int> res(ranks.size(), -1);
    for (size_t i = 0; i < ranks.size(); ++i) {
      if (atomsInPlay[i]) {
        res[i] = static_cast<int>(ranks[i]);
      }
    }
    return res;
  });
}

void defineRanking(nb::module_ &m) {
  m.def(
      "CanonicalRankAtoms",
      [](MolHolder &holder, bool breakTies, bool includeChirality,
         bool includeIsotopes, bool includeAtomMaps,
         bool includeChiralPresence) {
        return readMol(holder, [&](const RDMol &mol) {
          std::vector<unsigned int> ranks(mol.getNumAtoms());
          Canon::rankMolAtoms(mol, ranks, breakTies, includeChirality,
                              includeIsotopes, includeAtomMaps,
                              includeChiralPresence);
          return ranks;
        });
      },
      "mol"_a, "breakTies"_a = true, "includeChirality"_a = true,
      "includeIsotopes"_a = true, "includeAtomMaps"_a = true,
      "includeChiralPresence"_a = false,
      "Returns each atom's canonical rank, as Chem.CanonicalRankAtoms does.\n\n"
      "Without breakTies, atoms the molecular graph cannot tell apart share a "
      "rank. The molecule's rings are found for the call if it has none, and "
      "not stored.");
  m.def("CanonicalRankAtomsInFragment", canonicalRankAtomsInFragment, "mol"_a,
        "atomsToUse"_a, "bondsToUse"_a = nb::none(),
        "atomSymbols"_a = nb::none(), "breakTies"_a = true,
        "includeChirality"_a = true, "includeIsotopes"_a = true,
        "includeAtomMaps"_a = true, "includeChiralPresence"_a = false,
        "Returns the canonical rank of each atom in a fragment, and -1 for "
        "the others, as Chem.CanonicalRankAtomsInFragment does.\n\n"
        "The fragment is the atoms in atomsToUse and the bonds in bondsToUse, "
        "or no bonds without it. atomSymbols holds a symbol for each atom, "
        "which ranking compares in place of the atom's element and the "
        "invariants after it. A negative index raises ValueError.");
}

}  // namespace
}  // namespace RDKit::v2::python

NB_MODULE(rdmolfiles, m) {
  m.doc() =
      "RDKit v2's molecule parsers and canonical ranking, with v1's Python "
      "names.";
  // v2.Mol, and v1's SmilesParserParams.
  nb::module_::import_("rdkit.Chem.v2.rdchem");
  nb::module_::import_("rdkit.Chem.rdmolfiles");
  RDKit::v2::python::defineSmiles(m);
  RDKit::v2::python::defineRanking(m);
}
