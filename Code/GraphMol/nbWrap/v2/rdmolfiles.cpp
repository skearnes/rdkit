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
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/Canon.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/new_canon.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/RDLog.h>

#include <boost/dynamic_bitset.hpp>

#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "MolHolder.h"
#include "MolSuppliers.h"
#include "MolWriters.h"
#include "Text.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using Replacements = std::map<std::string, std::string>;

//! Parses \c smiles as RDMolFromSmiles does, or returns null where v1's
//! Python MolFromSmiles returns None.
/*!
  v1's binding returns None whenever the parse or the sanitization fails or
  raises. Converting is outside that, so an error in it raises. This repeats
  RDMolFromSmiles to keep the failures apart, since the parse can itself throw
  ValueErrorException for a CXSMILES error.
*/
MolHolder *molFromSmiles(const std::string &smiles,
                         const v2::SmilesParse::SmilesParserParams &params) {
  nb::gil_scoped_release release;
  std::unique_ptr<RWMol> mol;
  try {
    mol = v2::SmilesParse::detail::parseUnsanitizedSmiles(smiles, params);
  } catch (...) {
    return nullptr;
  }
  if (!mol) {
    return nullptr;
  }
  RDMol converted = toRDMol(*mol);
  try {
    v2::SmilesParse::detail::finishParsedSmiles(converted, params);
  } catch (...) {
    return nullptr;
  }
  return new MolHolder(std::move(converted));
}

//! v1's Python SmilesParserParams as the parameters MolFromSmiles takes.
v2::SmilesParse::SmilesParserParams fromV1(
    const RDKit::v1::SmilesParserParams &v1Params) {
  v2::SmilesParse::SmilesParserParams params;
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
    R"DOC(Returns a v2 Mol parsed from a SMILES, or None on failure.

Takes v1's MolFromSmiles arguments: a Chem.SmilesParserParams, or sanitize
and replacements. The SMILES is parsed as v1's MolFromSmiles parses it, so the
result is None wherever v1's is, but the rings and the stereo are found without
legacy modes, whatever v1's SetUseLegacyRingFinding and
SetUseLegacyStereoPerception say.)DOC";

void defineSmiles(nb::module_ &m) {
  m.def(
      "MolFromSmiles",
      [](const Text &smiles, const RDKit::v1::SmilesParserParams &params) {
        return molFromSmiles(toString(smiles), fromV1(params));
      },
      "SMILES"_a, "params"_a, nb::rv_policy::take_ownership, molFromSmilesDoc);
  m.def(
      "MolFromSmiles",
      [](const Text &smiles, bool sanitize, const Replacements &replacements) {
        // As for v1, sanitize also decides whether hydrogens are removed.
        v2::SmilesParse::SmilesParserParams params;
        params.sanitize = sanitize;
        params.removeHs = sanitize;
        params.replacements = replacements;
        return molFromSmiles(toString(smiles), params);
      },
      "SMILES"_a, "sanitize"_a = true, "replacements"_a = Replacements(),
      nb::rv_policy::take_ownership, molFromSmilesDoc);
}

//! Parses \c smarts and converts the molecule, or returns null where v1's
//! Python MolFromSmarts returns None.
/*!
  \c parse calls v1's SmartsToMol. As for molFromSmiles, an error in it gives
  null and one in the conversion raises.
*/
template <class Parse>
MolHolder *molFromSmarts(Parse &&parse) {
  nb::gil_scoped_release release;
  std::unique_ptr<RWMol> mol;
  try {
    mol.reset(parse());
  } catch (...) {
    return nullptr;
  }
  return mol ? new MolHolder(toRDMol(*mol)) : nullptr;
}

const char *molFromSmartsDoc =
    R"DOC(Returns a v2 Mol parsed from a SMARTS, or None on failure.

Takes v1's MolFromSmarts arguments: a Chem.SmartsParserParams, or mergeHs and
replacements. The SMARTS is parsed as v1's MolFromSmarts parses it, so the
result is None wherever v1's is.)DOC";

void defineSmarts(nb::module_ &m) {
  m.def(
      "MolFromSmarts",
      // params is a copy, which another Python thread cannot change while the
      // GIL is released.
      [](const Text &smarts, RDKit::v1::SmartsParserParams params) {
        const std::string text = toString(smarts);
        return molFromSmarts([&] { return SmartsToMol(text, params); });
      },
      "SMARTS"_a, "params"_a, nb::rv_policy::take_ownership, molFromSmartsDoc);
  m.def(
      "MolFromSmarts",
      [](const Text &smarts, bool mergeHs, Replacements replacements) {
        const std::string text = toString(smarts);
        return molFromSmarts(
            [&] { return SmartsToMol(text, 0, mergeHs, &replacements); });
      },
      "SMARTS"_a, "mergeHs"_a = false, "replacements"_a = Replacements(),
      nb::rv_policy::take_ownership, molFromSmartsDoc);
}

//! Reads a mol block from \c stream as RDMolFromMolDataStream does, or returns
//! null where v1's Python readers return None.
/*!
  As for molFromSmiles, an error in the parse or the sanitization gives null
  and one in the conversion raises.
*/
MolHolder *molFromMolStream(
    std::istream &stream, const v2::FileParsers::MolFileParserParams &params) {
  nb::gil_scoped_release release;
  v2::FileParsers::detail::ParsedMol parsed;
  unsigned int line = 0;
  try {
    parsed = v2::FileParsers::detail::parseUnsanitizedMol(stream, line, params);
  } catch (const FileParseException &e) {
    BOOST_LOG(rdWarningLog) << e.what() << std::endl;
    return nullptr;
  } catch (...) {
    return nullptr;
  }
  if (!parsed.mol) {
    return nullptr;
  }
  RDMol converted = toRDMol(*parsed.mol);
  try {
    v2::FileParsers::detail::finishParsedMol(converted,
                                             parsed.chiralityPossible, params);
  } catch (...) {
    return nullptr;
  }
  return new MolHolder(std::move(converted));
}

const char *molFromMolBlockDoc =
    R"DOC(Returns a v2 Mol read from a mol block, or None on failure.

Takes v1's MolFromMolBlock arguments. The block, a str or bytes, is parsed as
v1's MolFromMolBlock parses it, so the result is None wherever v1's is, but the
rings and the stereo are found without legacy modes, whatever v1's
SetUseLegacyRingFinding and SetUseLegacyStereoPerception say.

removeHs has no effect without sanitize. Without strictParsing, the parser
accepts some blocks that break the format's rules.)DOC";

const char *molFromMolFileDoc =
    R"DOC(Returns a v2 Mol read from a mol file, or None on failure.

Reads the file as MolFromMolBlock reads a block. A file that cannot be opened
raises OSError, as in v1.)DOC";

void defineMolBlockReaders(nb::module_ &m) {
  m.def(
      "MolFromMolBlock",
      [](const Text &molBlock, bool sanitize, bool removeHs,
         bool strictParsing) {
        std::istringstream stream(toString(molBlock));
        return molFromMolStream(stream, {.sanitize = sanitize,
                                         .removeHs = removeHs,
                                         .strictParsing = strictParsing});
      },
      "molBlock"_a, "sanitize"_a = true, "removeHs"_a = true,
      "strictParsing"_a = true, nb::rv_policy::take_ownership,
      molFromMolBlockDoc);
  m.def(
      "MolFromMolFile",
      [](const std::string &molFileName, bool sanitize, bool removeHs,
         bool strictParsing) {
        std::ifstream stream(molFileName);
        if (!stream) {
          PyErr_SetString(PyExc_OSError,
                          ("Bad input file " + molFileName).c_str());
          throw nb::python_error();
        }
        return molFromMolStream(stream, {.sanitize = sanitize,
                                         .removeHs = removeHs,
                                         .strictParsing = strictParsing});
      },
      "molFileName"_a, "sanitize"_a = true, "removeHs"_a = true,
      "strictParsing"_a = true, nb::rv_policy::take_ownership,
      molFromMolFileDoc);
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

//! Returns the items of \c obj as strings, or nothing for None.
std::optional<std::vector<std::string>> readStrings(const nb::object &obj) {
  std::optional<std::vector<std::string>> res;
  if (!obj.is_none()) {
    res.emplace();
    for (nb::handle item : obj) {
      res->push_back(nb::cast<std::string>(item));
    }
  }
  return res;
}

//! Throws ValueErrorException for an index outside [0, count), with v1's
//! message for one past the end.
void checkIndices(const std::vector<int> &indices, unsigned int count) {
  for (int idx : indices) {
    if (idx < 0) {
      throw ValueErrorException("list element is negative");
    }
    if (static_cast<unsigned int>(idx) >= count) {
      throw ValueErrorException("list element larger than allowed value");
    }
  }
}

//! Returns a bitset of \c count bits with \c indices set, after checking
//! them as checkIndices does.
boost::dynamic_bitset<> toBitset(const std::vector<int> &indices,
                                 unsigned int count) {
  checkIndices(indices, count);
  boost::dynamic_bitset<> res(count);
  for (int idx : indices) {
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
  const auto symbols = readStrings(atomSymbols);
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
      "CanonicalizeEnhancedStereo",
      [](MolHolder &holder) {
        writeMol(holder,
                 [](RDMol &mol) { Canon::canonicalizeEnhancedStereo(mol); });
      },
      "mol"_a,
      "Inverts the stereo of each AND and OR stereo group whose lowest-ranked "
      "atom or bond is clockwise, which leaves the group's meaning as it is, "
      "and sorts its atoms and bonds by rank. Clears the groups' IDs.");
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
      "Returns each atom's canonical rank, as v1's CanonicalRankAtoms does.\n\n"
      "Without breakTies, atoms the molecular graph cannot tell apart share a "
      "rank. The molecule's rings are found for the call if it has none, and "
      "not stored.");
  m.def("CanonicalRankAtomsInFragment", canonicalRankAtomsInFragment, "mol"_a,
        "atomsToUse"_a, "bondsToUse"_a = nb::none(),
        "atomSymbols"_a = nb::none(), "breakTies"_a = true,
        "includeChirality"_a = true, "includeIsotopes"_a = true,
        "includeAtomMaps"_a = true, "includeChiralPresence"_a = false,
        "Returns the canonical rank of each atom in a fragment, and -1 for "
        "the others, as v1's CanonicalRankAtomsInFragment does.\n\n"
        "The fragment is the atoms in atomsToUse and the bonds in bondsToUse, "
        "or no bonds without it. atomSymbols holds a symbol for each atom, "
        "which ranking compares in place of the atom's element and the "
        "invariants after it. A negative index raises ValueError.");
}

//! Returns \c write's result for the molecule in \c holder.
/*!
  Random SMILES draw from the generator that v1's writers share, which is not
  thread-safe, so they are written from a copy with the GIL held, as v1's
  bindings write them. Other SMILES are written with the GIL released.
*/
template <class F>
std::string writeSmiles(MolHolder &holder, bool doRandom, F &&write) {
  if (!doRandom) {
    return readMol(holder, write);
  }
  const RDMol copy =
      readMol(holder, [](const RDMol &mol) { return RDMol(mol); });
  return write(copy);
}

//! A SMILES, and the atom and bond indices in the order it writes them.
using SmilesWithOrder = std::tuple<std::string, std::vector<unsigned int>,
                                   std::vector<unsigned int>>;

SmilesWithOrder withOrder(std::string smiles, SmilesOutputOrder &order) {
  return {std::move(smiles), std::move(order.atoms), std::move(order.bonds)};
}

// The writers take params by value: the copy is made with the GIL held, so
// another Python thread cannot change it while they write.
std::string molToSmiles(MolHolder &holder, SmilesWriteParams params) {
  return writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    return MolToSmiles(mol, params);
  });
}

SmilesWithOrder molToSmilesWithOrder(MolHolder &holder,
                                     SmilesWriteParams params) {
  SmilesOutputOrder order;
  auto smiles = writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    return MolToSmiles(mol, params, &order);
  });
  return withOrder(std::move(smiles), order);
}

std::string molToCXSmiles(MolHolder &holder, SmilesWriteParams params,
                          std::uint32_t flags,
                          RestoreBondDirOption restoreBondDirs) {
  return writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    return MolToCXSmiles(mol, params, flags, restoreBondDirs);
  });
}

//! The atoms and bonds of a fragment to write, read from Python's arguments.
struct Fragment {
  Fragment(const nb::object &atomsToUse, const nb::object &bondsToUse)
      : atoms(readIndices(atomsToUse)) {
    if (!bondsToUse.is_none()) {
      bonds = readIndices(bondsToUse);
    }
  }
  //! Makes v1's checks of the indices, in v1's order.
  void check(const RDMol &mol) const {
    checkIndices(atoms, mol.getNumAtoms());
    if (atoms.empty()) {
      throw ValueErrorException("atomsToUse must not be empty");
    }
    if (bonds) {
      checkIndices(*bonds, mol.getNumBonds());
    }
  }
  const std::vector<int> *bondsOrNull() const {
    return bonds ? &*bonds : nullptr;
  }

  std::vector<int> atoms;
  std::optional<std::vector<int>> bonds;
};

//! v2's MolFragmentToSmiles or MolFragmentToCXSmiles.
using FragmentWriter = std::string (*)(const RDMol &, const SmilesWriteParams &,
                                       const std::vector<int> &,
                                       const std::vector<int> *,
                                       const std::vector<std::string> *,
                                       const std::vector<std::string> *,
                                       SmilesOutputOrder *);

//! Returns \c write's SMILES for a fragment of the molecule in \c holder,
//! after v1's checks of the fragment's indices and symbols, in v1's order.
//! \c order, if not null, receives the output order.
template <FragmentWriter write>
std::string writeFragment(MolHolder &holder, const SmilesWriteParams &params,
                          const nb::object &atomsToUse,
                          const nb::object &bondsToUse,
                          const nb::object &atomSymbols,
                          const nb::object &bondSymbols,
                          SmilesOutputOrder *order) {
  const Fragment fragment(atomsToUse, bondsToUse);
  const auto atomStrings = readStrings(atomSymbols);
  const auto bondStrings = readStrings(bondSymbols);
  return writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    fragment.check(mol);
    if (atomStrings && atomStrings->size() != mol.getNumAtoms()) {
      throw ValueErrorException(
          "length of atom symbol list != number of atoms");
    }
    if (bondStrings && bondStrings->size() != mol.getNumBonds()) {
      throw ValueErrorException(
          "length of bond symbol list != number of bonds");
    }
    return write(mol, params, fragment.atoms, fragment.bondsOrNull(),
                 atomStrings ? &*atomStrings : nullptr,
                 bondStrings ? &*bondStrings : nullptr, order);
  });
}

template <FragmentWriter write>
std::string molFragmentToSmiles(MolHolder &holder, SmilesWriteParams params,
                                const nb::object &atomsToUse,
                                const nb::object &bondsToUse,
                                const nb::object &atomSymbols,
                                const nb::object &bondSymbols) {
  return writeFragment<write>(holder, params, atomsToUse, bondsToUse,
                              atomSymbols, bondSymbols, nullptr);
}

template <FragmentWriter write>
SmilesWithOrder molFragmentToSmilesWithOrder(MolHolder &holder,
                                             SmilesWriteParams params,
                                             const nb::object &atomsToUse,
                                             const nb::object &bondsToUse,
                                             const nb::object &atomSymbols,
                                             const nb::object &bondSymbols) {
  SmilesOutputOrder order;
  auto smiles = writeFragment<write>(holder, params, atomsToUse, bondsToUse,
                                     atomSymbols, bondSymbols, &order);
  return withOrder(std::move(smiles), order);
}

const char *molToSmilesDoc =
    R"DOC(Returns a v2 Mol's SMILES, as v1's MolToSmiles does.

Takes v1's MolToSmiles arguments, or a Chem.SmilesWriteParams. Other Python
threads run while it writes, except while it writes random SMILES (doRandom):
those draw from the generator that v1's writers share, so they are written
with the GIL held.)DOC";

const char *molFragmentToSmilesDoc =
    R"DOC(Returns a fragment's SMILES, as v1's MolFragmentToSmiles does.

Takes v1's MolFragmentToSmiles arguments, or a Chem.SmilesWriteParams
before the fragment's. The fragment is the atoms in atomsToUse and the bonds in
bondsToUse, or without it the bonds between those atoms. atomSymbols and
bondSymbols hold a symbol for each of the molecule's atoms and bonds, written
in place of its own. A negative index raises ValueError. Random SMILES are
written with the GIL held, as for MolToSmiles.)DOC";

const char *molToCXSmilesDoc =
    R"DOC(Returns a v2 Mol's CXSMILES, as v1's MolToCXSmiles does.

Takes v1's MolToCXSmiles arguments, or a Chem.SmilesWriteParams with the
extensions to write (Chem.CXSmilesFields) and whether to restore the bond
directions from a mol block's wedging or clear them
(Chem.RestoreBondDirOption). It writes from a copy and leaves the molecule as
it is. Random CXSMILES are written with the GIL held, as for MolToSmiles.)DOC";

const char *molFragmentToCXSmilesDoc =
    R"DOC(Returns a fragment's CXSMILES, as v1's MolFragmentToCXSmiles does.

Takes v1's MolFragmentToCXSmiles arguments, or a Chem.SmilesWriteParams
before the fragment's, and writes every CXSMILES extension. It picks the
wedges on a copy and leaves the molecule as it is, where v1 wedges the
molecule's bonds. A negative index raises ValueError. Random CXSMILES are
written with the GIL held, as for MolToSmiles.)DOC";

const char *molToSmilesWithOrderDoc =
    R"DOC(Returns a v2 Mol's SMILES and the order it writes atoms and bonds in.

Returns (smiles, atomOrder, bondOrder): the SMILES that MolToSmiles writes,
and the atom and bond indices in the order the SMILES writes them, which v1's
MolToSmiles stores in the molecule's _smilesAtomOutputOrder and
_smilesBondOutputOrder properties. Takes what MolToSmiles takes.)DOC";

const char *molFragmentToSmilesWithOrderDoc =
    R"DOC(Returns a fragment's SMILES and the order it writes atoms and bonds in.

Returns (smiles, atomOrder, bondOrder), as MolToSmilesWithOrder does, for the
SMILES that MolFragmentToSmiles writes. Takes what MolFragmentToSmiles
takes.)DOC";

const char *molFragmentToCXSmilesWithOrderDoc =
    R"DOC(Returns a fragment's CXSMILES and the order it writes atoms and bonds in.

Returns (smiles, atomOrder, bondOrder), as MolToSmilesWithOrder does, for the
CXSMILES that MolFragmentToCXSmiles writes. Takes what MolFragmentToCXSmiles
takes.)DOC";

//! Defines \c writer under \c name with v1's two overloads: one that takes a
//! SmilesWriteParams, and one that takes v1's keywords for its fields.
template <auto writer>
void defineMolWriter(nb::module_ &m, const char *name, const char *doc) {
  m.def(name, writer, "mol"_a, "params"_a, doc);
  m.def(
      name,
      [](MolHolder &holder, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit, bool doRandom, bool ignoreAtomMapNumbers) {
        return writer(holder, RDKit::detail::smilesWriteParams(
                                  isomericSmiles, kekuleSmiles, rootedAtAtom,
                                  canonical, allBondsExplicit, allHsExplicit,
                                  doRandom, ignoreAtomMapNumbers));
      },
      "mol"_a, "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, "doRandom"_a = false,
      "ignoreAtomMapNumbers"_a = false, doc);
}

//! Defines the fragment writer \c writer under \c name with v1's two
//! overloads, as defineMolWriter does.
template <auto writer>
void defineFragmentWriter(nb::module_ &m, const char *name, const char *doc) {
  m.def(name, writer, "mol"_a, "params"_a, "atomsToUse"_a,
        "bondsToUse"_a = nb::none(), "atomSymbols"_a = nb::none(),
        "bondSymbols"_a = nb::none(), doc);
  m.def(
      name,
      [](MolHolder &holder, const nb::object &atomsToUse,
         const nb::object &bondsToUse, const nb::object &atomSymbols,
         const nb::object &bondSymbols, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit) {
        return writer(holder,
                      RDKit::detail::smilesWriteParams(
                          isomericSmiles, kekuleSmiles, rootedAtAtom, canonical,
                          allBondsExplicit, allHsExplicit, false, false),
                      atomsToUse, bondsToUse, atomSymbols, bondSymbols);
      },
      "mol"_a, "atomsToUse"_a, "bondsToUse"_a = nb::none(),
      "atomSymbols"_a = nb::none(), "bondSymbols"_a = nb::none(),
      "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, doc);
}

void defineWriters(nb::module_ &m) {
  defineMolWriter<molToSmiles>(m, "MolToSmiles", molToSmilesDoc);
  defineMolWriter<molToSmilesWithOrder>(m, "MolToSmilesWithOrder",
                                        molToSmilesWithOrderDoc);
  defineFragmentWriter<molFragmentToSmiles<MolFragmentToSmiles>>(
      m, "MolFragmentToSmiles", molFragmentToSmilesDoc);
  defineFragmentWriter<molFragmentToSmilesWithOrder<MolFragmentToSmiles>>(
      m, "MolFragmentToSmilesWithOrder", molFragmentToSmilesWithOrderDoc);
  m.def("MolToCXSmiles", molToCXSmiles, "mol"_a, "params"_a,
        "flags"_a = SmilesWrite::CXSmilesFields::CX_ALL,
        "restoreBondDirs"_a = RestoreBondDirOption::RestoreBondDirOptionClear,
        molToCXSmilesDoc);
  m.def(
      "MolToCXSmiles",
      [](MolHolder &holder, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit, bool doRandom) {
        return molToCXSmiles(
            holder,
            RDKit::detail::smilesWriteParams(
                isomericSmiles, kekuleSmiles, rootedAtAtom, canonical,
                allBondsExplicit, allHsExplicit, doRandom, false),
            SmilesWrite::CXSmilesFields::CX_ALL,
            RestoreBondDirOption::RestoreBondDirOptionClear);
      },
      "mol"_a, "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, "doRandom"_a = false, molToCXSmilesDoc);
  defineFragmentWriter<molFragmentToSmiles<MolFragmentToCXSmiles>>(
      m, "MolFragmentToCXSmiles", molFragmentToCXSmilesDoc);
  defineFragmentWriter<molFragmentToSmilesWithOrder<MolFragmentToCXSmiles>>(
      m, "MolFragmentToCXSmilesWithOrder", molFragmentToCXSmilesWithOrderDoc);
}

const char *molToSmartsDoc =
    R"DOC(Returns a v2 Mol's SMARTS, as v1's MolToSmarts does.

Takes v1's MolToSmarts arguments, or a Chem.SmilesWriteParams. Other Python
threads run while it writes.)DOC";

const char *molToSmartsWithOrderDoc =
    R"DOC(Returns a v2 Mol's SMARTS and the order it writes atoms and bonds in.

Returns (smarts, atomOrder, bondOrder), as MolToSmilesWithOrder does, for the
SMARTS that MolToSmarts writes. Takes what MolToSmarts takes.)DOC";

const char *molFragmentToSmartsDoc =
    R"DOC(Returns a fragment's SMARTS, as v1's MolFragmentToSmarts does.

The fragment is the atoms in atomsToUse and the bonds in bondsToUse, or
without it the bonds between those atoms. A negative index raises
ValueError.)DOC";

const char *molFragmentToSmartsWithOrderDoc =
    R"DOC(Returns a fragment's SMARTS and the order it writes atoms and bonds in.

Returns (smarts, atomOrder, bondOrder), as MolToSmilesWithOrder does, for the
SMARTS that MolFragmentToSmarts writes. Takes what MolFragmentToSmarts
takes.)DOC";

const char *molToCXSmartsDoc =
    R"DOC(Returns a v2 Mol's CXSMARTS, as v1's MolToCXSmarts does.)DOC";

const char *molFragmentToCXSmartsDoc =
    R"DOC(Returns a fragment's CXSMARTS, as v1's MolFragmentToCXSmarts does.

Takes what MolFragmentToSmarts takes.)DOC";

SmilesWithOrder molToSmartsWithOrder(MolHolder &holder,
                                     SmilesWriteParams params) {
  SmilesOutputOrder order;
  auto smarts = readMol(holder, [&](const RDMol &mol) {
    return MolToSmarts(mol, params, &order);
  });
  return withOrder(std::move(smarts), order);
}
std::string molToSmarts(MolHolder &holder, SmilesWriteParams params) {
  return std::get<0>(molToSmartsWithOrder(holder, std::move(params)));
}

//! Defines \c writer under \c name with MolToSmarts's two overloads.
template <auto writer>
void defineSmartsWriter(nb::module_ &m, const char *name, const char *doc) {
  m.def(
      name,
      [](MolHolder &holder, bool isomericSmiles, int rootedAtAtom) {
        SmilesWriteParams params;
        params.doIsomericSmiles = isomericSmiles;
        params.rootedAtAtom = rootedAtAtom;
        return writer(holder, params);
      },
      "mol"_a, "isomericSmiles"_a = true, "rootedAtAtom"_a = -1, doc);
  m.def(name, writer, "mol"_a, "params"_a, doc);
}

//! v2's MolFragmentToSmarts or MolFragmentToCXSmarts.
using FragmentSmartsWriter = std::string (*)(const RDMol &,
                                             const SmilesWriteParams &,
                                             const std::vector<int> &,
                                             const std::vector<int> *,
                                             SmilesOutputOrder *);

template <FragmentSmartsWriter write>
SmilesWithOrder molFragmentToSmartsWithOrder(MolHolder &holder,
                                             const nb::object &atomsToUse,
                                             const nb::object &bondsToUse,
                                             bool isomericSmarts) {
  const Fragment fragment(atomsToUse, bondsToUse);
  SmilesWriteParams params;
  params.doIsomericSmiles = isomericSmarts;
  SmilesOutputOrder order;
  auto smarts = readMol(holder, [&](const RDMol &mol) {
    fragment.check(mol);
    return write(mol, params, fragment.atoms, fragment.bondsOrNull(), &order);
  });
  return withOrder(std::move(smarts), order);
}
template <FragmentSmartsWriter write>
std::string molFragmentToSmarts(MolHolder &holder, const nb::object &atomsToUse,
                                const nb::object &bondsToUse,
                                bool isomericSmarts) {
  return std::get<0>(molFragmentToSmartsWithOrder<write>(
      holder, atomsToUse, bondsToUse, isomericSmarts));
}

void defineSmartsWriters(nb::module_ &m) {
  defineSmartsWriter<molToSmarts>(m, "MolToSmarts", molToSmartsDoc);
  defineSmartsWriter<molToSmartsWithOrder>(m, "MolToSmartsWithOrder",
                                           molToSmartsWithOrderDoc);
  m.def(
      "MolToCXSmarts",
      [](MolHolder &holder, bool isomericSmiles) {
        return readMol(holder, [isomericSmiles](const RDMol &mol) {
          return MolToCXSmarts(mol, isomericSmiles);
        });
      },
      "mol"_a, "isomericSmiles"_a = true, molToCXSmartsDoc);
  const auto defineFragment = [&m](const char *name, auto writer,
                                   const char *doc) {
    m.def(name, writer, "mol"_a, "atomsToUse"_a, "bondsToUse"_a = nb::none(),
          "isomericSmarts"_a = true, doc);
  };
  defineFragment("MolFragmentToSmarts",
                 &molFragmentToSmarts<MolFragmentToSmarts>,
                 molFragmentToSmartsDoc);
  defineFragment("MolFragmentToSmartsWithOrder",
                 &molFragmentToSmartsWithOrder<MolFragmentToSmarts>,
                 molFragmentToSmartsWithOrderDoc);
  defineFragment("MolFragmentToCXSmarts",
                 &molFragmentToSmarts<MolFragmentToCXSmarts>,
                 molFragmentToCXSmartsDoc);
}

// The mol block writers copy params with the GIL held, so another Python
// thread cannot change them while they write with the GIL released.
template <std::string (*write)(const RDMol &, const MolWriterParams &, int)>
std::string molBlock(MolHolder &holder, const MolWriterParams *params,
                     int confId) {
  const MolWriterParams values = params ? *params : MolWriterParams();
  return readMol(holder,
                 [&](const RDMol &mol) { return write(mol, values, confId); });
}

template <void (*write)(const RDMol &, const std::string &,
                        const MolWriterParams &, int)>
void molFile(MolHolder &holder, const std::string &filename,
             const MolWriterParams *params, int confId) {
  const MolWriterParams values = params ? *params : MolWriterParams();
  readMol(holder, [&](const RDMol &mol) {
    return write(mol, filename, values, confId);
  });
}

const char *molToMolBlockDoc =
    R"DOC(Returns a v2 Mol's mol block, as v1's MolToMolBlock does.

Takes v1's MolToMolBlock arguments: a Chem.MolWriterParams or v1's keywords
for its fields, and the ID of the conformer to write, or -1 for the first.
With includeStereo set, a molecule without a conformer is written with 2D
coordinates, and gets no conformer itself. A missing conformer raises
Chem.ConformerException. Other Python threads run while it writes.)DOC";

const char *molToV2KMolBlockDoc =
    R"DOC(Returns a v2 Mol's V2000 mol block, as v1's MolToV2KMolBlock does.

Takes v1's MolToV2KMolBlock arguments: a Chem.MolWriterParams, or None for
its defaults, and a conformer ID. More than 999 atoms, bonds, or substance
groups raise ValueError.)DOC";

const char *molToV3KMolBlockDoc =
    R"DOC(Returns a v2 Mol's V3000 mol block, as v1's MolToV3KMolBlock does.

Takes the arguments MolToMolBlock does, but forceV3000.)DOC";

const char *molToMolFileDoc =
    R"DOC(Writes a v2 Mol's mol block to a file, as v1's MolToMolFile does.

Takes the arguments MolToMolBlock does, after the file's name. A file that
cannot be opened raises Chem.BadFileException. The block is written before
the file is opened, so a molecule that cannot be written leaves no file,
where v1 leaves an empty one.)DOC";

const char *molToV3KMolFileDoc =
    R"DOC(Writes a V3000 mol block to a file, as v1's MolToV3KMolFile does.

Takes the arguments MolToMolFile does, but forceV3000.)DOC";

void defineMolBlockWriters(nb::module_ &m) {
  m.def("MolToMolBlock", molBlock<MolToMolBlock>, "mol"_a, "params"_a,
        "confId"_a = -1, molToMolBlockDoc);
  m.def(
      "MolToMolBlock",
      [](MolHolder &holder, bool includeStereo, int confId, bool kekulize,
         bool forceV3000) {
        const MolWriterParams params{includeStereo, kekulize, forceV3000};
        return molBlock<MolToMolBlock>(holder, &params, confId);
      },
      "mol"_a, "includeStereo"_a = true, "confId"_a = -1, "kekulize"_a = true,
      "forceV3000"_a = false, molToMolBlockDoc);
  m.def("MolToV2KMolBlock", molBlock<MolToV2KMolBlock>, "mol"_a,
        "params"_a.none() = nb::none(), "confId"_a = -1, molToV2KMolBlockDoc);
  m.def("MolToV3KMolBlock", molBlock<MolToV3KMolBlock>, "mol"_a, "params"_a,
        "confId"_a = -1, molToV3KMolBlockDoc);
  m.def(
      "MolToV3KMolBlock",
      [](MolHolder &holder, bool includeStereo, int confId, bool kekulize) {
        const MolWriterParams params{includeStereo, kekulize, true};
        return molBlock<MolToV3KMolBlock>(holder, &params, confId);
      },
      "mol"_a, "includeStereo"_a = true, "confId"_a = -1, "kekulize"_a = true,
      molToV3KMolBlockDoc);
  m.def("MolToMolFile", molFile<MolToMolFile>, "mol"_a, "filename"_a,
        "params"_a, "confId"_a = -1, molToMolFileDoc);
  m.def(
      "MolToMolFile",
      [](MolHolder &holder, const std::string &filename, bool includeStereo,
         int confId, bool kekulize, bool forceV3000) {
        const MolWriterParams params{includeStereo, kekulize, forceV3000};
        molFile<MolToMolFile>(holder, filename, &params, confId);
      },
      "mol"_a, "filename"_a, "includeStereo"_a = true, "confId"_a = -1,
      "kekulize"_a = true, "forceV3000"_a = false, molToMolFileDoc);
  m.def("MolToV3KMolFile", molFile<MolToV3KMolFile>, "mol"_a, "filename"_a,
        "params"_a, "confId"_a = -1, molToV3KMolFileDoc);
  m.def(
      "MolToV3KMolFile",
      [](MolHolder &holder, const std::string &filename, bool includeStereo,
         int confId, bool kekulize) {
        const MolWriterParams params{includeStereo, kekulize, true};
        molFile<MolToV3KMolFile>(holder, filename, &params, confId);
      },
      "mol"_a, "filename"_a, "includeStereo"_a = true, "confId"_a = -1,
      "kekulize"_a = true, molToV3KMolFileDoc);
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdmolfiles, m) {
  m.doc() =
      "RDKit v2's SMILES, SMARTS, mol block, and SD file readers, its writers, "
      "and canonical ranking, with v1's Python names.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  RDKit::python::addV1Types(
      m, "rdkit.Chem.rdmolfiles",
      {"BadFileException", "CXSmilesFields", "FileParseException",
       "MolWriterParams", "RestoreBondDirOption", "SmartsParserParams",
       "SmilesParserParams", "SmilesWriteParams"});
  RDKit::python::defineSmiles(m);
  RDKit::python::defineSmarts(m);
  RDKit::python::defineMolBlockReaders(m);
  RDKit::python::defineMolSuppliers(m);
  RDKit::python::defineRanking(m);
  RDKit::python::defineWriters(m);
  RDKit::python::defineSmartsWriters(m);
  RDKit::python::defineMolBlockWriters(m);
  RDKit::python::defineMolWriters(m);
}
