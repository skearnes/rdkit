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
#include <GraphMol/SmilesParse/V2/SmilesWrite.h>
#include <RDGeneral/Exceptions.h>

#include <boost/dynamic_bitset.hpp>

#include <cstdint>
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

// The writers take params by value: the copy is made with the GIL held, so
// another Python thread cannot change it while they write.
std::string molToSmiles(MolHolder &holder, SmilesWriteParams params) {
  return writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    return v2::MolToSmiles(mol, params);
  });
}

std::string molToCXSmiles(MolHolder &holder, SmilesWriteParams params,
                          std::uint32_t flags,
                          RestoreBondDirOption restoreBondDirs) {
  return writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    return v2::MolToCXSmiles(mol, params, flags, restoreBondDirs);
  });
}

//! Returns \c write's result for a fragment of the molecule in \c holder,
//! after v1's checks of the fragment's indices and symbols, in v1's order.
template <class F>
std::string writeFragment(MolHolder &holder, const SmilesWriteParams &params,
                          const nb::object &atomsToUse,
                          const nb::object &bondsToUse,
                          const nb::object &atomSymbols,
                          const nb::object &bondSymbols, F &&write) {
  const std::vector<int> atoms = readIndices(atomsToUse);
  std::optional<std::vector<int>> bonds;
  if (!bondsToUse.is_none()) {
    bonds = readIndices(bondsToUse);
  }
  const auto atomStrings = readStrings(atomSymbols);
  const auto bondStrings = readStrings(bondSymbols);
  return writeSmiles(holder, params.doRandom, [&](const RDMol &mol) {
    checkIndices(atoms, mol.getNumAtoms());
    if (atoms.empty()) {
      throw ValueErrorException("atomsToUse must not be empty");
    }
    if (bonds) {
      checkIndices(*bonds, mol.getNumBonds());
    }
    if (atomStrings && atomStrings->size() != mol.getNumAtoms()) {
      throw ValueErrorException(
          "length of atom symbol list != number of atoms");
    }
    if (bondStrings && bondStrings->size() != mol.getNumBonds()) {
      throw ValueErrorException(
          "length of bond symbol list != number of bonds");
    }
    return write(mol, atoms, bonds ? &*bonds : nullptr,
                 atomStrings ? &*atomStrings : nullptr,
                 bondStrings ? &*bondStrings : nullptr);
  });
}

std::string molFragmentToSmiles(MolHolder &holder, SmilesWriteParams params,
                                const nb::object &atomsToUse,
                                const nb::object &bondsToUse,
                                const nb::object &atomSymbols,
                                const nb::object &bondSymbols) {
  return writeFragment(
      holder, params, atomsToUse, bondsToUse, atomSymbols, bondSymbols,
      [&params](const RDMol &mol, const std::vector<int> &atoms,
                const std::vector<int> *bonds,
                const std::vector<std::string> *atomStrings,
                const std::vector<std::string> *bondStrings) {
        return v2::MolFragmentToSmiles(mol, params, atoms, bonds, atomStrings,
                                       bondStrings);
      });
}

std::string molFragmentToCXSmiles(MolHolder &holder, SmilesWriteParams params,
                                  const nb::object &atomsToUse,
                                  const nb::object &bondsToUse,
                                  const nb::object &atomSymbols,
                                  const nb::object &bondSymbols) {
  return writeFragment(
      holder, params, atomsToUse, bondsToUse, atomSymbols, bondSymbols,
      [&params](const RDMol &mol, const std::vector<int> &atoms,
                const std::vector<int> *bonds,
                const std::vector<std::string> *atomStrings,
                const std::vector<std::string> *bondStrings) {
        return v2::MolFragmentToCXSmiles(mol, params, atoms, bonds, atomStrings,
                                         bondStrings);
      });
}

//! SmilesWriteParams from v1's keyword arguments to the SMILES writers.
SmilesWriteParams writeParams(bool isomericSmiles, bool kekuleSmiles,
                              int rootedAtAtom, bool canonical,
                              bool allBondsExplicit, bool allHsExplicit) {
  SmilesWriteParams params;
  params.doIsomericSmiles = isomericSmiles;
  params.doKekule = kekuleSmiles;
  params.rootedAtAtom = rootedAtAtom;
  params.canonical = canonical;
  params.allBondsExplicit = allBondsExplicit;
  params.allHsExplicit = allHsExplicit;
  return params;
}

const char *molToSmilesDoc =
    R"DOC(Returns a v2.Mol's SMILES, as Chem.MolToSmiles does.

Takes Chem.MolToSmiles's arguments, or a Chem.SmilesWriteParams. Other Python
threads run while it writes, except while it writes random SMILES (doRandom):
those draw from the generator that v1's writers share, so they are written
with the GIL held.)DOC";

const char *molFragmentToSmilesDoc =
    R"DOC(Returns a fragment's SMILES, as Chem.MolFragmentToSmiles does.

The fragment is the atoms in atomsToUse and the bonds in bondsToUse, or
without it the bonds between those atoms. atomSymbols and bondSymbols hold a
symbol for each of the molecule's atoms and bonds, written in place of its
own. A negative index raises ValueError. Random SMILES are written with the
GIL held, as for MolToSmiles.)DOC";

const char *molToCXSmilesDoc =
    R"DOC(Returns a v2.Mol's CXSMILES, as Chem.MolToCXSmiles does.

Takes Chem.MolToCXSmiles's arguments, or a Chem.SmilesWriteParams with the
extensions to write (Chem.CXSmilesFields) and whether to restore the bond
directions from a mol block's wedging or clear them
(Chem.RestoreBondDirOption). It writes from a copy and leaves the molecule as
it is. Random CXSMILES are written with the GIL held, as for MolToSmiles.)DOC";

const char *molFragmentToCXSmilesDoc =
    R"DOC(Returns a fragment's CXSMILES, as Chem.MolFragmentToCXSmiles does.

Takes Chem.MolFragmentToCXSmiles's arguments and writes every CXSMILES
extension. It picks the wedges on a copy and leaves the molecule as it is,
where v1 wedges the molecule's bonds. A negative index raises ValueError.
Random CXSMILES are written with the GIL held, as for MolToSmiles.)DOC";

void defineWriters(nb::module_ &m) {
  m.def("MolToSmiles", molToSmiles, "mol"_a, "params"_a, molToSmilesDoc);
  m.def(
      "MolToSmiles",
      [](MolHolder &holder, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit, bool doRandom, bool ignoreAtomMapNumbers) {
        auto params = writeParams(isomericSmiles, kekuleSmiles, rootedAtAtom,
                                  canonical, allBondsExplicit, allHsExplicit);
        params.doRandom = doRandom;
        params.ignoreAtomMapNumbers = ignoreAtomMapNumbers;
        return molToSmiles(holder, params);
      },
      "mol"_a, "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, "doRandom"_a = false,
      "ignoreAtomMapNumbers"_a = false, molToSmilesDoc);

  m.def("MolFragmentToSmiles", molFragmentToSmiles, "mol"_a, "params"_a,
        "atomsToUse"_a, "bondsToUse"_a = nb::none(),
        "atomSymbols"_a = nb::none(), "bondSymbols"_a = nb::none(),
        molFragmentToSmilesDoc);
  m.def(
      "MolFragmentToSmiles",
      [](MolHolder &holder, const nb::object &atomsToUse,
         const nb::object &bondsToUse, const nb::object &atomSymbols,
         const nb::object &bondSymbols, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit) {
        return molFragmentToSmiles(
            holder,
            writeParams(isomericSmiles, kekuleSmiles, rootedAtAtom, canonical,
                        allBondsExplicit, allHsExplicit),
            atomsToUse, bondsToUse, atomSymbols, bondSymbols);
      },
      "mol"_a, "atomsToUse"_a, "bondsToUse"_a = nb::none(),
      "atomSymbols"_a = nb::none(), "bondSymbols"_a = nb::none(),
      "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, molFragmentToSmilesDoc);

  m.def("MolToCXSmiles", molToCXSmiles, "mol"_a, "params"_a,
        "flags"_a = SmilesWrite::CXSmilesFields::CX_ALL,
        "restoreBondDirs"_a = RestoreBondDirOption::RestoreBondDirOptionClear,
        molToCXSmilesDoc);
  m.def(
      "MolToCXSmiles",
      [](MolHolder &holder, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit, bool doRandom) {
        auto params = writeParams(isomericSmiles, kekuleSmiles, rootedAtAtom,
                                  canonical, allBondsExplicit, allHsExplicit);
        params.doRandom = doRandom;
        return molToCXSmiles(holder, params,
                             SmilesWrite::CXSmilesFields::CX_ALL,
                             RestoreBondDirOption::RestoreBondDirOptionClear);
      },
      "mol"_a, "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, "doRandom"_a = false, molToCXSmilesDoc);

  m.def("MolFragmentToCXSmiles", molFragmentToCXSmiles, "mol"_a, "params"_a,
        "atomsToUse"_a, "bondsToUse"_a = nb::none(),
        "atomSymbols"_a = nb::none(), "bondSymbols"_a = nb::none(),
        molFragmentToCXSmilesDoc);
  m.def(
      "MolFragmentToCXSmiles",
      [](MolHolder &holder, const nb::object &atomsToUse,
         const nb::object &bondsToUse, const nb::object &atomSymbols,
         const nb::object &bondSymbols, bool isomericSmiles, bool kekuleSmiles,
         int rootedAtAtom, bool canonical, bool allBondsExplicit,
         bool allHsExplicit) {
        return molFragmentToCXSmiles(
            holder,
            writeParams(isomericSmiles, kekuleSmiles, rootedAtAtom, canonical,
                        allBondsExplicit, allHsExplicit),
            atomsToUse, bondsToUse, atomSymbols, bondSymbols);
      },
      "mol"_a, "atomsToUse"_a, "bondsToUse"_a = nb::none(),
      "atomSymbols"_a = nb::none(), "bondSymbols"_a = nb::none(),
      "isomericSmiles"_a = true, "kekuleSmiles"_a = false,
      "rootedAtAtom"_a = -1, "canonical"_a = true, "allBondsExplicit"_a = false,
      "allHsExplicit"_a = false, molFragmentToCXSmilesDoc);
}

}  // namespace
}  // namespace RDKit::v2::python

NB_MODULE(rdmolfiles, m) {
  m.doc() =
      "RDKit v2's molecule parsers, SMILES writers, and canonical ranking, "
      "with v1's Python names.";
  // v2.Mol, and v1's SmilesParserParams and SmilesWriteParams.
  nb::module_::import_("rdkit.Chem.v2.rdchem");
  nb::module_::import_("rdkit.Chem.rdmolfiles");
  RDKit::v2::python::defineSmiles(m);
  RDKit::v2::python::defineRanking(m);
  RDKit::v2::python::defineWriters(m);
}
