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
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/Bridgeheads.h>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/ChemTransforms/MolFragmenter.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/GenericGroups/GenericGroups.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/Substruct/SubstructUtils.h>
#include <RDBoost/Wrap_nb.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "Arrays.h"
#include "Handles.h"
#include "MolHolder.h"
#include "V1Types.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using RingList = std::vector<std::vector<int>>;

//! Returns a tuple of the values.
template <class Values>
nb::tuple newTuple(Values values) {
  nb::list res;
  for (auto &value : values) {
    res.append(std::move(value));
  }
  return nb::tuple(res);
}

//! Binds a function that changes a molecule in place and takes only the
//! molecule, under v1's name.
template <void (*Function)(RDMol &)>
void defineInPlace(nb::module_ &m, const char *name, const char *doc) {
  m.def(
      name,
      [](MolHolder &holder) {
        writeMol(holder, [](RDMol &mol) { Function(mol); });
      },
      "mol"_a, doc);
}

RDKit::MolOps::SanitizeFlags sanitizeMol(MolHolder &holder,
                                         std::uint64_t sanitizeOps,
                                         bool catchErrors) {
  return writeMol(holder, [sanitizeOps, catchErrors](RDMol &mol) {
    unsigned int operationThatFailed = RDKit::MolOps::SANITIZE_NONE;
    if (catchErrors) {
      try {
        MolOps::sanitizeMol(mol, operationThatFailed,
                            static_cast<unsigned int>(sanitizeOps));
      } catch (...) {
      }
    } else {
      MolOps::sanitizeMol(mol, operationThatFailed,
                          static_cast<unsigned int>(sanitizeOps));
    }
    return static_cast<RDKit::MolOps::SanitizeFlags>(operationThatFailed);
  });
}

//! Returns a copy of the molecule with \c change applied, for the functions
//! that v1 binds as returning a new molecule. Only the copy takes the lock.
template <class F>
MolHolder *changedCopy(MolHolder &holder, F &&change) {
  auto copy = readMol(holder, [](const RDMol &mol) { return RDMol(mol); });
  {
    nb::gil_scoped_release release;
    change(copy);
  }
  return new MolHolder(std::move(copy));
}

void defineSanitization(nb::module_ &m) {
  m.def(
      "SanitizeMol", &sanitizeMol, "mol"_a,
      "sanitizeOps"_a = static_cast<std::uint64_t>(RDKit::MolOps::SANITIZE_ALL),
      "catchErrors"_a = false,
      "Sanitizes the molecule in place, as v1's SanitizeMol does.\n\n"
      "Runs the steps in sanitizeOps and returns the step that failed, or "
      "SANITIZE_NONE. A failure raises the step's exception unless "
      "catchErrors is True.");
  m.def(
      "Kekulize",
      [](MolHolder &holder, bool clearAromaticFlags, bool canonical) {
        writeMol(holder, [clearAromaticFlags, canonical](RDMol &mol) {
          MolOps::Kekulize(mol, clearAromaticFlags, canonical);
        });
      },
      "mol"_a, "clearAromaticFlags"_a = false, "canonical"_a = true,
      "Kekulizes the molecule in place, as v1's Kekulize does, raising "
      "Chem.KekulizeException if it cannot.");
  m.def(
      "KekulizeIfPossible",
      [](MolHolder &holder, bool clearAromaticFlags, bool canonical) {
        writeMol(holder, [clearAromaticFlags, canonical](RDMol &mol) {
          MolOps::KekulizeIfPossible(mol, clearAromaticFlags, canonical);
        });
      },
      "mol"_a, "clearAromaticFlags"_a = false, "canonical"_a = true,
      "Kekulizes the molecule in place if it can, as v1's KekulizeIfPossible "
      "does, leaving it unchanged otherwise.");
  m.def(
      "SetAromaticity",
      [](MolHolder &holder, RDKit::MolOps::AromaticityModel model) {
        writeMol(holder,
                 [model](RDMol &mol) { MolOps::setAromaticity(mol, model); });
      },
      "mol"_a, "model"_a = RDKit::MolOps::AROMATICITY_DEFAULT,
      "Sets aromaticity in place under the given model, as "
      "v1's SetAromaticity does.");
  defineInPlace<&MolOps::cleanUp>(
      m, "Cleanup",
      "Standardizes functional groups in place, as v1's Cleanup does.");
  defineInPlace<&MolOps::cleanUpOrganometallics>(
      m, "CleanupOrganometallics",
      "Standardizes bonds to metals in place, as v1's CleanupOrganometallics "
      "does.");
  defineInPlace<&MolOps::assignRadicals>(
      m, "AssignRadicals",
      "Assigns radical counts in place, as v1's AssignRadicals does.");
  defineInPlace<&MolOps::setConjugation>(
      m, "SetConjugation",
      "Marks conjugated bonds in place, as v1's SetConjugation does.");
  defineInPlace<&MolOps::setHybridization>(
      m, "SetHybridization",
      "Assigns hybridization in place, as v1's SetHybridization does.");
  defineInPlace<&MolOps::cleanupChirality>(
      m, "CleanupChirality",
      "Removes chirality markers from atoms that cannot carry them, in place, "
      "as v1's CleanupChirality does.");
  defineInPlace<&MolOps::cleanupAtropisomers>(
      m, "CleanupAtropisomers",
      "Removes atropisomer markers from bonds that cannot carry them, in "
      "place, as v1's CleanupAtropisomers does.");
}

void defineRings(nb::module_ &m) {
  defineInPlace<&MolOps::fastFindRings>(
      m, "FastFindRings",
      "Finds ring membership in place without the SSSR, as "
      "v1's FastFindRings does.");
  m.def(
      "FindRingFamilies",
      [](MolHolder &holder, bool includeDativeBonds,
         bool includeHydrogenBonds) {
        writeMol(holder,
                 [includeDativeBonds, includeHydrogenBonds](RDMol &mol) {
                   MolOps::findRingFamilies(mol, includeDativeBonds,
                                            includeHydrogenBonds);
                 });
      },
      "mol"_a, "includeDativeBonds"_a = false, "includeHydrogenBonds"_a = false,
      "Finds the unique ring families in place, as v1's FindRingFamilies "
      "does.");
  m.def(
      "GetSSSR",
      [](MolHolder &holder, bool includeDativeBonds,
         bool includeHydrogenBonds) {
        return writeMol(holder,
                        [includeDativeBonds, includeHydrogenBonds](RDMol &mol) {
                          RingList rings;
                          MolOps::findSSSR(mol, rings, includeDativeBonds,
                                           includeHydrogenBonds);
                          return rings;
                        });
      },
      "mol"_a, "includeDativeBonds"_a = false, "includeHydrogenBonds"_a = false,
      "Finds the SSSR, storing it as the molecule's ring information, and "
      "returns its rings as lists of atom indices, as v1's GetSSSR does.");
  m.def(
      "GetSymmSSSR",
      [](MolHolder &holder, bool includeDativeBonds, bool includeHydrogenBonds,
         MolOps::SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR) {
        return writeMol(holder, [=](RDMol &mol) {
          RingList rings;
          MolOps::symmetrizeSSSR(mol, rings, algorithm, recalcSSSR,
                                 includeDativeBonds, includeHydrogenBonds);
          return rings;
        });
      },
      "mol"_a, "includeDativeBonds"_a = false, "includeHydrogenBonds"_a = false,
      "algorithm"_a = MolOps::SymmetrizeSSSRAlgorithm::DEFAULT,
      "recalcSSSR"_a = true,
      "Finds the symmetrized SSSR, storing it as the molecule's ring "
      "information, and returns its rings as lists of atom indices, as "
      "v1's GetSymmSSSR does with legacy ring finding off. DEFAULT is RDL "
      "whatever v1's SetUseLegacyRingFinding says, and LEGACY raises "
      "ValueError.");
}

MolHolder *addHs(MolHolder &holder, const MolOps::AddHsParameters &ps,
                 const nb::object &onlyOnAtoms) {
  const auto atoms = pythonObjectToVect<unsigned int>(onlyOnAtoms);
  return changedCopy(holder, [&ps, &atoms](RDMol &mol) {
    if (atoms) {
      for (const auto atomIdx : *atoms) {
        if (atomIdx >= mol.getNumAtoms()) {
          throw ValueErrorException("list element larger than allowed value");
        }
      }
    }
    MolOps::addHs(mol, ps, atoms.get());
  });
}

void defineHydrogens(nb::module_ &m) {
  m.def(
      "AddHs",
      // params is a copy, which another Python thread cannot change while the
      // GIL is released.
      [](MolHolder &holder, MolOps::AddHsParameters params,
         const nb::object &onlyOnAtoms) {
        return addHs(holder, params, onlyOnAtoms);
      },
      "mol"_a, "params"_a, "onlyOnAtoms"_a = nb::none(),
      nb::rv_policy::take_ownership,
      "Returns a copy of the molecule with its hydrogens as atoms in the "
      "graph, as v1's AddHs does. With onlyOnAtoms, a sequence of atom "
      "indices, it adds only those atoms' hydrogens.");
  m.def(
      "AddHs",
      [](MolHolder &holder, bool explicitOnly, bool addCoords,
         const nb::object &onlyOnAtoms, bool addResidueInfo) {
        return addHs(holder, {explicitOnly, addCoords, addResidueInfo},
                     onlyOnAtoms);
      },
      "mol"_a, "explicitOnly"_a = false, "addCoords"_a = false,
      "onlyOnAtoms"_a = nb::none(), "addResidueInfo"_a = false,
      nb::rv_policy::take_ownership,
      "Returns a copy of the molecule with its hydrogens as atoms in the "
      "graph, as v1's AddHs does.\n\n"
      "explicitOnly adds only the hydrogens of atoms with a fixed count. "
      "addCoords sets the hydrogens' positions in every conformer, rather "
      "than leaving them at the origin. onlyOnAtoms, a sequence of atom "
      "indices, adds only those atoms' hydrogens. addResidueInfo gives the "
      "hydrogens of an atom with PDB residue information their own.");
  m.def(
      "NeedsHs",
      [](MolHolder &holder) {
        return readMol(holder,
                       [](const RDMol &mol) { return MolOps::needsHs(mol); });
      },
      "mol"_a,
      "Returns whether the molecule has hydrogens that are not atoms in the "
      "graph.");
  m.def(
      "SetTerminalAtomCoords",
      [](MolHolder &holder, unsigned int idx, unsigned int otherIdx) {
        writeMol(holder, [idx, otherIdx](RDMol &mol) {
          MolOps::setTerminalAtomCoords(mol, idx, otherIdx);
        });
      },
      "mol"_a, "idx"_a, "otherIdx"_a,
      "Sets the position of atom idx, whose only neighbor is atom otherIdx, in "
      "every conformer, from the geometry around that neighbor.");
  m.def(
      "RemoveHs",
      [](MolHolder &holder, bool implicitOnly, bool updateExplicitCount,
         bool sanitize) {
        MolOps::RemoveHsParameters ps;
        ps.removeNonimplicit = !implicitOnly;
        ps.updateExplicitCount = updateExplicitCount;
        return changedCopy(holder, [&ps, sanitize](RDMol &mol) {
          MolOps::removeHs(mol, ps, sanitize);
        });
      },
      "mol"_a, "implicitOnly"_a = false, "updateExplicitCount"_a = false,
      "sanitize"_a = true, nb::rv_policy::take_ownership,
      "Returns a copy of the molecule with hydrogen atoms removed, as "
      "v1's RemoveHs does.");
  m.def(
      "RemoveHs",
      // ps is a copy, which another Python thread cannot change while the
      // GIL is released.
      [](MolHolder &holder, MolOps::RemoveHsParameters ps, bool sanitize) {
        return changedCopy(holder, [&ps, sanitize](RDMol &mol) {
          MolOps::removeHs(mol, ps, sanitize);
        });
      },
      "mol"_a, "params"_a, "sanitize"_a = true, nb::rv_policy::take_ownership,
      "Returns a copy of the molecule with the hydrogen atoms that params "
      "selects removed, as v1's RemoveHs does.");
  m.def(
      "RemoveAllHs",
      [](MolHolder &holder, bool sanitize) {
        return changedCopy(holder, [sanitize](RDMol &mol) {
          MolOps::removeAllHs(mol, sanitize);
        });
      },
      "mol"_a, "sanitize"_a = true, nb::rv_policy::take_ownership,
      "Returns a copy of the molecule with all hydrogen atoms removed, as "
      "v1's RemoveAllHs does.");
}

void defineStereo(nb::module_ &m) {
  m.def(
      "AssignStereochemistry",
      [](MolHolder &holder, bool cleanIt, bool force,
         bool flagPossibleStereoCenters) {
        writeMol(holder, [=](RDMol &mol) {
          MolOps::assignStereochemistry(mol, cleanIt, force,
                                        flagPossibleStereoCenters);
        });
      },
      "mol"_a, "cleanIt"_a = false, "force"_a = false,
      "flagPossibleStereoCenters"_a = false,
      "Perceives stereochemistry in place, as v1's AssignStereochemistry does "
      "with legacy stereo perception off, whatever "
      "v1's SetUseLegacyStereoPerception says.\n\n"
      "With cleanIt, clears every _CIPCode and _ChiralityPossible first, and "
      "then stereo from atoms and bonds that cannot have it. Without force, "
      "does nothing for a molecule whose stereochemistry is already assigned. "
      "With flagPossibleStereoCenters, sets _ChiralityPossible on the atoms "
      "that could be stereo centers. Sets no _CIPCode: assign CIP labels with "
      "rdkit.V2.Chem.rdCIPLabeler.AssignCIPLabels.");
  m.def(
      "SetBondStereoFromDirections",
      [](MolHolder &holder) {
        writeMol(holder,
                 [](RDMol &mol) { MolOps::setBondStereoFromDirections(mol); });
      },
      "mol"_a,
      "Sets the stereo of double bonds from the directions of their "
      "neighboring single bonds, in place, as "
      "v1's SetBondStereoFromDirections does.");
  m.def(
      "SetDoubleBondNeighborDirections",
      [](MolHolder &holder, ConformerHandle *conf) {
        if (!conf) {
          writeMol(holder, [](RDMol &mol) {
            MolOps::setDoubleBondNeighborDirections(mol);
          });
          return;
        }
        writeFromHandle(
            holder, *conf,
            [](RDMol &mol, const RDMol &source, std::uint32_t index) {
              if (source.getNumAtoms() < mol.getNumAtoms()) {
                throw ValueErrorException(
                    "the conformer has fewer atoms than the molecule");
              }
              MolOps::setDoubleBondNeighborDirections(
                  mol, RDKit::detail::ConformerView(
                           source.getConformerPositionsByIndex(index),
                           source.is3DConformerByIndex(index)));
            });
      },
      "mol"_a, "conf"_a = nb::none(),
      "Sets the directions of the single bonds next to double bonds, in "
      "place, as v1's SetDoubleBondNeighborDirections does: from the "
      "positions in conf, or without it from the double bonds' stereo.");
  m.def(
      "AssignStereochemistryFrom3D",
      [](MolHolder &holder, int confId, bool replaceExistingTags) {
        writeMol(holder, [=](RDMol &mol) {
          MolOps::assignStereochemistryFrom3D(mol, confId, replaceExistingTags);
        });
      },
      "mol"_a, "confId"_a = -1, "replaceExistingTags"_a = true,
      "Perceives stereochemistry from a 3D conformer, in place, as v1's "
      "AssignStereochemistryFrom3D does with legacy stereo perception off. "
      "Does nothing if the conformer is not 3D or the molecule has none.\n\n"
      "confId is the conformer's ID, or negative for the first. Without "
      "replaceExistingTags, atoms that have a chiral tag keep it.");
  m.def(
      "AssignAtomChiralTagsFromStructure",
      [](MolHolder &holder, int confId, bool replaceExistingTags) {
        writeMol(holder, [=](RDMol &mol) {
          MolOps::assignChiralTypesFrom3D(mol, confId, replaceExistingTags);
        });
      },
      "mol"_a, "confId"_a = -1, "replaceExistingTags"_a = true,
      "Sets the atoms' chiral tags from a 3D conformer, in place, as v1's "
      "AssignAtomChiralTagsFromStructure does. It does not check whether the "
      "atoms are stereo centers, which AssignStereochemistryFrom3D does.");
  m.def(
      "AssignChiralTypesFromBondDirs",
      [](MolHolder &holder, int confId, bool replaceExistingTags) {
        writeMol(holder, [=](RDMol &mol) {
          MolOps::assignChiralTypesFromBondDirs(mol, confId,
                                                replaceExistingTags);
        });
      },
      "mol"_a, "confId"_a = -1, "replaceExistingTags"_a = true,
      "Sets the atoms' chiral tags from the wedged bonds and a conformer, in "
      "place, as v1's AssignChiralTypesFromBondDirs does.");
  m.def(
      "AssignAtomChiralTagsFromMolParity",
      [](MolHolder &holder, bool replaceExistingTags) {
        writeMol(holder, [=](RDMol &mol) {
          MolOps::assignChiralTypesFromMolParity(mol, replaceExistingTags);
        });
      },
      "mol"_a, "replaceExistingTags"_a = true,
      "Sets the atoms' chiral tags from their molParity properties, in place, "
      "as v1's AssignAtomChiralTagsFromMolParity does.");
  m.def(
      "ReapplyMolBlockWedging",
      [](MolHolder &holder, bool allBondTypes, bool verify) {
        writeMol(holder, [=](RDMol &mol) {
          Chirality::reapplyMolBlockWedging(mol, allBondTypes, verify);
        });
      },
      "mol"_a, "allBondTypes"_a = true, "verify"_a = false,
      "Gives the bonds the wedging that they had in the mol block they were "
      "read from, in place, as v1's ReapplyMolBlockWedging does.\n\n"
      "Without allBondTypes, only single and aromatic bonds get it. With "
      "verify, a bond gets it only where it makes sense, at a chiral center "
      "or an atropisomeric bond.");
  defineInPlace<&MolOps::removeStereochemistry>(
      m, "RemoveStereochemistry",
      "Removes all stereochemistry from the atoms and bonds, in place, as v1's "
      "RemoveStereochemistry does.");
  m.def(
      "FindPotentialStereo",
      [](MolHolder &holder, bool cleanIt, bool flagPossible) {
        if (cleanIt) {
          return writeMol(holder, [flagPossible](RDMol &mol) {
            return Chirality::findPotentialStereo(mol, true, flagPossible);
          });
        }
        return readMol(holder, [flagPossible](const RDMol &mol) {
          return Chirality::findPotentialStereo(mol, false, flagPossible);
        });
      },
      "mol"_a, "cleanIt"_a = false, "flagPossible"_a = true,
      "Returns the atoms and bonds that are or could be stereo centers, as "
      "v1's FindPotentialStereo does, as a list of Chem.StereoInfo.\n\n"
      "Without cleanIt, leaves the molecule as it is, where v1 sets "
      "properties on it, and raises ValueError if its property cache needs "
      "updating. With cleanIt, clears stereo from atoms and bonds that cannot "
      "have it and sets v1's properties, except that it stores no "
      "_potentialStereo. With flagPossible, includes atoms and bonds that "
      "could be stereo centers but have no stereo specified.");
}

void defineStereoGroupFunctions(nb::module_ &m) {
  m.def(
      "CleanupStereoGroups",
      [](MolHolder &holder) {
        writeMol(holder,
                 [](RDMol &mol) { Chirality::cleanupStereoGroups(mol); });
      },
      "mol"_a,
      "Removes atoms and bonds without stereo from the stereo groups, in "
      "place, as v1's CleanupStereoGroups does.");
}

void defineGenericGroups(nb::module_ &m) {
  m.def(
      "SetGenericQueriesFromProperties",
      [](MolHolder &holder, bool useAtomLabels, bool useSGroups) {
        writeMol(holder, [useAtomLabels, useSGroups](RDMol &mol) {
          GenericGroups::setGenericQueriesFromProperties(mol, useAtomLabels,
                                                         useSGroups);
        });
      },
      "mol"_a, "useAtomLabels"_a = true, "useSGroups"_a = true,
      "Makes atoms match generic groups, such as ARY for an aryl group, in "
      "place, as v1's SetGenericQueriesFromProperties does. The groups come "
      "from CXSMILES atom labels and from substance groups, both of which "
      "are removed once read. Searches use them if "
      "Chem.SubstructMatchParameters has useGenericMatchers set.");
  m.def(
      "ConvertGenericQueriesToSubstanceGroups",
      [](MolHolder &holder) {
        writeMol(holder, [](RDMol &mol) {
          GenericGroups::convertGenericQueriesToSubstanceGroups(mol);
        });
      },
      "mol"_a,
      "Turns the generic groups that SetGenericQueriesFromProperties gave to "
      "atoms back into substance groups, in place, as v1's "
      "ConvertGenericQueriesToSubstanceGroups does.");
}

//! Returns an adjusted copy of a molecule. params is a copy, which another
//! Python thread cannot change while the GIL is released.
template <void (*Adjust)(RDMol &, const MolOps::AdjustQueryParameters *)>
MolHolder *adjustedCopy(
    MolHolder &holder,
    const std::optional<MolOps::AdjustQueryParameters> params) {
  return changedCopy(holder, [&params](RDMol &mol) {
    Adjust(mol, params ? &*params : nullptr);
  });
}

void defineQueryAdjustments(nb::module_ &m) {
  m.def("AdjustQueryProperties", &adjustedCopy<&MolOps::adjustQueryProperties>,
        "mol"_a, "params"_a = nb::none(), nb::rv_policy::take_ownership,
        "Returns a copy of the molecule whose atoms and bonds have queries "
        "that match more or fewer molecules, as v1's AdjustQueryProperties "
        "does.\n\n"
        "params, an AdjustQueryParameters, says what to adjust. By default the "
        "copy's aromaticity is perceived, its dummy atoms match any atom, and "
        "its ring atoms match only atoms of the same degree.");
  m.def("AdjustQueryPropertiesWithGenericGroups",
        &adjustedCopy<&GenericGroups::adjustQueryPropertiesWithGenericGroups>,
        "mol"_a, "params"_a = nb::none(), nb::rv_policy::take_ownership,
        "Returns the copy that AdjustQueryProperties does, after "
        "SetGenericQueriesFromProperties, as v1's "
        "AdjustQueryPropertiesWithGenericGroups does.");
}

void defineMatrices(nb::module_ &m) {
  m.def(
      "GetDistanceMatrix",
      [](MolHolder &holder, bool useBO, bool useAtomWts, bool,
         const std::string &) {
        auto [distances, numAtoms] =
            readMol(holder, [useBO, useAtomWts](const RDMol &mol) {
              return std::pair(MolOps::getDistanceMat(mol, useBO, useAtomWts),
                               std::size_t(mol.getNumAtoms()));
            });
        return newArray<double, 2>(std::move(distances), {numAtoms, numAtoms});
      },
      "mol"_a, "useBO"_a = false, "useAtomWts"_a = false, "force"_a = false,
      "prefix"_a = "",
      "Returns the topological distance matrix as a (numAtoms, numAtoms) "
      "array, as v1's GetDistanceMatrix does.\n\n"
      "With useBO a bond's length is the inverse of its order, or 2/3 for an "
      "aromatic bond, rather than 1. With useAtomWts each diagonal entry is 6 "
      "over the atom's atomic number rather than 0. Atoms that no path joins "
      "are 1e8 apart. The matrix is computed on each call and not stored on "
      "the molecule, so force and prefix, which name v1's stored matrix, "
      "change nothing.");
  m.def(
      "Get3DDistanceMatrix",
      [](MolHolder &holder, int confId, bool useAtomWts, bool,
         const std::string &) {
        auto [distances, numAtoms] =
            readMol(holder, [confId, useAtomWts](const RDMol &mol) {
              return std::pair(
                  MolOps::get3DDistanceMat(mol, confId, useAtomWts),
                  std::size_t(mol.getNumAtoms()));
            });
        return newArray<double, 2>(std::move(distances), {numAtoms, numAtoms});
      },
      "mol"_a, "confId"_a = -1, "useAtomWts"_a = false, "force"_a = false,
      "prefix"_a = "",
      "Returns the distances between the atoms of a conformer as a (numAtoms, "
      "numAtoms) array, as v1's Get3DDistanceMatrix does. useAtomWts, force, "
      "and prefix are as for GetDistanceMatrix.");
  m.def(
      "GetAdjacencyMatrix",
      [](MolHolder &holder, bool useBO, int emptyVal, bool,
         const std::string &) {
        auto [matrix, numAtoms] =
            readMol(holder, [useBO, emptyVal](const RDMol &mol) {
              return std::pair(MolOps::getAdjacencyMatrix(mol, useBO, emptyVal),
                               std::size_t(mol.getNumAtoms()));
            });
        const std::array<std::size_t, 2> shape{numAtoms, numAtoms};
        if (useBO) {
          return nb::cast(newArray<double, 2>(std::move(matrix), shape));
        }
        return nb::cast(newArray<int, 2>(
            std::vector<int>(matrix.begin(), matrix.end()), shape));
      },
      "mol"_a, "useBO"_a = false, "emptyVal"_a = 0, "force"_a = false,
      "prefix"_a = "",
      "Returns the adjacency matrix as a (numAtoms, numAtoms) array, as v1's "
      "GetAdjacencyMatrix does.\n\n"
      "Entries for bonded atoms are 1, in an array of ints, or with useBO the "
      "bond's contribution to the atom's valence, in an array of floats. Other "
      "entries are emptyVal. force and prefix are as for GetDistanceMatrix.");
}

nb::tuple getShortestPath(MolHolder &holder, int aid1, int aid2) {
  const auto path = readMol(holder, [aid1, aid2](const RDMol &mol) {
    const int numAtoms = mol.getNumAtoms();
    if (aid1 < 0 || aid1 >= numAtoms || aid2 < 0 || aid2 >= numAtoms) {
      throw ValueErrorException("bad atom index");
    }
    return MolOps::getShortestPath(mol, aid1, aid2);
  });
  return newTuple(path);
}

nb::tuple detectChemistryProblems(MolHolder &holder, unsigned int sanitizeOps) {
  return newTuple(readMol(holder, [sanitizeOps](const RDMol &mol) {
    return MolOps::detectChemistryProblems(mol, sanitizeOps);
  }));
}

//! Binds functions that only read the molecule.
void defineMoleculeQueries(nb::module_ &m) {
  m.def(
      "GetFormalCharge",
      [](MolHolder &holder) {
        return readMol(holder, [](const RDMol &mol) {
          return MolOps::getFormalCharge(mol);
        });
      },
      "mol"_a, "Returns the sum of the atoms' formal charges.");
  m.def("GetShortestPath", &getShortestPath, "mol"_a, "aid1"_a, "aid2"_a,
        "Returns the indices of the atoms on a shortest path between two "
        "different atoms, from aid1 to aid2, or an empty tuple if no path "
        "joins them.");
  m.def("DetectChemistryProblems", &detectChemistryProblems, "mol"_a,
        "sanitizeOps"_a = RDKit::MolOps::SANITIZE_ALL,
        "Returns the problems that sanitization would raise for valences and "
        "kekulization, all of them rather than the first, and leaves the "
        "molecule as it is.");
  m.def(
      "FindBridgeheads",
      [](MolHolder &holder, const std::vector<unsigned int> &onlyWithAtoms) {
        return readMol(holder, [&onlyWithAtoms](const RDMol &mol) {
          return MolOps::findBridgeheads(mol, onlyWithAtoms);
        });
      },
      "mol"_a, "onlyWithAtoms"_a = nb::list(),
      "Returns the pairs of bridgehead atoms and of rings that share them, as "
      "v1's FindBridgeheads does. onlyWithAtoms limits them to pairs with at "
      "least one of these atoms. Finds the rings if they are not known, "
      "without storing them on the molecule.");
  m.def(
      "FindBridgeheadAtoms",
      [](MolHolder &holder, const std::vector<unsigned int> &onlyWithAtoms) {
        return readMol(holder, [&onlyWithAtoms](const RDMol &mol) {
          return MolOps::findBridgeheadAtoms(mol, onlyWithAtoms);
        });
      },
      "mol"_a, "onlyWithAtoms"_a = nb::list(),
      "Returns the indices of the bridgehead atoms, or of those in "
      "onlyWithAtoms. Finds the rings as FindBridgeheads does.");
  m.def(
      "FindMesoCenters",
      [](MolHolder &holder, bool includeIsotopes, bool includeAtomMaps) {
        return newTuple(readMol(
            holder, [includeIsotopes, includeAtomMaps](const RDMol &mol) {
              return Chirality::findMesoCenters(mol, includeIsotopes,
                                                includeAtomMaps);
            }));
      },
      "mol"_a, "includeIsotopes"_a = true, "includeAtomMaps"_a = false,
      "Returns the pairs of atoms that are meso centers of each other, as v1's "
      "FindMesoCenters does, without setting v1's _mesoOtherAtom properties.");
  m.def(
      "CountAtomElec",
      [](AtomHandle &atom) {
        return readHandle(atom, [](const RDMol &mol, uint32_t index) {
          return MolOps::countAtomElec(mol, index);
        });
      },
      "atom"_a,
      "Returns the number of electrons the atom can donate for aromaticity.");
  m.def(
      "AtomHasConjugatedBond",
      [](AtomHandle &atom) {
        return readHandle(atom, [](const RDMol &mol, uint32_t index) {
          return MolOps::atomHasConjugatedBond(mol, index);
        });
      },
      "atom"_a, "Returns whether one of the atom's bonds is conjugated.");
}

//! Returns a holder of the molecule, or null, which Python sees as None.
MolHolder *newHolder(std::unique_ptr<RDMol> mol) {
  return mol ? new MolHolder(std::move(*mol)) : nullptr;
}

//! Returns a tuple of the molecules.
nb::tuple molTuple(std::vector<std::unique_ptr<RDMol>> mols) {
  nb::list res;
  for (auto &mol : mols) {
    res.append(makeOwner(std::move(*mol)));
  }
  return nb::tuple(res);
}

//! Returns a tuple of each fragment's atom indices.
nb::tuple indexTuples(const std::vector<std::vector<int>> &fragments) {
  nb::list res;
  for (const auto &atoms : fragments) {
    res.append(newTuple(atoms));
  }
  return nb::tuple(res);
}

nb::tuple getMolFrags(MolHolder &holder, bool asMols, bool sanitizeFrags,
                      const nb::object &frags,
                      const nb::object &fragsMolAtomMapping) {
  if (!asMols) {
    return indexTuples(readMol(holder, [](const RDMol &mol) {
      std::vector<std::vector<int>> atoms;
      MolOps::getMolFrags(mol, atoms);
      return atoms;
    }));
  }
  nb::list fragsList;
  if (!frags.is_none()) {
    fragsList = nb::cast<nb::list>(frags);
  }
  nb::list mappingList;
  if (!fragsMolAtomMapping.is_none()) {
    mappingList = nb::cast<nb::list>(fragsMolAtomMapping);
  }
  std::vector<int> fragmentOf;
  std::vector<std::vector<int>> mapping;
  auto mols =
      readMol(holder, [sanitizeFrags, &fragmentOf, &mapping](const RDMol &mol) {
        return MolOps::getMolFrags(mol, sanitizeFrags, &fragmentOf, &mapping);
      });
  for (const int fragment : fragmentOf) {
    fragsList.append(fragment);
  }
  mappingList.extend(indexTuples(mapping));
  return molTuple(std::move(mols));
}

MolHolder *renumberAtoms(MolHolder &holder, const nb::object &newOrder) {
  const auto order = pythonObjectToVect<unsigned int>(newOrder);
  return changedCopy(holder, [&order](RDMol &mol) {
    if (!order || order->size() != mol.getNumAtoms()) {
      throw ValueErrorException(
          "newOrder must have one entry for each of the molecule's atoms");
    }
    mol.renumberAtoms(*order);
  });
}

MolHolder *combineMolecules(MolHolder &mol1, MolHolder &mol2,
                            const std::optional<RDGeom::Point3D> &offset) {
  const auto origin = offset.value_or(RDGeom::Point3D(0, 0, 0));
  const auto res = readMols({&mol1, &mol2},
                            [origin](const std::vector<const RDMol *> &mols) {
                              return combineMols(*mols[0], *mols[1], origin);
                            });
  return new MolHolder(std::move(*res));
}

MolHolder *removeCore(MolHolder &mol, MolHolder &core, bool replaceDummies,
                      bool labelByIndex, bool requireDummyMatch,
                      bool useChirality) {
  return newHolder(
      readMols({&mol, &core}, [&](const std::vector<const RDMol *> &mols) {
        return replaceCore(*mols[0], *mols[1], replaceDummies, labelByIndex,
                           requireDummyMatch, useChirality);
      }));
}

MolHolder *removeMatchedCore(MolHolder &mol, MolHolder &core,
                             const nb::sequence &matches, bool replaceDummies,
                             bool labelByIndex, bool requireDummyMatch) {
  MatchVectType match;
  bool hasCoreIndices = true;
  for (const auto entry : matches) {
    if (nb::isinstance<nb::sequence>(entry)) {
      match.push_back(nb::cast<std::pair<int, int>>(entry));
    } else {
      hasCoreIndices = false;
      match.emplace_back(static_cast<int>(match.size()), nb::cast<int>(entry));
    }
  }
  return newHolder(
      readMols({&mol, &core}, [&](const std::vector<const RDMol *> &mols) {
        if (!hasCoreIndices && match.size() != mols[1]->getNumAtoms()) {
          throw ValueErrorException(
              "matches must have a (core atom, molecule atom) pair for each "
              "match, or one molecule atom for each of the core's atoms");
        }
        return replaceCore(*mols[0], *mols[1], match, replaceDummies,
                           labelByIndex, requireDummyMatch);
      }));
}

//! Converts the matches that GetSubstructMatches returns, of which there must
//! be some.
std::vector<MatchVectType> toMatches(const nb::sequence &matches) {
  std::vector<MatchVectType> res;
  for (const auto atoms : matches) {
    auto &match = res.emplace_back();
    for (const auto atom : nb::cast<nb::sequence>(atoms)) {
      match.emplace_back(static_cast<int>(match.size()), nb::cast<int>(atom));
    }
    if (match.empty()) {
      throw ValueErrorException("tuples in matches must not be empty");
    }
  }
  if (res.empty()) {
    throw ValueErrorException("matches must not be empty");
  }
  return res;
}

nb::tuple matchedAtoms(const MatchVectType &match) {
  nb::list res;
  for (const auto &[coreAtom, atom] : match) {
    res.append(atom);
  }
  return nb::tuple(res);
}

//! Calls \c choose with the molecules under their shared locks, after it checks
//! that each match has a molecule atom for each of the core's atoms.
template <class F>
auto chooseMatches(MolHolder &mol, MolHolder &core,
                   const std::vector<MatchVectType> &matches, F &&choose) {
  return readMols({&mol, &core}, [&](const std::vector<const RDMol *> &mols) {
    for (const auto &match : matches) {
      if (match.size() != mols[1]->getNumAtoms()) {
        throw ValueErrorException(
            "matches must have one molecule atom for each of the core's atoms");
      }
      for (const auto &[coreAtom, atom] : match) {
        if (atom < 0 ||
            static_cast<unsigned int>(atom) >= mols[0]->getNumAtoms()) {
          throw ValueErrorException("matches has an atom the molecule lacks");
        }
      }
    }
    return choose(*mols[0], *mols[1], matches);
  });
}

using DummyLabels = std::vector<std::pair<unsigned int, unsigned int>>;
using BondTypes = std::vector<Bond::BondType>;

//! Converts the indices of bonds to break, of which there must be some.
std::vector<unsigned int> bondIndicesToBreak(
    const nb::object &bondIndices, const std::optional<BondTypes> &bondTypes) {
  const auto res = pythonObjectToVect<unsigned int>(bondIndices);
  if (!res || res->empty()) {
    throw ValueErrorException("empty bond indices");
  }
  if (bondTypes && bondTypes->size() != res->size()) {
    throw ValueErrorException(
        "bondTypes must have one entry for each of the bondIndices");
  }
  return *res;
}

//! Throws ValueErrorException if the molecule lacks one of the bonds.
void checkBondIndices(const RDMol &mol,
                      const std::vector<unsigned int> &bondIndices) {
  for (const auto bond : bondIndices) {
    if (bond >= mol.getNumBonds()) {
      throw ValueErrorException("bondIndices has a bond the molecule lacks");
    }
  }
}

MolHolder *breakBonds(MolHolder &holder, const nb::object &bondIndices,
                      bool addDummies,
                      const std::optional<DummyLabels> &dummyLabels,
                      const std::optional<BondTypes> &bondTypes,
                      nb::object cutsPerAtom) {
  const auto bonds = bondIndicesToBreak(bondIndices, bondTypes);
  std::vector<unsigned int> cuts;
  if (!cutsPerAtom.is_none()) {
    cuts.resize(nb::len(cutsPerAtom));
  }
  auto res = readMol(holder, [&](const RDMol &mol) {
    checkBondIndices(mol, bonds);
    if (!cutsPerAtom.is_none() && cuts.size() < mol.getNumAtoms()) {
      throw ValueErrorException("cutsPerAtom shorter than the number of atoms");
    }
    return MolFragmenter::fragmentOnBonds(
        mol, bonds, addDummies, dummyLabels ? &*dummyLabels : nullptr,
        bondTypes ? &*bondTypes : nullptr,
        cutsPerAtom.is_none() ? nullptr : &cuts);
  });
  for (size_t atom = 0; atom < cuts.size(); ++atom) {
    cutsPerAtom[atom] = cuts[atom];
  }
  return newHolder(std::move(res));
}

nb::tuple breakSomeBonds(MolHolder &holder, const nb::object &bondIndices,
                         unsigned int numToBreak, bool addDummies,
                         const std::optional<DummyLabels> &dummyLabels,
                         const std::optional<BondTypes> &bondTypes,
                         bool returnCutsPerAtom) {
  const auto bonds = bondIndicesToBreak(bondIndices, bondTypes);
  std::vector<std::vector<unsigned int>> cuts;
  auto mols = readMol(holder, [&](const RDMol &mol) {
    checkBondIndices(mol, bonds);
    std::vector<std::unique_ptr<RDMol>> res;
    MolFragmenter::fragmentOnSomeBonds(mol, bonds, res, numToBreak, addDummies,
                                       dummyLabels ? &*dummyLabels : nullptr,
                                       bondTypes ? &*bondTypes : nullptr,
                                       returnCutsPerAtom ? &cuts : nullptr);
    return res;
  });
  auto res = molTuple(std::move(mols));
  if (!returnCutsPerAtom) {
    return res;
  }
  nb::list cutTuples;
  for (const auto &counts : cuts) {
    cutTuples.append(newTuple(counts));
  }
  return nb::make_tuple(res, nb::tuple(cutTuples));
}

//! Binds functions that remove or replace parts of a molecule.
void defineTransformations(nb::module_ &m) {
  m.def(
      "DeleteSubstructs",
      [](MolHolder &mol, MolHolder &query, bool onlyFrags, bool useChirality) {
        return newHolder(readMols(
            {&mol, &query}, [&](const std::vector<const RDMol *> &mols) {
              return deleteSubstructs(*mols[0], *mols[1], onlyFrags,
                                      useChirality);
            }));
      },
      "mol"_a, "query"_a, "onlyFrags"_a = false, "useChirality"_a = false,
      nb::rv_policy::take_ownership,
      "Returns a copy of the molecule without the atoms that match the query, "
      "as v1's DeleteSubstructs does. With onlyFrags, removes only whole "
      "fragments.");
  m.def(
      "ReplaceSubstructs",
      [](MolHolder &mol, MolHolder &query, MolHolder &replacement,
         bool replaceAll, unsigned int replacementConnectionPoint,
         bool useChirality) {
        return molTuple(readMols({&mol, &query, &replacement},
                                 [&](const std::vector<const RDMol *> &mols) {
                                   return replaceSubstructs(
                                       *mols[0], *mols[1], *mols[2], replaceAll,
                                       replacementConnectionPoint,
                                       useChirality);
                                 }));
      },
      "mol"_a, "query"_a, "replacement"_a, "replaceAll"_a = false,
      "replacementConnectionPoint"_a = 0, "useChirality"_a = false,
      "Returns a tuple of copies of the molecule, each with one match of the "
      "query replaced, or with replaceAll one copy with every match replaced, "
      "as v1's ReplaceSubstructs does.\n\n"
      "The replacement's atom replacementConnectionPoint gets the bonds of the "
      "atom that matches the query's first atom. Without a match, the tuple "
      "holds a copy of the molecule.");
  m.def(
      "ReplaceSidechains",
      [](MolHolder &mol, MolHolder &coreQuery, bool useChirality) {
        return newHolder(readMols(
            {&mol, &coreQuery}, [&](const std::vector<const RDMol *> &mols) {
              return replaceSidechains(*mols[0], *mols[1], useChirality);
            }));
      },
      "mol"_a, "coreQuery"_a, "useChirality"_a = false,
      nb::rv_policy::take_ownership,
      "Returns the part of the molecule that matches the query, with a dummy "
      "atom for each sidechain, as v1's ReplaceSidechains does. Returns None "
      "without a match.");
  m.def("ReplaceCore", &removeMatchedCore, "mol"_a, "core"_a, "matches"_a,
        "replaceDummies"_a = true, "labelByIndex"_a = false,
        "requireDummyMatch"_a = false, nb::rv_policy::take_ownership,
        "Returns the molecule's sidechains, with dummy atoms where they meet "
        "the core, as v1's ReplaceCore does.\n\n"
        "matches says which atoms are the core: a result of GetSubstructMatch, "
        "or a (core atom, molecule atom) pair for each match. The other "
        "arguments are those of the function without matches.");
  m.def(
      "ReplaceCore", &removeCore, "mol"_a, "coreQuery"_a,
      "replaceDummies"_a = true, "labelByIndex"_a = false,
      "requireDummyMatch"_a = false, "useChirality"_a = false,
      nb::rv_policy::take_ownership,
      "Returns the molecule's sidechains, with dummy atoms where they meet "
      "the core, which is the query's first match.\n\n"
      "The dummy atoms' isotopes number them from 1, or with labelByIndex are "
      "the indices of the query's atoms. replaceDummies says whether atoms "
      "that match the query's dummy atoms belong to the core. Returns None "
      "without a match, and with requireDummyMatch if a sidechain is attached "
      "where the query has no dummy atom.");
  m.def(
      "GetMostSubstitutedCoreMatch",
      [](MolHolder &mol, MolHolder &core, const nb::sequence &matches) {
        return matchedAtoms(chooseMatches(
            mol, core, toMatches(matches),
            [](const RDMol &mol, const RDMol &core,
               const std::vector<MatchVectType> &matches) -> MatchVectType {
              return getMostSubstitutedCoreMatch(mol, core, matches);
            }));
      },
      "mol"_a, "core"_a, "matches"_a,
      "Returns the match, of those that GetSubstructMatches returns, with the "
      "most heavy atoms at the core's terminal dummy atoms, as v1's "
      "GetMostSubstitutedCoreMatch does.\n\n"
      "The molecule needs explicit hydrogens for the dummy atoms to match.");
  m.def(
      "SortMatchesByDegreeOfCoreSubstitution",
      [](MolHolder &mol, MolHolder &core, const nb::sequence &matches) {
        nb::list res;
        for (const auto &match :
             chooseMatches(mol, core, toMatches(matches),
                           [](const RDMol &mol, const RDMol &core,
                              const std::vector<MatchVectType> &matches) {
                             return sortMatchesByDegreeOfCoreSubstitution(
                                 mol, core, matches);
                           })) {
          res.append(matchedAtoms(match));
        }
        return nb::tuple(res);
      },
      "mol"_a, "core"_a, "matches"_a,
      "Returns the matches sorted so that those with the most heavy atoms at "
      "the core's terminal dummy atoms come first, as v1's "
      "SortMatchesByDegreeOfCoreSubstitution does.");
  m.def(
      "MurckoDecompose",
      [](MolHolder &holder) {
        return newHolder(readMol(
            holder, [](const RDMol &mol) { return MurckoDecompose(mol); }));
      },
      "mol"_a, nb::rv_policy::take_ownership,
      "Returns the molecule's Murcko scaffold: its rings and the atoms that "
      "link them.");
  m.def(
      "FragmentOnBRICSBonds",
      [](MolHolder &holder) {
        return newHolder(readMol(holder, [](const RDMol &mol) {
          return MolFragmenter::fragmentOnBRICSBonds(mol);
        }));
      },
      "mol"_a, nb::rv_policy::take_ownership,
      "Returns a copy of the molecule with its BRICS bonds broken.");
  m.def("FragmentOnBonds", &breakBonds, "mol"_a, "bondIndices"_a,
        "addDummies"_a = true, "dummyLabels"_a = nb::none(),
        "bondTypes"_a = nb::none(), "cutsPerAtom"_a = nb::none(),
        nb::rv_policy::take_ownership,
        "Returns a copy of the molecule with the bonds broken, as v1's "
        "FragmentOnBonds does.\n\n"
        "addDummies says whether to put a dummy atom at each end. Its isotope "
        "is the index of the atom it stands for, unless dummyLabels has a pair "
        "for each bond: the label of the dummy that stands for the bond's "
        "first atom, and that for its second. bondTypes has the type of each "
        "bond's new bonds, by default its own type. cutsPerAtom can be a list "
        "with an entry for each atom, to fill with the number of its bonds "
        "that were broken.");
  m.def("FragmentOnSomeBonds", &breakSomeBonds, "mol"_a, "bondIndices"_a,
        "numToBreak"_a = 1, "addDummies"_a = true, "dummyLabels"_a = nb::none(),
        "bondTypes"_a = nb::none(), "returnCutsPerAtom"_a = false,
        "Returns a tuple of copies of the molecule, one for each way to choose "
        "numToBreak of the bonds, with those broken as FragmentOnBonds breaks "
        "them. With returnCutsPerAtom, returns a tuple of that and, for each "
        "copy, a tuple of the number of each atom's bonds that were broken.");
}

//! Binds functions that split, renumber, and combine molecules.
void defineFragments(nb::module_ &m) {
  m.def("GetMolFrags", &getMolFrags, "mol"_a, "asMols"_a = false,
        "sanitizeFrags"_a = true, "frags"_a = nb::none(),
        "fragsMolAtomMapping"_a = nb::none(),
        "Returns a tuple of the molecule's disconnected fragments, as v1's "
        "GetMolFrags does: each a tuple of atom indices, or with asMols a new "
        "molecule, sanitized unless sanitizeFrags is false.\n\n"
        "With asMols, frags and fragsMolAtomMapping can be empty lists to "
        "fill: frags with the index of each atom's fragment, and "
        "fragsMolAtomMapping with a tuple of each fragment's atom indices. "
        "Every fragment has the molecule's properties.");
  m.def("RenumberAtoms", &renumberAtoms, "mol"_a, "newOrder"_a,
        nb::rv_policy::take_ownership,
        "Returns a copy of the molecule with its atoms in another order, as "
        "v1's RenumberAtoms does.\n\n"
        "newOrder holds the current index of the atom to go at each new index: "
        "with [3, 2, 0, 1], atom 3 becomes atom 0. The copy keeps the "
        "molecule's substance groups and its properties, except computed "
        "ones.");
  m.def("CombineMols", &combineMolecules, "mol1"_a, "mol2"_a,
        "offset"_a = nb::none(), nb::rv_policy::take_ownership,
        "Returns a new molecule with the atoms of mol1 and then those of mol2, "
        "as v1's CombineMols does. offset, a Point3D, is added to the "
        "positions of mol2's atoms.");
}

}  // namespace
}  // namespace RDKit::python

NB_MODULE(rdmolops, m) {
  m.doc() = "RDKit v2's molecule operations, with v1's Python names.";
  // registers v2's Mol
  nb::module_::import_("rdkit.V2.Chem.rdchem");
  RDKit::python::addV1Types(
      m, "rdkit.Chem.rdmolops",
      {"AddHsParameters", "AdjustQueryParameters", "AdjustQueryWhichFlags",
       "AromaticityModel", "Bridgehead", "RemoveHsParameters", "SanitizeFlags",
       "SymmetrizeSSSRAlgorithm"});
  RDKit::python::defineSanitization(m);
  RDKit::python::defineRings(m);
  RDKit::python::defineHydrogens(m);
  RDKit::python::defineStereo(m);
  RDKit::python::defineStereoGroupFunctions(m);
  RDKit::python::defineGenericGroups(m);
  RDKit::python::defineQueryAdjustments(m);
  RDKit::python::defineMatrices(m);
  RDKit::python::defineMoleculeQueries(m);
  RDKit::python::defineFragments(m);
  RDKit::python::defineTransformations(m);
}
