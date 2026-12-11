//
//  Copyright (C) 2003-2023 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//  23/12/2013:
//     V3000 mol block writer contributed by Jan Holst Jensen
//
#include "FileParsers.h"
#include "FileParserUtils.h"
#include <RDGeneral/Invariant.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/FileParsers/Shared/MolFileWrite.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDKitQueries.h>
#include <GraphMol/SubstanceGroup.h>
#include <RDGeneral/LocaleSwitcher.h>

#include <fstream>
#include <string>
#include <vector>

#include <boost/dynamic_bitset.hpp>
#include <RDGeneral/BadFileException.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/Depictor/RDDepictor.h>

#include <boost/algorithm/string.hpp>

namespace RDKit {

//*************************************
//
// Every effort has been made to adhere to MDL's standard
// for mol files
//
//*************************************

namespace {
int getQueryBondTopology(const Bond *bond) {
  PRECONDITION(bond, "no bond");
  PRECONDITION(bond->hasQuery(), "no query");
  int res = 0;
  Bond::QUERYBOND_QUERY *qry = bond->getQuery();
  // start by catching combined bond order + bond topology queries

  if (qry->getDescription() == "BondAnd" && !qry->getNegation() &&
      qry->endChildren() - qry->beginChildren() == 2) {
    auto child1 = qry->beginChildren();
    auto child2 = child1 + 1;
    if (((*child1)->getDescription() == "BondInRing") !=
        ((*child2)->getDescription() == "BondInRing")) {
      if ((*child1)->getDescription() != "BondInRing") {
        std::swap(child1, child2);
      }
      qry = child1->get();
    }
  }
  if (qry->getDescription() == "BondInRing") {
    if (qry->getNegation()) {
      res = 2;
    } else {
      res = 1;
    }
  }
  return res;
}

// returns 0 if there's a basic bond-order query
int getQueryBondSymbol(const Bond *bond) {
  PRECONDITION(bond, "no bond");
  PRECONDITION(bond->hasQuery(), "no query");
  int res = 8;

  Bond::QUERYBOND_QUERY *qry = bond->getQuery();
  if (qry->getDescription() == "BondOrder" || getQueryBondTopology(bond)) {
    // trap the simple bond-order query
    res = 0;
  } else {
    // start by catching combined bond order + bond topology queries
    if (qry->getDescription() == "BondAnd" && !qry->getNegation() &&
        qry->endChildren() - qry->beginChildren() == 2) {
      auto child1 = qry->beginChildren();
      auto child2 = child1 + 1;
      if ((*child2)->getDescription() == "BondInRing") {
        qry = child1->get();
      } else if ((*child1)->getDescription() == "BondInRing") {
        qry = child2->get();
      }
    }
    if (qry->getDescription() == "BondOr" && !qry->getNegation()) {
      if (qry->endChildren() - qry->beginChildren() == 2) {
        auto child1 = qry->beginChildren();
        auto child2 = child1 + 1;
        if ((*child1)->getDescription() == "BondOrder" &&
            !(*child1)->getNegation() &&
            (*child2)->getDescription() == "BondOrder" &&
            !(*child2)->getNegation()) {
          // ok, it's a bond query we have a chance of dealing with
          int t1 = static_cast<BOND_EQUALS_QUERY *>(child1->get())->getVal();
          int t2 = static_cast<BOND_EQUALS_QUERY *>(child2->get())->getVal();
          if (t1 > t2) {
            std::swap(t1, t2);
          }
          if (t1 == Bond::SINGLE && t2 == Bond::DOUBLE) {
            res = 5;
          } else if (t1 == Bond::SINGLE && t2 == Bond::AROMATIC) {
            res = 6;
          } else if (t1 == Bond::DOUBLE && t2 == Bond::AROMATIC) {
            res = 7;
          }
        }
      }
    } else if (qry->getDescription() == "SingleOrAromaticBond" &&
               !qry->getNegation()) {
      res = 6;
    } else if (qry->getDescription() == "SingleOrDoubleBond" &&
               !qry->getNegation()) {
      res = 5;
    } else if (qry->getDescription() == "DoubleOrAromaticBond" &&
               !qry->getNegation()) {
      res = 7;
    }
  }
  return res;
}

bool hasComplexQuery(const Atom *atom) {
  PRECONDITION(atom, "bad atom");
  bool res = false;
  if (atom->hasQuery()) {
    res = true;
    // counter examples:
    //  1) atomic number
    //  2) the smarts parser inserts AtomAnd queries
    //     for "C" or "c":
    //
    std::string descr = atom->getQuery()->getDescription();
    if (descr == "AtomAtomicNum" &&
        static_cast<ATOM_EQUALS_QUERY *>(atom->getQuery())->getVal() ==
            atom->getAtomicNum()) {
      res = false;
    } else if (descr == "AtomAnd") {
      if ((*atom->getQuery()->beginChildren())->getDescription() ==
          "AtomAtomicNum") {
        res = false;
      }
    }
  }
  return res;
}

void createSMARTSQSubstanceGroups(ROMol &mol) {
  auto isRedundantQuery = [](const auto query) {
    if (query->getDescription() == "AtomAnd" &&
        (query->endChildren() - query->beginChildren() == 2) &&
        (*query->beginChildren())->getDescription() == "AtomAtomicNum" &&
        !(*query->beginChildren())->getNegation() &&
        !(*(query->beginChildren() + 1))->getNegation() &&
        ((*(query->beginChildren() + 1))->getDescription() == "AtomIsotope" ||
         (*(query->beginChildren() + 1))->getDescription() ==
             "AtomFormalCharge")) {
      return true;
    }
    return false;
  };
  for (const auto atom : mol.atoms()) {
    if (atom->hasQuery()) {
      std::string sma;

      if (!atom->getPropIfPresent(common_properties::MRV_SMA, sma) &&
          !isAtomListQuery(atom) &&
          atom->getQuery()->getDescription() != "AtomNull" &&
          // we may want to re-think this next one.
          // including AtomType queries will result in an entry
          // for every atom that comes from SMARTS, and I don't think
          // we want that.
          !boost::starts_with(atom->getQuery()->getDescription(), "AtomType") &&
          !boost::starts_with(atom->getQuery()->getDescription(),
                              "AtomAtomicNum") &&
          !isRedundantQuery(atom->getQuery())) {
        sma = SmartsWrite::GetAtomSmarts(static_cast<const QueryAtom *>(atom));
      }
      if (!sma.empty()) {
        SubstanceGroup sg(&mol, "DAT");
        sg.setProp("QUERYTYPE", "SMARTSQ");
        sg.setProp("QUERYOP", "=");
        std::vector<std::string> dataFields{sma};
        sg.setProp("DATAFIELDS", dataFields);
        sg.addAtomWithIdx(atom->getIdx());
        addSubstanceGroup(mol, sg);
      }
    }
  }
}

//! The query policy of the shared mol block writer for v1's molecules.
struct MolFileQueries {
  using AtomRef = Shared::AtomHandle<const ROMol>;
  using BondRef = Shared::BondHandle<const ROMol>;

  static bool isAtomListQuery(AtomRef atom) {
    return RDKit::isAtomListQuery(atom.descriptor());
  }

  static bool hasComplexQuery(AtomRef atom) {
    return RDKit::hasComplexQuery(atom.descriptor());
  }

  static INT_VECT atomListValues(AtomRef atom) {
    INT_VECT vals;
    getAtomListQueryVals(atom.descriptor()->getQuery(), vals);
    return vals;
  }

  static bool atomListIsNegated(AtomRef atom) {
    return atom.descriptor()->getQuery()->getNegation();
  }

  static std::string atomSmarts(AtomRef atom) {
    return SmartsWrite::GetAtomSmarts(
        static_cast<const QueryAtom *>(atom.descriptor()));
  }

  static std::string genericSymbol(AtomRef atom) {
    if (!atom.hasQuery()) {
      return "";
    }
    const auto query = atom.descriptor()->getQuery();
    if (query->getTypeLabel() == "A" ||
        (query->getNegation() && query->getDescription() == "AtomAtomicNum" &&
         static_cast<ATOM_EQUALS_QUERY *>(query)->getVal() == 1)) {
      return "A";
    } else if (query->getTypeLabel() == "Q" ||
               (query->getNegation() && query->getDescription() == "AtomOr" &&
                query->endChildren() - query->beginChildren() == 2 &&
                (*query->beginChildren())->getDescription() ==
                    "AtomAtomicNum" &&
                static_cast<ATOM_EQUALS_QUERY *>(
                    (*query->beginChildren()).get())
                        ->getVal() == 6 &&
                (*++(query->beginChildren()))->getDescription() ==
                    "AtomAtomicNum" &&
                static_cast<ATOM_EQUALS_QUERY *>(
                    (*++(query->beginChildren())).get())
                        ->getVal() == 1)) {
      return "Q";
    } else if (query->getTypeLabel() == "X") {
      return "X";
    } else if (query->getTypeLabel() == "M") {
      return "M";
    } else if (query->getTypeLabel() == "AH") {
      return "AH";
    } else if (query->getTypeLabel() == "QH") {
      return "QH";
    } else if (query->getTypeLabel() == "XH") {
      return "XH";
    } else if (query->getTypeLabel() == "MH") {
      return "MH";
    }
    return "";
  }

  static int bondSymbol(BondRef bond) {
    return bond.descriptor()->hasQuery() ? getQueryBondSymbol(bond.descriptor())
                                         : 0;
  }

  static int bondTopology(BondRef bond) {
    return bond.descriptor()->hasQuery()
               ? getQueryBondTopology(bond.descriptor())
               : 0;
  }

  static void addQuerySubstanceGroups(ROMol &mol) {
    createSMARTSQSubstanceGroups(mol);
  }
};

using Shared::MolFileWriting::MolFileFormat;
}  // namespace

namespace FileParserUtils {
void moveAdditionalPropertiesToSGroups(RWMol &mol) {
  Shared::MolFileWriting::moveAdditionalPropertiesToSGroups<MolFileQueries,
                                                            ROMol>(mol);
}

std::string getV3000CTAB(const ROMol &tmol,
                         const boost::dynamic_bitset<> &wasAromatic, int confId,
                         unsigned int precision) {
  // TODO(skearnes/rdkit#104): picking the bonds to wedge edits the molecule.
  return Shared::MolFileWriting::getV3000CTAB<MolFileQueries>(
      const_cast<ROMol &>(tmol), wasAromatic, confId, precision);
}
}  // namespace FileParserUtils

void prepareMol(RWMol &trwmol, const MolWriterParams &params,
                boost::dynamic_bitset<> &aromaticBonds) {
  Shared::MolFileWriting::kekulizeForMolFile<ROMol>(trwmol, params.kekulize,
                                                    aromaticBonds);

  if (params.includeStereo && !trwmol.getNumConformers()) {
    // generate coordinates so that the stereo we generate makes sense
    RDDepict::compute2DCoords(trwmol);
  }
  FileParserUtils::moveAdditionalPropertiesToSGroups(trwmol);
}

std::string MolToMolBlock(const ROMol &mol, const MolWriterParams &params,
                          int confId) {
  RDKit::Utils::LocaleSwitcher switcher;
  RWMol trwmol(mol);
  boost::dynamic_bitset<> aromaticBonds(trwmol.getNumBonds());
  prepareMol(trwmol, params, aromaticBonds);
  MolFileFormat whichFormat =
      params.forceV3000 ? MolFileFormat::V3000 : MolFileFormat::unspecified;
  return Shared::MolFileWriting::outputMolToMolBlock<MolFileQueries, ROMol>(
      trwmol, confId, whichFormat, params.precision, aromaticBonds);
}

std::string MolToV2KMolBlock(const ROMol &mol, const MolWriterParams &params,
                             int confId) {
  RDKit::Utils::LocaleSwitcher switcher;
  RWMol trwmol(mol);
  boost::dynamic_bitset<> aromaticBonds(trwmol.getNumBonds());
  prepareMol(trwmol, params, aromaticBonds);
  return Shared::MolFileWriting::outputMolToMolBlock<MolFileQueries, ROMol>(
      trwmol, confId, MolFileFormat::V2000, params.precision, aromaticBonds);
}

//------------------------------------------------
//
//  Dump a molecule to a file
//
//------------------------------------------------
void MolToMolFile(const ROMol &mol, const std::string &fName,
                  const MolWriterParams &params, int confId) {
  auto *outStream = new std::ofstream(fName.c_str());
  if (!(*outStream) || outStream->bad()) {
    delete outStream;
    std::ostringstream errout;
    errout << "Bad output file " << fName;
    throw BadFileException(errout.str());
  }
  std::string outString = MolToMolBlock(mol, params, confId);
  *outStream << outString;
  delete outStream;
}
}  // namespace RDKit
