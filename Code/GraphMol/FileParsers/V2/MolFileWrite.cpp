//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/FileParsers/V2/MolFileWrite.h>

#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/FileParsers/Shared/MolFileWrite.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/LocaleSwitcher.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <cstdint>
#include <fstream>
#include <string>

namespace RDKit::v2 {
namespace {
using Shared::MolFileWriting::MolFileFormat;

//! The query policy of the shared mol block writer for v2's molecules. The
//! writers reject a molecule with query atoms or bonds, so every atom and
//! bond it reads has none.
struct MolFileQueries {
  template <class AtomRef>
  static bool isAtomListQuery(AtomRef) {
    return false;
  }
  template <class AtomRef>
  static bool hasComplexQuery(AtomRef) {
    return false;
  }
  template <class AtomRef>
  static INT_VECT atomListValues(AtomRef) {
    return {};
  }
  template <class AtomRef>
  static bool atomListIsNegated(AtomRef) {
    return false;
  }
  template <class AtomRef>
  static std::string atomSmarts(AtomRef) {
    return "";
  }
  template <class AtomRef>
  static std::string genericSymbol(AtomRef) {
    return "";
  }
  template <class BondRef>
  static int bondSymbol(BondRef) {
    return 0;
  }
  template <class BondRef>
  static int bondTopology(BondRef) {
    return 0;
  }
  static void addQuerySubstanceGroups(RDMol &) {}
};

void checkNoQueries(const RDMol &mol) {
  for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    if (mol.hasAtomQuery(atomIdx)) {
      throw ValueErrorException(
          "v2's mol block writer does not support query atoms");
    }
  }
  for (std::uint32_t bondIdx = 0; bondIdx < mol.getNumBonds(); ++bondIdx) {
    if (mol.hasBondQuery(bondIdx)) {
      throw ValueErrorException(
          "v2's mol block writer does not support query bonds");
    }
  }
}

//! Prepares a copy of the molecule as v1's prepareMol does, and returns its
//! mol block in \c whichFormat.
std::string writeMolBlock(const RDMol &mol, const MolWriterParams &params,
                          int confId, MolFileFormat whichFormat) {
  checkNoQueries(mol);
  if (params.includeStereo && !mol.getNumConformers()) {
    throw ValueErrorException(
        "v2's mol block writer cannot compute coordinates: the molecule needs "
        "a conformer, or includeStereo false");
  }
  Utils::LocaleSwitcher switcher;
  RDMol copy(mol);
  boost::dynamic_bitset<> aromaticBonds(copy.getNumBonds());
  Shared::MolFileWriting::kekulizeForMolFile(copy, params.kekulize,
                                             aromaticBonds);
  Shared::MolFileWriting::moveAdditionalPropertiesToSGroups<MolFileQueries>(
      copy);
  return Shared::MolFileWriting::outputMolToMolBlock<MolFileQueries>(
      copy, confId, whichFormat, params.precision, aromaticBonds);
}

void writeMolFile(const std::string &molBlock, const std::string &fName) {
  std::ofstream outStream(fName);
  if (!outStream || outStream.bad()) {
    throw BadFileException("Bad output file " + fName);
  }
  outStream << molBlock;
}
}  // namespace

std::string MolToMolBlock(const RDMol &mol, const MolWriterParams &params,
                          int confId) {
  return writeMolBlock(
      mol, params, confId,
      params.forceV3000 ? MolFileFormat::V3000 : MolFileFormat::unspecified);
}

std::string MolToV2KMolBlock(const RDMol &mol, const MolWriterParams &params,
                             int confId) {
  return writeMolBlock(mol, params, confId, MolFileFormat::V2000);
}

std::string MolToV3KMolBlock(const RDMol &mol, const MolWriterParams &params,
                             int confId) {
  return writeMolBlock(mol, params, confId, MolFileFormat::V3000);
}

void MolToMolFile(const RDMol &mol, const std::string &fName,
                  const MolWriterParams &params, int confId) {
  writeMolFile(MolToMolBlock(mol, params, confId), fName);
}

void MolToV3KMolFile(const RDMol &mol, const std::string &fName,
                     const MolWriterParams &params, int confId) {
  writeMolFile(MolToV3KMolBlock(mol, params, confId), fName);
}

}  // namespace RDKit::v2
