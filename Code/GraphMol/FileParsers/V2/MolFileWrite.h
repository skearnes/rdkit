//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file FileParsers/V2/MolFileWrite.h
//! The overloads of FileWriters.h's functions that take v2's molecule, by
//! their v2 names, and overloads that take v1's free arguments.
#include <RDGeneral/export.h>
#ifndef RD_FILEPARSERS_V2_MOLFILEWRITE_H
#define RD_FILEPARSERS_V2_MOLFILEWRITE_H

#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/V2/RDMol.h>

#include <string>

namespace RDKit::v2 {

using RDKit::MolToMolBlock;
using RDKit::MolToMolFile;
using RDKit::MolToV2KMolBlock;

//! Takes v1's free arguments, the MolWriterParams fields they set.
inline std::string MolToMolBlock(const RDMol &mol, bool includeStereo = true,
                                 int confId = -1, bool kekulize = true,
                                 bool forceV3000 = false) {
  return MolToMolBlock(
      mol, MolWriterParams{includeStereo, kekulize, forceV3000}, confId);
}

//! Returns the molecule's V3000 mol block, as v1's MolToV3KMolBlock: as
//! MolToMolBlock does with \c params.forceV3000 set.
inline std::string MolToV3KMolBlock(const RDMol &mol,
                                    const MolWriterParams &params,
                                    int confId = -1) {
  MolWriterParams v3KParams{params};
  v3KParams.forceV3000 = true;
  return MolToMolBlock(mol, v3KParams, confId);
}

//! \overload
//! Takes v1's free arguments, the MolWriterParams fields they set.
inline std::string MolToV3KMolBlock(const RDMol &mol, bool includeStereo = true,
                                    int confId = -1, bool kekulize = true) {
  return MolToV3KMolBlock(mol, MolWriterParams{includeStereo, kekulize, true},
                          confId);
}

//! Takes v1's free arguments, the MolWriterParams fields they set.
inline void MolToMolFile(const RDMol &mol, const std::string &fName,
                         bool includeStereo = true, int confId = -1,
                         bool kekulize = true, bool forceV3000 = false) {
  MolToMolFile(mol, fName, MolWriterParams{includeStereo, kekulize, forceV3000},
               confId);
}

//! Writes the molecule's V3000 mol block to the file \c fName, as v1's
//! MolToV3KMolFile: as MolToMolFile does with \c params.forceV3000 set.
inline void MolToV3KMolFile(const RDMol &mol, const std::string &fName,
                            const MolWriterParams &params, int confId = -1) {
  MolWriterParams v3KParams{params};
  v3KParams.forceV3000 = true;
  MolToMolFile(mol, fName, v3KParams, confId);
}

//! \overload
//! Takes v1's free arguments, the MolWriterParams fields they set.
inline void MolToV3KMolFile(const RDMol &mol, const std::string &fName,
                            bool includeStereo = true, int confId = -1,
                            bool kekulize = true) {
  MolToV3KMolFile(mol, fName, MolWriterParams{includeStereo, kekulize, true},
                  confId);
}

}  // namespace RDKit::v2
#endif
