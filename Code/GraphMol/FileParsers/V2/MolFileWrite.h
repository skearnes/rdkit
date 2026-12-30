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
//! Writing mol blocks from v2's molecule, with v1's mol block writer.
#include <RDGeneral/export.h>
#ifndef RD_FILEPARSERS_V2_MOLFILEWRITE_H
#define RD_FILEPARSERS_V2_MOLFILEWRITE_H

#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/V2/RDMol.h>

#include <string>

namespace RDKit::v2 {

//! Returns the molecule's mol block, as v1's MolToMolBlock.
/*!
  The writer works on a copy, so the molecule is unchanged, and several
  threads may write one molecule at once. The block is V3000 if
  \c params.forceV3000 is set or V2000 cannot hold the molecule, and V2000
  otherwise.

  \param confId the conformer whose coordinates are written; the first for a
  negative ID.

  \throws ValueErrorException if the molecule has query atoms or bonds, or if
  \c params.includeStereo is set and the molecule has no conformer: v1 computes
  2D coordinates for it, which v2 cannot.
  \throws ConformerException if there is no conformer with \c confId.
*/
RDKIT_FILEPARSERSV2_EXPORT std::string MolToMolBlock(
    const RDMol &mol, const MolWriterParams &params, int confId = -1);

//! \overload
//! Takes v1's free arguments, the MolWriterParams fields they set.
inline std::string MolToMolBlock(const RDMol &mol, bool includeStereo = true,
                                 int confId = -1, bool kekulize = true,
                                 bool forceV3000 = false) {
  return MolToMolBlock(
      mol, MolWriterParams{includeStereo, kekulize, forceV3000}, confId);
}

//! Returns the molecule's V2000 mol block, as v1's MolToV2KMolBlock.
/*!
  \throws ValueErrorException as MolToMolBlock does, and if the molecule has
  more than 999 atoms, bonds, or substance groups, an atom map number or
  isotope above 999, or coordinates outside V2000's range.
  \throws ConformerException if there is no conformer with \c confId.
*/
RDKIT_FILEPARSERSV2_EXPORT std::string MolToV2KMolBlock(
    const RDMol &mol, const MolWriterParams &params = {}, int confId = -1);

//! Returns the molecule's V3000 mol block, as v1's MolToV3KMolBlock: as
//! MolToMolBlock does with \c params.forceV3000 set.
RDKIT_FILEPARSERSV2_EXPORT std::string MolToV3KMolBlock(
    const RDMol &mol, const MolWriterParams &params, int confId = -1);

//! \overload
//! Takes v1's free arguments, the MolWriterParams fields they set.
inline std::string MolToV3KMolBlock(const RDMol &mol, bool includeStereo = true,
                                    int confId = -1, bool kekulize = true) {
  return MolToV3KMolBlock(mol, MolWriterParams{includeStereo, kekulize, true},
                          confId);
}

//! Writes the molecule's mol block to the file \c fName, as v1's
//! MolToMolFile.
/*!
  \throws BadFileException if the file cannot be opened, and as MolToMolBlock
  does. The block is written before the file is opened, so a molecule that
  cannot be written leaves no file, where v1 leaves an empty one.
*/
RDKIT_FILEPARSERSV2_EXPORT void MolToMolFile(const RDMol &mol,
                                             const std::string &fName,
                                             const MolWriterParams &params,
                                             int confId = -1);

//! \overload
//! Takes v1's free arguments, the MolWriterParams fields they set.
inline void MolToMolFile(const RDMol &mol, const std::string &fName,
                         bool includeStereo = true, int confId = -1,
                         bool kekulize = true, bool forceV3000 = false) {
  MolToMolFile(mol, fName, MolWriterParams{includeStereo, kekulize, forceV3000},
               confId);
}

//! Writes the molecule's V3000 mol block to the file \c fName, as v1's
//! MolToV3KMolFile: as MolToMolFile does with \c params.forceV3000 set.
RDKIT_FILEPARSERSV2_EXPORT void MolToV3KMolFile(const RDMol &mol,
                                                const std::string &fName,
                                                const MolWriterParams &params,
                                                int confId = -1);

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
