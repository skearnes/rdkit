//
//  Copyright (C) 2004-2024 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#ifndef RD_SMARTSWRITE_H_012020
#define RD_SMARTSWRITE_H_012020

#include <string>
#include <vector>
#include "SmilesWrite.h"

namespace RDKit {
class Atom;
class Bond;
class RDMol;
class ROMol;

namespace SmartsWrite {
//! returns the SMARTS for an Atom
RDKIT_SMILESPARSE_EXPORT std::string GetAtomSmarts(
    const Atom *qatom, const SmilesWriteParams &params);

//! returns the SMARTS for an Atom
inline std::string GetAtomSmarts(const Atom *qatom) {
  SmilesWriteParams params;
  return GetAtomSmarts(qatom, params);
};
//! \overload
RDKIT_SMILESPARSE_EXPORT std::string GetAtomSmarts(
    const RDMol &mol, unsigned int atomIdx,
    const SmilesWriteParams &params = {});

//! returns the SMARTS for a Bond
RDKIT_SMILESPARSE_EXPORT std::string GetBondSmarts(
    const Bond *qbond, const SmilesWriteParams &params, int atomToLeftIdx = -1);
//! returns the SMARTS for a Bond
inline std::string GetBondSmarts(const Bond *qbond, int atomToLeftIdx = -1) {
  SmilesWriteParams params;
  params.doIsomericSmiles = false;
  return GetBondSmarts(qbond, params, atomToLeftIdx);
};
//! \overload
RDKIT_SMILESPARSE_EXPORT std::string GetBondSmarts(
    const RDMol &mol, unsigned int bondIdx, const SmilesWriteParams &params,
    int atomToLeftIdx = -1);
}  // namespace SmartsWrite
RDKIT_SMILESPARSE_EXPORT std::string MolToSmarts(
    const ROMol &mol, const SmilesWriteParams &params);

//! returns the SMARTS for a molecule
inline std::string MolToSmarts(const ROMol &mol, bool doIsomericSmarts = true,
                               int rootedAtAtom = -1) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  params.rootedAtAtom = rootedAtAtom;
  return MolToSmarts(mol, params);
};

RDKIT_SMILESPARSE_EXPORT std::string MolFragmentToSmarts(
    const ROMol &mol, const SmilesWriteParams &params,
    const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr);

//! returns the CXSMARTS for a molecule
RDKIT_SMILESPARSE_EXPORT std::string MolToCXSmarts(
    const ROMol &mol, const SmilesWriteParams &params);

RDKIT_SMILESPARSE_EXPORT std::string MolFragmentToCXSmarts(
    const ROMol &mol, const SmilesWriteParams &params,
    const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr);

inline std::string MolFragmentToSmarts(
    const ROMol &mol, const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    bool doIsomericSmarts = true) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  return MolFragmentToSmarts(mol, params, atomsToUse, bondsToUse);
}

//! returns the CXSMARTS for a molecule
inline std::string MolToCXSmarts(const ROMol &mol,
                                 bool doIsomericSmarts = true) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  return MolToCXSmarts(mol, params);
}

inline std::string MolFragmentToCXSmarts(
    const ROMol &mol, const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    bool doIsomericSmarts = true) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  return MolFragmentToCXSmarts(mol, params, atomsToUse, bondsToUse);
}

//! \name SMARTS for an RDMol
/*!
  The writers work on a copy, so the molecule is unchanged, and several threads
  may write one molecule at once. \c order, if not null, receives the order in
  which the atoms and bonds were written.
*/
//! @{
RDKIT_SMILESPARSE_EXPORT std::string MolToSmarts(
    const RDMol &mol, const SmilesWriteParams &params,
    SmilesOutputOrder *order = nullptr);
RDKIT_SMILESPARSE_EXPORT std::string MolFragmentToSmarts(
    const RDMol &mol, const SmilesWriteParams &params,
    const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    SmilesOutputOrder *order = nullptr);
RDKIT_SMILESPARSE_EXPORT std::string MolToCXSmarts(
    const RDMol &mol, const SmilesWriteParams &params,
    SmilesOutputOrder *order = nullptr);
RDKIT_SMILESPARSE_EXPORT std::string MolFragmentToCXSmarts(
    const RDMol &mol, const SmilesWriteParams &params,
    const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    SmilesOutputOrder *order = nullptr);

inline std::string MolToSmarts(const RDMol &mol, bool doIsomericSmarts = true,
                               int rootedAtAtom = -1) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  params.rootedAtAtom = rootedAtAtom;
  return MolToSmarts(mol, params);
}
inline std::string MolFragmentToSmarts(
    const RDMol &mol, const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    bool doIsomericSmarts = true) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  return MolFragmentToSmarts(mol, params, atomsToUse, bondsToUse);
}
inline std::string MolToCXSmarts(const RDMol &mol,
                                 bool doIsomericSmarts = true) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  return MolToCXSmarts(mol, params);
}
inline std::string MolFragmentToCXSmarts(
    const RDMol &mol, const std::vector<int> &atomsToUse,
    const std::vector<int> *bondsToUse = nullptr,
    bool doIsomericSmarts = true) {
  SmilesWriteParams params;
  params.doIsomericSmiles = doIsomericSmarts;
  return MolFragmentToCXSmarts(mol, params, atomsToUse, bondsToUse);
}
//! @}
};  // namespace RDKit

#endif
