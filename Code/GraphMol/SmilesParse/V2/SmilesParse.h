//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file SmilesParse/V2/SmilesParse.h
//! Parsing SMILES and SMARTS into v2's molecule.
#include <RDGeneral/export.h>
#ifndef RD_SMILESPARSE_V2_SMILESPARSE_H
#define RD_SMILESPARSE_V2_SMILESPARSE_H

#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/V2/RDMol.h>

#include <memory>
#include <string>

namespace RDKit::v2::SmilesParse {

//! Parses a SMILES into an RDMol, with MolFromSmiles and then toRDMol.
/*!
  Parses as v1's MolFromSmiles does, but perceives stereo with v2's
  assignStereochemistry, which has no legacy mode.

  Returns null for a SMILES syntax error. A CXSMILES error or a failed
  sanitization throws as it does for MolFromSmiles.

  \throws ValueErrorException if toRDMol does.
*/
RDKIT_SMILESPARSEV2_EXPORT std::unique_ptr<RDMol> RDMolFromSmiles(
    const std::string &smi,
    const SmilesParserParams &params = SmilesParserParams());

//! Parses a SMARTS into an RDMol, with MolFromSmarts and then toRDMol.
/*!
  Returns null for a SMARTS syntax error. A CXSMARTS error throws as it does for
  MolFromSmarts.
*/
RDKIT_SMILESPARSEV2_EXPORT std::unique_ptr<RDMol> RDMolFromSmarts(
    const std::string &sma,
    const SmartsParserParams &params = SmartsParserParams());

namespace detail {
//! Converts a molecule from v1's MolFromSmilesWithoutStereoPerception,
//! parsed with \c params, and perceives its stereo as RDMolFromSmiles does.
RDKIT_SMILESPARSEV2_EXPORT RDMol
rdmolFromParsedSmiles(const RWMol &mol, const SmilesParserParams &params);
}  // namespace detail

}  // namespace RDKit::v2::SmilesParse
#endif
