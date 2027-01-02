//
//  Copyright (c) 2007-2026, Novartis Institutes for BioMedical Research Inc.
//  and other RDKit contributors
//
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of Novartis Institutes for BioMedical Research Inc.
//       nor the names of its contributors may be used to endorse or promote
//       products derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//

#include <GraphMol/QueryOps.h>
#include <GraphMol/ChemReactions/Reaction.h>
#include <GraphMol/ChemReactions/ReactionParser.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileParserUtils.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConversion.h>
#include <sstream>
#include <RDGeneral/StreamOps.h>
#include <RDGeneral/FileParseException.h>

#include <fstream>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/lexical_cast.hpp>
#include <boost/algorithm/string/trim.hpp>
#include <boost/tokenizer.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include "ReactionUtils.h"

namespace RDKit {

using namespace v2::FileParsers;

namespace {
//! Reads a template's mol block.
void readTemplate(std::istream &inStream, unsigned int &line,
                  const MolFileParserParams &params, ROMOL_SPTR &res) {
  res = ROMOL_SPTR(MolFromMolDataStream(inStream, line, params).release());
}
void readTemplate(std::istream &inStream, unsigned int &line,
                  const MolFileParserParams &params,
                  std::shared_ptr<RDMol> &res) {
  res = RDMolFromMolDataStream(inStream, line, params);
}

//! Does to a template what follows reading its CTAB.
void finishTemplate(std::unique_ptr<RWMol> mol, bool chiralityPossible,
                    const MolFileParserParams &params, ROMOL_SPTR &res) {
  FileParserUtils::finishMolProcessing(mol.get(), chiralityPossible, params);
  res = ROMOL_SPTR(mol.release());
}
void finishTemplate(std::unique_ptr<RWMol> mol, bool chiralityPossible,
                    const MolFileParserParams &params,
                    std::shared_ptr<RDMol> &res) {
  v2::FileParsers::detail::prepareForRDMol(*mol, params);
  res = std::make_shared<RDMol>(toRDMol(*mol));
  v2::FileParsers::detail::finishParsedMol(*res, chiralityPossible, params);
}

void replaceAtomWithQueryAtom(Shared::MolHandle<ROMol> mol,
                              Shared::AtomHandle<ROMol> atom) {
  QueryOps::replaceAtomWithQueryAtom(static_cast<RWMol *>(&mol.mol()),
                                     atom.descriptor());
}
void replaceAtomWithQueryAtom(Shared::MolHandle<RDMol> mol,
                              Shared::AtomHandle<RDMol> atom) {
  QueryOps::replaceAtomWithQueryAtom(mol.mol(), atom->getIdx());
}

void updateStereo(ChemicalReaction &rxn) { updateProductsStereochem(&rxn); }
void updateStereo(RDMolReaction &rxn) { updateProductsStereochem(rxn); }

//! The type of the pointers that a reaction holds its templates by.
template <class Reaction>
using TemplatePtr =
    std::remove_cvref_t<decltype(std::declval<Reaction>().getReactants()[0])>;

template <class Reaction>
void ParseV2000RxnBlock(std::istream &inStream, unsigned int &line,
                        const MolFileParserParams &params,
                        std::unique_ptr<Reaction> &rxn) {
  std::string tempStr;
  // FIX: parse name and comment fields
  line++;
  tempStr = getLine(inStream);
  line++;
  tempStr = getLine(inStream);
  line++;
  tempStr = getLine(inStream);
  line++;
  tempStr = getLine(inStream);
  if (inStream.eof()) {
    throw ChemicalReactionParserException("premature EOF hit.");
  }

  unsigned int nReacts = 0, nProds = 0, nAgents = 0;
  unsigned int spos = 0;
  if (tempStr.size() < 6) {
    throw ChemicalReactionParserException("rxn counts line is too short");
  }
  rxn = std::make_unique<Reaction>();
  try {
    nReacts =
        FileParserUtils::stripSpacesAndCast<unsigned int>(tempStr.substr(0, 3));
    spos = 3;
    nProds = FileParserUtils::stripSpacesAndCast<unsigned int>(
        tempStr.substr(spos, 3));
    spos = 6;
    ;
    if (tempStr.size() > 6) {
      std::string trimmed = boost::trim_copy(tempStr.substr(spos, 3));
      if (trimmed.size() > 0) {
        nAgents = FileParserUtils::stripSpacesAndCast<unsigned int>(
            tempStr.substr(spos, 3));
        spos = 9;
      }
    }
  } catch (boost::bad_lexical_cast &) {
    std::ostringstream errout;
    errout << "Cannot convert " << tempStr.substr(spos, 3) << " to int";
    throw ChemicalReactionParserException(errout.str());
  }

  for (unsigned int i = 0; i < nReacts; ++i) {
    line++;
    tempStr = getLine(inStream);
    if (inStream.eof()) {
      throw ChemicalReactionParserException("premature EOF hit.");
    }
    if (tempStr.substr(0, 4) != "$MOL") {
      throw ChemicalReactionParserException("$MOL header not found");
    }
    TemplatePtr<Reaction> react;
    try {
      readTemplate(inStream, line, params, react);
    } catch (FileParseException &e) {
      std::ostringstream errout;
      errout << "Cannot parse reactant " << i << ". The error was:\n\t"
             << e.what();
      throw ChemicalReactionParserException(errout.str());
    }
    if (!react) {
      throw ChemicalReactionParserException("Null reactant in reaction file.");
    }
    rxn->addReactantTemplate(std::move(react));
  }
  for (unsigned int i = 0; i < nProds; ++i) {
    line++;
    tempStr = getLine(inStream);
    if (inStream.eof()) {
      throw ChemicalReactionParserException("premature EOF hit.");
    }
    if (tempStr.substr(0, 4) != "$MOL") {
      throw ChemicalReactionParserException("$MOL header not found");
    }
    TemplatePtr<Reaction> prod;
    try {
      readTemplate(inStream, line, params, prod);
    } catch (FileParseException &e) {
      std::ostringstream errout;
      errout << "Cannot parse product " << i << ". The error was:\n\t"
             << e.what();
      throw ChemicalReactionParserException(errout.str());
    }
    if (!prod) {
      throw ChemicalReactionParserException("Null product in reaction file.");
    }
    rxn->addProductTemplate(std::move(prod));
  }

  for (unsigned int i = 0; i < nAgents; ++i) {
    line++;
    tempStr = getLine(inStream);
    if (inStream.eof()) {
      throw ChemicalReactionParserException("premature EOF hit.");
    }
    if (tempStr.substr(0, 4) != "$MOL") {
      throw ChemicalReactionParserException("$MOL header not found");
    }
    // we don't sanitize or remove Hs from agents
    MolFileParserParams agentParams;
    agentParams.sanitize = false;
    agentParams.removeHs = false;
    agentParams.strictParsing = params.strictParsing;
    TemplatePtr<Reaction> agent;
    try {
      readTemplate(inStream, line, agentParams, agent);
    } catch (FileParseException &e) {
      std::ostringstream errout;
      errout << "Cannot parse agent " << i << ". The error was:\n\t"
             << e.what();
      throw ChemicalReactionParserException(errout.str());
    }
    rxn->addAgentTemplate(std::move(agent));
  }
}

template <class Reaction>
void ParseV3000RxnBlock(std::istream &inStream, unsigned int &line,
                        const MolFileParserParams &params,
                        std::unique_ptr<Reaction> &rxn) {
  std::string tempStr;

  // skip the header block:
  line++;
  tempStr = getLine(inStream);
  line++;
  tempStr = getLine(inStream);
  line++;
  tempStr = getLine(inStream);
  line++;

  tempStr = FileParserUtils::getV3000Line(&inStream, line);
  boost::to_upper(tempStr);
  tempStr = boost::trim_copy(tempStr);
  std::vector<std::string> tokens;
  boost::split(tokens, tempStr, boost::is_any_of(" \t"),
               boost::token_compress_on);
  if (tokens.size() < 3 || tokens[0] != "COUNTS") {
    throw ChemicalReactionParserException("bad counts line");
  }
  auto nReacts = FileParserUtils::stripSpacesAndCast<unsigned int>(tokens[1]);
  auto nProds = FileParserUtils::stripSpacesAndCast<unsigned int>(tokens[2]);
  unsigned int nAgents = 0;
  if (tokens.size() > 3) {
    nAgents = FileParserUtils::stripSpacesAndCast<unsigned int>(tokens[3]);
  }

  tempStr = FileParserUtils::getV3000Line(&inStream, line);
  boost::to_upper(tempStr);
  if (tempStr.length() < 14 || tempStr.substr(0, 14) != "BEGIN REACTANT") {
    throw FileParseException("BEGIN REACTANT line not found");
  }
  rxn = std::make_unique<Reaction>();
  const bool expectMEND = false;
  for (unsigned int i = 0; i < nReacts; ++i) {
    TemplatePtr<Reaction> react;
    unsigned int natoms, nbonds;
    bool chiralityPossible = false;
    Conformer *conf = nullptr;
    auto mol = std::make_unique<RWMol>();
    try {
      FileParserUtils::ParseV3000CTAB(&inStream, line, mol.get(), conf,
                                      chiralityPossible, natoms, nbonds,
                                      params.strictParsing, expectMEND);
      finishTemplate(std::move(mol), chiralityPossible, params, react);
    } catch (FileParseException &e) {
      std::ostringstream errout;
      errout << "Cannot parse reactant " << i << ". The error was:\n\t"
             << e.what();
      throw ChemicalReactionParserException(errout.str());
    }
    if (!react) {
      throw ChemicalReactionParserException("Null reactant in reaction file.");
    }
    rxn->addReactantTemplate(std::move(react));
  }
  tempStr = FileParserUtils::getV3000Line(&inStream, line);
  boost::to_upper(tempStr);
  if (tempStr.length() < 12 || tempStr.substr(0, 12) != "END REACTANT") {
    throw FileParseException("END REACTANT line not found");
  }
  tempStr = FileParserUtils::getV3000Line(&inStream, line);
  boost::to_upper(tempStr);
  if (tempStr.length() < 13 || tempStr.substr(0, 13) != "BEGIN PRODUCT") {
    throw FileParseException("BEGIN PRODUCT line not found");
  }
  for (unsigned int i = 0; i < nProds; ++i) {
    TemplatePtr<Reaction> prod;
    unsigned int natoms, nbonds;
    bool chiralityPossible = false;
    Conformer *conf = nullptr;
    auto mol = std::make_unique<RWMol>();
    try {
      FileParserUtils::ParseV3000CTAB(&inStream, line, mol.get(), conf,
                                      chiralityPossible, natoms, nbonds,
                                      params.strictParsing, expectMEND);
      finishTemplate(std::move(mol), chiralityPossible, params, prod);
    } catch (FileParseException &e) {
      std::ostringstream errout;
      errout << "Cannot parse product " << i << ". The error was:\n\t"
             << e.what();
      throw ChemicalReactionParserException(errout.str());
    }
    if (!prod) {
      throw ChemicalReactionParserException("Null product in reaction file.");
    }
    rxn->addProductTemplate(std::move(prod));
  }
  tempStr = FileParserUtils::getV3000Line(&inStream, line);
  boost::to_upper(tempStr);
  if (tempStr.length() < 11 || tempStr.substr(0, 11) != "END PRODUCT") {
    throw FileParseException("END PRODUCT line not found");
  }

  if (nAgents) {
    tempStr = FileParserUtils::getV3000Line(&inStream, line);
    boost::to_upper(tempStr);
    if (tempStr.length() < 11 || tempStr.substr(0, 11) != "BEGIN AGENT") {
      throw FileParseException("BEGIN AGENT line not found");
    }
  }
  for (unsigned int i = 0; i < nAgents; ++i) {
    TemplatePtr<Reaction> agent;
    unsigned int natoms, nbonds;
    bool chiralityPossible = false;
    Conformer *conf = nullptr;
    auto mol = std::make_unique<RWMol>();
    try {
      FileParserUtils::ParseV3000CTAB(&inStream, line, mol.get(), conf,
                                      chiralityPossible, natoms, nbonds, true,
                                      false);
      finishTemplate(std::move(mol), chiralityPossible, params, agent);

    } catch (FileParseException &e) {
      std::ostringstream errout;
      errout << "Cannot parse agent " << i << ". The error was:\n\t"
             << e.what();
      throw ChemicalReactionParserException(errout.str());
    }
    rxn->addAgentTemplate(std::move(agent));
  }
  if (nAgents) {
    tempStr = FileParserUtils::getV3000Line(&inStream, line);
    boost::to_upper(tempStr);
    if (tempStr.length() < 9 || tempStr.substr(0, 9) != "END AGENT") {
      throw FileParseException("END AGENT line not found");
    }
  }
}

//! Gives every atom of the templates a query.
template <class Templates>
void convertAtomsToQueries(const Templates &templates) {
  for (const auto &templ : templates) {
    const Shared::MolHandle mol(*templ);
    for (const auto atom : mol.atoms()) {
      replaceAtomWithQueryAtom(mol, atom);
    }
  }
}

//! The body of ReactionFromRxnDataStream.
template <class Reaction>
std::unique_ptr<Reaction> readReaction(std::istream &inStream,
                                       unsigned int &line,
                                       const MolFileParserParams &params) {
  std::string tempStr;

  // header line
  line++;
  tempStr = getLine(inStream);
  if (inStream.eof()) {
    throw ChemicalReactionParserException("premature EOF hit.");
  }
  if (tempStr.substr(0, 4) != "$RXN") {
    throw ChemicalReactionParserException("$RXN header not found");
  }
  int version = 2000;
  if (tempStr.size() >= 10 && tempStr.substr(5, 5) == "V3000") {
    version = 3000;
  }

  std::unique_ptr<Reaction> res;
  try {
    if (version == 2000) {
      ParseV2000RxnBlock(inStream, line, params, res);
    } else {
      ParseV3000RxnBlock(inStream, line, params, res);
    }
  } catch (ChemicalReactionParserException &e) {
    // catch our exceptions and throw them back after cleanup
    res.reset();
    throw e;
  }
  // convert atoms to queries:
  convertAtomsToQueries(res->getReactants());
  convertAtomsToQueries(res->getProducts());
  updateStereo(*res);

  // RXN-based reactions do not have implicit properties
  res->setImplicitPropertiesFlag(false);
  return res;
}

//! The body of ReactionFromRxnBlock.
template <class Reaction>
std::unique_ptr<Reaction> readRxnBlock(const std::string &rxnBlock,
                                       const MolFileParserParams &params) {
  std::istringstream inStream(rxnBlock);
  unsigned int line = 0;
  return readReaction<Reaction>(inStream, line, params);
}

//! The body of ReactionFromRxnFile.
template <class Reaction>
std::unique_ptr<Reaction> readRxnFile(const std::string &fName,
                                      const MolFileParserParams &params) {
  std::ifstream inStream(fName.c_str());
  if (!inStream || inStream.eof()) {
    return nullptr;
  }
  unsigned int line = 0;
  return readReaction<Reaction>(inStream, line, params);
}
}  // namespace

std::unique_ptr<RDMolReaction> RDMolReactionFromRxnBlock(
    const std::string &rxnBlock, const MolFileParserParams &params) {
  return readRxnBlock<RDMolReaction>(rxnBlock, params);
}
std::unique_ptr<RDMolReaction> RDMolReactionFromRxnFile(
    const std::string &fileName, const MolFileParserParams &params) {
  return readRxnFile<RDMolReaction>(fileName, params);
}

namespace v2 {
namespace ReactionParser {

//! Parse a text stream in MDL rxn format into a ChemicalReaction
std::unique_ptr<ChemicalReaction> ReactionFromRxnDataStream(
    std::istream &inStream, unsigned int &line,
    const MolFileParserParams &params) {
  return readReaction<ChemicalReaction>(inStream, line, params);
}

std::unique_ptr<ChemicalReaction> ReactionFromRxnBlock(
    const std::string &rxnBlock, const MolFileParserParams &params) {
  return readRxnBlock<ChemicalReaction>(rxnBlock, params);
}

std::unique_ptr<ChemicalReaction> ReactionFromRxnFile(
    const std::string &fName, const MolFileParserParams &params) {
  return readRxnFile<ChemicalReaction>(fName, params);
}
}  // namespace ReactionParser
}  // namespace v2
}  // namespace RDKit
