//
//  Copyright (c) 2010-2024, Novartis Institutes for BioMedical Research Inc.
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

#include <GraphMol/ChemReactions/Reaction.h>
#include <GraphMol/ChemReactions/ReactionParser.h>
#include <GraphMol/ChemReactions/ReactionUtils.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileParserUtils.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/FileParsers/MolFileStereochem.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>

#include <sstream>

namespace {

template <class Mol>
void setRXNRoleOfAllMoleculeAtoms(Mol &mol, int role) {
  for (const auto oAtom : RDKit::Shared::MolHandle(mol).atoms()) {
    oAtom->setProp(RDKit::common_properties::molRxnRole, role);
  }
}

// The order in which each template's atoms and bonds are written: an ROMol
// stores its own.
std::string molToText(const RDKit::ROMol &mol, bool toSmiles,
                      const RDKit::SmilesWriteParams &params,
                      std::vector<RDKit::SmilesOutputOrder> &) {
  return toSmiles ? MolToSmiles(mol, params) : MolToSmarts(mol, params);
}
std::string molToText(const RDKit::RDMol &mol, bool toSmiles,
                      const RDKit::SmilesWriteParams &params,
                      std::vector<RDKit::SmilesOutputOrder> &orders) {
  auto &order = orders.emplace_back();
  return toSmiles ? MolToSmiles(mol, params, &order)
                  : MolToSmarts(mol, params, &order);
}

template <class Mol>
std::string molToString(const Mol &mol, bool toSmiles,
                        const RDKit::SmilesWriteParams &params,
                        std::vector<RDKit::SmilesOutputOrder> &orders) {
  std::string res = molToText(mol, toSmiles, params, orders);
  std::vector<int> mapping;
  if (RDKit::MolOps::getMolFrags(mol, mapping) > 1) {
    res = "(" + res + ")";
  }
  return res;
}

template <class Templates>
std::string chemicalReactionTemplatesToString(
    const Templates &templates, bool toSmiles,
    const RDKit::SmilesWriteParams &params,
    std::vector<RDKit::SmilesOutputOrder> &orders) {
  std::string res = "";
  std::vector<std::string> vfragsmi;
  for (const auto &mol : templates) {
    vfragsmi.push_back(molToString(*mol, toSmiles, params, orders));
  }
  if (params.canonical) {
    std::sort(vfragsmi.begin(), vfragsmi.end());
  }
  for (unsigned i = 0; i < vfragsmi.size(); ++i) {
    res += vfragsmi[i];
    if (i < vfragsmi.size() - 1) {
      res += ".";
    }
  }
  return res;
}

std::string getCXExtensions(const RDKit::ChemicalReaction &rxn,
                            const std::vector<RDKit::SmilesOutputOrder> &,
                            std::uint32_t flags) {
  std::vector<RDKit::ROMol *> mols;
  for (const auto &templates :
       {rxn.getReactants(), rxn.getAgents(), rxn.getProducts()}) {
    for (const auto &mol : templates) {
      mols.push_back(mol.get());
    }
  }
  return RDKit::SmilesWrite::getCXExtensions(mols, flags);
}
std::string getCXExtensions(const RDKit::RDMolReaction &rxn,
                            const std::vector<RDKit::SmilesOutputOrder> &orders,
                            std::uint32_t flags) {
  std::vector<const RDKit::RDMol *> mols;
  for (const auto &templates :
       {rxn.getReactants(), rxn.getAgents(), rxn.getProducts()}) {
    for (const auto &mol : templates) {
      mols.push_back(mol.get());
    }
  }
  return RDKit::SmilesWrite::getCXExtensions(mols, orders, flags);
}

template <class Reaction>
std::string chemicalReactionToRxnToString(
    const Reaction &rxn, bool toSmiles, const RDKit::SmilesWriteParams &params,
    bool includeCX,
    std::uint32_t flags = RDKit::SmilesWrite::CXSmilesFields::CX_ALL) {
  std::string res = "";
  std::vector<RDKit::SmilesOutputOrder> orders;
  res += chemicalReactionTemplatesToString(rxn.getReactants(), toSmiles, params,
                                           orders);
  res += ">";
  res += chemicalReactionTemplatesToString(rxn.getAgents(), toSmiles, params,
                                           orders);
  res += ">";
  res += chemicalReactionTemplatesToString(rxn.getProducts(), toSmiles, params,
                                           orders);

  if (includeCX) {
    auto ext = getCXExtensions(rxn, orders, flags);
    if (!ext.empty()) {
      res += " ";
      res += ext;
    }
  }

  return res;
}

template <class Mol>
void write_template(std::ostringstream &res, const Mol &tpl) {
  std::conditional_t<std::is_same_v<Mol, RDKit::RDMol>, RDKit::RDMol,
                     RDKit::RWMol>
      trwmol(tpl);

  if (trwmol.needsUpdatePropertyCache()) {
    trwmol.updatePropertyCache(false);
  }
  RDKit::FileParserUtils::moveAdditionalPropertiesToSGroups(trwmol);

  res << RDKit::FileParserUtils::getV3000CTAB(trwmol, -1);
}

}  // namespace

namespace RDKit {
namespace {
//! The body of ChemicalReactionToV3KRxnBlock.
template <class Reaction>
std::string reactionToV3KRxnBlock(const Reaction &rxn, bool separateAgents) {
  std::ostringstream res;
  res << "$RXN V3000\n\n      RDKit\n\n";

  if (separateAgents) {
    res << "M  V30 COUNTS " << rxn.getNumReactantTemplates() << " "
        << rxn.getNumProductTemplates() << " " << rxn.getNumAgentTemplates();
  } else {
    res << "M  V30 COUNTS "
        << rxn.getNumReactantTemplates() + rxn.getNumAgentTemplates() << " "
        << rxn.getNumProductTemplates();
  }
  res << "\n";

  res << "M  V30 BEGIN REACTANT\n";
  for (const auto &rt : rxn.getReactants()) {
    write_template(res, *rt);
  }
  if (!separateAgents) {
    for (const auto &at : rxn.getAgents()) {
      write_template(res, *at);
    }
  }
  res << "M  V30 END REACTANT\n";
  res << "M  V30 BEGIN PRODUCT\n";
  for (const auto &pt : rxn.getProducts()) {
    write_template(res, *pt);
  }
  res << "M  V30 END PRODUCT\n";
  if (separateAgents) {
    res << "M  V30 BEGIN AGENT\n";
    for (const auto &rt : rxn.getAgents()) {
      write_template(res, *rt);
    }
    res << "M  V30 END AGENT\n";
  }

  res << "M  END\n";
  return res.str();
}

//! The body of ChemicalReactionToRxnBlock.
template <class Reaction>
std::string reactionToRxnBlock(const Reaction &rxn, bool separateAgents,
                               bool forceV3000) {
  if (forceV3000) {
    return reactionToV3KRxnBlock(rxn, separateAgents);
  }
  std::ostringstream res;
  res << "$RXN\n\n      RDKit\n\n";
  if (separateAgents) {
    res << std::setw(3) << rxn.getNumReactantTemplates() << std::setw(3)
        << rxn.getNumProductTemplates() << std::setw(3)
        << rxn.getNumAgentTemplates() << "\n";
  } else {
    res << std::setw(3)
        << (rxn.getNumReactantTemplates() + rxn.getNumAgentTemplates())
        << std::setw(3) << rxn.getNumProductTemplates() << "\n";
  }

  for (const auto &mol : rxn.getReactants()) {
    res << "$MOL\n";
    res << MolToMolBlock(*mol, true, -1, false);
  }
  if (!separateAgents) {
    for (const auto &mol : rxn.getAgents()) {
      res << "$MOL\n";
      res << MolToMolBlock(*mol, true, -1, false);
    }
  }
  for (const auto &mol : rxn.getProducts()) {
    res << "$MOL\n";
    res << MolToMolBlock(*mol, true, -1, false);
  }
  if (separateAgents) {
    for (const auto &mol : rxn.getAgents()) {
      res << "$MOL\n";
      res << MolToMolBlock(*mol, true, -1, false);
    }
  }
  return res.str();
}

//! Gives the atoms of a template's copy their role, and adds them to \c res.
//! An ROMol template keeps the role too.
void addWithRole(RWMol &res, ROMol &mol, int role) {
  setRXNRoleOfAllMoleculeAtoms(mol, role);
  res.insertMol(mol);
}
void addWithRole(RDMol &res, const RDMol &mol, int role) {
  RDMol copy(mol);
  setRXNRoleOfAllMoleculeAtoms(copy, role);
  res.insertMol(copy);
}

//! The body of ChemicalReactionToRxnMol.
template <class Product, class Reaction>
std::unique_ptr<Product> reactionToRxnMol(const Reaction &rxn) {
  auto res = std::make_unique<Product>();

  for (const auto &mol : rxn.getReactants()) {
    addWithRole(*res, *mol, 1);
  }
  for (const auto &mol : rxn.getProducts()) {
    addWithRole(*res, *mol, 2);
  }
  for (const auto &mol : rxn.getAgents()) {
    addWithRole(*res, *mol, 3);
  }
  return res;
}
}  // namespace

//! returns the reaction SMARTS for a reaction
std::string ChemicalReactionToRxnSmarts(const ChemicalReaction &rxn,
                                        const SmilesWriteParams &params) {
  return chemicalReactionToRxnToString(rxn, false, params, false);
}
//! returns the reaction SMILES for a reaction
std::string ChemicalReactionToRxnSmiles(const ChemicalReaction &rxn,
                                        const SmilesWriteParams &params) {
  return chemicalReactionToRxnToString(rxn, true, params, false);
}
//! returns the reaction SMARTS for a reaction with CX extension
std::string ChemicalReactionToCXRxnSmarts(const ChemicalReaction &rxn,
                                          const SmilesWriteParams &params,
                                          std::uint32_t flags) {
  return chemicalReactionToRxnToString(rxn, false, params, true, flags);
}
//! returns the reaction SMILES for a reaction with CX extension
std::string ChemicalReactionToCXRxnSmiles(const ChemicalReaction &rxn,
                                          const SmilesWriteParams &params,
                                          std::uint32_t flags) {
  return chemicalReactionToRxnToString(rxn, true, params, true, flags);
}

//! returns an RXN block for a reaction
std::string ChemicalReactionToV3KRxnBlock(const ChemicalReaction &rxn,
                                          bool separateAgents) {
  return reactionToV3KRxnBlock(rxn, separateAgents);
}
//! returns an RXN block for a reaction
std::string ChemicalReactionToRxnBlock(const ChemicalReaction &rxn,
                                       bool separateAgents, bool forceV3000) {
  return reactionToRxnBlock(rxn, separateAgents, forceV3000);
}

std::string ChemicalReactionToRxnSmarts(const RDMolReaction &rxn,
                                        const SmilesWriteParams &params) {
  return chemicalReactionToRxnToString(rxn, false, params, false);
}
std::string ChemicalReactionToRxnSmiles(const RDMolReaction &rxn,
                                        const SmilesWriteParams &params) {
  return chemicalReactionToRxnToString(rxn, true, params, false);
}
std::string ChemicalReactionToCXRxnSmarts(const RDMolReaction &rxn,
                                          const SmilesWriteParams &params,
                                          std::uint32_t flags) {
  return chemicalReactionToRxnToString(rxn, false, params, true, flags);
}
std::string ChemicalReactionToCXRxnSmiles(const RDMolReaction &rxn,
                                          const SmilesWriteParams &params,
                                          std::uint32_t flags) {
  return chemicalReactionToRxnToString(rxn, true, params, true, flags);
}

std::string ChemicalReactionToV3KRxnBlock(const RDMolReaction &rxn,
                                          bool separateAgents) {
  return reactionToV3KRxnBlock(rxn, separateAgents);
}
std::string ChemicalReactionToRxnBlock(const RDMolReaction &rxn,
                                       bool separateAgents, bool forceV3000) {
  return reactionToRxnBlock(rxn, separateAgents, forceV3000);
}

//! returns a ROMol with RXNMolRole used for a reaction
ROMol *ChemicalReactionToRxnMol(const ChemicalReaction &rxn) {
  return reactionToRxnMol<RWMol>(rxn).release();
}
std::unique_ptr<RDMol> ChemicalReactionToRxnMol(const RDMolReaction &rxn) {
  return reactionToRxnMol<RDMol>(rxn);
}
}  // namespace RDKit
