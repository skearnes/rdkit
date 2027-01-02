//
//  Copyright (c) 2007-2021, Novartis Institutes for BioMedical Research Inc.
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
#include <GraphMol/ChemReactions/ReactionPickler.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/QueryOps.h>
#include <boost/dynamic_bitset.hpp>
#include <map>
#include <algorithm>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/ChemReactions/ReactionUtils.h>
#include "GraphMol/ChemReactions/ReactionRunner.h"
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConversion.h>

namespace RDKit {
using Shared::AtomHandle;
using Shared::BondHandle;
using Shared::MolHandle;

namespace {
//! The type of the pointers that a reaction holds its templates by.
template <class Mol>
using MolPtr = std::conditional_t<std::is_same_v<Mol, RDMol>,
                                  std::shared_ptr<RDMol>, ROMOL_SPTR>;

//! Replaces the molecules in \c to with copies of those in \c from.
void copyTemplates(const RDMolReaction::Templates &from,
                   RDMolReaction::Templates &to) {
  to.clear();
  to.reserve(from.size());
  for (const auto &mol : from) {
    to.push_back(std::make_shared<RDMol>(*mol));
  }
}

//! The body of runReactant on a reactant to change.
template <class Reaction, class Product>
bool runInPlace(const Reaction &rxn, Product &reactant,
                bool removeUnmatchedAtoms) {
  if (rxn.getReactants().size() != 1 || rxn.getProducts().size() != 1) {
    throw ChemicalReactionException(
        "Only single reactant - single product reactions can be run in place.");
  }
  return run_Reactant(rxn, reactant, removeUnmatchedAtoms);
}
}  // namespace

std::vector<MOL_SPTR_VECT> ChemicalReaction::runReactants(
    const MOL_SPTR_VECT reactants, unsigned int maxProducts) const {
  return run_Reactants(*this, reactants, maxProducts);
}

std::vector<MOL_SPTR_VECT> ChemicalReaction::runReactant(
    const ROMOL_SPTR reactant, unsigned int reactionTemplateIdx) const {
  return run_Reactant(*this, reactant, reactionTemplateIdx);
}

bool ChemicalReaction::runReactant(RWMol &reactant,
                                   bool removeUnmatchedAtoms) const {
  return runInPlace(*this, reactant, removeUnmatchedAtoms);
}

RDMolReaction::RDMolReaction(const RDMolReaction &other)
    : RDMolReaction(other.withTemplates(
          [](const auto &mol) { return std::make_shared<RDMol>(*mol); })) {}
RDMolReaction &RDMolReaction::operator=(const RDMolReaction &other) {
  if (this != &other) {
    *this = RDMolReaction(other);
  }
  return *this;
}

RDMolReaction RDMolReaction::withTemplates(
    const std::function<std::shared_ptr<RDMol>(const std::shared_ptr<RDMol> &)>
        &f) const {
  RDMolReaction res;
  static_cast<RDProps &>(res) = *this;
  for (const auto &mol : d_reactantTemplates) {
    res.addReactantTemplate(f(mol));
  }
  for (const auto &mol : d_productTemplates) {
    res.addProductTemplate(f(mol));
  }
  for (const auto &mol : d_agentTemplates) {
    res.addAgentTemplate(f(mol));
  }
  res.df_needsInit = df_needsInit;
  res.df_implicitProperties = df_implicitProperties;
  res.d_substructParams = d_substructParams;
  return res;
}

RDMolReaction toRDMolReaction(const ChemicalReaction &rxn) {
  RDMolReaction res;
  static_cast<RDProps &>(res) = rxn;
  for (const auto &mol : rxn.getReactants()) {
    res.addReactantTemplate(std::make_shared<RDMol>(toRDMol(*mol)));
  }
  for (const auto &mol : rxn.getProducts()) {
    res.addProductTemplate(std::make_shared<RDMol>(toRDMol(*mol)));
  }
  for (const auto &mol : rxn.getAgents()) {
    res.addAgentTemplate(std::make_shared<RDMol>(toRDMol(*mol)));
  }
  res.setImplicitPropertiesFlag(rxn.getImplicitPropertiesFlag());
  res.getSubstructParams() = rxn.getSubstructParams();
  if (rxn.isInitialized()) {
    const bool silent = true;
    res.initReactantMatchers(silent);
  }
  return res;
}

unsigned int RDMolReaction::addReactantTemplate(std::shared_ptr<RDMol> mol) {
  PRECONDITION(mol, "bad molecule");
  df_needsInit = true;
  d_reactantTemplates.push_back(std::move(mol));
  return getNumReactantTemplates();
}
unsigned int RDMolReaction::addAgentTemplate(std::shared_ptr<RDMol> mol) {
  PRECONDITION(mol, "bad molecule");
  d_agentTemplates.push_back(std::move(mol));
  return getNumAgentTemplates();
}
unsigned int RDMolReaction::addProductTemplate(std::shared_ptr<RDMol> mol) {
  PRECONDITION(mol, "bad molecule");
  d_productTemplates.push_back(std::move(mol));
  return getNumProductTemplates();
}

std::vector<RDMolReaction::Templates> RDMolReaction::runReactants(
    const std::vector<const RDMol *> &reactants,
    unsigned int maxProducts) const {
  return run_Reactants(*this, reactants, maxProducts);
}
std::vector<RDMolReaction::Templates> RDMolReaction::runReactant(
    const RDMol *reactant, unsigned int reactantTemplateIdx) const {
  return run_Reactant(*this, reactant, reactantTemplateIdx);
}
bool RDMolReaction::runReactant(RDMol &reactant,
                                bool removeUnmatchedAtoms) const {
  return runInPlace(*this, reactant, removeUnmatchedAtoms);
}

ChemicalReaction::ChemicalReaction(const std::string &pickle) {
  ReactionPickler::reactionFromPickle(pickle, this);
}

void ChemicalReaction::initReactantMatchers(bool silent) {
  unsigned int nWarnings, nErrors;
  if (!this->validate(nWarnings, nErrors, silent)) {
    BOOST_LOG(rdErrorLog) << "initialization failed\n";
    this->df_needsInit = true;
  } else {
    this->df_needsInit = false;
  }
}

namespace {
//! The value that an equality query compares with.
template <class Target>
int valueOf(const Queries::Query<int, Target, true> *query) {
  return static_cast<const Queries::EqualityQuery<int, Target, true> *>(query)
      ->getVal();
}

//! The body of validate. Notes on the atoms of \c products, the reaction's
//! product templates or copies of them, what their queries say about the
//! products.
template <class Mol, class Reaction>
bool validateReaction(const Reaction &rxn,
                      const std::vector<MolPtr<Mol>> &products,
                      unsigned int &numWarnings, unsigned int &numErrors,
                      bool silent) {
  bool res = true;
  numWarnings = 0;
  numErrors = 0;

  if (!rxn.getNumReactantTemplates()) {
    if (!silent) {
      BOOST_LOG(rdErrorLog) << "reaction has no reactants\n";
    }
    numErrors++;
    res = false;
  }

  if (!rxn.getNumProductTemplates()) {
    if (!silent) {
      BOOST_LOG(rdErrorLog) << "reaction has no products\n";
    }
    numErrors++;
    res = false;
  }

  std::vector<int> mapNumbersSeen;
  std::map<int, AtomHandle<const Mol>> reactingAtoms;
  unsigned int molIdx = 0;
  for (const auto &mol : rxn.getReactants()) {
    bool thisMolMapped = false;
    for (const auto atom : MolHandle(std::as_const(*mol)).atoms()) {
      int mapNum;
      if (atom->getPropIfPresent(common_properties::molAtomMapNumber, mapNum)) {
        thisMolMapped = true;
        if (std::find(mapNumbersSeen.begin(), mapNumbersSeen.end(), mapNum) !=
            mapNumbersSeen.end()) {
          if (!silent) {
            BOOST_LOG(rdErrorLog) << "reactant atom-mapping number " << mapNum
                                  << " found multiple times.\n";
          }
          numErrors++;
          res = false;
        } else {
          mapNumbersSeen.push_back(mapNum);
          reactingAtoms[mapNum] = atom;
        }
      }
    }
    if (!thisMolMapped) {
      if (!silent) {
        BOOST_LOG(rdWarningLog)
            << "reactant " << molIdx << " has no mapped atoms.\n";
      }
      numWarnings++;
    }
    molIdx++;
  }

  std::vector<int> productNumbersSeen;
  molIdx = 0;
  for (const auto &mol : products) {
    // clear out some possible cached properties to prevent
    // misleading warnings
    for (const auto atom : MolHandle(*mol).atoms()) {
      if (atom->hasProp(common_properties::_QueryFormalCharge)) {
        atom->clearProp(common_properties::_QueryFormalCharge);
      }
      if (atom->hasProp(common_properties::_QueryHCount)) {
        atom->clearProp(common_properties::_QueryHCount);
      }
      if (atom->hasProp(common_properties::_QueryMass)) {
        atom->clearProp(common_properties::_QueryMass);
      }
      if (atom->hasProp(common_properties::_QueryIsotope)) {
        atom->clearProp(common_properties::_QueryIsotope);
      }
    }
    bool thisMolMapped = false;
    for (const auto atom : MolHandle(*mol).atoms()) {
      int mapNum;
      if (atom->getPropIfPresent(common_properties::molAtomMapNumber, mapNum)) {
        thisMolMapped = true;
        bool seenAlready =
            std::find(productNumbersSeen.begin(), productNumbersSeen.end(),
                      mapNum) != productNumbersSeen.end();
        if (seenAlready) {
          if (!silent) {
            BOOST_LOG(rdWarningLog) << "product atom-mapping number " << mapNum
                                    << " found multiple times.\n";
          }
          numWarnings++;
          // ------------
          //   Always check to see if the atoms connectivity changes independent
          //   if it is mapped multiple times
          // ------------
          const auto rAtom = reactingAtoms[mapNum];
          CHECK_INVARIANT(rAtom, "missing atom");
          if (rAtom->getDegree() != atom->getDegree()) {
            atom->setProp(common_properties::_ReactionDegreeChanged, 1);
          }

        } else {
          productNumbersSeen.push_back(mapNum);
        }
        auto ivIt =
            std::find(mapNumbersSeen.begin(), mapNumbersSeen.end(), mapNum);
        if (ivIt == mapNumbersSeen.end()) {
          if (!seenAlready) {
            if (!silent) {
              BOOST_LOG(rdWarningLog) << "product atom-mapping number "
                                      << mapNum << " not found in reactants.\n";
            }
            numWarnings++;
          }
        } else {
          mapNumbersSeen.erase(ivIt);

          // ------------
          //   The atom is mapped, check to see if its connectivity changes
          // ------------
          const auto rAtom = reactingAtoms[mapNum];
          CHECK_INVARIANT(rAtom, "missing atom");
          if (rAtom->getDegree() != atom->getDegree()) {
            atom->setProp(common_properties::_ReactionDegreeChanged, 1);
          }
        }
      }

      // ------------
      //    Deal with queries
      // ------------
      if (atom->hasQuery()) {
        std::list<decltype(atom->getQuery())> queries;
        queries.push_back(atom->getQuery());
        while (!queries.empty()) {
          const auto *query = queries.front();
          queries.pop_front();
          for (auto qIter = query->beginChildren();
               qIter != query->endChildren(); ++qIter) {
            queries.push_back((*qIter).get());
          }
          if (query->getDescription() == "AtomFormalCharge" ||
              query->getDescription() == "AtomNegativeFormalCharge") {
            int qval;
            int neg =
                query->getDescription() == "AtomNegativeFormalCharge" ? -1 : 1;
            if (atom->getPropIfPresent(common_properties::_QueryFormalCharge,
                                       qval) &&
                (neg * qval) != valueOf(query)) {
              if (!silent) {
                BOOST_LOG(rdWarningLog)
                    << "atom " << atom->getIdx() << " in product " << molIdx
                    << " has multiple charge specifications.\n";
              }
              numWarnings++;
            } else {
              int neg = query->getDescription() == "AtomNegativeFormalCharge"
                            ? -1
                            : 1;
              atom->setProp(common_properties::_QueryFormalCharge,
                            neg * valueOf(query));
            }
          } else if (query->getDescription() == "AtomHCount") {
            int qval;
            if (atom->getPropIfPresent(common_properties::_QueryHCount, qval) &&
                qval != valueOf(query)) {
              if (!silent) {
                BOOST_LOG(rdWarningLog)
                    << "atom " << atom->getIdx() << " in product " << molIdx
                    << " has multiple H count specifications.\n";
              }
              numWarnings++;
            } else {
              atom->setProp(common_properties::_QueryHCount, valueOf(query));
            }
          } else if (query->getDescription() == "AtomMass") {
            int qval;
            if (atom->getPropIfPresent(common_properties::_QueryMass, qval) &&
                qval != valueOf(query)) {
              if (!silent) {
                BOOST_LOG(rdWarningLog)
                    << "atom " << atom->getIdx() << " in product " << molIdx
                    << " has multiple mass specifications.\n";
              }
              numWarnings++;
            } else {
              atom->setProp(common_properties::_QueryMass,
                            valueOf(query) / massIntegerConversionFactor);
            }
          } else if (query->getDescription() == "AtomIsotope") {
            int qval;
            if (atom->getPropIfPresent(common_properties::_QueryIsotope,
                                       qval) &&
                qval != valueOf(query)) {
              if (!silent) {
                BOOST_LOG(rdWarningLog)
                    << "atom " << atom->getIdx() << " in product " << molIdx
                    << " has multiple isotope specifications.\n";
              }
              numWarnings++;
            } else {
              atom->setProp(common_properties::_QueryIsotope, valueOf(query));
            }
          }
        }
      }
    }
    if (!thisMolMapped) {
      if (!silent) {
        BOOST_LOG(rdWarningLog)
            << "product " << molIdx << " has no mapped atoms.\n";
      }
      numWarnings++;
    }
    molIdx++;
  }
  if (!mapNumbersSeen.empty()) {
    if (!silent) {
      std::ostringstream ostr;
      ostr
          << "mapped atoms in the reactants were not mapped in the products.\n";
      ostr << "  unmapped numbers are: ";
      for (std::vector<int>::const_iterator ivIt = mapNumbersSeen.begin();
           ivIt != mapNumbersSeen.end(); ++ivIt) {
        ostr << *ivIt << " ";
      }
      ostr << "\n";
      BOOST_LOG(rdWarningLog) << ostr.str();
    }
    numWarnings++;
  }

  return res;
}
}  // namespace

bool ChemicalReaction::validate(unsigned int &numWarnings,
                                unsigned int &numErrors, bool silent) const {
  return validateReaction<ROMol>(*this, m_productTemplates, numWarnings,
                                 numErrors, silent);
}
void RDMolReaction::initReactantMatchers(bool silent) {
  unsigned int nWarnings, nErrors;
  df_needsInit = !validateReaction<RDMol>(*this, d_productTemplates, nWarnings,
                                          nErrors, silent);
  if (df_needsInit) {
    BOOST_LOG(rdErrorLog) << "initialization failed\n";
  }
}

bool RDMolReaction::validate(unsigned int &numWarnings, unsigned int &numErrors,
                             bool silent) const {
  Templates products;
  copyTemplates(d_productTemplates, products);
  return validateReaction<RDMol>(*this, products, numWarnings, numErrors,
                                 silent);
}

namespace {
//! The body of isMoleculeReactantOfReaction and isMoleculeProductOfReaction.
template <class Reaction, class Mol>
bool matchesTemplates(const Reaction &rxn, const Mol &mol,
                      const std::vector<MolPtr<Mol>> &templates,
                      std::vector<unsigned int> &which, bool stopAtFirstMatch) {
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initReactantMatchers() must be called first");
  }
  which.clear();
  unsigned int template_idx = 0;
  for (const auto &templ : templates) {
    auto tvect = SubstructMatch(mol, *templ, rxn.getSubstructParams());
    if (!tvect.empty()) {
      which.push_back(template_idx);
      if (stopAtFirstMatch) {
        return true;
      }
    }
    ++template_idx;
  }
  return !which.empty();
}
//! \c which is the first template that matches, or the number of templates.
template <class Reaction, class Mol>
bool matchesTemplates(const Reaction &rxn, const Mol &mol,
                      const std::vector<MolPtr<Mol>> &templates,
                      unsigned int &which) {
  std::vector<unsigned int> matches;
  bool res = matchesTemplates(rxn, mol, templates, matches, true);
  if (matches.empty()) {
    which = rdcast<unsigned int>(templates.size());
  } else {
    which = matches[0];
  }
  return res;
}

//! The body of isMoleculeAgentOfReaction.
template <class Reaction, class Mol>
bool matchesAgent(const Reaction &rxn, const Mol &mol, unsigned int &which) {
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initReactantMatchers() must be called first");
  }
  which = 0;
  for (const auto &templ : rxn.getAgents()) {
    if (templ->getNumHeavyAtoms() != mol.getNumHeavyAtoms()) {
      ++which;
      continue;
    }
    if (templ->getNumBonds() != mol.getNumBonds()) {
      ++which;
      continue;
    }
    if (MolOps::getAvgMolWt(*templ) != MolOps::getAvgMolWt(mol)) {
      ++which;
      continue;
    }
    auto tvect = SubstructMatch(mol, *templ, rxn.getSubstructParams());
    if (!tvect.empty()) {
      return true;
    }
    ++which;
  }
  return false;
}
}  // namespace

bool isMoleculeReactantOfReaction(const ChemicalReaction &rxn, const ROMol &mol,
                                  std::vector<unsigned int> &which,
                                  bool stopAtFirstMatch) {
  return matchesTemplates(rxn, mol, rxn.getReactants(), which,
                          stopAtFirstMatch);
}
bool isMoleculeReactantOfReaction(const ChemicalReaction &rxn, const ROMol &mol,
                                  unsigned int &which) {
  return matchesTemplates(rxn, mol, rxn.getReactants(), which);
}
bool isMoleculeReactantOfReaction(const ChemicalReaction &rxn,
                                  const ROMol &mol) {
  unsigned int ignore;
  return matchesTemplates(rxn, mol, rxn.getReactants(), ignore);
}
bool isMoleculeReactantOfReaction(const RDMolReaction &rxn, const RDMol &mol,
                                  std::vector<unsigned int> &which,
                                  bool stopAtFirstMatch) {
  return matchesTemplates(rxn, mol, rxn.getReactants(), which,
                          stopAtFirstMatch);
}
bool isMoleculeReactantOfReaction(const RDMolReaction &rxn, const RDMol &mol,
                                  unsigned int &which) {
  return matchesTemplates(rxn, mol, rxn.getReactants(), which);
}
bool isMoleculeReactantOfReaction(const RDMolReaction &rxn, const RDMol &mol) {
  unsigned int ignore;
  return matchesTemplates(rxn, mol, rxn.getReactants(), ignore);
}

bool isMoleculeProductOfReaction(const ChemicalReaction &rxn, const ROMol &mol,
                                 std::vector<unsigned int> &which,
                                 bool stopAtFirstMatch) {
  return matchesTemplates(rxn, mol, rxn.getProducts(), which, stopAtFirstMatch);
}
bool isMoleculeProductOfReaction(const ChemicalReaction &rxn, const ROMol &mol,
                                 unsigned int &which) {
  return matchesTemplates(rxn, mol, rxn.getProducts(), which);
}
bool isMoleculeProductOfReaction(const ChemicalReaction &rxn,
                                 const ROMol &mol) {
  unsigned int ignore;
  return matchesTemplates(rxn, mol, rxn.getProducts(), ignore);
}
bool isMoleculeProductOfReaction(const RDMolReaction &rxn, const RDMol &mol,
                                 std::vector<unsigned int> &which,
                                 bool stopAtFirstMatch) {
  return matchesTemplates(rxn, mol, rxn.getProducts(), which, stopAtFirstMatch);
}
bool isMoleculeProductOfReaction(const RDMolReaction &rxn, const RDMol &mol,
                                 unsigned int &which) {
  return matchesTemplates(rxn, mol, rxn.getProducts(), which);
}
bool isMoleculeProductOfReaction(const RDMolReaction &rxn, const RDMol &mol) {
  unsigned int ignore;
  return matchesTemplates(rxn, mol, rxn.getProducts(), ignore);
}

bool isMoleculeAgentOfReaction(const ChemicalReaction &rxn, const ROMol &mol,
                               unsigned int &which) {
  return matchesAgent(rxn, mol, which);
}
bool isMoleculeAgentOfReaction(const ChemicalReaction &rxn, const ROMol &mol) {
  unsigned int ignore;
  return matchesAgent(rxn, mol, ignore);
}
bool isMoleculeAgentOfReaction(const RDMolReaction &rxn, const RDMol &mol,
                               unsigned int &which) {
  return matchesAgent(rxn, mol, which);
}
bool isMoleculeAgentOfReaction(const RDMolReaction &rxn, const RDMol &mol) {
  unsigned int ignore;
  return matchesAgent(rxn, mol, ignore);
}

void addRecursiveQueriesToReaction(
    ChemicalReaction &rxn, const std::map<std::string, ROMOL_SPTR> &queries,
    const std::string_view &propName,
    std::vector<std::vector<std::pair<unsigned int, std::string>>>
        *reactantLabels) {
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initReactantMatchers() must be called first");
  }

  if (reactantLabels != nullptr) {
    (*reactantLabels).resize(0);
  }

  for (MOL_SPTR_VECT::const_iterator rIt = rxn.beginReactantTemplates();
       rIt != rxn.endReactantTemplates(); ++rIt) {
    if (reactantLabels != nullptr) {
      std::vector<std::pair<unsigned int, std::string>> labels;
      addRecursiveQueries(**rIt, queries, propName, &labels);
      (*reactantLabels).push_back(labels);
    } else {
      addRecursiveQueries(**rIt, queries, propName);
    }
  }
}

namespace {
// recursively looks for atomic number queries anywhere in this set of children
// or its children
int numComplexQueries(
    Queries::Query<int, Atom const *, true>::CHILD_VECT_CI childIt,
    Queries::Query<int, Atom const *, true>::CHILD_VECT_CI endChildren) {
  int res = 0;
  while (childIt != endChildren) {
    std::string descr = (*childIt)->getDescription();
    if (descr == "AtomAtomicNum" || descr == "AtomNull") {
      ++res;
    } else {
      res += numComplexQueries((*childIt)->beginChildren(),
                               (*childIt)->endChildren());
    }
    ++childIt;
  }
  return res;
}
template <class Mol>
bool isChangedAtom(AtomHandle<Mol> rAtom, AtomHandle<Mol> pAtom, int mapNum,
                   const std::map<int, AtomHandle<Mol>> &mappedProductAtoms) {
  PRECONDITION(mappedProductAtoms.find(mapNum) != mappedProductAtoms.end(),
               "atom not mapped in products");

  if (rAtom.getAtomicNum() != pAtom.getAtomicNum() &&
      pAtom.getAtomicNum() > 0) {
    // the atomic number changed and the product wasn't a dummy
    return true;
  } else if (rAtom.getDegree() != pAtom.getDegree()) {
    // the degree changed
    return true;
  } else if (pAtom.getAtomicNum() > 0 && rAtom.isComplexQuery()) {
    // more than a simple query
    return true;
  }

  // now check bond layout:
  std::map<unsigned int, BondHandle<Mol>> reactantBonds;
  for (const auto bond : rAtom.bonds()) {
    const auto nbr = bond->getOtherAtom(rAtom);
    int mapNum;
    if (nbr->getPropIfPresent(common_properties::molAtomMapNumber, mapNum)) {
      reactantBonds[mapNum] = bond;
    } else {
      // if we have an un-mapped neighbor, we are automatically a reacting
      // atom:
      return true;
    }
  }
  for (const auto pBond : pAtom.bonds()) {
    const auto nbr = pBond->getOtherAtom(pAtom);
    int mapNum;
    if (nbr->getPropIfPresent(common_properties::molAtomMapNumber, mapNum)) {
      // if we don't have a bond to a similarly mapped atom in the reactant,
      // we're done:
      if (reactantBonds.find(mapNum) == reactantBonds.end()) {
        return true;
      }
      const auto rBond = reactantBonds[mapNum];

      // bond comparison logic:
      if (rBond->hasQuery()) {
        if (!pBond->hasQuery()) {
          // reactant query, product not query: always a change
          return true;
        } else {
          if (pBond->getQuery()->getDescription() == "BondNull") {
            // null queries are trump, they match everything
          } else if (rBond->getBondType() == Bond::SINGLE &&
                     pBond->getBondType() == Bond::SINGLE &&
                     ((rBond->getQuery()->getDescription() == "BondOr" &&
                       pBond->getQuery()->getDescription() == "BondOr") ||
                      (rBond->getQuery()->getDescription() ==
                           "SingleOrAromaticBond" &&
                       pBond->getQuery()->getDescription() ==
                           "SingleOrAromaticBond"))) {
            // The SMARTS parser tags unspecified bonds as single, but then
            // adds a query so that they match single or double. these cases
            // match
          } else {
            if (rBond->getBondType() == pBond->getBondType() &&
                rBond->getQuery()->getDescription() == "BondOrder" &&
                pBond->getQuery()->getDescription() == "BondOrder" &&
                valueOf(rBond->getQuery()) == valueOf(pBond->getQuery())) {
              // bond order queries with equal orders also match
            } else {
              // anything else does not match
              return true;
            }
          }
        }
      } else if (pBond->hasQuery()) {
        // reactant not query, product query
        // if product is anything other than the null query
        // it's a change:
        if (pBond->getQuery()->getDescription() != "BondNull") {
          return true;
        }

      } else {
        // neither has a query, just compare the types
        if (rBond->getBondType() != pBond->getBondType()) {
          return true;
        }
      }
    }
  }

  // haven't found anything to say that we are changed, so we must
  // not be
  return false;
}

template <class Mol>
void getMappedAtoms(MolHandle<Mol> mol,
                    std::map<int, AtomHandle<Mol>> &mappedAtoms) {
  for (const auto atom : mol->atoms()) {
    // we only worry about mapped atoms:
    int mapNum;
    if (atom->getPropIfPresent(common_properties::molAtomMapNumber, mapNum)) {
      mappedAtoms[mapNum] = atom;
    }
  }
}

//! The body of getReactingAtoms.
template <class Mol, class Reaction>
VECT_INT_VECT findReactingAtoms(const Reaction &rxn, bool mappedAtomsOnly) {
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initReactantMatchers() must be called first");
  }
  VECT_INT_VECT res;
  res.resize(rxn.getNumReactantTemplates());

  // find mapped atoms in the products :
  std::map<int, AtomHandle<const Mol>> mappedProductAtoms;
  for (const auto &mol : rxn.getProducts()) {
    getMappedAtoms(MolHandle<const Mol>(*mol), mappedProductAtoms);
  }

  // now loop over mapped atoms in the reactants, keeping track of
  // which reactant they are associated with, and check for changes.
  auto resIt = res.begin();
  for (const auto &mol : rxn.getReactants()) {
    for (const auto oAtom : MolHandle<const Mol>(*mol).atoms()) {
      // unmapped atoms are definitely changing:
      int mapNum;
      if (!oAtom->getPropIfPresent(common_properties::molAtomMapNumber,
                                   mapNum)) {
        if (!mappedAtomsOnly) {
          resIt->push_back(oAtom->getIdx());
        }
      } else {
        // but mapped ones require more careful consideration
        // if this is found in a reactant:
        if (mappedProductAtoms.find(mapNum) != mappedProductAtoms.end()) {
          if (isChangedAtom(oAtom, mappedProductAtoms[mapNum], mapNum,
                            mappedProductAtoms)) {
            resIt->push_back(oAtom->getIdx());
          }
        }
      }
    }
    ++resIt;
  }
  return res;
}

//! Removes the templates with too few mapped atoms, adding them to \c agents
//! and \c targetVector if given.
template <class Templates>
void removeUnmappedTemplates(Templates &templates,
                             double thresholdUnmappedAtoms, Templates *agents,
                             Templates *targetVector) {
  Templates res_templates;
  for (const auto &templ : templates) {
    if (isReactionTemplateMoleculeAgent(*templ, thresholdUnmappedAtoms)) {
      if (agents) {
        agents->push_back(templ);
      }
      if (targetVector) {
        targetVector->push_back(templ);
      }
    } else {
      res_templates.push_back(templ);
    }
  }
  templates = std::move(res_templates);
}

//! Removes the templates, adding them to \c targetVector if given.
template <class Templates>
void removeTemplates(Templates &templates, Templates *targetVector) {
  if (targetVector) {
    targetVector->insert(targetVector->end(), templates.begin(),
                         templates.end());
  }
  templates.clear();
}
}  // end of anonymous namespace

VECT_INT_VECT getReactingAtoms(const ChemicalReaction &rxn,
                               bool mappedAtomsOnly) {
  return findReactingAtoms<ROMol>(rxn, mappedAtomsOnly);
}
VECT_INT_VECT getReactingAtoms(const RDMolReaction &rxn, bool mappedAtomsOnly) {
  return findReactingAtoms<RDMol>(rxn, mappedAtomsOnly);
}

void ChemicalReaction::removeUnmappedReactantTemplates(
    double thresholdUnmappedAtoms, bool moveToAgentTemplates,
    MOL_SPTR_VECT *targetVector) {
  removeUnmappedTemplates(m_reactantTemplates, thresholdUnmappedAtoms,
                          moveToAgentTemplates ? &m_agentTemplates : nullptr,
                          targetVector);
}
void ChemicalReaction::removeUnmappedProductTemplates(
    double thresholdUnmappedAtoms, bool moveToAgentTemplates,
    MOL_SPTR_VECT *targetVector) {
  removeUnmappedTemplates(m_productTemplates, thresholdUnmappedAtoms,
                          moveToAgentTemplates ? &m_agentTemplates : nullptr,
                          targetVector);
}
void ChemicalReaction::removeAgentTemplates(MOL_SPTR_VECT *targetVector) {
  removeTemplates(m_agentTemplates, targetVector);
}
void RDMolReaction::removeUnmappedReactantTemplates(
    double thresholdUnmappedAtoms, bool moveToAgentTemplates,
    Templates *targetVector) {
  removeUnmappedTemplates(d_reactantTemplates, thresholdUnmappedAtoms,
                          moveToAgentTemplates ? &d_agentTemplates : nullptr,
                          targetVector);
}
void RDMolReaction::removeUnmappedProductTemplates(
    double thresholdUnmappedAtoms, bool moveToAgentTemplates,
    Templates *targetVector) {
  removeUnmappedTemplates(d_productTemplates, thresholdUnmappedAtoms,
                          moveToAgentTemplates ? &d_agentTemplates : nullptr,
                          targetVector);
}
void RDMolReaction::removeAgentTemplates(Templates *targetVector) {
  removeTemplates(d_agentTemplates, targetVector);
}

}  // namespace RDKit
