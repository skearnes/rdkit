//
//  Copyright (c) 2014, Novartis Institutes for BioMedical Research Inc.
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
#include <GraphMol/ChemReactions/ReactionUtils.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <cmath>

namespace RDKit {
using Shared::AtomHandle;
using Shared::MolHandle;

MOL_SPTR_VECT::const_iterator getStartIterator(const ChemicalReaction &rxn,
                                               ReactionMoleculeType t) {
  MOL_SPTR_VECT::const_iterator begin;
  if (t == Reactant) {
    begin = rxn.beginReactantTemplates();
  }
  if (t == Product) {
    begin = rxn.beginProductTemplates();
    ;
  }
  if (t == Agent) {
    begin = rxn.beginAgentTemplates();
  }
  return begin;
}

MOL_SPTR_VECT::const_iterator getEndIterator(const ChemicalReaction &rxn,
                                             ReactionMoleculeType t) {
  MOL_SPTR_VECT::const_iterator end;
  if (t == Reactant) {
    end = rxn.endReactantTemplates();
  }
  if (t == Product) {
    end = rxn.endProductTemplates();
    ;
  }
  if (t == Agent) {
    end = rxn.endAgentTemplates();
  }
  return end;
}

namespace {
//! The templates of a kind.
template <class Reaction>
const auto &templatesOf(const Reaction &rxn, ReactionMoleculeType t) {
  switch (t) {
    case Reactant:
      return rxn.getReactants();
    case Product:
      return rxn.getProducts();
    default:
      return rxn.getAgents();
  }
}

//! The body of the functions that look for the templates of a kind of one
//! reaction in those of another.
template <class Reaction>
bool hasTemplateSubstructMatch(const Reaction &rxn, const Reaction &query_rxn,
                               ReactionMoleculeType t) {
  const auto &templates = templatesOf(rxn, t);
  const auto &queries = templatesOf(query_rxn, t);
  if (templates.size() < queries.size()) {
    return false;
  }
  if (queries.empty()) {
    return true;
  }
  for (const auto &templ : templates) {
    for (const auto &query : queries) {
      auto tvect = SubstructMatch(*templ, *query, rxn.getSubstructParams());
      if (!tvect.empty()) {
        return true;
      }
    }
  }
  return false;
}

//! The body of hasReactionSubstructMatch.
template <class Reaction>
bool hasAllSubstructMatches(const Reaction &rxn, const Reaction &query_rxn,
                            bool includeAgents) {
  if (includeAgents) {
    return (hasReactantTemplateSubstructMatch(rxn, query_rxn) &&
            hasProductTemplateSubstructMatch(rxn, query_rxn) &&
            hasAgentTemplateSubstructMatch(rxn, query_rxn));
  }
  return (hasReactantTemplateSubstructMatch(rxn, query_rxn) &&
          hasProductTemplateSubstructMatch(rxn, query_rxn));
}

//! The body of hasReactionAtomMapping.
template <class Reaction>
bool hasMappedAtoms(const Reaction &rxn) {
  for (const auto t : {Reactant, Product}) {
    for (const auto &mol : templatesOf(rxn, t)) {
      if (MolOps::getNumAtomsWithDistinctProperty(
              *mol, common_properties::molAtomMapNumber)) {
        return true;
      }
    }
  }
  return false;
}

//! The body of isReactionTemplateMoleculeAgent.
template <class Mol>
bool isAgent(const Mol &mol, double agentThreshold) {
  unsigned numMappedAtoms = MolOps::getNumAtomsWithDistinctProperty(
      mol, common_properties::molAtomMapNumber);
  unsigned numAtoms = mol.getNumHeavyAtoms();
  return !(numAtoms > 0u && static_cast<double>(numMappedAtoms) /
                                    static_cast<double>(numAtoms) >=
                                agentThreshold);
}
}  // namespace

bool hasReactantTemplateSubstructMatch(const ChemicalReaction &rxn,
                                       const ChemicalReaction &query_rxn) {
  return hasTemplateSubstructMatch(rxn, query_rxn, Reactant);
}
bool hasProductTemplateSubstructMatch(const ChemicalReaction &rxn,
                                      const ChemicalReaction &query_rxn) {
  return hasTemplateSubstructMatch(rxn, query_rxn, Product);
}
bool hasAgentTemplateSubstructMatch(const ChemicalReaction &rxn,
                                    const ChemicalReaction &query_rxn) {
  return hasTemplateSubstructMatch(rxn, query_rxn, Agent);
}
bool hasReactionSubstructMatch(const ChemicalReaction &rxn,
                               const ChemicalReaction &query_rxn,
                               bool includeAgents) {
  return hasAllSubstructMatches(rxn, query_rxn, includeAgents);
}
bool hasReactionAtomMapping(const ChemicalReaction &rxn) {
  return hasMappedAtoms(rxn);
}
bool isReactionTemplateMoleculeAgent(const ROMol &mol, double agentThreshold) {
  return isAgent(mol, agentThreshold);
}

bool hasReactantTemplateSubstructMatch(const RDMolReaction &rxn,
                                       const RDMolReaction &query_rxn) {
  return hasTemplateSubstructMatch(rxn, query_rxn, Reactant);
}
bool hasProductTemplateSubstructMatch(const RDMolReaction &rxn,
                                      const RDMolReaction &query_rxn) {
  return hasTemplateSubstructMatch(rxn, query_rxn, Product);
}
bool hasAgentTemplateSubstructMatch(const RDMolReaction &rxn,
                                    const RDMolReaction &query_rxn) {
  return hasTemplateSubstructMatch(rxn, query_rxn, Agent);
}
bool hasReactionSubstructMatch(const RDMolReaction &rxn,
                               const RDMolReaction &query_rxn,
                               bool includeAgents) {
  return hasAllSubstructMatches(rxn, query_rxn, includeAgents);
}
bool hasReactionAtomMapping(const RDMolReaction &rxn) {
  return hasMappedAtoms(rxn);
}
bool isReactionTemplateMoleculeAgent(const RDMol &mol, double agentThreshold) {
  return isAgent(mol, agentThreshold);
}

namespace {

template <class Mol, class Reaction>
void getMappingNumAtomIdxMapReactants(
    const Reaction &rxn, std::map<int, AtomHandle<Mol>> &reactantAtomMapping) {
  for (const auto &mol : rxn.getReactants()) {
    for (const auto atom : MolHandle(*mol).atoms()) {
      int reactMapNum;
      if (atom->getPropIfPresent(common_properties::molAtomMapNumber,
                                 reactMapNum)) {
        reactantAtomMapping[reactMapNum] = atom;
      }
    }
  }
}

// returns the atom map numbers of the neighbors of atom1 in the order in which
// the neighbors are attached. -1 in the vector for unmapped atoms,
// -1 at the end of the vector if the degree of atom1 < the degree of atom 2
template <class Mol>
std::pair<unsigned int, std::vector<int>> getNbrOrder(AtomHandle<Mol> atom1,
                                                      AtomHandle<Mol> atom2) {
  std::vector<int> order;
  order.reserve(atom1->getDegree());
  unsigned nUnmapped = 0;
  for (const auto nbrAtom : atom1->neighbors()) {
    if (nbrAtom->getAtomMapNum() > 0) {
      order.push_back(nbrAtom->getAtomMapNum());
    } else {
      order.push_back(-1);
      ++nUnmapped;
    }
  }
  if (atom1->getDegree() < atom2->getDegree()) {
    order.push_back(-1);
    ++nUnmapped;
  }
  return {nUnmapped, order};
}

bool checkOrderOverlap(std::vector<int> &order, unsigned int nUnmapped,
                       const std::vector<int> &refOrder) {
  bool allFound = true;
  for (auto elem : refOrder) {
    if (elem >= 0) {
      if (std::find(order.begin(), order.end(), elem) == order.end()) {
        // this one was not there, is there an unmapped slot for
        // it (i.e. a -1 value in the order)?
        if (nUnmapped) {
          auto negOne = std::find(order.begin(), order.end(), -1);
          if (negOne != order.end()) {
            *negOne = elem;
          } else {
            allFound = false;
            break;
          }
        } else {
          allFound = false;
          break;
        }
      }
    }
  }
  return allFound;
}

// returns -1 if we don't find a good match
template <class Mol>
int countSwaps(AtomHandle<Mol> reactAtom, AtomHandle<Mol> prodAtom) {
  PRECONDITION(reactAtom, "bad atom");
  PRECONDITION(prodAtom, "bad atom");
  if (reactAtom->getDegree() >= 3 && prodAtom->getDegree() >= 3 &&
      std::abs(static_cast<int>(prodAtom->getDegree()) -
               static_cast<int>(reactAtom->getDegree())) <= 1) {
    std::vector<int> reactOrder;
    unsigned int nReactUnmapped;
    std::tie(nReactUnmapped, reactOrder) = getNbrOrder(reactAtom, prodAtom);
    if (nReactUnmapped <= 1) {
      std::vector<int> prodOrder;
      unsigned int nProdUnmapped;
      std::tie(nProdUnmapped, prodOrder) = getNbrOrder(prodAtom, reactAtom);
      if (nProdUnmapped <= 1) {
        // check that each element of the product mappings is
        // in the reactant mappings
        if (checkOrderOverlap(reactOrder, nReactUnmapped, prodOrder)) {
          // found a match for all the product atoms, what about all
          // the reactant atoms?
          if (checkOrderOverlap(prodOrder, nProdUnmapped, reactOrder)) {
            return countSwapsToInterconvert(reactOrder, prodOrder);
          }
        }
      }
    }
  }
  return -1;
}

//! The body of updateProductsStereochem.
template <class Mol, class Reaction>
void updateInversionFlags(const Reaction &rxn) {
  std::map<int, AtomHandle<Mol>> reactantMapping;
  getMappingNumAtomIdxMapReactants(rxn, reactantMapping);
  for (const auto &prod : rxn.getProducts()) {
    for (const auto prodAtom : MolHandle(*prod).atoms()) {
      if (prodAtom->hasProp(common_properties::molInversionFlag)) {
        continue;
      }
      if (!prodAtom->hasProp(common_properties::molAtomMapNumber)) {
        // if we have stereochemistry specified, it's automatically
        // creating stereochem:
        prodAtom->setProp(common_properties::molInversionFlag, 4);
        continue;
      }
      const auto mapNum =
          prodAtom->template getProp<int>(common_properties::molAtomMapNumber);
      if (reactantMapping.find(mapNum) != reactantMapping.end()) {
        const auto reactAtom = reactantMapping[mapNum];
        if (prodAtom->getChiralTag() != Atom::CHI_UNSPECIFIED &&
            prodAtom->getChiralTag() != Atom::CHI_OTHER) {
          if (reactAtom->getChiralTag() != Atom::CHI_UNSPECIFIED &&
              reactAtom->getChiralTag() != Atom::CHI_OTHER) {
            // both have stereochem specified, we're either preserving
            // or inverting
            if (reactAtom->getChiralTag() == prodAtom->getChiralTag()) {
              prodAtom->setProp(common_properties::molInversionFlag, 2);
            } else {
              // FIX: this is technically fragile: it should be checking
              // if the atoms both have tetrahedral chirality. However,
              // at the moment that's the only chirality available, so
              // there's no need to go monkeying around.
              prodAtom->setProp(common_properties::molInversionFlag, 1);
            }

            // FIX this should move out into a separate function
            // last thing to check here: if the ordering of the bonds
            // around the atom changed from reactants->products then we
            // may need to adjust the inversion flag
            int nSwaps = countSwaps(reactAtom, prodAtom);
            if (nSwaps >= 0 && nSwaps % 2) {
              auto mival = prodAtom->template getProp<int>(
                  common_properties::molInversionFlag);
              if (mival == 1) {
                prodAtom->setProp(common_properties::molInversionFlag, 2);
              } else if (mival == 2) {
                prodAtom->setProp(common_properties::molInversionFlag, 1);
              } else {
                CHECK_INVARIANT(false, "inconsistent molInversionFlag");
              }
            }
          } else {
            // stereochem in the product, but not in the reactant
            prodAtom->setProp(common_properties::molInversionFlag, 4);
          }
        } else if (reactantMapping[mapNum]->getChiralTag() !=
                       Atom::CHI_UNSPECIFIED &&
                   reactantMapping[mapNum]->getChiralTag() != Atom::CHI_OTHER) {
          // stereochem in the reactant, but not the product:
          prodAtom->setProp(common_properties::molInversionFlag, 3);
        }
      } else {
        // introduction of new stereocenter by the reaction
        prodAtom->setProp(common_properties::molInversionFlag, 4);
      }
    }
  }
}
}  // namespace

int countSwapsBetweenReactantAndProduct(const Atom *reactAtom,
                                        const Atom *prodAtom) {
  PRECONDITION(reactAtom, "bad atom");
  PRECONDITION(prodAtom, "bad atom");
  return countSwaps<const ROMol>({reactAtom->getOwningMol(), reactAtom},
                                 {prodAtom->getOwningMol(), prodAtom});
}

void updateProductsStereochem(ChemicalReaction *rxn) {
  updateInversionFlags<ROMol>(*rxn);
}
void updateProductsStereochem(RDMolReaction &rxn) {
  updateInversionFlags<RDMol>(rxn);
}

namespace {

template <class MolPtr>
void removeMappingNumbersFromReactionMoleculeTemplate(
    const std::vector<MolPtr> &molVec) {
  for (const auto &mol : molVec) {
    for (const auto atom : MolHandle(*mol).atoms()) {
      if (atom->hasProp(common_properties::molAtomMapNumber)) {
        atom->clearProp(common_properties::molAtomMapNumber);
      }
    }
  }
}

}  // namespace

void removeMappingNumbersFromReactions(const ChemicalReaction &rxn) {
  removeMappingNumbersFromReactionMoleculeTemplate(rxn.getAgents());
  removeMappingNumbersFromReactionMoleculeTemplate(rxn.getProducts());
  removeMappingNumbersFromReactionMoleculeTemplate(rxn.getReactants());
}
void removeMappingNumbersFromReactions(RDMolReaction &rxn) {
  removeMappingNumbersFromReactionMoleculeTemplate(rxn.getAgents());
  removeMappingNumbersFromReactionMoleculeTemplate(rxn.getProducts());
  removeMappingNumbersFromReactionMoleculeTemplate(rxn.getReactants());
}

}  // namespace RDKit
