//
//  Copyright (c) 2014-2023, Novartis Institutes for BioMedical Research Inc.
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
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/QueryOps.h>
#include <boost/dynamic_bitset.hpp>
#include <map>
#include <algorithm>
#include <optional>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include "GraphMol/ChemReactions/ReactionRunner.h"
#include <RDGeneral/Invariant.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>

namespace RDKit {
using Shared::AtomHandle;
using Shared::BondHandle;
using Shared::MolHandle;

typedef std::vector<MatchVectType> VectMatchVectType;
typedef std::vector<VectMatchVectType> VectVectMatchVectType;

namespace {
const std::string WAS_DUMMY =
    "was_dummy";  // was the atom originally a dummy in product

// Intended as a temporary mark, will be removed from final reaction products.
const std::string _UnknownStereoRxnBond = "_UnknownStereoRxnBond";

//! The type of a product made from a template of type \c Mol.
template <class Mol>
using ProductOf = std::conditional_t<std::is_same_v<Mol, RDMol>, RDMol, RWMol>;

//! The type of the pointers that a reaction holds its templates by, and gives
//! its products by.
template <class Mol>
using MolPtr = std::conditional_t<std::is_same_v<Mol, RDMol>,
                                  std::shared_ptr<RDMol>, ROMOL_SPTR>;

//! The pointers to the molecules, without a share in them.
std::vector<const ROMol *> pointersTo(const MOL_SPTR_VECT &mols) {
  std::vector<const ROMol *> res;
  res.reserve(mols.size());
  for (const auto &mol : mols) {
    res.push_back(mol.get());
  }
  return res;
}

// The steps below depend on how each molecule type stores its queries.

//! Adds a copy of an atom, without its query, to the molecule.
AtomHandle<RWMol> addAtomWithoutQuery(MolHandle<RWMol> mol,
                                      AtomHandle<const ROMol> atom) {
  auto *newAtom = new Atom(*atom.descriptor());
  mol.mol().addAtom(newAtom, false, true);
  return {mol.mol(), newAtom};
}
AtomHandle<RDMol> addAtomWithoutQuery(MolHandle<RDMol> mol,
                                      AtomHandle<const RDMol> atom) {
  const auto atomIdx = mol.mol().addAtom(atom.mol(), atom.descriptor());
  mol.mol().setAtomQuery(atomIdx, nullptr);
  return mol.getAtomWithIdx(atomIdx);
}

//! Adds a copy of an atom, with any query, to the molecule.
AtomHandle<RWMol> addAtomCopy(MolHandle<RWMol> mol,
                              AtomHandle<const ROMol> atom) {
  Atom *newAtom = nullptr;
  if (!atom->hasQuery()) {
    newAtom = new Atom(*atom.descriptor());
  } else {
    newAtom =
        new QueryAtom(dynamic_cast<const QueryAtom &>(*atom.descriptor()));
  }
  mol.mol().addAtom(newAtom, false, true);
  return {mol.mol(), newAtom};
}
AtomHandle<RDMol> addAtomCopy(MolHandle<RDMol> mol,
                              AtomHandle<const RDMol> atom) {
  return mol.getAtomWithIdx(mol.mol().addAtom(atom.mol(), atom.descriptor()));
}

//! Gives an atom the query of another.
void copyAtomQuery(AtomHandle<RWMol> to, AtomHandle<const ROMol> from) {
  // finally: if the reactant atom is a query we should copy over the
  // query information. We need to replace the atom to do this
  QueryAtom newAtom(*to.descriptor());
  newAtom.setQuery(from->getQuery()->copy());
  // replaceAtom copies
  to.mol().replaceAtom(to->getIdx(), &newAtom);
}
void copyAtomQuery(AtomHandle<RDMol> to, AtomHandle<const RDMol> from) {
  to.mol().setAtomQuery(
      to.descriptor(),
      std::unique_ptr<RDMol::QUERYATOM_QUERY>(from->getQuery()->copy()));
}

//! Gives a bond the type and query of another, and nothing else of either.
void replaceWithQueryBond(BondHandle<RWMol> to, BondHandle<const ROMol> from) {
  QueryBond qBond(from->getBondType());
  qBond.setQuery(from->getQuery()->copy());
  // replaceBond copies, so we are safe passing a pointer
  // to a local:
  to.mol().replaceBond(to->getIdx(), &qBond);
}
void replaceWithQueryBond(BondHandle<RDMol> to, BondHandle<const RDMol> from) {
  to.mol().replaceBond(to.descriptor(), from.mol(), from.descriptor());
  to->clearStereoAtoms();
  to->setStereo(Bond::BondStereo::STEREONONE);
  to->setBondDir(Bond::BondDir::NONE);
  to->setIsConjugated(false);
}

//! Gives the molecule a conformer.
void addConformer(RWMol &mol, std::unique_ptr<Conformer> conformer) {
  mol.addConformer(conformer.release(), true);
}
void addConformer(RDMol &mol, std::unique_ptr<Conformer> conformer) {
  std::vector<double> positions;
  positions.reserve(3 * mol.getNumAtoms());
  for (const auto &position : conformer->getPositions()) {
    positions.insert(positions.end(), {position.x, position.y, position.z});
  }
  mol.addConformer(positions.data(), -1, conformer->is3D());
}
}  // namespace

namespace ReactionRunnerUtils {

struct ReactantProductAtomMapping {
  ReactantProductAtomMapping(unsigned lenghtBitSet) {
    mappedAtoms.resize(lenghtBitSet);
    skippedAtoms.resize(lenghtBitSet);
  }

  boost::dynamic_bitset<> mappedAtoms;
  boost::dynamic_bitset<> skippedAtoms;
  std::map<unsigned int, std::vector<unsigned int>> reactProdAtomMap;
  std::map<unsigned int, unsigned int> prodReactAtomMap;
  std::map<unsigned int, unsigned int> prodAtomBondMap;

  // maps (atom map number,atom map number) pairs in the reactant template
  // to whether or not they are bonded in the template.
  std::map<std::pair<unsigned int, unsigned int>, unsigned int>
      reactantTemplateAtomBonds;
};

namespace {

//! returns whether or not all reactants matched
const unsigned int MatchAll = UINT_MAX;

/**
 * A storage class to find and store a StereoBond End Atom's
 * corresponding anchor and non-anchor neighbors.
 *
 * The class is agnostic about the stereo type of the bond (E/Z or CIS/TRANS)
 */
template <class Mol>
class StereoBondEndCap {
 private:
  unsigned m_anchor;
  AtomHandle<const Mol> m_nonAnchor;

  StereoBondEndCap() = delete;
  StereoBondEndCap(const StereoBondEndCap &) = delete;
  StereoBondEndCap &operator=(const StereoBondEndCap &) = delete;

 public:
  StereoBondEndCap(AtomHandle<const Mol> atom,
                   AtomHandle<const Mol> otherDblBndAtom,
                   const unsigned stereoAtomIdx)
      : m_anchor(stereoAtomIdx) {
    PRECONDITION(atom, "no atom");
    PRECONDITION(otherDblBndAtom, "no atom");
    PRECONDITION(atom->getTotalDegree() <= 3,
                 "Stereo Bond extremes must have less than four neighbors");

    const unsigned otherIdx = otherDblBndAtom->getIdx();
    for (const auto nbr : atom->neighbors()) {
      if (nbr->getIdx() != otherIdx && nbr->getIdx() != stereoAtomIdx) {
        m_nonAnchor = nbr;
        break;
      }
    }
  }

  StereoBondEndCap(StereoBondEndCap &&) = default;
  StereoBondEndCap &operator=(StereoBondEndCap &&) = default;

  bool hasNonAnchor() const { return bool(m_nonAnchor); }
  unsigned getAnchorIdx() const { return m_anchor; }
  unsigned getNonAnchorIdx() const { return m_nonAnchor->getIdx(); }

  std::pair<UINT_VECT, bool> getProductAnchorCandidates(
      ReactantProductAtomMapping *mapping) {
    auto &react2Prod = mapping->reactProdAtomMap;

    bool swapStereo = false;
    auto newAnchorMatches = react2Prod.find(getAnchorIdx());
    if (newAnchorMatches != react2Prod.end()) {
      // The corresponding StereoAtom exists in the product
      return {newAnchorMatches->second, swapStereo};

    } else if (hasNonAnchor()) {
      // The non-StereoAtom neighbor exists in the product
      newAnchorMatches = react2Prod.find(getNonAnchorIdx());
      if (newAnchorMatches != react2Prod.end()) {
        swapStereo = true;
        return {newAnchorMatches->second, swapStereo};
      }
    }
    // None of the neighbors survived the reaction
    return {{}, swapStereo};
  }
};
}  // namespace

template <class Mol, class Params>
VectMatchVectType getReactantMatchesToTemplate(const Mol &reactant,
                                               const Mol &templ,
                                               unsigned int maxMatches,
                                               const Params &ssparams) {
  // NOTE that we are *not* uniquifying the results.
  //   This is because we need multiple matches in reactions. For example,
  //   The ring-closure coded as:
  //     [C:1]=[C:2] + [C:3]=[C:4][C:5]=[C:6] ->
  //     [C:1]1[C:2][C:3][C:4]=[C:5][C:6]1
  //   should give 4 products here:
  //     [Cl]C=C + [Br]C=CC=C ->
  //       [Cl]C1C([Br])C=CCC1
  //       [Cl]C1CC(Br)C=CC1
  //       C1C([Br])C=CCC1[Cl]
  //       C1CC([Br])C=CC1[Cl]
  //   Yes, in this case there are only 2 unique products, but that's
  //   a factor of the reactants' symmetry.
  //
  //   There's no particularly straightforward way of solving this problem
  //   of recognizing cases where we should give all matches and cases where we
  //   shouldn't; it's safer to just produce everything and let the caller deal
  //   with uniquifying their results.
  VectMatchVectType res;

  Params ssps = ssparams;
  ssps.uniquify = false;
  ssps.maxMatches = maxMatches;
  auto matchesHere = SubstructMatch(reactant, templ, ssps);
  res.reserve(matchesHere.size());
  for (const auto &match : matchesHere) {
    bool keep = true;
    for (const auto &pr : match) {
      if (MolHandle(reactant).getAtomWithIdx(pr.second)->hasProp(
              common_properties::_protected)) {
        keep = false;
        break;
      }
    }
    if (keep) {
      res.push_back(std::move(match));
    }
  }
  return res;
}

template <class Mol, class Reaction>
bool getReactantMatches(const std::vector<const Mol *> &reactants,
                        const Reaction &rxn,
                        VectVectMatchVectType &matchesByReactant,
                        unsigned int maxMatches,
                        unsigned int matchSingleReactant = MatchAll) {
  PRECONDITION(reactants.size() == rxn.getNumReactantTemplates(),
               "reactant size mismatch");

  matchesByReactant.clear();
  matchesByReactant.resize(reactants.size());

  bool res = true;
  for (unsigned int i = 0; i < rxn.getNumReactantTemplates(); i++) {
    if (matchSingleReactant == MatchAll || matchSingleReactant == i) {
      auto matches = getReactantMatchesToTemplate<Mol>(
          *reactants[i], *rxn.getReactants()[i], maxMatches,
          rxn.getSubstructParams());
      if (matches.empty()) {
        // no point continuing if we don't match one of the reactants:
        res = false;
        break;
      }
      matchesByReactant[i] = std::move(matches);
    }
  }
  return res;
}  // end of getReactantMatches()

// Return false if maxProducts has been hit...
//  Otherwise we can't tell if we were stopped exactly
//  or were terminated.
bool recurseOverReactantCombinations(
    const VectVectMatchVectType &matchesByReactant,
    VectVectMatchVectType &matchesPerProduct, unsigned int level,
    VectMatchVectType combination, unsigned int maxProducts) {
  unsigned int nReactants = matchesByReactant.size();
  URANGE_CHECK(level, nReactants);
  PRECONDITION(combination.size() == nReactants, "bad combination size");

  if (maxProducts && matchesPerProduct.size() >= maxProducts) {
    return false;
  }

  bool keepGoing = true;
  for (auto reactIt = matchesByReactant[level].begin();
       reactIt != matchesByReactant[level].end(); ++reactIt) {
    VectMatchVectType prod = combination;
    prod[level] = *reactIt;
    if (level == nReactants - 1) {
      // this is the bottom of the recursion:
      if (maxProducts && matchesPerProduct.size() >= maxProducts) {
        keepGoing = false;
        break;
      }
      matchesPerProduct.push_back(prod);

    } else {
      keepGoing = recurseOverReactantCombinations(
          matchesByReactant, matchesPerProduct, level + 1, prod, maxProducts);
    }
  }
  return keepGoing;
}  // end of recurseOverReactantCombinations

template <class Product, class Mol>
void updateImplicitAtomProperties(AtomHandle<Product> prodAtom,
                                  AtomHandle<Mol> reactAtom) {
  PRECONDITION(prodAtom, "no product atom");
  PRECONDITION(reactAtom, "no reactant atom");
  if (prodAtom->getAtomicNum() != reactAtom->getAtomicNum()) {
    // if we changed atom identity all bets are off, just
    // return
    return;
  }
  if (!prodAtom->hasProp(common_properties::_QueryFormalCharge)) {
    prodAtom->setFormalCharge(reactAtom->getFormalCharge());
  }
  if (!prodAtom->hasProp(common_properties::_QueryIsotope)) {
    prodAtom->setIsotope(reactAtom->getIsotope());
  }
  if (!prodAtom->hasProp(common_properties::_ReactionDegreeChanged)) {
    if (!prodAtom->hasProp(common_properties::_QueryHCount)) {
      prodAtom->setNumExplicitHs(reactAtom->getNumExplicitHs());
      prodAtom->setNoImplicit(reactAtom->getNoImplicit());
    }
  }
}

void generateReactantCombinations(
    const VectVectMatchVectType &matchesByReactant,
    VectVectMatchVectType &matchesPerProduct, unsigned int maxProducts) {
  matchesPerProduct.clear();
  VectMatchVectType tmp;
  tmp.clear();
  tmp.resize(matchesByReactant.size());
  if (!recurseOverReactantCombinations(matchesByReactant, matchesPerProduct, 0,
                                       tmp, maxProducts)) {
    BOOST_LOG(rdWarningLog) << "Maximum product count hit " << maxProducts
                            << ", stopping reaction early...\n";
  }
}  // end of generateReactantCombinations()

template <class TemplateMol, class Mol>
bool updatePropsFromImplicitProps(AtomHandle<TemplateMol> templateAtom,
                                  AtomHandle<Mol> atom) {
  PRECONDITION(templateAtom, "no atom");
  PRECONDITION(atom, "no atom");
  bool res = false;
  int val;
  if (templateAtom->getPropIfPresent(common_properties::_QueryFormalCharge,
                                     val) &&
      val != atom->getFormalCharge()) {
    atom->setFormalCharge(val);
    res = true;
  }
  unsigned int uval;
  if (templateAtom->getPropIfPresent(common_properties::_QueryHCount, uval)) {
    if (!atom->getNoImplicit() || atom->getNumExplicitHs() != uval) {
      atom->setNumExplicitHs(uval);
      atom->setNoImplicit(true);  // this was github #1544
      res = true;
    }
  }
  if (templateAtom->getPropIfPresent(common_properties::_QueryMass, uval)) {
    // FIX: technically should do something with this
    // atom->setMass(val);
  }
  if (templateAtom->getPropIfPresent(common_properties::_QueryIsotope, uval) &&
      uval != atom->getIsotope()) {
    atom->setIsotope(uval);
    res = true;
  }
  return res;
}

//! The body of convertTemplateToMol.
template <class Mol>
std::unique_ptr<ProductOf<Mol>> templateToMol(const Mol &prodTemplate) {
  auto res = std::make_unique<ProductOf<Mol>>();
  const MolHandle resHandle(*res);

  // --------- --------- --------- --------- --------- ---------
  // Initialize by making a copy of the product template as a normal molecule.
  // NOTE that we can't just use a normal copy because we do not want to end up
  // with query atoms or bonds in the product.

  // copy in the atoms:
  for (const auto oAtom : MolHandle(prodTemplate).atoms()) {
    const auto newAtom = addAtomWithoutQuery(resHandle, oAtom);
    int mapNum;
    if (newAtom->getPropIfPresent(common_properties::molAtomMapNumber,
                                  mapNum)) {
      // set bookmarks for the mapped atoms:
      resHandle.setAtomBookmark(newAtom, mapNum);
      // now clear the molAtomMapNumber property so that it doesn't
      // end up in the products (this was bug 3140490):
      newAtom->clearProp(common_properties::molAtomMapNumber);
      newAtom->setProp(common_properties::reactionMapNum, mapNum);
    }

    newAtom->setChiralTag(Atom::CHI_UNSPECIFIED);
    // if the product-template atom has the inversion flag set
    // to 4 (=SET), then bring its stereochem over, otherwise we'll
    // ignore it:
    int iFlag;
    if (oAtom->getPropIfPresent(common_properties::molInversionFlag, iFlag)) {
      if (iFlag == 4) {
        newAtom->setChiralTag(oAtom->getChiralTag());
      }
    }

    // check for properties we need to set:
    updatePropsFromImplicitProps(newAtom, newAtom);
  }
  // and the bonds:
  for (const auto oldB : MolHandle(prodTemplate).bonds()) {
    resHandle.addBond(oldB->getBeginAtomIdx(), oldB->getEndAtomIdx(),
                      oldB->getBondType());
    // make sure we don't lose the bond dir information:
    const auto newB = resHandle.getBondWithIdx(res->getNumBonds() - 1);
    newB->setBondDir(oldB->getBondDir());
    // Special case/hack:
    //  The product has been processed by the SMARTS parser.
    //  The SMARTS parser tags unspecified bonds as single, but then adds
    //  a query so that they match single or double
    //  This caused Issue 1748846
    //   http://sourceforge.net/tracker/index.php?func=detail&aid=1748846&group_id=160139&atid=814650
    //  We need to fix that little problem now:
    if (oldB->hasQuery()) {
      //  remember that the product has been processed by the SMARTS parser.
      std::string queryDescription = oldB->getQuery()->getDescription();
      if (queryDescription == "BondOr" && oldB->getBondType() == Bond::SINGLE) {
        //  We need to fix that little problem now:
        if (newB->getBeginAtom()->getIsAromatic() &&
            newB->getEndAtom()->getIsAromatic()) {
          newB->setBondType(Bond::AROMATIC);
          newB->setIsAromatic(true);
        } else {
          newB->setBondType(Bond::SINGLE);
          newB->setIsAromatic(false);
        }
      } else if (queryDescription == "BondNull") {
        newB->setProp(common_properties::NullBond, 1);
      }
    }

    // Double bond stereo: if a double bond has at least one bond on each side,
    // and none of those has a direction, then mark it as unknown stereo to have
    // it reset later on. This has to be done before the reactant atoms are
    // added,
    if (oldB->getBondType() == Bond::BondType::DOUBLE) {
      const auto startAtom = oldB->getBeginAtom();
      const auto endAtom = oldB->getEndAtom();

      if (startAtom->getDegree() > 1 && endAtom->getDegree() > 1 &&
          (!Chirality::getNeighboringDirectedBond(MolHandle(prodTemplate),
                                                  startAtom) ||
           !Chirality::getNeighboringDirectedBond(MolHandle(prodTemplate),
                                                  endAtom))) {
        newB->setProp(_UnknownStereoRxnBond, 1);
      }
    }

    // copy properties over:
    bool preserveExisting = true;
    newB->updateProps(oldB, preserveExisting);
  }
  return res;
}  // end of templateToMol()

RWMOL_SPTR convertTemplateToMol(const ROMOL_SPTR prodTemplateSptr) {
  return RWMOL_SPTR(templateToMol(*prodTemplateSptr).release());
}

template <class Mol, class Product>
ReactantProductAtomMapping *getAtomMappingsReactantProduct(
    const MatchVectType &match, const Mol &reactantTemplate,
    MolHandle<Product> product, unsigned numReactAtoms) {
  auto *mapping = new ReactantProductAtomMapping(numReactAtoms);

  // keep track of which mapped atoms in the reactant template are bonded to
  // each other.
  // This is part of the fix for #1387
  {
    for (const auto bond : MolHandle(reactantTemplate).bonds()) {
      // this will put in pairs with 0s for things that aren't mapped, but we
      // don't care about that
      int a1mapidx = bond->getBeginAtom()->getAtomMapNum();
      int a2mapidx = bond->getEndAtom()->getAtomMapNum();
      if (a1mapidx > a2mapidx) {
        std::swap(a1mapidx, a2mapidx);
      }
      mapping->reactantTemplateAtomBonds[std::make_pair(a1mapidx, a2mapidx)] =
          1;
    }
  }

  for (const auto &i : match) {
    const auto templateAtom =
        MolHandle(reactantTemplate).getAtomWithIdx(i.first);
    int molAtomMapNumber;
    if (templateAtom->getPropIfPresent(common_properties::molAtomMapNumber,
                                       molAtomMapNumber)) {
      if (product->hasAtomBookmark(molAtomMapNumber)) {
        for (const auto &a :
             product->getAllAtomsWithBookmark(molAtomMapNumber)) {
          unsigned int pIdx = a->getIdx();
          mapping->reactProdAtomMap[i.second].push_back(pIdx);
          mapping->mappedAtoms[i.second] = 1;
          CHECK_INVARIANT(pIdx < product->getNumAtoms(), "yikes!");
          mapping->prodReactAtomMap[pIdx] = i.second;
        }
      } else {
        // this skippedAtom has an atomMapNumber, but it's not in this product
        // (it's either in another product or it's not mapped at all).
        mapping->skippedAtoms[i.second] = 1;
      }
    } else {
      // This skippedAtom appears in the match, but not in a product:
      mapping->skippedAtoms[i.second] = 1;
    }
  }
  return mapping;
}

namespace {
template <class Product>
unsigned reactProdMapAnchorIdx(MolHandle<Product> pMol,
                               AtomHandle<Product> atom,
                               const RDKit::UINT_VECT &pMatches) {
  PRECONDITION(atom, "no atom");
  if (pMatches.size() == 1) {
    return pMatches[0];
  }

  const unsigned atomIdx = atom->getIdx();

  auto areAtomsBonded = [&pMol, atomIdx](const unsigned &pAnchor) {
    return bool(pMol.getBondBetweenAtoms(atomIdx, pAnchor));
  };

  auto match = std::find_if(pMatches.begin(), pMatches.end(), areAtomsBonded);

  CHECK_INVARIANT(match != pMatches.end(), "match not found");
  return *match;
}

template <class Product, class Mol>
void forwardReactantBondStereo(ReactantProductAtomMapping *mapping,
                               MolHandle<Product> product,
                               BondHandle<Product> pBond,
                               BondHandle<const Mol> rBond) {
  PRECONDITION(mapping, "no mapping");
  PRECONDITION(pBond, "no bond");
  PRECONDITION(rBond, "no bond");
  PRECONDITION(rBond->getStereo() > Bond::BondStereo::STEREOANY,
               "bond in reactant must have defined stereo");

  auto &prod2React = mapping->prodReactAtomMap;

  const auto rStart = rBond->getBeginAtom();
  const auto rEnd = rBond->getEndAtom();
  const auto rStereoAtoms = Chirality::findStereoAtoms(rBond);
  if (rStereoAtoms.size() != 2) {
    BOOST_LOG(rdWarningLog)
        << "WARNING: neither stereo atoms nor CIP codes found for double bond. "
           "Stereochemistry info will not be propagated to product."
        << std::endl;
    pBond->setStereo(Bond::BondStereo::STEREONONE);
    return;
  }

  StereoBondEndCap<Mol> start(rStart, rEnd, rStereoAtoms[0]);
  StereoBondEndCap<Mol> end(rEnd, rStart, rStereoAtoms[1]);

  // The bond might be matched backwards in the reaction
  if (prod2React[pBond->getBeginAtomIdx()] == rEnd->getIdx()) {
    std::swap(start, end);
  } else if (prod2React[pBond->getBeginAtomIdx()] != rStart->getIdx()) {
    throw std::logic_error("Reactant and Product bond ends do not match");
  }

  /**
   *  The reactants stereo can be transmitted in three similar ways:
   *
   * 1. Survival of both stereoatoms: direct forwarding happens, i.e.,
   *
   *    C/C=C/[Br] in reaction [C:1]=[C:2]>>[Si:1]=[C:2]:
   *
   *    C/C=C/[Br] >> C/Si=C/[Br], C/C=Si/[Br] (2 product sets)
   *
   *    Both stereoatoms exist unaltered in both product sets, so we can forward
   *    the same bond stereochemistry (trans) and set the stereoatoms in the
   *    product to the mapped indexes of the stereoatoms in the reactant.
   *
   * 2. Survival of both anti-stereoatoms: as this pair is symmetric to the
   *    stereoatoms, direct forwarding also happens in this case, i.e.,
   *
   *    Cl/C(C)=C(/Br)F in reaction
   *        [Cl:4][C:1]=[C:2][Br:3]>>[C:1]=[C:2].[Br:3].[Cl:4]:
   *      Cl/C(C)=C(/Br)F >> C/C=C/F + Br + Cl
   *
   *    Both stereoatoms in the reactant are split from the molecule,
   *    but the anti-stereoatoms remain in it. Since these have symmetrical
   *    orientation to the stereoatoms, we can use these (their mapped
   *    equivalents) as stereoatoms in the product and use the same
   *    stereochemistry label (trans).
   *
   * 3. Survival of a mixed pair stereoatom-anti-stereoatom: such a pair
   *    defines the opposite stereochemistry to the one labeled on the
   *    reactant, but it is also valid, as long ase we use the properly mapped
   *    indexes:
   *
   *    Cl/C(C)=C(/Br)F in reaction [Cl:4][C:1]=[C:2][Br:3]>>[C:1]=[C:2].[Br:3]:
   *
   *        Cl/C(C)=C(/Br)F >> C/C=C/F + Br
   *
   *    In this case, one of the stereoatoms is conserved, and the other one is
   *    switched to the other neighbor at the same end of the bond as the
   *    non-conserved stereoatom. Since the reference changed, the
   *    stereochemistry label needs to be flipped too: in this case, the
   *    reactant was trans, and the product will be cis.
   *
   *    Reaction [Cl:4][C:1]=[C:2][Br:3]>>[C:1]=[C:2].[Cl:4] would have the same
   *    effect, with the only difference that the non-conserved stereoatom would
   *    be the one at the opposite end of the reactant.
   */
  auto pStartAnchorCandidates = start.getProductAnchorCandidates(mapping);
  auto pEndAnchorCandidates = end.getProductAnchorCandidates(mapping);

  // The reaction has invalidated the reactant's stereochemistry
  if (pStartAnchorCandidates.first.empty() ||
      pEndAnchorCandidates.first.empty()) {
    return;
  }

  unsigned pStartAnchorIdx = reactProdMapAnchorIdx(
      product, pBond->getBeginAtom(), pStartAnchorCandidates.first);
  unsigned pEndAnchorIdx = reactProdMapAnchorIdx(product, pBond->getEndAtom(),
                                                 pEndAnchorCandidates.first);

  if (!product.getBondBetweenAtoms(pBond->getBeginAtomIdx(), pStartAnchorIdx) ||
      !product.getBondBetweenAtoms(pBond->getEndAtomIdx(), pEndAnchorIdx)) {
    BOOST_LOG(rdWarningLog) << "stereo atoms in input cannot be mapped to "
                               "output (atoms are no longer bonded)\n";
  } else {
    pBond->setStereoAtoms(pStartAnchorIdx, pEndAnchorIdx);
    bool flipStereo =
        (pStartAnchorCandidates.second + pEndAnchorCandidates.second) % 2;

    if (rBond->getStereo() == Bond::BondStereo::STEREOCIS ||
        rBond->getStereo() == Bond::BondStereo::STEREOZ) {
      if (flipStereo) {
        pBond->setStereo(Bond::BondStereo::STEREOTRANS);
      } else {
        pBond->setStereo(Bond::BondStereo::STEREOCIS);
      }
    } else {
      if (flipStereo) {
        pBond->setStereo(Bond::BondStereo::STEREOCIS);
      } else {
        pBond->setStereo(Bond::BondStereo::STEREOTRANS);
      }
    }
  }
}

template <class Product>
void translateProductStereoBondDirections(BondHandle<Product> pBond,
                                          BondHandle<Product> start,
                                          BondHandle<Product> end) {
  PRECONDITION(pBond, "no bond");
  PRECONDITION(start && end && Chirality::hasStereoBondDir(start) &&
                   Chirality::hasStereoBondDir(end),
               "Both neighboring bonds must have bond directions");

  unsigned pStartAnchorIdx = start->getOtherAtomIdx(pBond->getBeginAtomIdx());
  unsigned pEndAnchorIdx = end->getOtherAtomIdx(pBond->getEndAtomIdx());

  pBond->setStereoAtoms(pStartAnchorIdx, pEndAnchorIdx);

  bool sameDir = start->getBondDir() == end->getBondDir();

  if (start->getBeginAtom() == pBond->getBeginAtom()) {
    sameDir = !sameDir;
  }
  if (end->getBeginAtom() != pBond->getEndAtom()) {
    sameDir = !sameDir;
  }

  if (sameDir) {
    pBond->setStereo(Bond::BondStereo::STEREOTRANS);
  } else {
    pBond->setStereo(Bond::BondStereo::STEREOCIS);
  }
}

/**
 * Core of the double bond stereochemistry handling (the first stereo check on
 * the product template does actually happen in convertTemplateToMol()).
 *
 * Stereo in the product templates (defined by bond directions) will override
 * the one in the reactants.
 *
 * Each double bond will be checked against the following rules:
 * 1- if product bond is marked as unknown, set it to STEREONONE (it is either
 * not a stereo bond, or we don't have information to determine whether it
 * should be STEREOANY) and skip to the next one.
 * 2- if the product has bond directions set, deduce the final stereochemistry
 * from them.
 * 3- if there are no bond directions, check the atom mapping in the reaction to
 * see if the reactant's stereochemistry is preserved.
 * 4- in any other case, keep the STEREONONE label.
 */
template <class Product, class Mol>
void updateStereoBonds(MolHandle<Product> product,
                       MolHandle<const Mol> reactant,
                       ReactantProductAtomMapping *mapping) {
  for (const auto pBond : product->bonds()) {
    // We are only interested in double bonds
    if (pBond->getBondType() != Bond::BondType::DOUBLE) {
      continue;
    } else if (pBond->hasProp(_UnknownStereoRxnBond)) {
      pBond->setStereo(Bond::BondStereo::STEREONONE);
      pBond->clearProp(_UnknownStereoRxnBond);
      continue;
    }

    // Check if the reaction defined the stereo for the bond: SMARTS can only
    // use bond directions for this, and both sides of the double bond must have
    // them, else they will be ignored, as there is no reference to decide the
    // stereo.
    const auto pBondStartDirBond =
        Chirality::getNeighboringDirectedBond(product, pBond->getBeginAtom());
    const auto pBondEndDirBond =
        Chirality::getNeighboringDirectedBond(product, pBond->getEndAtom());
    if (pBondStartDirBond && pBondEndDirBond) {
      translateProductStereoBondDirections(pBond, pBondStartDirBond,
                                           pBondEndDirBond);
    } else {
      // If the reaction did not specify the stereo, then we need to rely on the
      // atom mapping and use the reactant's stereo.

      // The atoms and the bond might have been added in the reaction
      const auto begIdxItr =
          mapping->prodReactAtomMap.find(pBond->getBeginAtomIdx());
      if (begIdxItr == mapping->prodReactAtomMap.end()) {
        continue;
      }
      const auto endIdxItr =
          mapping->prodReactAtomMap.find(pBond->getEndAtomIdx());
      if (endIdxItr == mapping->prodReactAtomMap.end()) {
        continue;
      }

      const auto rBond =
          reactant.getBondBetweenAtoms(begIdxItr->second, endIdxItr->second);

      if (rBond && rBond->getBondType() == Bond::BondType::DOUBLE) {
        // The bond might not have been present in the reactant, or its order
        // might have changed
        if (rBond->getStereo() > Bond::BondStereo::STEREOANY) {
          // If the bond had stereo, forward it
          forwardReactantBondStereo(mapping, product, pBond, rBond);
        } else if (rBond->getStereo() == Bond::BondStereo::STEREOANY) {
          pBond->setStereo(Bond::BondStereo::STEREOANY);
        }
      }
      // No stereo: Bond::BondStereo::STEREONONE
    }
  }
}
}  // namespace

template <class Product, class Mol>
void setReactantBondPropertiesToProduct(MolHandle<Product> product,
                                        MolHandle<const Mol> reactant,
                                        ReactantProductAtomMapping *mapping) {
  for (unsigned int bidx = 0; bidx < product->getNumBonds(); ++bidx) {
    auto pBond = product->getBondWithIdx(bidx);
    auto rBondBegin = mapping->prodReactAtomMap.find(pBond->getBeginAtomIdx());
    auto rBondEnd = mapping->prodReactAtomMap.find(pBond->getEndAtomIdx());

    if (rBondBegin == mapping->prodReactAtomMap.end() ||
        rBondEnd == mapping->prodReactAtomMap.end()) {
      continue;
    }

    // the bond is between two mapped atoms from this reactant:
    const auto rBond =
        reactant.getBondBetweenAtoms(rBondBegin->second, rBondEnd->second);
    if (!rBond) {
      continue;
    }
    if (!pBond->hasProp(common_properties::NullBond) &&
        !pBond->hasProp(common_properties::_MolFileBondQuery) &&
        !rBond->hasQuery()) {
      continue;
    }

    if (!rBond->hasQuery()) {
      pBond->setBondType(rBond->getBondType());
    } else {
      replaceWithQueryBond(pBond, rBond);
      pBond = product->getBondWithIdx(bidx);
    }
    if (rBond->getBondType() == Bond::DOUBLE &&
        rBond->getBondDir() == Bond::EITHERDOUBLE) {
      pBond->setBondDir(Bond::EITHERDOUBLE);
    }

    pBond->setIsAromatic(rBond->getIsAromatic());

    pBond->updateProps(rBond);
    if (pBond->hasProp(common_properties::NullBond)) {
      pBond->clearProp(common_properties::NullBond);
    }
  }
}

template <class Product>
void checkProductChirality(Atom::ChiralType reactantChirality,
                           AtomHandle<Product> productAtom) {
  const auto flagVal =
      productAtom->template getProp<int>(common_properties::molInversionFlag);
  switch (flagVal) {
    case 0:
      // reaction doesn't have anything to say about the chirality
      // FIX: should we clear the chirality or leave it alone? for now we leave
      // it alone
      productAtom->setChiralTag(reactantChirality);
      break;
    case 1:
      // reaction inverts chirality
      if (reactantChirality != Atom::CHI_TETRAHEDRAL_CW &&
          reactantChirality != Atom::CHI_TETRAHEDRAL_CCW) {
        BOOST_LOG(rdWarningLog)
            << "unsupported chiral type on reactant atom ignored\n";
      } else {
        productAtom->setChiralTag(reactantChirality);
        productAtom->invertChirality();
      }
      break;
    case 2:
      // reaction retains chirality:
      // retention: just set to the reactant
      productAtom->setChiralTag(reactantChirality);
      break;
    case 3:
      // reaction destroys chirality:
      // remove stereo
      productAtom->setChiralTag(Atom::CHI_UNSPECIFIED);
      break;
    case 4:
      // reaction creates chirality.
      // set stereo, so leave it the way it was in the product template
      break;
    default:
      BOOST_LOG(rdWarningLog) << "unrecognized chiral inversion/retention flag "
                                 "on product atom ignored\n";
  }
}

template <class Product, class Mol>
void setReactantAtomPropertiesToProduct(AtomHandle<Product> productAtom,
                                        AtomHandle<const Mol> reactantAtom,
                                        bool setImplicitProperties,
                                        unsigned int reactantId) {
  // which properties need to be set from the reactant?
  if (productAtom->getAtomicNum() <= 0 ||
      productAtom->hasProp(common_properties::_MolFileAtomQuery)) {
    productAtom->setAtomicNum(reactantAtom->getAtomicNum());
    productAtom->setIsAromatic(reactantAtom->getIsAromatic());
    // don't copy isotope information over from dummy atoms
    // (part of github #243) unless we're setting implicit properties,
    // in which case we do need to copy them in (github #1269)
    if (!setImplicitProperties) {
      productAtom->setIsotope(reactantAtom->getIsotope());
    }
    // remove dummy labels (if present)
    if (productAtom->hasProp(common_properties::dummyLabel)) {
      productAtom->clearProp(common_properties::dummyLabel);
    }
    if (productAtom->hasProp(common_properties::_MolFileRLabel)) {
      productAtom->clearProp(common_properties::_MolFileRLabel);
    }
    productAtom->setProp(WAS_DUMMY, true);
  } else {
    // remove bookkeeping labels (if present)
    if (productAtom->hasProp(WAS_DUMMY)) {
      productAtom->clearProp(WAS_DUMMY);
    }
  }
  productAtom->setProp(common_properties::reactantAtomIdx,
                       reactantAtom->getIdx());
  productAtom->setProp(common_properties::reactantIdx, reactantId);
  if (setImplicitProperties) {
    updateImplicitAtomProperties(productAtom, reactantAtom);
  }
  // One might be tempted to copy over the reactant atom's chirality into the
  // product atom if chirality is not specified on the product. This would be a
  // very bad idea because the order of bonds will almost certainly change on
  // the atom and the chirality is referenced to bond order.

  // --------- --------- --------- --------- --------- ---------
  // While we're here, set the stereochemistry
  // FIX: this should be free-standing, not in this function.
  if (reactantAtom->getChiralTag() != Atom::CHI_UNSPECIFIED &&
      reactantAtom->getChiralTag() != Atom::CHI_OTHER &&
      productAtom->hasProp(common_properties::molInversionFlag)) {
    checkProductChirality(reactantAtom->getChiralTag(), productAtom);
  }

  // copy over residue information if it's there. This was github #1632
  if (reactantAtom->getMonomerInfo()) {
    productAtom->setMonomerInfo(std::unique_ptr<AtomMonomerInfo>(
        reactantAtom->getMonomerInfo()->copy()));
  }
}

BondHandle<RWMol> addBondToProduct(BondHandle<const ROMol> origB,
                                   RWMol &product, unsigned int begAtomIdx,
                                   unsigned int endAtomIdx) {
  if (!origB->hasQuery()) {
    auto idx = product.addBond(begAtomIdx, endAtomIdx, origB->getBondType());
    return {product, product.getBondWithIdx(idx - 1)};
  } else {
    auto *qbond = new QueryBond(origB->getBondType());
    qbond->setBeginAtomIdx(begAtomIdx);
    qbond->setEndAtomIdx(endAtomIdx);
    qbond->setQuery(origB->getQuery()->copy());
    bool takeOwnership = true;
    product.addBond(qbond, takeOwnership);
    return {product, qbond};
  }
}
BondHandle<RDMol> addBondToProduct(BondHandle<const RDMol> origB,
                                   RDMol &product, unsigned int begAtomIdx,
                                   unsigned int endAtomIdx) {
  const auto *query = origB->getQuery();
  // an aromatic bond with a query makes neither itself nor its atoms aromatic
  const bool updateAromaticity = !query;
  product.addBond(begAtomIdx, endAtomIdx,
                  BondEnums::BondType(origB->getBondType()), updateAromaticity);
  const auto res = MolHandle(product).getBondWithIdx(product.getNumBonds() - 1);
  if (query) {
    res->setIsAromatic(false);
    product.setBondQuery(
        res->getIdx(), std::unique_ptr<RDMol::QUERYBOND_QUERY>(query->copy()));
  }
  product.getAtom(begAtomIdx).clearPropertyCache();
  product.getAtom(endAtomIdx).clearPropertyCache();
  return res;
}

template <class Mol, class Product>
void addMissingProductBonds(BondHandle<const Mol> origB,
                            MolHandle<Product> product,
                            ReactantProductAtomMapping *mapping) {
  unsigned int begIdx = origB->getBeginAtomIdx();
  unsigned int endIdx = origB->getEndAtomIdx();

  std::vector<unsigned> prodBeginIdxs = mapping->reactProdAtomMap[begIdx];
  std::vector<unsigned> prodEndIdxs = mapping->reactProdAtomMap[endIdx];
  CHECK_INVARIANT(prodBeginIdxs.size() == prodEndIdxs.size(),
                  "Different number of start-end points for product bonds.");
  for (unsigned i = 0; i < prodBeginIdxs.size(); i++) {
    addBondToProduct(origB, product.mol(), prodBeginIdxs.at(i),
                     prodEndIdxs.at(i));
  }
}

template <class Mol, class Product>
void addMissingProductAtom(AtomHandle<const Mol> reactAtom,
                           unsigned reactNeighborIdx, unsigned prodNeighborIdx,
                           MolHandle<Product> product,
                           MolHandle<const Mol> reactant,
                           ReactantProductAtomMapping *mapping,
                           unsigned int reactantId) {
  const auto newAtom = addAtomCopy(product, reactAtom);
  unsigned reactAtomIdx = reactAtom->getIdx();
  newAtom->setProp(common_properties::reactantAtomIdx, reactAtomIdx);
  newAtom->setProp(common_properties::reactantIdx, reactantId);
  unsigned productIdx = newAtom->getIdx();
  mapping->reactProdAtomMap[reactAtomIdx].push_back(productIdx);
  mapping->prodReactAtomMap[productIdx] = reactAtomIdx;
  // add the bonds
  const auto origB =
      reactant.getBondBetweenAtoms(reactNeighborIdx, reactAtomIdx);
  unsigned int begIdx = productIdx;
  unsigned int endIdx = prodNeighborIdx;
  if (origB->getBeginAtomIdx() == reactNeighborIdx) {
    std::swap(begIdx, endIdx);
  }
  const auto prodB = addBondToProduct(origB, product.mol(), begIdx, endIdx);
  if (origB->getBondType() == Bond::DOUBLE &&
      origB->getBondDir() == Bond::EITHERDOUBLE) {
    prodB->setBondDir(Bond::EITHERDOUBLE);
  }
  bool preserveExisting = true;
  prodB->updateProps(origB, preserveExisting);
}

template <class Mol, class Product>
void addReactantNeighborsToProduct(
    MolHandle<const Mol> reactant, AtomHandle<const Mol> reactantAtom,
    MolHandle<Product> product, boost::dynamic_bitset<> &visitedAtoms,
    std::vector<AtomHandle<const Mol>> &chiralAtomsToCheck,
    ReactantProductAtomMapping *mapping, unsigned int reactantId) {
  std::list<AtomHandle<const Mol>> atomStack;
  atomStack.push_back(reactantAtom);

  // std::cerr << "-------------------" << std::endl;
  // std::cerr << "  add reactant neighbors from: " << reactantAtom.getIdx()
  //           << std::endl;
  // #if 1
  //   product->updatePropertyCache(false);
  //   product->debugMol(std::cerr);
  //   std::cerr << "-------------------" << std::endl;
  // #endif

  while (!atomStack.empty()) {
    const auto lReactantAtom = atomStack.front();
    // std::cerr << "    front: " << lReactantAtom->getIdx() << std::endl;
    atomStack.pop_front();

    // each atom in the stack is guaranteed to already be in the product:
    CHECK_INVARIANT(mapping->reactProdAtomMap.find(lReactantAtom->getIdx()) !=
                        mapping->reactProdAtomMap.end(),
                    "reactant atom on traversal stack not present in product.");

    std::vector<unsigned> lReactantAtomProductIndex =
        mapping->reactProdAtomMap[lReactantAtom->getIdx()];
    unsigned lreactIdx = lReactantAtom->getIdx();
    visitedAtoms[lreactIdx] = 1;
    // Check our neighbors:
    for (const auto neighbor : lReactantAtom->neighbors()) {
      const auto nbrIdx = neighbor->getIdx();
      // Four possibilities here. The neighbor:
      //  0) has been visited already: do nothing
      //  1) is part of the match (thus already in the product): set a bond to
      //  it
      //  2) has been added: set a bond to it
      //  3) has not yet been added: add it, set a bond to it, and push it
      //     onto the stack
      // std::cerr << "       nbr: " << nbrIdx << std::endl;
      // std::cerr << "              visited: " << visitedAtoms[nbrIdx]
      //           << "  skipped: " << mapping->skippedAtoms[nbrIdx]
      //           << " mapped: " << mapping->mappedAtoms[nbrIdx]
      //           << " mappedO: " << mapping->mappedAtoms[lreactIdx] <<
      //           std::endl;
      if (!visitedAtoms[nbrIdx] && !mapping->skippedAtoms[nbrIdx]) {
        if (mapping->mappedAtoms[nbrIdx]) {
          // this is case 1 (neighbor in match); set a bond to the neighbor if
          // this atom
          // is not also in the match (match-match bonds were set when the
          // product template was
          // copied in to start things off).;
          if (!mapping->mappedAtoms[lreactIdx]) {
            CHECK_INVARIANT(mapping->reactProdAtomMap.find(nbrIdx) !=
                                mapping->reactProdAtomMap.end(),
                            "reactant atom not present in product.");
            const auto origB = reactant.getBondBetweenAtoms(lreactIdx, nbrIdx);
            addMissingProductBonds(origB, product, mapping);
          } else {
            // both mapped atoms are in the match.
            // they are bonded in the reactant (otherwise we wouldn't be here),
            //
            // If they do not have already have a bond in the product and did
            // not have one in the reactant template then set one here
            // If they do have a bond in the reactant template, then we
            // assume that this is an intentional bond break, so we don't do
            // anything
            //
            // this was github #1387
            unsigned prodBeginIdx = mapping->reactProdAtomMap[lreactIdx][0];
            unsigned prodEndIdx = mapping->reactProdAtomMap[nbrIdx][0];
            if (!product->getBondBetweenAtoms(prodBeginIdx, prodEndIdx)) {
              // They must be mapped
              CHECK_INVARIANT(
                  product->getAtomWithIdx(prodBeginIdx)
                          ->hasProp(common_properties::reactionMapNum) &&
                      product->getAtomWithIdx(prodEndIdx)
                          ->hasProp(common_properties::reactionMapNum),
                  "atoms should be mapped in product");
              int a1mapidx = product->getAtomWithIdx(prodBeginIdx)
                                 ->template getProp<int>(
                                     common_properties::reactionMapNum);
              int a2mapidx = product->getAtomWithIdx(prodEndIdx)
                                 ->template getProp<int>(
                                     common_properties::reactionMapNum);
              if (a1mapidx > a2mapidx) {
                std::swap(a1mapidx, a2mapidx);
              }
              if (mapping->reactantTemplateAtomBonds.find(
                      std::make_pair(a1mapidx, a2mapidx)) ==
                  mapping->reactantTemplateAtomBonds.end()) {
                const auto origB =
                    reactant.getBondBetweenAtoms(lreactIdx, nbrIdx);
                addMissingProductBonds(origB, product, mapping);
              }
            }
          }
        } else if (mapping->reactProdAtomMap.find(nbrIdx) !=
                   mapping->reactProdAtomMap.end()) {
          // case 2, the neighbor has been added and we just need to set a bond
          // to it:
          const auto origB = reactant.getBondBetweenAtoms(lreactIdx, nbrIdx);
          addMissingProductBonds(origB, product, mapping);
        } else {
          // case 3, add the atom, a bond to it, and push the atom onto the
          // stack
          for (unsigned int i : lReactantAtomProductIndex) {
            addMissingProductAtom(neighbor, lreactIdx, i, product, reactant,
                                  mapping, reactantId);
          }
          // update the stack:
          atomStack.push_back(neighbor);
          // if the atom is chiral, we need to check its bond ordering later:
          if (neighbor->getChiralTag() != Atom::CHI_UNSPECIFIED) {
            chiralAtomsToCheck.push_back(neighbor);
          }
        }
      }
    }
  }  // end of atomStack traversal
}

template <class Mol, class Product>
void checkAndCorrectChiralityOfMatchingAtomsInProduct(
    MolHandle<const Mol> reactant, unsigned reactantAtomIdx,
    AtomHandle<const Mol> reactantAtom, MolHandle<Product> product,
    ReactantProductAtomMapping *mapping) {
  for (unsigned i = 0; i < mapping->reactProdAtomMap[reactantAtomIdx].size();
       i++) {
    unsigned productAtomIdx = mapping->reactProdAtomMap[reactantAtomIdx][i];
    const auto productAtom = product->getAtomWithIdx(productAtomIdx);

    int inversionFlag = 0;
    productAtom->getPropIfPresent(common_properties::molInversionFlag,
                                  inversionFlag);
    // if stereochemistry wasn't present in the reactant or if we're
    // either creating or destroying stereo we don't mess with this
    if (reactantAtom->getChiralTag() == Atom::CHI_UNSPECIFIED ||
        reactantAtom->getChiralTag() == Atom::CHI_OTHER || inversionFlag > 2) {
      continue;
    }

    // we can only do something sensible here if the degree in the reactants
    // and products differs by at most one
    if (reactantAtom->getDegree() < 3 || productAtom->getDegree() < 3 ||
        std::abs(static_cast<int>(reactantAtom->getDegree()) -
                 static_cast<int>(productAtom->getDegree())) > 1) {
      continue;
    }
    unsigned int nUnknown = 0;
    // get the order of the bonds around the atom in the reactant:
    INT_LIST rOrder;
    for (const auto rBond : reactantAtom->bonds()) {
      rOrder.push_back(rBond->getIdx());
    }
    INT_LIST pOrder;
    for (const auto nbr : productAtom->neighbors()) {
      const auto nbri = nbr->getIdx();
      if (mapping->prodReactAtomMap.find(nbri) ==
              mapping->prodReactAtomMap.end() ||
          !reactant.getBondBetweenAtoms(reactantAtom->getIdx(),
                                        mapping->prodReactAtomMap[nbri])) {
        ++nUnknown;
        // if there's more than one bond in the product that doesn't
        // correspond to anything in the reactant, we're also doomed
        if (nUnknown > 1) {
          break;
        }
        // otherwise, add a -1 to the bond order that we'll fill in later
        pOrder.push_back(-1);
      } else {
        const auto rBond = reactant.getBondBetweenAtoms(
            reactantAtom->getIdx(), mapping->prodReactAtomMap[nbri]);
        CHECK_INVARIANT(rBond, "expected reactant bond not found");
        pOrder.push_back(rBond->getIdx());
      }
    }
    if (nUnknown == 1) {
      if (reactantAtom->getDegree() == productAtom->getDegree()) {
        // there's a reactant bond that hasn't yet been accounted for:
        int unmatchedBond = -1;

        for (const auto rBond : reactantAtom->bonds()) {
          if (std::find(pOrder.begin(), pOrder.end(), rBond->getIdx()) ==
              pOrder.end()) {
            unmatchedBond = rBond->getIdx();
            break;
          }
        }
        // what must be true at this point:
        //  1) there's a -1 in pOrder that we'll substitute for
        //  2) unmatchedBond contains the index of the substitution
        auto bPos = std::find(pOrder.begin(), pOrder.end(), -1);
        if (unmatchedBond >= 0 && bPos != pOrder.end()) {
          *bPos = unmatchedBond;
        }
        nUnknown = 0;
        CHECK_INVARIANT(
            std::find(pOrder.begin(), pOrder.end(), -1) == pOrder.end(),
            "extra unmapped atom");
      } else if (productAtom->getDegree() > reactantAtom->getDegree()) {
        // the product has an extra bond. we can just remove the -1 from the
        // list:
        auto bPos = std::find(pOrder.begin(), pOrder.end(), -1);
        pOrder.erase(bPos);
        nUnknown = 0;
        CHECK_INVARIANT(
            std::find(pOrder.begin(), pOrder.end(), -1) == pOrder.end(),
            "extra unmapped atom");
      }
    }
    if (!nUnknown) {
      if (reactantAtom->getDegree() > productAtom->getDegree()) {
        // we lost a bond from the reactant.
        // we can just remove the unmatched reactant bond from the list
        auto rOrderIter = rOrder.begin();
        while (rOrderIter != rOrder.end() && rOrder.size() > pOrder.size()) {
          // we may invalidate the iterator so keep track of what comes next:
          auto thisOne = rOrderIter++;
          if (std::find(pOrder.begin(), pOrder.end(), *thisOne) ==
              pOrder.end()) {
            // not in the products:
            rOrder.erase(thisOne);
          }
        }
      }
      productAtom->setChiralTag(reactantAtom->getChiralTag());
      int nSwaps = countSwapsToInterconvert(rOrder, pOrder);
      bool invert = false;
      if (nSwaps % 2) {
        invert = true;
      }
      int inversionFlag;
      if (productAtom->getPropIfPresent(common_properties::molInversionFlag,
                                        inversionFlag) &&
          inversionFlag == 1) {
        invert = !invert;
      }
      if (invert) {
        productAtom->invertChirality();
      }
    }
  }
}

// Check the chirality of atoms not directly involved in the reaction
template <class Mol, class Product>
void checkAndCorrectChiralityOfProduct(
    const std::vector<AtomHandle<const Mol>> &chiralAtomsToCheck,
    MolHandle<Product> product, ReactantProductAtomMapping *mapping) {
  for (const auto &reactantAtom : chiralAtomsToCheck) {
    CHECK_INVARIANT(reactantAtom->getChiralTag() != Atom::CHI_UNSPECIFIED,
                    "missing atom chirality.");
    const auto reactAtomDegree = reactantAtom->getDegree();
    for (unsigned i = 0;
         i < mapping->reactProdAtomMap[reactantAtom->getIdx()].size(); i++) {
      unsigned productAtomIdx =
          mapping->reactProdAtomMap[reactantAtom->getIdx()][i];
      const auto productAtom = product->getAtomWithIdx(productAtomIdx);
      CHECK_INVARIANT(
          reactantAtom->getChiralTag() == productAtom->getChiralTag(),
          "invalid product chirality.");

      if (reactAtomDegree != productAtom->getDegree()) {
        // If the number of bonds to the atom has changed in the course of the
        // reaction we're lost, so remove chirality.
        //  A word of explanation here: the atoms in the chiralAtomsToCheck
        //  set are not explicitly mapped atoms of the reaction, so we really
        //  have no idea what to do with this case. At the moment I'm not even
        //  really sure how this could happen, but better safe than sorry.
        productAtom->setChiralTag(Atom::CHI_UNSPECIFIED);
      } else if (reactantAtom->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ||
                 reactantAtom->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW) {
        // this will contain the indices of product bonds in the
        // reactant order:
        INT_LIST newOrder;
        for (const auto reactantBond : reactantAtom->bonds()) {
          unsigned int oAtomIdx =
              reactantBond->getOtherAtomIdx(reactantAtom->getIdx());
          CHECK_INVARIANT(mapping->reactProdAtomMap.find(oAtomIdx) !=
                              mapping->reactProdAtomMap.end(),
                          "other atom from bond not mapped.");
          unsigned neighborBondIdx = mapping->reactProdAtomMap[oAtomIdx][i];
          const auto productBond = product->getBondBetweenAtoms(
              productAtom->getIdx(), neighborBondIdx);
          CHECK_INVARIANT(productBond, "no matching bond found in product");
          newOrder.push_back(productBond->getIdx());
        }
        int nSwaps = productAtom->getPerturbationOrder(newOrder);
        if (nSwaps % 2) {
          productAtom->invertChirality();
        }
      } else {
        // not tetrahedral chirality, don't do anything.
      }
    }
  }  // end of loop over chiralAtomsToCheck
}

///
// Copy enhanced stereo groups from one reactant to the product
// stereo groups are copied if any atoms are in the product with
// the stereochemical information from the reactant preserved.
template <class Mol, class Product>
void copyEnhancedStereoGroups(MolHandle<const Mol> reactant,
                              MolHandle<Product> product,
                              const ReactantProductAtomMapping &mapping) {
  auto new_stereo_groups = product.newStereoGroups();
  bool anyGroups = false;
  for (const auto sg : reactant.getStereoGroups()) {
    std::vector<Shared::AtomDescriptor<Product>> atoms;
    std::vector<Shared::BondDescriptor<Product>> bonds;
    for (const auto reactantAtom : sg.getAtoms()) {
      auto productAtoms = mapping.reactProdAtomMap.find(reactantAtom->getIdx());
      if (productAtoms == mapping.reactProdAtomMap.end()) {
        continue;
      }

      for (auto &productAtomIdx : productAtoms->second) {
        auto productAtom = product->getAtomWithIdx(productAtomIdx);
        // If chirality destroyed by the reaction, skip the atom
        if (productAtom->getChiralTag() == Atom::CHI_UNSPECIFIED) {
          continue;
        }
        // If chirality defined explicitly by the reaction, skip the atom
        int flagVal = 0;
        productAtom->getPropIfPresent(common_properties::molInversionFlag,
                                      flagVal);
        if (flagVal == 4) {
          continue;
        }
        atoms.push_back(productAtom.descriptor());
      }
    }
    if (!atoms.empty()) {
      product.addStereoGroup(new_stereo_groups, sg.getGroupType(),
                             std::move(atoms), std::move(bonds),
                             sg.getReadId());
      anyGroups = true;
    }
  }

  // Although we have added storage, and canonicalization of Atropisomers,
  // searching is not yet supported.  When it is, we will need to copy
  // bond-part of the SG groups to the products as appropriate.

  if (anyGroups) {
    for (unsigned int i = 0; i < product.numStereoGroups(); ++i) {
      product.copyStereoGroup(i, new_stereo_groups);
    }
    product->setStereoGroups(std::move(new_stereo_groups));
  }
}

template <class Mol>
void generateProductConformers(Conformer *productConf,
                               MolHandle<const Mol> reactant,
                               ReactantProductAtomMapping *mapping) {
  if (!reactant.getNumConformers()) {
    return;
  }
  const auto reactConf = reactant.getConformer(-1);
  if (reactant.conformerIs3D(reactConf)) {
    productConf->set3D(true);
  }
  for (const auto &[pr, prodIdxs] : mapping->reactProdAtomMap) {
    if (prodIdxs.size() > 1) {
      BOOST_LOG(rdWarningLog) << "reactant atom match more than one product "
                                 "atom, coordinates need to be revised\n";
    }
    // is this reliable when multiple product atom mapping occurs????
    for (unsigned int prodIdx : prodIdxs) {
      productConf->setAtomPos(prodIdx,
                              reactant.conformerAtomPos(reactConf, pr));
    }
  }
}

template <class Reaction, class Product, class Mol>
void addReactantAtomsAndBonds(const Reaction &rxn, MolHandle<Product> product,
                              MolHandle<const Mol> reactant,
                              const MatchVectType &match,
                              const Mol &reactantTemplate,
                              Conformer *productConf, unsigned int reactantId) {
  // start by looping over all matches and marking the reactant atoms that
  // have already been "added" by virtue of being in the product. We'll also
  // mark "skipped" atoms: those that are in the match, but not in this
  // particular product (or, perhaps, not in any product)
  // At the same time we'll set up a map between the indices of those
  // atoms and their index in the product.
  ReactantProductAtomMapping *mapping = getAtomMappingsReactantProduct(
      match, reactantTemplate, product, reactant->getNumAtoms());

  boost::dynamic_bitset<> visitedAtoms(reactant->getNumAtoms());

  // ---------- ---------- ---------- ---------- ---------- ----------
  // Loop over the bonds in the product and look for those that have
  // the NullBond property set. These are bonds for which no information
  // (other than their existence) was provided in the template
  setReactantBondPropertiesToProduct(product, reactant, mapping);

  // ---------- ---------- ---------- ---------- ---------- ----------
  // Loop over the atoms in the match that were added to the product
  // From the corresponding atom in the reactant, do a graph traversal
  // to find other connected atoms that should be added:

  std::vector<AtomHandle<const Mol>> chiralAtomsToCheck;
  for (const auto &matchIdx : match) {
    int reactantAtomIdx = matchIdx.second;
    if (mapping->mappedAtoms[reactantAtomIdx]) {
      CHECK_INVARIANT(mapping->reactProdAtomMap.find(reactantAtomIdx) !=
                          mapping->reactProdAtomMap.end(),
                      "mapped reactant atom not present in product.");

      const auto reactantAtom = reactant->getAtomWithIdx(reactantAtomIdx);
      for (unsigned i = 0;
           i < mapping->reactProdAtomMap[reactantAtomIdx].size(); i++) {
        // here's a pointer to the atom in the product:
        unsigned productAtomIdx = mapping->reactProdAtomMap[reactantAtomIdx][i];
        const auto productAtom = product->getAtomWithIdx(productAtomIdx);
        setReactantAtomPropertiesToProduct(productAtom, reactantAtom,
                                           rxn.getImplicitPropertiesFlag(),
                                           reactantId);
        if (reactantAtom->hasQuery()) {
          copyAtomQuery(productAtom, reactantAtom);
        }
      }
      // now traverse:
      addReactantNeighborsToProduct(reactant, reactantAtom, product,
                                    visitedAtoms, chiralAtomsToCheck, mapping,
                                    reactantId);

      // now that we've added all the reactant's neighbors, check to see if
      // it is chiral in the reactant but is not in the reaction. If so
      // we need to worry about its chirality
      checkAndCorrectChiralityOfMatchingAtomsInProduct(
          reactant, reactantAtomIdx, reactantAtom, product, mapping);
    }
  }  // end of loop over matched atoms

  // ---------- ---------- ---------- ---------- ---------- ----------
  // now we need to loop over atoms from the reactants that were chiral but
  // not directly involved in the reaction in order to make sure their
  // chirality hasn't been disturbed
  checkAndCorrectChiralityOfProduct(chiralAtomsToCheck, product, mapping);

  updateStereoBonds(product, reactant, mapping);

  // ---------- ---------- ---------- ---------- ---------- ----------
  // Copy enhanced StereoGroup data from reactant to product if it is
  // still valid. Uses ChiralTag checks above.
  copyEnhancedStereoGroups(reactant, product, *mapping);

  // ---------- ---------- ---------- ---------- ---------- ----------
  // finally we may need to set the coordinates in the product conformer:
  if (productConf) {
    productConf->resize(product->getNumAtoms());
    generateProductConformers(productConf, reactant, mapping);
  }

  delete (mapping);
}  // end of addReactantAtomsAndBonds

namespace {
template <class Mol, class Product>
void copyTemplateStereoGroupsToMol(MolHandle<const Mol> templateMol,
                                   MolHandle<Product> product) {
  if (!templateMol.numStereoGroups()) {
    return;
  }

  using ProductAtoms = std::vector<Shared::AtomDescriptor<Product>>;
  using ProductBonds = std::vector<Shared::BondDescriptor<Product>>;
  boost::dynamic_bitset<> atomsInTemplateStereoGroups(product->getNumAtoms());
  auto newStereoGroups = product.newStereoGroups();
  bool anyGroups = false;
  for (const auto sg : templateMol.getStereoGroups()) {
    bool keepIt = true;
    ProductAtoms atoms;
    for (const auto atom : sg.getAtoms()) {
      if (auto mapNum = atom->getAtomMapNum()) {
        for (const auto productAtom : product->atoms()) {
          int oldMapNum = 0;
          if (productAtom->getPropIfPresent(common_properties::reactionMapNum,
                                            oldMapNum) &&
              oldMapNum == mapNum) {
            atoms.push_back(productAtom.descriptor());
            atomsInTemplateStereoGroups.set(productAtom->getIdx());
          }
        }
      } else {
        keepIt = false;
        break;
      }
    }
    if (keepIt && !atoms.empty()) {
      product.addStereoGroup(newStereoGroups, sg.getGroupType(),
                             std::move(atoms), ProductBonds(), sg.getReadId());
      anyGroups = true;
    }
  }
  if (anyGroups) {
    // remove any stereo groups that are already present in the product (these
    // were copied over from the reactant in copyEnhancedStereoGroups()) and
    // that overlap with the added ones
    unsigned int groupIdx = 0;
    for (const auto productSG : product.getStereoGroups()) {
      unsigned int nOverlappingAtoms = 0;
      ProductAtoms newAtoms;
      for (const auto atom : productSG.getAtoms()) {
        if (atomsInTemplateStereoGroups[atom->getIdx()]) {
          ++nOverlappingAtoms;
        } else {
          newAtoms.push_back(atom.descriptor());
        }
      }
      if (!nOverlappingAtoms) {
        // no overlapping atoms, we can just keep the stereogroup.
        product.copyStereoGroup(groupIdx, newStereoGroups);
      } else if (!newAtoms.empty()) {
        // some of the atoms in the stereo group are not already there
        // in the product, we need to split the stereo group
        product.addStereoGroup(newStereoGroups, productSG.getGroupType(),
                               std::move(newAtoms), ProductBonds(),
                               productSG.getReadId());
      }
      // else: all atoms in the stereo group are already there, we can skip it
      ++groupIdx;
    }
    product->setStereoGroups(std::move(newStereoGroups));
  }
}
}  // namespace

//! The body of generateOneProductSet.
template <class Reaction, class Mol>
std::vector<MolPtr<Mol>> makeProducts(
    const Reaction &rxn, const std::vector<const Mol *> &reactants,
    const std::vector<MatchVectType> &reactantsMatch) {
  PRECONDITION(reactants.size() == reactantsMatch.size(),
               "vector size mismatch");

  // if any of the reactants have a conformer, we'll go ahead and
  // generate conformers for the products:
  bool doConfs = false;
  // if any of the reactants have a single bond with directionality specified,
  // we will make sure that the output molecules have directionality
  // specified.
  bool doBondDirs = false;
  for (const auto &reactant : reactants) {
    if (reactant->getNumConformers()) {
      doConfs = true;
    }
    for (const auto bnd : MolHandle(*reactant).bonds()) {
      if (bnd->getBondType() == Bond::SINGLE &&
          bnd->getBondDir() > Bond::NONE) {
        doBondDirs = true;
        break;
      }
    }
    if (doConfs && doBondDirs) {
      break;
    }
  }

  std::vector<MolPtr<Mol>> res;
  res.resize(rxn.getNumProductTemplates());
  unsigned int prodId = 0;
  for (const auto &productTemplate : rxn.getProducts()) {
    // copy product template and its properties to a new product RWMol
    auto product = templateToMol<Mol>(*productTemplate);
    std::unique_ptr<Conformer> conf;
    if (doConfs) {
      conf = std::make_unique<Conformer>();
      conf->set3D(false);
    }

    unsigned int reactantId = 0;
    for (const auto &reactantTemplate : rxn.getReactants()) {
      addReactantAtomsAndBonds<Reaction, ProductOf<Mol>, Mol>(
          rxn, MolHandle(*product), MolHandle(*reactants.at(reactantId)),
          reactantsMatch.at(reactantId), *reactantTemplate, conf.get(),
          reactantId);
      reactantId++;
    }

    if (doConfs) {
      addConformer(*product, std::move(conf));
    }

    // if there was bond direction information in any reactant, it has been
    // lost, add it back.
    if (doBondDirs) {
      MolOps::setDoubleBondNeighborDirections(*product);
    }

    // if the product template has stereo groups, copy them over now
    copyTemplateStereoGroupsToMol<Mol>(
        MolHandle(std::as_const(*productTemplate)), MolHandle(*product));
    product->updatePropertyCache(false);
    res[prodId] = std::move(product);
    ++prodId;
  }
  return res;
}

MOL_SPTR_VECT
generateOneProductSet(const ChemicalReaction &rxn,
                      const MOL_SPTR_VECT &reactants,
                      const std::vector<MatchVectType> &reactantsMatch) {
  return makeProducts(rxn, pointersTo(reactants), reactantsMatch);
}

template <class Mol>
void identifyAtomsInReactantTemplateNotProductTemplate(
    const Mol &reactant, boost::dynamic_bitset<> &atoms,
    std::map<unsigned int, unsigned int> &reactantProductMap,
    const MatchVectType &reactantMatch) {
  for (const auto atom : MolHandle(reactant).atoms()) {
    if (atom->getAtomMapNum()) {
      if (reactantProductMap.find(atom->getAtomMapNum()) ==
          reactantProductMap.end()) {
        // atom map not present in product
        atoms.set(reactantMatch[atom->getIdx()].second);
      }
    } else {
      // unmapped atoms in the reactants are lost in the products:
      atoms.set(reactantMatch[atom->getIdx()].second);
    }
  }
}
template <class Mol>
void traverseToFindAtomsToRemove(MolHandle<const Mol> reactant,
                                 MolHandle<const Mol> templ,
                                 boost::dynamic_bitset<> &atoms,
                                 const MatchVectType &reactantMatch) {
  // toRemove marks both atoms that need to be removed and those we can traverse
  // to
  boost::dynamic_bitset<> toRemove = ~atoms;
  for (const auto &tpl : reactantMatch) {
    toRemove.reset(tpl.second);
  }
  for (const auto &tpl : reactantMatch) {
    std::deque<AtomHandle<const Mol>> toConsider;
    if (templ.getAtomWithIdx(tpl.first)->getAtomMapNum() &&
        !atoms[tpl.second]) {
      toConsider.push_back(reactant.getAtomWithIdx(tpl.second));
    }

    while (!toConsider.empty()) {
      auto atom = toConsider.back();
      toConsider.pop_back();
      toRemove.reset(atom->getIdx());
      for (const auto nbr : reactant.atomNeighbors(atom)) {
        if (toRemove[nbr->getIdx()]) {
          toConsider.push_front(nbr);
        }
      }
    }
  }
  atoms |= toRemove;
}

}  // namespace ReactionRunnerUtils

namespace {
//! Throws unless the reaction can run on the reactants.
template <class Reaction, class Reactants>
void checkReactants(const Reaction &rxn, const Reactants &reactants) {
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initMatchers() must be called before runReactants()");
  }
  if (reactants.size() != rxn.getNumReactantTemplates()) {
    throw ChemicalReactionException(
        "Number of reactants provided does not match number of reactant "
        "templates.");
  }
  for (const auto &reactant : reactants) {
    CHECK_INVARIANT(reactant, "bad molecule in reactants");
  }
}

//! The body of run_Reactants.
template <class Reaction, class Mol>
std::vector<std::vector<MolPtr<Mol>>> runAllReactants(
    const Reaction &rxn, const std::vector<const Mol *> &reactants,
    unsigned int maxProducts) {
  std::vector<std::vector<MolPtr<Mol>>> productMols;

  // if we have no products, return now:
  if (!rxn.getNumProductTemplates()) {
    return productMols;
  }

  // find the matches for each reactant:
  VectVectMatchVectType matchesByReactant;
  if (!ReactionRunnerUtils::getReactantMatches(
          reactants, rxn, matchesByReactant, maxProducts)) {
    // some reactants didn't find a match, return an empty product list:
    return productMols;
  }
  // -------------------------------------------------------
  // we now have matches for each reactant, so we can start creating products:
  // start by doing the combinatorics on the matches:
  VectVectMatchVectType reactantMatchesPerProduct;
  ReactionRunnerUtils::generateReactantCombinations(
      matchesByReactant, reactantMatchesPerProduct, maxProducts);
  productMols.resize(reactantMatchesPerProduct.size());

  for (unsigned int productId = 0; productId != productMols.size();
       ++productId) {
    productMols[productId] = ReactionRunnerUtils::makeProducts(
        rxn, reactants, reactantMatchesPerProduct[productId]);
  }

  return productMols;
}  // end of runAllReactants()
}  // namespace

std::vector<MOL_SPTR_VECT> run_Reactants(const ChemicalReaction &rxn,
                                         const MOL_SPTR_VECT &reactants,
                                         unsigned int maxProducts) {
  checkReactants(rxn, reactants);
  for (const auto &msptr : reactants) {
    msptr->clearAllAtomBookmarks();  // we use this as scratch space
  }
  return runAllReactants(rxn, pointersTo(reactants), maxProducts);
}
std::vector<std::vector<std::shared_ptr<RDMol>>> run_Reactants(
    const RDMolReaction &rxn, const std::vector<const RDMol *> &reactants,
    unsigned int maxProducts) {
  checkReactants(rxn, reactants);
  return runAllReactants(rxn, reactants, maxProducts);
}

namespace {
template <class Mol, class Product>
bool updateAtomsModifiedByReaction(
    MolHandle<Product> reactant, MolHandle<const Mol> reactantTemplate,
    MolHandle<const Mol> productTemplate,
    const std::map<unsigned int, unsigned int> &productAtomMap,
    const std::map<unsigned int, unsigned int> &reactantProductMap,
    const MatchVectType &match) {
  bool molModified = false;
  for (const auto &pr : reactantProductMap) {
    const auto rAtom = reactantTemplate->getAtomWithIdx(pr.second);
    const auto pAtom =
        productTemplate->getAtomWithIdx(productAtomMap.at(pr.first));
    const auto atom = reactant.getAtomWithIdx(match[pr.second].second);
    if (rAtom->getAtomicNum() != pAtom->getAtomicNum() &&
        (pAtom->getAtomicNum() || !pAtom->hasQuery())) {
      atom->setAtomicNum(pAtom->getAtomicNum());
      molModified = true;
    }
    if (ReactionRunnerUtils::updatePropsFromImplicitProps(pAtom, atom)) {
      molModified = true;
    }
    // check if we need to modify stereo
    int molInversionFlag;
    if (pAtom->getPropIfPresent(common_properties::molInversionFlag,
                                molInversionFlag)) {
      auto atomTag = atom->getChiralTag();
      switch (molInversionFlag) {
        case 0:  // no chiral impact, do nothing
        case 2:  // retention, do nothing
          break;
        case 1:
          // inversion
          if (atomTag != Atom::ChiralType::CHI_OTHER &&
              atomTag != Atom::ChiralType::CHI_UNSPECIFIED) {
            atom->invertChirality();
            molModified = true;
          }
          break;
        case 3:
          // destroy
          atom->setChiralTag(Atom::ChiralType::CHI_UNSPECIFIED);
          molModified = true;
          break;
        case 4:
          // create
          atom->setChiralTag(pAtom->getChiralTag());
          molModified = true;
          // check swaps
          {
            std::vector<int> porder;
            for (const auto nbrAtom : productTemplate->atomNeighbors(pAtom)) {
              if (nbrAtom->getAtomMapNum()) {
                porder.push_back(nbrAtom->getAtomMapNum());
              }
            }
            // get the ordered vect of atom map numbers for the neighbors
            // of atom
            std::vector<int> aorder;
            for (const auto nbrAtom : atom->neighbors()) {
              const auto aidx = nbrAtom->getIdx();
              auto miter = std::find_if(
                  match.begin(), match.end(), [aidx](const auto &pr) {
                    return static_cast<unsigned int>(pr.second) == aidx;
                  });
              if (miter != match.end()) {
                auto rNbr = reactantTemplate->getAtomWithIdx(miter->first);
                if (rNbr->getAtomMapNum()) {
                  aorder.push_back(rNbr->getAtomMapNum());
                }
              }
            }
            if (porder.size() == aorder.size()) {
              auto nswaps = countSwapsToInterconvert(aorder, porder);
              if (nswaps % 2) {
                atom->invertChirality();
              }
            }
          }
          break;
        default:
          BOOST_LOG(rdWarningLog)
              << "unrecognized chiral inversion/retention flag "
                 "on product atom ignored\n";
      }
    }
  }
  return molModified;
}

template <class Mol, class Product>
bool updateBondsModifiedByReaction(
    MolHandle<Product> reactant, MolHandle<const Mol> reactantTemplate,
    MolHandle<const Mol> productTemplate,
    const std::map<unsigned int, unsigned int> &productAtomMap,
    const std::map<unsigned int, unsigned int> &reactantProductMap,
    const MatchVectType &match) {
  bool molModified = false;
  for (const auto &pr : reactantProductMap) {
    const auto rAtom = reactantTemplate->getAtomWithIdx(pr.second);
    const auto pAtom =
        productTemplate->getAtomWithIdx(productAtomMap.at(pr.first));
    const auto atom = reactant.getAtomWithIdx(match[pr.second].second);
    for (const auto nbr : productTemplate->atomNeighbors(pAtom)) {
      if (nbr->getAtomMapNum() &&
          reactantProductMap.find(nbr->getAtomMapNum()) !=
              reactantProductMap.end()) {
        const auto pBond = productTemplate->getBondBetweenAtoms(pAtom->getIdx(),
                                                                nbr->getIdx());
        ASSERT_INVARIANT(pBond,
                         "missing bond between known neighbors in product");
        const auto rBond = reactantTemplate->getBondBetweenAtoms(
            rAtom->getIdx(), reactantProductMap.at(nbr->getAtomMapNum()));
        if (rBond) {
          if (pBond->getBondType() != Bond::BondType::UNSPECIFIED &&
              pBond->getBondType() != rBond->getBondType()) {
            const auto bond = reactant.getBondBetweenAtoms(
                match[rBond->getBeginAtomIdx()].second,
                match[rBond->getEndAtomIdx()].second);
            ASSERT_INVARIANT(
                bond, "missing bond between known neighbors in reactant");
            bond->setBondType(pBond->getBondType());
            molModified = true;
          }
        } else {
          // there was no corresponding bond in the reactant template, was there
          // one in the reactant?
          const auto bond = reactant.getBondBetweenAtoms(
              match[rAtom->getIdx()].second,
              match[reactantProductMap.at(nbr->getAtomMapNum())].second);
          if (!bond) {
            auto begIdx = match[reactantProductMap.at(
                                    pBond->getBeginAtom()->getAtomMapNum())]
                              .second;
            auto endIdx = match[reactantProductMap.at(
                                    pBond->getEndAtom()->getAtomMapNum())]
                              .second;

            ReactionRunnerUtils::addBondToProduct(pBond, reactant.mol(), begIdx,
                                                  endIdx);
            molModified = true;
          } else if (bond->getBondType() != pBond->getBondType()) {
            bond->setBondType(pBond->getBondType());
            molModified = true;
          }
        }
      }
    }
    // now look for bonds which were in the reactant template but are not in the
    // product template
    for (const auto nbr : reactantTemplate->atomNeighbors(rAtom)) {
      if (nbr->getAtomMapNum() &&
          productAtomMap.find(nbr->getAtomMapNum()) != productAtomMap.end() &&
          !productTemplate->getBondBetweenAtoms(
              pAtom->getIdx(), productAtomMap.at(nbr->getAtomMapNum()))) {
        // remove the bond in the reactant
        reactant.removeBond(atom->getIdx(), match[nbr->getIdx()].second);
        molModified = true;
      }
    }
  }
  return molModified;
}

// Modifies a single reactant IN PLACE
template <class Mol, class Reaction>
bool runReactantInPlace(const Reaction &rxn, ProductOf<Mol> &reactant,
                        bool removeUnmatchedAtoms) {
  PRECONDITION(rxn.getNumReactantTemplates() == 1,
               "only one reactant supported");
  PRECONDITION(rxn.getNumProductTemplates() == 1, "only one product supported");
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initMatchers() must be called before runReactants()");
  }
  const unsigned int reactantIdx = 0;
  const MolHandle<const Mol> reactantTemplate(*rxn.getReactants()[reactantIdx]);
  const MolHandle<const Mol> productTemplate(*rxn.getProducts()[0]);
  const Mol &constReactant = reactant;

  std::map<unsigned int, unsigned int>
      productAtomMap;  // atom mapnum -> product atom index
  for (const auto atom : productTemplate->atoms()) {
    if (atom->getAtomMapNum()) {
      productAtomMap[atom->getAtomMapNum()] = atom->getIdx();
    }
  }
  std::map<unsigned int, unsigned int>
      reactantProductMap;  // atom mapnum -> reactant atom index, for atoms
                           // which are also mapped in the product
  for (const auto atom : reactantTemplate->atoms()) {
    if (atom->getAtomMapNum()) {
      if (productAtomMap.find(atom->getAtomMapNum()) != productAtomMap.end()) {
        reactantProductMap[atom->getAtomMapNum()] = atom->getIdx();
      }
    }
  }

  // we don't support reactions with unmapped or new atoms in the products
  for (const auto atom : productTemplate->atoms()) {
    if (!atom->getAtomMapNum() ||
        reactantProductMap.find(atom->getAtomMapNum()) ==
            reactantProductMap.end()) {
      throw ChemicalReactionException(
          "single component reactions which add atoms in the product "
          "are not supported");
    }
  }

  auto reactantMatch = ReactionRunnerUtils::getReactantMatchesToTemplate(
      constReactant, reactantTemplate.mol(), 1, rxn.getSubstructParams());
  if (reactantMatch.empty()) {
    return false;
  }
  const auto &match = reactantMatch[0];

  // we now have a match for the reactant, so we can work on it
  // start by marking atoms which are in the reactant template, but not in the
  // product template for removal
  boost::dynamic_bitset<> atomsToRemove(reactant.getNumAtoms());
  // finds atoms in the reactantTemplate which aren't in the productTemplate
  ReactionRunnerUtils::identifyAtomsInReactantTemplateNotProductTemplate(
      reactantTemplate.mol(), atomsToRemove, reactantProductMap, match);
  if (removeUnmatchedAtoms) {
    // identify atoms which did not match something in the reactant template but
    // which should be removed from the molecule
    ReactionRunnerUtils::traverseToFindAtomsToRemove(
        MolHandle(constReactant), reactantTemplate, atomsToRemove, match);
  }
  bool molModified = false;
  reactant.beginBatchEdit();

  if (updateAtomsModifiedByReaction(MolHandle(reactant), reactantTemplate,
                                    productTemplate, productAtomMap,
                                    reactantProductMap, match)) {
    molModified = true;
  }

  if (updateBondsModifiedByReaction(MolHandle(reactant), reactantTemplate,
                                    productTemplate, productAtomMap,
                                    reactantProductMap, match)) {
    molModified = true;
  }

  // remove atoms which aren't transferred to the products (marked above)
  if (atomsToRemove.count()) {
    molModified = true;
    for (unsigned int i = 0; i < atomsToRemove.size(); ++i) {
      if (atomsToRemove[i]) {
        reactant.removeAtom(i);
      }
    }
  }
  reactant.commitBatchEdit();
  return molModified;
}

//! Throws unless the reaction can run on the reactant.
template <class Reaction, class Reactant>
void checkReactant(const Reaction &rxn, const Reactant &reactant) {
  if (!rxn.isInitialized()) {
    throw ChemicalReactionException(
        "initMatchers() must be called before runReactants()");
  }

  PRECONDITION(reactant, "bad molecule in reactants");
}

// Generate the product set based on a SINGLE reactant
template <class Reaction, class Mol>
std::vector<std::vector<MolPtr<Mol>>> runOneReactant(const Reaction &rxn,
                                                     const Mol &reactant,
                                                     unsigned int reactantIdx) {
  std::vector<std::vector<MolPtr<Mol>>> productMols;

  // if we have no products, return now:
  if (!rxn.getNumProductTemplates()) {
    return productMols;
  }

  PRECONDITION(static_cast<size_t>(reactantIdx) < rxn.getReactants().size(),
               "reactantIdx out of bounds");
  // find the matches for each reactant:
  VectVectMatchVectType matchesByReactant;

  // assemble the reactants (use an empty mol for missing reactants)
  const Mol noReactant;
  std::vector<const Mol *> reactants(rxn.getNumReactantTemplates(),
                                     &noReactant);
  reactants[reactantIdx] = &reactant;

  if (!ReactionRunnerUtils::getReactantMatches(
          reactants, rxn, matchesByReactant, 1000, reactantIdx)) {
    return productMols;
  }

  VectMatchVectType &matches = matchesByReactant[reactantIdx];
  // each match on a reactant is a separate product
  VectVectMatchVectType matchesAtReactants(matches.size());
  for (size_t i = 0; i < matches.size(); ++i) {
    matchesAtReactants[i].resize(rxn.getReactants().size());
    matchesAtReactants[i][reactantIdx] = matches[i];
  }
  productMols.resize(matches.size());

  for (unsigned int productId = 0; productId != productMols.size();
       ++productId) {
    productMols[productId] = ReactionRunnerUtils::makeProducts(
        rxn, reactants, matchesAtReactants[productId]);
  }

  return productMols;
}  // end of runOneReactant()
}  // namespace

bool run_Reactant(const ChemicalReaction &rxn, RWMol &reactant,
                  bool removeUnmatchedAtoms) {
  return runReactantInPlace<ROMol>(rxn, reactant, removeUnmatchedAtoms);
}
bool run_Reactant(const RDMolReaction &rxn, RDMol &reactant,
                  bool removeUnmatchedAtoms) {
  return runReactantInPlace<RDMol>(rxn, reactant, removeUnmatchedAtoms);
}

std::vector<MOL_SPTR_VECT> run_Reactant(const ChemicalReaction &rxn,
                                        const ROMOL_SPTR &reactant,
                                        unsigned int reactantIdx) {
  checkReactant(rxn, reactant);
  reactant->clearAllAtomBookmarks();  // we use this as scratch space
  return runOneReactant<ChemicalReaction, ROMol>(rxn, *reactant, reactantIdx);
}
std::vector<std::vector<std::shared_ptr<RDMol>>> run_Reactant(
    const RDMolReaction &rxn, const RDMol *reactant, unsigned int reactantIdx) {
  checkReactant(rxn, reactant);
  return runOneReactant(rxn, *reactant, reactantIdx);
}

namespace {
//! The lowest mark that the atom is bookmarked with, or -1.
int getAtomMapNo(AtomHandle<RWMol> atom) {
  for (const auto &it : *atom.mol().getAtomBookmarks()) {
    for (auto ait : it.second) {
      if (ait == atom.descriptor()) {
        return it.first;
      }
    }
  }
  return -1;
}
int getAtomMapNo(AtomHandle<RDMol> atom) {
  std::optional<int> lowest;
  for (const auto &[mark, atomIdxs] : atom.mol().getAtomBookmarks()) {
    if (std::ranges::find(atomIdxs, static_cast<int>(atom->getIdx())) !=
            atomIdxs.end() &&
        (!lowest || mark < *lowest)) {
      lowest = mark;
    }
  }
  return lowest.value_or(-1);
}
}  // namespace

namespace {
template <class Product>
struct RGroup {
  AtomHandle<Product> rAtom;
  Bond::BondType bond_type;
  int mapno;
  RGroup(AtomHandle<Product> atom, Bond::BondType type, int curmapno = -1)
      : rAtom(atom), bond_type(type), mapno(curmapno) {}
};

//! The body of reduceProductToSideChains.
template <class Mol>
std::unique_ptr<ProductOf<Mol>> sideChainsOf(const Mol &product,
                                             bool addDummyAtoms) {
  auto res = std::make_unique<ProductOf<Mol>>(product);
  const MolHandle mol(*res);

  // CHECK_INVARIANT(productID < rxn.getProducts().size());

  // Remove all atoms belonging to the product UNLESS
  //  they are attached to the reactant (inverse r-group)
  const unsigned int numAtoms = mol->getNumAtoms();

  // Go backwards through the atoms so that removing atoms doesn't
  //  muck up the next atom in the loops index.
  std::vector<unsigned int> atomsToRemove;
  for (int scaffold_atom_idx = numAtoms - 1; scaffold_atom_idx >= 0;
       --scaffold_atom_idx) {
    const auto scaffold_atom =
        mol->getAtomWithIdx(rdcast<unsigned int>(scaffold_atom_idx));
    // add map no's here from dummy atoms
    // was this atom in one of the reactant templates?
    if (scaffold_atom->hasProp(common_properties::reactionMapNum) ||
        !scaffold_atom->hasProp(common_properties::reactantAtomIdx)) {
      // are we attached to a reactant atom?
      std::vector<RGroup<ProductOf<Mol>>> bonds_to_product;
      for (const auto nbr : mol->atomNeighbors(scaffold_atom)) {
        if (!nbr->hasProp(common_properties::reactionMapNum) &&
            nbr->hasProp(common_properties::reactantAtomIdx)) {
          if (nbr->hasProp(WAS_DUMMY)) {
            bonds_to_product.emplace_back(
                nbr,
                mol->getBondBetweenAtoms(scaffold_atom->getIdx(), nbr->getIdx())
                    ->getBondType(),
                nbr->template getProp<int>(common_properties::reactionMapNum));
          } else {
            bonds_to_product.emplace_back(
                nbr,
                mol->getBondBetweenAtoms(scaffold_atom->getIdx(), nbr->getIdx())
                    ->getBondType());
          }
        }
      }

      // Search the atom bookmark to see if we can find the original
      //  reaction mapping number to the scaffold_atom
      //  sometimes this is a proper rgroup, so use that mapno
      // C-C:12 >> C:12 # will probably work
      //  C-C:12-C >>  C:12  # probably won't
      int mapno = -1;
      if (bonds_to_product.size()) {
        mapno = getAtomMapNo(scaffold_atom);
      }

      atomsToRemove.push_back(rdcast<unsigned int>(scaffold_atom_idx));

      if (bonds_to_product.size()) {
        if (addDummyAtoms) {
          // add dummy atom where the reaction scaffold would have been
          unsigned int idx = mol->addAtom(0);
          for (const auto &bi : bonds_to_product) {
            mol->addBond(idx, bi.rAtom->getIdx(), bi.bond_type);
            int atommapno = bi.mapno == -1 ? mapno : bi.mapno;

            if (atommapno) {
              const auto at = mol->getAtomWithIdx(idx);
              at->setProp(common_properties::molAtomMapNumber, atommapno);
            }
          }
        } else {
          for (const auto &bi : bonds_to_product) {
            int atommapno = bi.mapno == -1 ? mapno : bi.mapno;
            if (mapno != -1) {
              std::vector<int> rgroups;
              std::vector<int> bonds;
              bi.rAtom->getPropIfPresent(common_properties::_rgroupAtomMaps,
                                         rgroups);
              bi.rAtom->getPropIfPresent(common_properties::_rgroupBonds,
                                         bonds);

              rgroups.push_back(atommapno);
              // XXX THIS MAY NOT BE SAFE
              bonds.push_back(static_cast<int>(bi.bond_type));
              bi.rAtom->setProp(common_properties::_rgroupAtomMaps, rgroups);
              bi.rAtom->setProp(common_properties::_rgroupBonds, bonds);
            }
          }
        }
      }
    }
  }
  res->beginBatchEdit();
  for (unsigned int ai : atomsToRemove) {
    res->removeAtom(ai);
  }
  res->commitBatchEdit();
  return res;
}
}  // namespace

ROMol *reduceProductToSideChains(const ROMOL_SPTR &product,
                                 bool addDummyAtoms) {
  CHECK_INVARIANT(product, "bad molecule");
  return sideChainsOf<ROMol>(*product, addDummyAtoms).release();
}
std::unique_ptr<RDMol> reduceProductToSideChains(const RDMol &product,
                                                 bool addDummyAtoms) {
  return sideChainsOf(product, addDummyAtoms);
}

}  // namespace RDKit
