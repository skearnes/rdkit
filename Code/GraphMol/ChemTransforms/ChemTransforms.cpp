//
//  Copyright (C) 2006-2021 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/utils.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitQueries.h>
#include <RDGeneral/Exceptions.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <boost/tokenizer.hpp>
#include <boost/algorithm/string/trim.hpp>
#include <boost/algorithm/string.hpp>
#include <RDGeneral/BoostEndInclude.h>
#include <vector>
#include <algorithm>
#include <fstream>
#include <memory>
#include <ranges>
#include <sstream>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <RDGeneral/StreamOps.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/BadFileException.h>
#include <GraphMol/ChemTransforms/ChemTransforms.h>

namespace RDKit {
using Shared::AtomHandle;
using Shared::BondHandle;
using Shared::MolHandle;

namespace {
//! The type of a copy of a \c Mol that can be edited.
template <class Mol>
using EditableMol =
    std::conditional_t<std::is_same_v<Mol, RDMol>, RDMol, RWMol>;

//! The body of details::updateSubMolConfs.
template <class Mol, class Res>
void updateConformers(MolHandle<Mol> mol, MolHandle<Res> res,
                      const boost::dynamic_bitset<> &removedAtoms) {
  // update conformer information:
  res.clearConformers();
  for (auto citer = mol.beginConformers(); citer != mol.endConformers();
       ++citer) {
    const auto newConf = res.addConformer((*citer)->getId(), (*citer)->is3D());
    int aIdx = 0;
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      if (!removedAtoms[i]) {
        newConf->setAtomPos(aIdx, (*citer)->getAtomPos(i));
        ++aIdx;
      }
    }
  }
}

//! The body of details::copyStereoGroups. \c newAtomOf gives the atom of
//! \c newMol that stands for an atom of \c mol, or no atom.
template <class Mol, class NewMol, class NewAtomOf>
void copyGroupsToNewAtoms(MolHandle<Mol> mol, MolHandle<NewMol> newMol,
                          const NewAtomOf &newAtomOf) {
  // Copy over any stereo groups that lie in the new molecule
  if (mol.numStereoGroups()) {
    auto newStereoGroups = newMol.newStereoGroups();
    for (const auto stereoGroup : mol.getStereoGroups()) {
      std::vector<Shared::AtomDescriptor<NewMol>> newStereoAtoms;
      std::vector<Shared::BondDescriptor<NewMol>> newStereoBonds;
      for (const auto stereoGroupAtom : stereoGroup.getAtoms()) {
        if (const auto found = newAtomOf(stereoGroupAtom)) {
          newStereoAtoms.push_back(found.descriptor());
        }
      }
      for (const auto stereoGroupBond : stereoGroup.getBonds()) {
        const auto foundFirst = newAtomOf(stereoGroupBond->getBeginAtom());
        const auto foundSecond = newAtomOf(stereoGroupBond->getEndAtom());

        if (foundFirst && foundSecond) {
          newStereoBonds.push_back(
              newMol
                  .getBondBetweenAtoms(foundFirst->getIdx(),
                                       foundSecond->getIdx())
                  .descriptor());
        }
      }
      if (!newStereoAtoms.empty()) {
        newMol.addStereoGroup(newStereoGroups, stereoGroup.getGroupType(),
                              std::move(newStereoAtoms),
                              std::move(newStereoBonds),
                              stereoGroup.getReadId());
      }
    }
    newMol.setStereoGroups(std::move(newStereoGroups));
  }
}
}  // namespace

namespace details {
void updateSubMolConfs(const ROMol &mol, RWMol &res,
                       boost::dynamic_bitset<> &removedAtoms) {
  updateConformers(MolHandle(mol), MolHandle(res), removedAtoms);
}
void copyStereoGroups(const std::map<const Atom *, Atom *> &molAtomMap,
                      const ROMol &mol, RWMol &newMol) {
  copyGroupsToNewAtoms(
      MolHandle(mol), MolHandle(newMol),
      [&molAtomMap, &newMol](const auto &atom) -> AtomHandle<RWMol> {
        const auto found = molAtomMap.find(atom.descriptor());
        if (found == molAtomMap.end()) {
          return nullptr;
        }
        return {newMol, found->second};
      });
}
}  // namespace details

namespace {
struct SideChainMapping {
  int molIndex;
  int coreIndex;
  bool useMatch;

  SideChainMapping(int molIndex)
      : molIndex(molIndex), coreIndex(-1), useMatch(false) {}

  SideChainMapping(int molIndex, int coreIndex, bool useMatch)
      : molIndex(molIndex), coreIndex(coreIndex), useMatch(useMatch) {}
};

//! The parameters of the searches for the substructures to change.
SubstructMatchParameters searchParameters(bool useChirality) {
  SubstructMatchParameters params;
  params.uniquify = true;
  params.recursionPossible = true;
  params.useChirality = useChirality;
  return params;
}

//! The first match of the query, empty if there is none.
template <class Mol>
MatchVectType firstMatch(const Mol &mol, const Mol &query, bool useChirality) {
  auto params = searchParameters(useChirality);
  params.maxMatches = 1;
  auto matches = SubstructMatch(mol, query, params);
  return matches.empty() ? MatchVectType() : std::move(matches.front());
}

//! The body of RDKit::deleteSubstructs.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> deleteMatches(const Mol &mol,
                                                const Mol &query,
                                                bool onlyFrags,
                                                bool useChirality) {
  auto res = std::make_unique<EditableMol<Mol>>(mol);
  // do the substructure matching and get the atoms that match the query
  const auto fgpMatches =
      SubstructMatch(*res, query, searchParameters(useChirality));

  // if didn't find any matches nothing to be done here
  // simply return a copy of the molecule
  if (fgpMatches.empty()) {
    return res;
  }

  // all matches on the molecule - list of list of atom ids
  VECT_INT_VECT matches;
  matches.reserve(fgpMatches.size());
  for (const auto &mati : fgpMatches) {
    INT_VECT match;  // each match onto the molecule - list of atoms ids
    match.reserve(mati.size());
    for (const auto &mi : mati) {
      match.push_back(mi.second);
    }
    matches.push_back(std::move(match));
  }

  // now loop over the list of matches and check if we can delete any of them
  INT_VECT delList;
  if (onlyFrags) {
    VECT_INT_VECT frags;
    MolOps::getMolFrags(*res, frags);
    for (auto &fi : frags) {
      std::sort(fi.begin(), fi.end());
      for (auto &mxi : matches) {
        std::sort(mxi.begin(), mxi.end());
        if (fi == mxi) {
          INT_VECT tmp;
          Union(mxi, delList, tmp);
          delList = tmp;
          break;
        }  // end of if we found a matching fragment
      }  // end of loop over matches
    }  // end of loop over fragments
  } else {
    // in this case we want to delete any matches we find
    // simply loop over the matches and collect the atoms that need to
    // be removed
    for (const auto &mxi : matches) {
      INT_VECT tmp;
      Union(mxi, delList, tmp);
      delList = tmp;
    }
  }

  if (delList.empty()) {
    return res;
  }

  // now loop over the union list and delete the atoms
  res->beginBatchEdit();
  boost::dynamic_bitset<> removedAtoms(mol.getNumAtoms());
  for (auto idx : delList) {
    removedAtoms.set(idx);
    res->removeAtom(idx);
  }
  res->commitBatchEdit();

  updateConformers(MolHandle(mol), MolHandle(*res), removedAtoms);

  res->clearComputedProps(true);
  // update our properties, but allow unhappiness:
  res->updatePropertyCache(false);

  return res;
}

//! Adds a bond and drops the valences its atoms had without it, which
//! RDMol::addBond, unlike RWMol's, leaves alone.
template <class Mol>
void addBondToAtoms(MolHandle<Mol> mol, unsigned int beginAtomIdx,
                    unsigned int endAtomIdx, Bond::BondType type) {
  mol.addBond(beginAtomIdx, endAtomIdx, type);
  if constexpr (std::is_same_v<Mol, RDMol>) {
    mol.mol().getAtom(beginAtomIdx).clearPropertyCache();
    mol.mol().getAtom(endAtomIdx).clearPropertyCache();
  }
}

//! The body of RDKit::replaceSubstructs. \c MolPtr is the type of the pointers
//! it returns.
template <class MolPtr, class Mol>
std::vector<MolPtr> replaceMatches(const Mol &mol, const Mol &query,
                                   const Mol &replacement, bool replaceAll,
                                   unsigned int replacementConnectionPoint,
                                   bool useChirality) {
  PRECONDITION(replacementConnectionPoint < replacement.getNumAtoms(),
               "bad replacementConnectionPoint");
  std::vector<MolPtr> res;

  boost::dynamic_bitset<> removedAtoms(mol.getNumAtoms());
  // do the substructure matching and get the atoms that match the query
  const auto fgpMatches =
      SubstructMatch(mol, query, searchParameters(useChirality));

  // if we didn't find any matches, there's nothing to be done here
  // simply return a list with a copy of the starting molecule
  if (fgpMatches.size() == 0) {
    res.push_back(MolPtr(new Mol(mol)));
    res[0]->clearComputedProps(false);
    return res;
  }

  INT_VECT delList;

  // now loop over the list of matches and replace them:
  for (const auto &fgpMatche : fgpMatches) {
    INT_VECT match;  // each match onto the molecule - list of atoms ids
    for (const auto &mi : fgpMatche) {
      match.push_back(mi.second);
    }

    INT_VECT sortMatch = match;
    std::sort(sortMatch.begin(), sortMatch.end());

    if (!replaceAll || !res.size()) {
      res.push_back(MolPtr(new Mol(mol)));
    }
    auto *newMol = static_cast<EditableMol<Mol> *>(res.rbegin()->get());
    const MolHandle newMolHandle(*newMol);

    // we need a tab to the orig number of atoms because the
    // new molecule will start numbered above this:
    int numOrigAtoms = newMol->getNumAtoms();

    // Add the atoms and bonds from the replacement:
    newMol->insertMol(replacement);

    // loop over the central atom's (the first atom in match) bonds
    // and duplicate any that connect to the remainder of the molecule:
    // (adding a bond can invalidate the range of neighbors, so copy it)
    std::vector<unsigned int> nbrs;
    for (const auto nbr : newMolHandle.getAtomWithIdx(match[0])->neighbors()) {
      nbrs.push_back(nbr->getIdx());
    }
    for (const auto nbrIdx : nbrs) {
      // we don't want to duplicate any "intra-match" bonds:
      if (!std::binary_search(sortMatch.begin(), sortMatch.end(),
                              int(nbrIdx))) {
        const auto oBond = newMolHandle.getBondBetweenAtoms(match[0], nbrIdx);
        CHECK_INVARIANT(oBond, "required bond not found");
        addBondToAtoms(newMolHandle, numOrigAtoms + replacementConnectionPoint,
                       nbrIdx, oBond->getBondType());
      }
    }

    if (replaceAll) {
      // we'll accumulate  a list of atoms to be removed:
      INT_VECT tmp;
      Union(sortMatch, delList, tmp);
      delList = tmp;
    } else {
      // just delete the atoms now:
      newMol->beginBatchEdit();
      for (auto idx : sortMatch) {
        removedAtoms.set(idx);
        newMol->removeAtom(idx);
      }
      newMol->commitBatchEdit();
    }
  }

  if (delList.size()) {
    if (replaceAll) {
      // remove the atoms from the delList:
      auto *newMol = static_cast<EditableMol<Mol> *>(res[0].get());
      newMol->beginBatchEdit();
      for (auto idx : delList) {
        removedAtoms.set(idx);
        newMol->removeAtom(idx);
      }
      newMol->commitBatchEdit();
    }

    // clear conformers and computed props and do basic updates
    // on the resulting molecules, but allow unhappiness:
    for (auto &re : res) {
      updateConformers(MolHandle(mol),
                       MolHandle(static_cast<EditableMol<Mol> &>(*re)),
                       removedAtoms);
      re->clearComputedProps(true);
      re->updatePropertyCache(false);
    }
  }
  return res;
}

//! The body of RDKit::replaceSidechains.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> sidechainsToDummies(const Mol &mol,
                                                      const Mol &coreQuery,
                                                      bool useChirality) {
  // do the substructure matching and get the atoms that match the query
  const auto matchV = firstMatch(mol, coreQuery, useChirality);

  // if we didn't find any matches, there's nothing to be done here
  // simply return null to indicate the problem
  if (matchV.size() == 0) {
    return nullptr;
  }

  boost::dynamic_bitset<> matchingIndices(mol.getNumAtoms());
  for (auto mvit : matchV) {
    matchingIndices[mvit.second] = 1;
  }

  auto res = std::make_unique<EditableMol<Mol>>(mol);
  const MolHandle newMol(*res);
  boost::dynamic_bitset<> keepSet(newMol->getNumAtoms());
  std::vector<unsigned int> dummyIndices;
  for (auto mvit : matchV) {
    keepSet.set(mvit.second);
    // if the atom in the molecule has higher degree than the atom in the
    // core, we have an attachment point:
    if (newMol->getAtomWithIdx(mvit.second)->getDegree() >
        MolHandle(coreQuery).getAtomWithIdx(mvit.first)->getDegree()) {
      for (const auto at : newMol->getAtomWithIdx(mvit.second)->neighbors()) {
        if (!matchingIndices[at->getIdx()]) {
          // this neighbor isn't in the match, convert it to a dummy atom and
          // save it
          keepSet.set(at->getIdx());
          dummyIndices.push_back(at->getIdx());
          const auto b = newMol->getBondBetweenAtoms(mvit.second, at->getIdx());
          if (b) {
            b->setIsAromatic(false);
            b->setBondType(Bond::SINGLE);
          }
          at->setAtomicNum(0);
          if (at->getNumExplicitHs()) {
            at->setNumExplicitHs(0);
          }
          at->setIsAromatic(false);
          at->setIsotope(dummyIndices.size());
        }
      }
    }
  }
  boost::dynamic_bitset<> removedAtoms(mol.getNumAtoms());
  newMol->beginBatchEdit();
  for (const auto at : newMol->atoms()) {
    if (!keepSet.test(at->getIdx())) {
      res->removeAtom(at->getIdx());
      removedAtoms.set(at->getIdx());
    }
  }
  // Remove bonds between newly added dummies (if any)
  if (dummyIndices.size() > 1) {
    for (size_t i = 0; i < dummyIndices.size() - 1; ++i) {
      for (size_t j = i + 1; j < dummyIndices.size(); ++j) {
        const auto b =
            newMol->getBondBetweenAtoms(dummyIndices.at(i), dummyIndices.at(j));
        if (b) {
          newMol->removeBond(dummyIndices.at(i), dummyIndices.at(j));
        }
      }
    }
  }
  newMol->commitBatchEdit();

  updateConformers(MolHandle(mol), newMol, removedAtoms);

  // clear computed props and do basic updates on the
  // the resulting molecule, but allow unhappiness:
  newMol->clearComputedProps(true);
  newMol->updatePropertyCache(false);
  return res;
}

const std::string replaceCoreDummyBond = "_replaceCoreDummyBond";

template <class Mol>
int findNbrBond(MolHandle<Mol> mol, BondHandle<Mol> bond,
                AtomHandle<Mol> bondAtom, std::span<const int> bring,
                const boost::dynamic_bitset<> &removedAtoms) {
  int res = -1;
  for (const auto nbrBond : mol.atomBonds(bondAtom)) {
    if (nbrBond != bond &&
        (nbrBond->hasProp(replaceCoreDummyBond) ||
         (!removedAtoms[nbrBond->getOtherAtomIdx(bondAtom->getIdx())] &&
          std::find(bring.begin(), bring.end(), nbrBond->getIdx()) !=
              bring.end()))) {
      res = nbrBond->getOtherAtomIdx(bondAtom->getIdx());
      break;
    }
  }
  return res;
}

template <class Mol>
void setSubMolBrokenRingStereo(MolHandle<Mol> mol,
                               const boost::dynamic_bitset<> &removedAtoms) {
  PRECONDITION(mol.getRingInfo() && mol.getRingInfo()->isInitialized(),
               "bad ringinfo");

  for (const auto &bring : mol.getRingInfo()->bondRings()) {
    // check whether or not this bond ring is affected by the removal
    if (std::find_if(bring.begin(), bring.end(),
                     [&mol, &removedAtoms](auto idx) {
                       const auto bond = mol.getBondWithIdx(idx);
                       return removedAtoms[bond->getBeginAtomIdx()] ||
                              removedAtoms[bond->getEndAtomIdx()];
                     }) != bring.end()) {
      for (auto bidx : bring) {
        const auto bond = mol.getBondWithIdx(bidx);
        // is this a bond we can reasonably set cis/trans for and where neither
        // atom is being removed?
        if ((bond->getIsAromatic() ||
             bond->getBondType() == Bond::BondType::DOUBLE) &&
            bond->getStereo() == Bond::BondStereo::STEREONONE &&
            mol.getRingInfo()->minBondRingSize(bond->getIdx()) <
                Chirality::minRingSizeForDoubleBondStereo &&
            !removedAtoms[bond->getBeginAtomIdx()] &&
            !removedAtoms[bond->getEndAtomIdx()]) {
          // find the two neighboring bonds which are in the ring or to the
          // newly added dummy atoms. Make sure they aren't affected by the atom
          // removal
          int beginAtomNbrIdx =
              findNbrBond(mol, bond, bond->getBeginAtom(), bring, removedAtoms);
          if (beginAtomNbrIdx >= 0) {
            int endAtomNbrIdx =
                findNbrBond(mol, bond, bond->getEndAtom(), bring, removedAtoms);
            if (endAtomNbrIdx >= 0) {
              // we can set stereo on the bond
              bond->setStereoAtoms(beginAtomNbrIdx, endAtomNbrIdx);
              bond->setStereo(Bond::BondStereo::STEREOCIS);
            }
          }
        }
      }
    }
  }
}

//! \name Bonds from a sidechain to the core, with a new dummy atom in place of
//! the core atom
/*!
  dummyBond describes the bond, and addDummyBond adds it to the molecule, which
  has to wait until no loop goes through the sidechain atom's bonds. Stereo
  settings of the bond cannot be preserved.
*/
//! @{
std::unique_ptr<Bond> dummyBond(BondHandle<RWMol> connectingBond,
                                unsigned int sidechainAtomIdx,
                                unsigned int dummyIdx) {
  std::unique_ptr<Bond> bnd(connectingBond.descriptor()->copy());
  if (bnd->getStereo() > Bond::STEREOANY) {
    bnd->setStereo(Bond::STEREOANY);
  }
  if (bnd->getBeginAtomIdx() == sidechainAtomIdx) {
    bnd->setEndAtomIdx(dummyIdx);
  } else {
    bnd->setBeginAtomIdx(dummyIdx);
  }
  return bnd;
}
void addDummyBond(RWMol &mol, std::unique_ptr<Bond> &&bnd) {
  bnd->setProp(replaceCoreDummyBond, 1);
  mol.addBond(bnd.release(), true);
}

struct RDMolDummyBond {
  std::uint32_t connectingBondIdx;
  atomindex_t beginAtomIdx;
  atomindex_t endAtomIdx;
};
RDMolDummyBond dummyBond(BondHandle<RDMol> connectingBond,
                         unsigned int sidechainAtomIdx, unsigned int dummyIdx) {
  if (connectingBond->getBeginAtomIdx() == sidechainAtomIdx) {
    return {connectingBond->getIdx(), sidechainAtomIdx, dummyIdx};
  }
  return {connectingBond->getIdx(), dummyIdx, sidechainAtomIdx};
}
void addDummyBond(RDMol &mol, const RDMolDummyBond &bnd) {
  const auto type = mol.getBond(bnd.connectingBondIdx).getBondType();
  const auto stereo = mol.getBond(bnd.connectingBondIdx).getStereo();
  mol.addBond(bnd.beginAtomIdx, bnd.endAtomIdx, type, false);
  const auto newBondIdx = mol.getNumBonds() - 1;
  // This drops the stereo atoms, which the dummy atom is not bonded to.
  mol.replaceBond(newBondIdx, mol, bnd.connectingBondIdx);
  if (stereo > BondEnums::BondStereo::STEREOANY) {
    mol.getBond(newBondIdx).setStereo(BondEnums::BondStereo::STEREOANY);
  }
  mol.setSingleBondProp(replaceCoreDummyBond, newBondIdx, 1);
}
//! @}

//! The body of RDKit::replaceCore with a match.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> coreToDummies(MolHandle<const Mol> mol,
                                                MolHandle<const Mol> core,
                                                const MatchVectType &matchV,
                                                bool replaceDummies,
                                                bool labelByIndex,
                                                bool requireDummyMatch) {
  unsigned int origNumAtoms = mol.getNumAtoms();
  std::vector<std::pair<int, SideChainMapping>> matches;
  matches.reserve(origNumAtoms);

  std::vector<int> matchingIndices(origNumAtoms, -1);
  std::vector<int> allIndices(origNumAtoms, -1);
  boost::dynamic_bitset<> molAtomsMapped(origNumAtoms);
  boost::dynamic_bitset<> multipleMappedMolAtoms(origNumAtoms);
  for (const auto &mvit : matchV) {
    if (mvit.first < 0 || mvit.first >= rdcast<int>(core.getNumAtoms())) {
      throw ValueErrorException(
          "Supplied MatchVect indices out of bounds of the core molecule");
    }
    if (mvit.second < 0 || mvit.second >= rdcast<int>(mol.getNumAtoms())) {
      throw ValueErrorException(
          "Supplied MatchVect indices out of bounds of the target molecule");
    }
    bool useMatch = false;
    if (replaceDummies || core.getAtomWithIdx(mvit.first)->getAtomicNum() > 0) {
      matchingIndices[mvit.second] = mvit.first;
      useMatch = true;
    }
    allIndices[mvit.second] = mvit.first;
    SideChainMapping mapping(mvit.second, mvit.first, useMatch);
    matches.emplace_back(mvit.second, mapping);
    if (molAtomsMapped[mvit.second]) {
      multipleMappedMolAtoms.set(mvit.second);
    }
    molAtomsMapped.set(mvit.second);
  }

  boost::dynamic_bitset<> multipleOwnedBonds(mol.getNumBonds());
  if (multipleMappedMolAtoms.any()) {
    for (const auto &match : matches) {
      const auto &mappingInfo = match.second;
      if (multipleMappedMolAtoms[mappingInfo.molIndex]) {
        auto coreAtom = core.getAtomWithIdx(mappingInfo.coreIndex);
        CHECK_INVARIANT(
            coreAtom->getDegree() == 1,
            "Multiple core atoms match a mol atom, but one of the core "
            "atoms has degree > 1 ");
        auto coreNeighborIdx = (*coreAtom->neighbors().begin())->getIdx();
        auto molNeighborMatch =
            std::ranges::find_if(matchV, [coreNeighborIdx](auto p) {
              return p.first == static_cast<int>(coreNeighborIdx);
            });
        if (molNeighborMatch == matchV.end()) {
          throw ValueErrorException(
              "Supplied MatchVect is missing the neighbor of a multiply "
              "mapped core atom");
        }
        auto molNeighborIdx = molNeighborMatch->second;
        if (molNeighborIdx > -1) {
          auto connectingBond =
              mol.getBondBetweenAtoms(mappingInfo.molIndex, molNeighborIdx);
          CHECK_INVARIANT(connectingBond,
                          "expected bond in molecule not found");
          multipleOwnedBonds.set(connectingBond->getIdx());
        }
      }
    }
  }

  auto res = std::make_unique<EditableMol<Mol>>(mol.mol());
  const MolHandle newMol(*res);
  boost::dynamic_bitset<> keepAtoms(origNumAtoms);
  // the core atom that each new dummy atom stands for, in the order in which
  // the dummies are added to the molecule
  std::vector<unsigned int> dummyAtomNbrs;

  // go through the matches in query order, not target molecule
  //  order
  for (unsigned int i = 0; i < origNumAtoms; ++i) {
    if (!molAtomsMapped[i]) {
      SideChainMapping mapping(i);
      matches.emplace_back(i, mapping);
    }
  }

  std::sort(matches.begin(), matches.end(),
            [](const std::pair<int, SideChainMapping> &p1,
               const std::pair<int, SideChainMapping> &p2) {
              if (p1.second.coreIndex == p2.second.coreIndex) {
                return p1.first < p2.first;
              }
              return p1.second.coreIndex < p2.second.coreIndex;
            });
  std::vector<std::pair<int, Shared::AtomDescriptor<EditableMol<Mol>>>> dummies;

  for (const auto &match : matches) {
    const auto &mappingInfo = match.second;

    if (!mappingInfo.useMatch) {
      const auto sidechainAtom = newMol->getAtomWithIdx(mappingInfo.molIndex);
      // we're keeping the sidechain atoms:
      keepAtoms.set(mappingInfo.molIndex);

      // loop over our neighbors and see if any are in the match:
      std::list<unsigned int> nbrList;
      for (const auto nbr : sidechainAtom->neighbors()) {
        if (nbr->getIdx() >= origNumAtoms) {
          break;
        }
        // we need to add bonds and atoms to the molecule while looping
        // over neighbors. This invalidates iterators, so collect a list
        // of our neighbors now:
        nbrList.push_back(nbr->getIdx());
      }
      unsigned int whichNbr = 0;
      std::list<decltype(dummyBond(newMol->getBondWithIdx(0), 0, 0))> newBonds;
      for (unsigned int nbrIdx : nbrList) {
        const auto connectingBond =
            newMol->getBondBetweenAtoms(mappingInfo.molIndex, nbrIdx);
        bool bondToCore = matchingIndices[nbrIdx] > -1;
        bool coreBond =
            bondToCore && allIndices[nbrIdx] > -1 &&
            mappingInfo.coreIndex > -1 &&
            core.getBondBetweenAtoms(mappingInfo.coreIndex, allIndices[nbrIdx]);
        if (bondToCore && multipleMappedMolAtoms[mappingInfo.molIndex] &&
            mappingInfo.coreIndex > -1) {
          // The core has multiple atoms that map onto this mol atom - check we
          // have matched correct core bond.
          // Otherwise we can use this bond only if nobody else owns it.
          if (!coreBond && multipleOwnedBonds[connectingBond->getIdx()]) {
            bondToCore = false;
          }
        }
        if (bondToCore) {
          // we've matched an atom in the core.
          if (requireDummyMatch &&
              core.getAtomWithIdx(matchingIndices[nbrIdx])->getAtomicNum() !=
                  0) {
            return nullptr;
          }
          const auto newAt = newMol->getAtomWithIdx(newMol->addAtom(0));

          // if we were not in the matching list, still keep
          //  the original indices (replaceDummies=False)
          int mapping = mappingInfo.coreIndex;
          // If we don't have a core bond, the label belongs to the neighbor
          if (!coreBond) {
            mapping = allIndices[nbrIdx];
          }

          // we want to order the dummies in the same orders as
          //  the mappings, if not labelling by Index they are in arbitrary
          //  order
          //  right now so save and sort later.
          if (mapping != -1) {
            dummies.emplace_back(mapping, newAt.descriptor());
          } else {
            dummies.emplace_back(matchingIndices[nbrIdx], newAt.descriptor());
          }

          dummyAtomNbrs.push_back(nbrIdx);
          newBonds.push_back(
              dummyBond(connectingBond, mappingInfo.molIndex, newAt->getIdx()));

          // Check to see if we are breaking a stereo bond definition, by
          // removing one of the stereo atoms If so, set to the new atom
          for (const auto bond : newMol->atomBonds(sidechainAtom)) {
            if (bond->getIdx() == connectingBond->getIdx()) {
              continue;
            }

            if (bond->getStereo() > Bond::STEREOANY) {
              if (const int slot = bond->stereoAtomSlot(nbrIdx); slot >= 0) {
                bond->setStereoAtom(slot, newAt->getIdx());
              }
            }
          }

          // we may be changing the bond ordering at the atom.
          // e.g. replacing the N in C[C@](Cl)(N)F gives an atom ordering of
          // C[C?](Cl)(F)[X]
          // so we need the SMILES C[C@@](Cl)(F)[X] to maintain the appropriate
          // chirality
          // check for these cases and adjust our chirality flags as
          // appropriate.
          //
          if (sidechainAtom->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ||
              sidechainAtom->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW) {
            bool switchIt = false;
            switch (sidechainAtom->getDegree()) {
              case 4:
                //     start:         ordering:        swap?
                //   N[C@](F)(Cl)C -> F[C@@](Cl)(C)X    yes
                //   F[C@](N)(Cl)C -> F[C@](Cl)(C)X     no
                //   F[C@](Cl)(N)C -> F[C@@](Cl)(C)X    yes
                //   F[C@](Cl)(C)N -> F[C@](Cl)(C)X     no
                if (!(whichNbr % 2)) {
                  switchIt = true;
                }
                break;
              case 3:
                // things are different in the degree three case because of the
                // implicit H:
                //     start:         ordering:     swap?
                //   N[C@H](F)C -> [C@H](F)(C)X     yes
                //   [C@H](N)(F)C -> [C@H](F)(C)X   no
                //   F[C@H](N)C -> F[C@@H](C)X      yes
                //   F[C@H](C)N -> F[C@H](C)X       no
                if (whichNbr == 1) {
                  switchIt = true;
                }
                break;
            }
            if (switchIt) {
              sidechainAtom->invertChirality();
            }
            // the neighbor count needs to be decremented, in case an additional
            // bond to the core is present at this chiral center (unlikely!),
            // because this bond will now be at the end of the neighbor list.
            --whichNbr;
          }
        }
        ++whichNbr;
      }
      // add the bonds now, after we've finished the loop over neighbors:
      for (auto &newBond : newBonds) {
        addDummyBond(*res, std::move(newBond));
      }
    }
  }

  if (!labelByIndex) {
    // sort the mapping indices, but label from 1..N
    std::stable_sort(dummies.begin(), dummies.end());
    for (size_t nDummy = 0; nDummy < dummies.size(); ++nDummy) {
      AtomHandle<EditableMol<Mol>>(*res, dummies[nDummy].second)
          ->setIsotope(nDummy + 1);
    }
  } else {
    // don't sort, just label by the index
    for (auto &dummy : dummies) {
      AtomHandle<EditableMol<Mol>>(*res, dummy.second)->setIsotope(dummy.first);
    }
  }

  boost::dynamic_bitset<> removedAtoms(mol.getNumAtoms());
  // the index that each atom we keep has once the others are gone
  std::vector<unsigned int> newIndices(origNumAtoms);
  unsigned int numKept = 0;
  bool removedRingAtom = false;
  newMol->beginBatchEdit();
  for (unsigned int i = 0; i < origNumAtoms; ++i) {
    if (keepAtoms[i]) {
      newIndices[i] = numKept++;
    } else {
      res->removeAtom(i);
      removedAtoms.set(i);
      if (!removedRingAtom && mol.getRingInfo() &&
          mol.getRingInfo()->isInitialized() &&
          mol.getRingInfo()->numAtomRings(i)) {
        removedRingAtom = true;
      }
    }
  }
  if (removedRingAtom) {
    setSubMolBrokenRingStereo(newMol, removedAtoms);
    for (auto bond : newMol->bonds()) {
      bond->clearProp(replaceCoreDummyBond);
    }
  }
  newMol->commitBatchEdit();

  updateConformers(mol, newMol, removedAtoms);

  // Update any terminal dummy atom coordinates after removing atoms not in the
  // keeplist and calling updateSubMolConfs. Each dummy atom has one new bond,
  // and those follow the other bonds.
  for (unsigned int bondIdx = newMol->getNumBonds() - dummyAtomNbrs.size();
       bondIdx < newMol->getNumBonds(); ++bondIdx) {
    const auto newBond = newMol->getBondWithIdx(bondIdx);
    auto beginAtom = newBond->getBeginAtom();
    auto endAtom = newBond->getEndAtom();
    CHECK_INVARIANT(beginAtom->getDegree() == 1 || endAtom->getDegree() == 1,
                    "neither atom has degree one");
    if (newMol->getNumConformers()) {
      if (endAtom->getAtomicNum() == 0 && endAtom->getDegree() == 1) {
        MolOps::setTerminalAtomCoords(*res, endAtom->getIdx(),
                                      beginAtom->getIdx());
      } else {
        MolOps::setTerminalAtomCoords(*res, beginAtom->getIdx(),
                                      endAtom->getIdx());
      }
    }
  }

  // make a guess at the position of the dummy atoms showing the attachment
  // point:
  for (auto citer = mol.beginConformers(); citer != mol.endConformers();
       ++citer) {
    const auto newConf = newMol->editableConformer((*citer)->getId());
    for (unsigned int i = 0; i < dummyAtomNbrs.size(); ++i) {
      newConf->setAtomPos(numKept + i, (*citer)->getAtomPos(dummyAtomNbrs[i]));
    }
  }

  // copy over stereo groups
  copyGroupsToNewAtoms(
      mol, newMol, [&](const auto &atom) -> AtomHandle<EditableMol<Mol>> {
        if (!keepAtoms[atom->getIdx()]) {
          return nullptr;
        }
        return newMol->getAtomWithIdx(newIndices[atom->getIdx()]);
      });

  // clear computed props and do basic updates on
  // the resulting molecule, but allow unhappiness:
  newMol->clearComputedProps(true);
  newMol->updatePropertyCache(false);

  return res;
}

//! The body of RDKit::replaceCore without a match.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> matchedCoreToDummies(
    const Mol &mol, const Mol &coreQuery, bool replaceDummies,
    bool labelByIndex, bool requireDummyMatch, bool useChirality) {
  // do the substructure matching and get the atoms that match the query
  const auto matchV = firstMatch(mol, coreQuery, useChirality);

  // if we didn't find any matches, there's nothing to be done here
  // simply return null to indicate the problem
  if (matchV.size() == 0) {
    return nullptr;
  }

  return coreToDummies<Mol>(MolHandle(mol), MolHandle(coreQuery), matchV,
                            replaceDummies, labelByIndex, requireDummyMatch);
}

//! \name The shortest paths matrix, which ROMol stores
//! @{
boost::shared_array<int> pathMatrix(const ROMol &mol) {
  MolOps::getDistanceMat(mol, false, false, true);
  boost::shared_array<int> pathMat;
  mol.getProp(common_properties::DistanceMatrix_Paths, pathMat);
  return pathMat;
}
std::vector<int> pathMatrix(const RDMol &mol) {
  std::vector<int> pathMat;
  MolOps::getDistanceMat(mol, false, false, &pathMat);
  return pathMat;
}
//! @}

//! The body of RDKit::MurckoDecompose.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> murckoScaffold(const Mol &mol) {
  auto newMol = std::make_unique<EditableMol<Mol>>(mol);
  const MolHandle res(*newMol);
  unsigned int nAtoms = res->getNumAtoms();
  if (!nAtoms) {
    return newMol;
  }

  // start by getting the shortest paths matrix:
  const auto pathMat = pathMatrix(mol);

  boost::dynamic_bitset<> keepAtoms(nAtoms);
  const RingInfo *ringInfo = res->getRingInfo();
  for (unsigned int i = 0; i < nAtoms; ++i) {
    if (ringInfo->numAtomRings(i)) {
      keepAtoms[i] = 1;
    }
  }
  const auto rings = ringInfo->atomRings();
  // std::cerr<<"  rings: "<<rings.size()<<std::endl;
  // now find the shortest paths between each ring system and mark the atoms
  // along each as being keepers:
  for (size_t ringIdxI = 0; ringIdxI < rings.size(); ++ringIdxI) {
    for (size_t ringIdxJ = ringIdxI + 1; ringIdxJ < rings.size(); ++ringIdxJ) {
      int atomI = rings[ringIdxI][0];
      int atomJ = rings[ringIdxJ][0];
      // std::cerr<<atomI<<" -> "<<atomJ<<": ";
      while (atomI != atomJ) {
        keepAtoms[atomI] = 1;
        atomI = pathMat[atomJ * nAtoms + atomI];
        // test for the disconnected case:
        if (atomI < 0) {
          break;
        }
        // std::cerr<<atomI<<" ";
      }
      // std::cerr<<std::endl;
    }
  }

  boost::dynamic_bitset<> removedAtoms(nAtoms);
  res->beginBatchEdit();
  for (unsigned int i = 0; i < nAtoms; ++i) {
    if (!keepAtoms[i]) {
      const auto atom = res->getAtomWithIdx(i);
      bool removeIt = true;

      // check if the atom has a neighboring keeper:
      for (auto nbr : res->atomNeighbors(atom)) {
        if (keepAtoms[nbr->getIdx()]) {
          if (res->getBondBetweenAtoms(atom->getIdx(), nbr->getIdx())
                  ->getBondType() == Bond::DOUBLE) {
            removeIt = false;
            break;
          } else if (nbr->getIsAromatic() && nbr->getAtomicNum() != 6) {
            // fix aromatic heteroatoms:
            nbr->setNumExplicitHs(1);
          } else if (nbr->getIsAromatic() && nbr->getAtomicNum() == 6 &&
                     nbr->getFormalCharge() == 1) {
            // fix aromatic carbocations
            nbr->setNumExplicitHs(1);
          } else if (nbr->getNoImplicit() ||
                     nbr->getChiralTag() != Atom::CHI_UNSPECIFIED) {
            nbr->clearExplicitHs();
            nbr->setChiralTag(Atom::CHI_UNSPECIFIED);
          }
        }
      }

      if (removeIt) {
        newMol->removeAtom(atom->getIdx());
        removedAtoms.set(atom->getIdx());
      }
    }
  }
  res->commitBatchEdit();

  updateConformers(MolHandle(mol), res, removedAtoms);
  res->clearComputedProps();

  return newMol;
}

//! Gives the atoms of \c mol2, which follow those of \c mol1 in \c res, their
//! positions plus \c offset, in the conformers whose IDs \c mol2 has.
template <class Mol>
void combineConformers(MolHandle<Mol> res, MolHandle<const Mol> mol1,
                       MolHandle<const Mol> mol2, RDGeom::Point3D offset) {
  const unsigned int nAtoms1 = mol1.getNumAtoms();
  // copy over coordinates
  if (mol1.getNumConformers() && mol2.getNumConformers()) {
    if (mol1.getNumConformers() != mol2.getNumConformers()) {
      BOOST_LOG(rdWarningLog)
          << "combineMols: molecules have unequal numbers of conformers"
          << std::endl;
    }
    for (auto conf1It = res.beginConformers(); conf1It != res.endConformers();
         ++conf1It) {
      const auto conf1 = *conf1It;
      try {
        const auto conf2 = mol2.getConformer(conf1->getId());
        for (unsigned int i = 0; i < mol2.getNumAtoms(); ++i) {
          conf1->setAtomPos(i + nAtoms1, conf2->getAtomPos(i) + offset);
        }
      } catch (ConformerException &) {
        BOOST_LOG(rdWarningLog) << "combineMols: conformer id "
                                << conf1->getId() << " not found in mol2";
      }
    }
  }
}
}  // namespace

ROMol *deleteSubstructs(const ROMol &mol, const ROMol &query, bool onlyFrags,
                        bool useChirality) {
  return deleteMatches(mol, query, onlyFrags, useChirality).release();
}
std::unique_ptr<RDMol> deleteSubstructs(const RDMol &mol, const RDMol &query,
                                        bool onlyFrags, bool useChirality) {
  return deleteMatches(mol, query, onlyFrags, useChirality);
}

std::vector<ROMOL_SPTR> replaceSubstructs(
    const ROMol &mol, const ROMol &query, const ROMol &replacement,
    bool replaceAll, unsigned int replacementConnectionPoint,
    bool useChirality) {
  return replaceMatches<ROMOL_SPTR>(mol, query, replacement, replaceAll,
                                    replacementConnectionPoint, useChirality);
}
std::vector<std::unique_ptr<RDMol>> replaceSubstructs(
    const RDMol &mol, const RDMol &query, const RDMol &replacement,
    bool replaceAll, unsigned int replacementConnectionPoint,
    bool useChirality) {
  return replaceMatches<std::unique_ptr<RDMol>>(
      mol, query, replacement, replaceAll, replacementConnectionPoint,
      useChirality);
}

ROMol *replaceSidechains(const ROMol &mol, const ROMol &coreQuery,
                         bool useChirality) {
  return sidechainsToDummies(mol, coreQuery, useChirality).release();
}
std::unique_ptr<RDMol> replaceSidechains(const RDMol &mol,
                                         const RDMol &coreQuery,
                                         bool useChirality) {
  return sidechainsToDummies(mol, coreQuery, useChirality);
}

ROMol *replaceCore(const ROMol &mol, const ROMol &core,
                   const MatchVectType &matchV, bool replaceDummies,
                   bool labelByIndex, bool requireDummyMatch) {
  return coreToDummies<ROMol>(MolHandle(mol), MolHandle(core), matchV,
                              replaceDummies, labelByIndex, requireDummyMatch)
      .release();
}
std::unique_ptr<RDMol> replaceCore(const RDMol &mol, const RDMol &core,
                                   const MatchVectType &matchV,
                                   bool replaceDummies, bool labelByIndex,
                                   bool requireDummyMatch) {
  return coreToDummies<RDMol>(MolHandle(mol), MolHandle(core), matchV,
                              replaceDummies, labelByIndex, requireDummyMatch);
}

ROMol *replaceCore(const ROMol &mol, const ROMol &coreQuery,
                   bool replaceDummies, bool labelByIndex,
                   bool requireDummyMatch, bool useChirality) {
  return matchedCoreToDummies(mol, coreQuery, replaceDummies, labelByIndex,
                              requireDummyMatch, useChirality)
      .release();
}
std::unique_ptr<RDMol> replaceCore(const RDMol &mol, const RDMol &coreQuery,
                                   bool replaceDummies, bool labelByIndex,
                                   bool requireDummyMatch, bool useChirality) {
  return matchedCoreToDummies(mol, coreQuery, replaceDummies, labelByIndex,
                              requireDummyMatch, useChirality);
}

ROMol *MurckoDecompose(const ROMol &mol) {
  return murckoScaffold(mol).release();
}
std::unique_ptr<RDMol> MurckoDecompose(const RDMol &mol) {
  return murckoScaffold(mol);
}

ROMol *combineMols(const ROMol &mol1, const ROMol &mol2,
                   RDGeom::Point3D offset) {
  auto *res = new RWMol(mol1);
  res->insertMol(mol2);
  combineConformers<ROMol>(MolHandle<ROMol>(*res), MolHandle(mol1),
                           MolHandle(mol2), offset);
  res->clearComputedProps(true);
  return (ROMol *)res;
}
std::unique_ptr<RDMol> combineMols(const RDMol &mol1, const RDMol &mol2,
                                   RDGeom::Point3D offset) {
  auto res = std::make_unique<RDMol>(mol1);
  res->insertMol(mol2);
  combineConformers<RDMol>(MolHandle(*res), MolHandle(mol1), MolHandle(mol2),
                           offset);
  res->clearComputedProps(true);
  return res;
}

void addRecursiveQueries(
    ROMol &mol, const std::map<std::string, ROMOL_SPTR> &queries,
    const std::string_view &propName,
    std::vector<std::pair<unsigned int, std::string>> *reactantLabels) {
  std::string delim = ",";
  boost::char_separator<char> sep(delim.c_str());
  if (reactantLabels != nullptr) {
    (*reactantLabels).resize(0);
  }

  ROMol::VERTEX_ITER atBegin, atEnd;
  boost::tie(atBegin, atEnd) = mol.getVertices();
  while (atBegin != atEnd) {
    Atom *at = mol[*atBegin];
    ++atBegin;
    if (!at->hasProp(propName)) {
      continue;
    }
    std::string pval;
    at->getProp(propName, pval);
    std::string maybeSmarts =
        pval;  // keep unmodified in case we are a smarts string
    boost::algorithm::to_lower(pval);
    if (reactantLabels != nullptr) {
      std::pair<unsigned int, std::string> label(at->getIdx(), pval);
      (*reactantLabels).push_back(label);
    }

    QueryAtom::QUERYATOM_QUERY *qToAdd = nullptr;
    bool notFound = false;
    if (pval.find(delim) != std::string::npos) {
      boost::tokenizer<boost::char_separator<char>> tokens(pval, sep);
      boost::tokenizer<boost::char_separator<char>>::iterator token;
      qToAdd = new ATOM_OR_QUERY();
      qToAdd->setDescription("AtomOr");

      for (token = tokens.begin(); token != tokens.end(); ++token) {
        auto iter = queries.find(*token);
        if (iter == queries.end()) {
          delete qToAdd;
          notFound = true;
          break;
        }
        auto *tqp = new RecursiveStructureQuery(new ROMol(*(iter->second)));
        std::shared_ptr<RecursiveStructureQuery> nq(tqp);
        qToAdd->addChild(nq);
      }
    } else {
      auto iter = queries.find(pval);
      if (iter == queries.end()) {
        notFound = true;
      } else {
        qToAdd = new RecursiveStructureQuery(new ROMol(*(iter->second)));
      }
    }

    if (notFound) {
      // See if we are actually a smarts expression already
      RWMol *m = nullptr;
      try {
        m = SmartsToMol(maybeSmarts);
        if (!m) {
          throw KeyErrorException(pval);
        }
        qToAdd = new RecursiveStructureQuery(m);
      } catch (...) {
        throw KeyErrorException(pval);
      }
    }

    if (!at->hasQuery()) {
      QueryAtom qAt(*at);
      unsigned int idx = at->getIdx();
      static_cast<RWMol &>(mol).replaceAtom(idx, &qAt);
      at = mol.getAtomWithIdx(idx);
    }
    at->expandQuery(qToAdd, Queries::COMPOSITE_AND);
  }
}

void parseQueryDefFile(std::istream *inStream,
                       std::map<std::string, ROMOL_SPTR> &queryDefs,
                       bool standardize, const std::string &delimiter,
                       const std::string &comment, unsigned int nameColumn,
                       unsigned int smartsColumn) {
  PRECONDITION(inStream, "no stream");
  queryDefs.clear();

  boost::char_separator<char> sep(delimiter.c_str());
  unsigned int line = 0;
  std::string tempStr;
  while (!inStream->eof() && !inStream->fail()) {
    line++;
    tempStr = getLine(inStream);
    if (tempStr == "" || tempStr.find(comment) == 0) {
      continue;
    }
    boost::tokenizer<boost::char_separator<char>> tokens(tempStr, sep);
    unsigned int tpos;
    boost::tokenizer<boost::char_separator<char>>::iterator token;
    std::string qname = "";
    std::string qval = "";
    for (token = tokens.begin(), tpos = 0; token != tokens.end();
         ++token, ++tpos) {
      if (tpos == nameColumn) {
        qname = *token;
      } else if (tpos == smartsColumn) {
        qval = *token;
      }
    }
    boost::trim_if(qname, boost::is_any_of(" \t"));
    boost::trim_if(qval, boost::is_any_of(" \t"));
    if (qname == "" || qval == "") {
      continue;
    }
    RWMol *m = nullptr;
    try {
      m = SmartsToMol(qval);
    } catch (...) {
      m = nullptr;
    }
    if (!m) {
      BOOST_LOG(rdWarningLog) << "cannot convert SMARTS " << qval
                              << " to molecule at line " << line << std::endl;
      continue;
    }
    ROMOL_SPTR msptr(m);
    if (standardize) {
      boost::algorithm::to_lower(qname);
    }
    queryDefs[qname] = msptr;
  }
}

void parseQueryDefFile(const std::string &filename,
                       std::map<std::string, ROMOL_SPTR> &queryDefs,
                       bool standardize, const std::string &delimiter,
                       const std::string &comment, unsigned int nameColumn,
                       unsigned int smartsColumn) {
  std::ifstream inStream(filename.c_str());
  if (!inStream || (inStream.bad())) {
    std::ostringstream errout;
    errout << "Bad input file " << filename;
    throw BadFileException(errout.str());
  }
  parseQueryDefFile(&inStream, queryDefs, standardize, delimiter, comment,
                    nameColumn, smartsColumn);
}

void parseQueryDefText(const std::string &queryDefText,
                       std::map<std::string, ROMOL_SPTR> &queryDefs,
                       bool standardize, const std::string &delimiter,
                       const std::string &comment, unsigned int nameColumn,
                       unsigned int smartsColumn) {
  std::stringstream inStream(queryDefText);
  parseQueryDefFile(&inStream, queryDefs, standardize, delimiter, comment,
                    nameColumn, smartsColumn);
}
}  // end of namespace RDKit
