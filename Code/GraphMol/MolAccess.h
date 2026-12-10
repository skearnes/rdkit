//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file MolAccess.h
//! MolAccessor for ROMol and RWMol, through which a v1 file builds an
//! algorithm body from Shared/. Shared/MolAccessor.h describes the members.
#ifndef RD_MOLACCESS_H
#define RD_MOLACCESS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Canon.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Rings.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/SubstanceGroup.h>
#include <GraphMol/new_canon.h>
#include <RDGeneral/types.h>

#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace RDKit {
namespace Canon::details {
// Defined in Canon.cpp.
RDKIT_GRAPHMOL_EXPORT bool hasSingleHQuery(const Atom::QUERYATOM_QUERY *q);
}  // namespace Canon::details

template <>
struct MolAccessor<ROMol> {
  static constexpr bool hasLegacyModes = true;

  //! The canonical traversal's stack for this molecule type.
  using MolStack = Canon::MolStack;

  // Topology

  static auto atoms(ROMol &mol) { return mol.atoms(); }
  static auto atoms(const ROMol &mol) { return mol.atoms(); }

  static auto bonds(ROMol &mol) { return mol.bonds(); }
  static auto bonds(const ROMol &mol) { return mol.bonds(); }

  static unsigned int numAtoms(const ROMol &mol) { return mol.getNumAtoms(); }
  static unsigned int numBonds(const ROMol &mol) { return mol.getNumBonds(); }

  static auto atomBonds(ROMol &mol, const Atom *atom) {
    return mol.atomBonds(atom);
  }
  static auto atomBonds(const ROMol &mol, const Atom *atom) {
    return mol.atomBonds(atom);
  }

  static unsigned int atomIndex(const ROMol &, const Atom *atom) {
    return atom->getIdx();
  }

  static unsigned int otherAtomIndex(const ROMol &, const Bond *bond,
                                     unsigned int atomIdx) {
    return bond->getOtherAtomIdx(atomIdx);
  }

  static unsigned int endAtomIndex(const ROMol &, const Bond *bond) {
    return bond->getEndAtomIdx();
  }

  //! The bond's begin and end atoms, writable as Bond hands them out.
  static Atom *beginAtom(const ROMol &, const Bond *bond) {
    return bond->getBeginAtom();
  }
  static Atom *endAtom(const ROMol &, const Bond *bond) {
    return bond->getEndAtom();
  }

  static unsigned int beginAtomIndex(const ROMol &, const Bond *bond) {
    return bond->getBeginAtomIdx();
  }

  static unsigned int bondIndex(const ROMol &, const Bond *bond) {
    return bond->getIdx();
  }

  static Atom *atomWithIndex(ROMol &mol, unsigned int atomIdx) {
    return mol.getAtomWithIdx(atomIdx);
  }
  static const Atom *atomWithIndex(const ROMol &mol, unsigned int atomIdx) {
    return mol.getAtomWithIdx(atomIdx);
  }

  //! The bond with index \c bondIdx, found in linear time.
  static Bond *bondWithIndex(ROMol &mol, unsigned int bondIdx) {
    return mol.getBondWithIdx(bondIdx);
  }
  static const Bond *bondWithIndex(const ROMol &mol, unsigned int bondIdx) {
    return mol.getBondWithIdx(bondIdx);
  }

  static auto atomNeighbors(ROMol &mol, const Atom *atom) {
    return mol.atomNeighbors(atom);
  }
  static auto atomNeighbors(const ROMol &mol, const Atom *atom) {
    return mol.atomNeighbors(atom);
  }

  static Atom *otherAtom(ROMol &, Bond *bond, const Atom *atom) {
    return bond->getOtherAtom(atom);
  }
  static const Atom *otherAtom(const ROMol &, const Bond *bond,
                               const Atom *atom) {
    return bond->getOtherAtom(atom);
  }

  //! The bond between two atoms, or a descriptor that hasBond rejects.
  static Bond *bondBetween(ROMol &mol, unsigned int atom1,
                           unsigned int atom2) {
    return mol.getBondBetweenAtoms(atom1, atom2);
  }
  static const Bond *bondBetween(const ROMol &mol, unsigned int atom1,
                                 unsigned int atom2) {
    return mol.getBondBetweenAtoms(atom1, atom2);
  }
  static bool hasBond(const Bond *bond) { return bond != nullptr; }

  //! A bond descriptor that hasBond rejects.
  static Bond *noBond(ROMol &) { return nullptr; }
  static const Bond *noBond(const ROMol &) { return nullptr; }

  //! An atom descriptor for no atom, as for an implicit hydrogen.
  static Atom *noAtom(ROMol &) { return nullptr; }
  static const Atom *noAtom(const ROMol &) { return nullptr; }

  //! The ring information, writable even through a const ROMol.
  static RingInfo *ringInfo(const ROMol &mol) { return mol.getRingInfo(); }

  //! The number of bonds in the graph, without implicit hydrogens.
  static unsigned int degree(const ROMol &, const Atom *atom) {
    return atom->getDegree();
  }

  // Atom fields

  static int atomicNum(const ROMol &, const Atom *atom) {
    return atom->getAtomicNum();
  }

  //! The element symbol, or a dummy atom's label.
  static std::string symbol(const ROMol &, const Atom *atom) {
    return atom->getSymbol();
  }

  static int formalCharge(const ROMol &, const Atom *atom) {
    return atom->getFormalCharge();
  }

  static unsigned int numRadicalElectrons(const ROMol &, const Atom *atom) {
    return atom->getNumRadicalElectrons();
  }

  static Atom::ChiralType chiralTag(const ROMol &, const Atom *atom) {
    return atom->getChiralTag();
  }

  static void setChiralTag(ROMol &, Atom *atom, Atom::ChiralType tag) {
    atom->setChiralTag(tag);
  }

  //! The atom's common_properties::_chiralPermutation, or 0 without one.
  static unsigned int chiralPermutation(const ROMol &, const Atom *atom) {
    unsigned int perm = 0;
    atom->getPropIfPresent(common_properties::_chiralPermutation, perm);
    return perm;
  }

  static void setChiralPermutation(ROMol &, Atom *atom, unsigned int perm) {
    atom->setProp(common_properties::_chiralPermutation, perm);
  }

  //! Reads the atom's common_properties::_chiralPermutation as an int, which
  //! a caller may have set negative, if the atom has one.
  static bool signedChiralPermutationIfPresent(const ROMol &, const Atom *atom,
                                               int &perm) {
    return atom->getPropIfPresent(common_properties::_chiralPermutation, perm);
  }

  //! Stores the permutation as an int.
  static void setSignedChiralPermutation(ROMol &, Atom *atom, int perm) {
    atom->setProp(common_properties::_chiralPermutation, perm);
  }

  //! The permutation that describes the atom's non-tetrahedral stereo with
  //! its bonds in the order of \c probe, or 0 without one.
  static unsigned int chiralPermutationForOrder(const ROMol &, const Atom *atom,
                                                const INT_LIST &probe) {
    return Chirality::getChiralPermutation(atom, probe);
  }

  static Atom::HybridizationType hybridization(const ROMol &,
                                               const Atom *atom) {
    return atom->getHybridization();
  }

  static void setHybridization(ROMol &, Atom *atom,
                               Atom::HybridizationType hybridization) {
    atom->setHybridization(hybridization);
  }

  //! The number of bonds, counting implicit hydrogens.
  static unsigned int totalDegree(const ROMol &, const Atom *atom) {
    return atom->getTotalDegree();
  }

  static unsigned int totalValence(const ROMol &, const Atom *atom) {
    return atom->getTotalValence();
  }

  //! The explicit valence, counting explicit hydrogens. Needs the explicit
  //! valence computed.
  static unsigned int explicitValence(const ROMol &, const Atom *atom) {
    return atom->getValence(Atom::ValenceType::EXPLICIT);
  }

  //! Recomputes the explicit valence without checking it, and returns it as
  //! explicitValence does.
  static unsigned int calcExplicitValence(ROMol &, Atom *atom) {
    return atom->calcExplicitValence(false);
  }

  //! Recomputes the implicit valence without checking it, and returns it.
  static unsigned int calcImplicitValence(ROMol &, Atom *atom) {
    return atom->calcImplicitValence(false);
  }

  //! The implicit valence. Needs the implicit valence computed.
  static unsigned int implicitValence(const ROMol &, const Atom *atom) {
    return atom->getValence(Atom::ValenceType::IMPLICIT);
  }

  static unsigned int numExplicitHs(const ROMol &, const Atom *atom) {
    return atom->getNumExplicitHs();
  }

  //! Whether the hydrogen count is fixed rather than computed from the
  //! valence model: noImplicit.
  static bool hydrogenCountFixed(const ROMol &, const Atom *atom) {
    return atom->getNoImplicit();
  }

  static void setFormalCharge(ROMol &, Atom *atom, int charge) {
    atom->setFormalCharge(charge);
  }

  static void setNumRadicalElectrons(ROMol &, Atom *atom, unsigned int num) {
    atom->setNumRadicalElectrons(num);
  }

  static int countAtomElec(const ROMol &, const Atom *atom) {
    return MolOps::countAtomElec(atom);
  }

  static unsigned int isotope(const ROMol &, const Atom *atom) {
    return atom->getIsotope();
  }

  static int atomMapNum(const ROMol &, const Atom *atom) {
    return atom->getAtomMapNum();
  }

  static void setAtomMapNum(ROMol &, Atom *atom, int mapNum) {
    atom->setAtomMapNum(mapNum);
  }

  //! Whether the atom's query requires exactly one hydrogen, as the SMARTS
  //! [C;H1] does.
  static bool hasSingleHQuery(const ROMol &, const Atom *atom) {
    return atom->hasQuery() &&
           Canon::details::hasSingleHQuery(atom->getQuery());
  }

  static bool hasQuery(const ROMol &, const Atom *atom) {
    return atom->hasQuery();
  }

  //! Whether the atom or one of its bonds is aromatic.
  static bool isAromaticAtom(const ROMol &, const Atom *atom) {
    return RDKit::isAromaticAtom(*atom);
  }

  //! The atom's own aromatic flag, which isAromaticAtom widens to its bonds.
  static bool atomIsAromatic(const ROMol &, const Atom *atom) {
    return atom->getIsAromatic();
  }

  static void setAtomIsAromatic(ROMol &, Atom *atom, bool aromatic) {
    atom->setIsAromatic(aromatic);
  }

  //! Whether the atom is a metal, by the definition of the \c M query.
  static bool isMetal(const ROMol &, const Atom *atom) {
    return QueryOps::isMetal(*atom);
  }

  //! Whether the atom is a bridgehead, found in the molecule's own rings,
  //! which queryIsAtomBridgehead symmetrizes first if needed. \c rings, the
  //! same rings, goes unused.
  static bool isAtomBridgehead(const ROMol &, const RingInfo &,
                               const Atom *atom) {
    return queryIsAtomBridgehead(atom);
  }

  //! Whether the atom is a dummy: atomic number 0 without a query, or a query
  //! that matches any atom.
  static bool isAtomDummy(const ROMol &, const Atom *atom) {
    return RDKit::isAtomDummy(atom);
  }

  //! Whether the atom has a complex query, as isComplexQuery defines it.
  static bool isComplexAtomQuery(const ROMol &, const Atom *atom) {
    return RDKit::isComplexQuery(atom);
  }

  //! The number of hydrogens on the atom that are not in the graph: the
  //! explicit and implicit hydrogens.
  static unsigned int totalNumHs(const ROMol &, const Atom *atom) {
    return atom->getTotalNumHs();
  }

  //! totalNumHs plus the hydrogen atoms bonded to the atom in the graph.
  static unsigned int totalNumHsWithNeighbors(const ROMol &, const Atom *atom) {
    return atom->getTotalNumHs(true);
  }

  //! The isotope's mass, or the element's atomic weight without an isotope.
  static double mass(const ROMol &, const Atom *atom) {
    return atom->getMass();
  }

  //! Whether the atom carries common_properties::isImplicit.
  static bool isImplicitHydrogen(const ROMol &, const Atom *atom) {
    return atom->hasProp(common_properties::isImplicit);
  }

  //! Whether the atom has square-planar, trigonal-bipyramidal, or octahedral
  //! stereo.
  static bool hasNonTetrahedralStereo(const ROMol &, const Atom *atom) {
    return Chirality::hasNonTetrahedralStereo(atom);
  }

  //! The number of swaps that turn \c probe into the order of the atom's
  //! bonds.
  static int perturbationOrder(const ROMol &, const Atom *atom,
                               const INT_LIST &probe) {
    return atom->getPerturbationOrder(probe);
  }

  static void invertChirality(ROMol &, Atom *atom) {
    atom->invertChirality();
  }

  //! Marks the atom with common_properties::_UnknownStereo.
  static void setUnknownStereo(ROMol &, Atom *atom) {
    atom->setProp(common_properties::_UnknownStereo, 1);
  }

  //! Updates the atom's cached valences without checking them.
  static void updatePropertyCache(ROMol &, Atom *atom) {
    atom->updatePropertyCache(false);
  }

  //! Whether the atom's cached valences are missing or stale.
  static bool atomNeedsUpdatePropertyCache(const ROMol &, const Atom *atom) {
    return atom->needsUpdatePropertyCache();
  }

  // Bond fields

  static Bond::BondType bondType(const ROMol &, const Bond *bond) {
    return bond->getBondType();
  }

  static double bondTypeAsDouble(const ROMol &, const Bond *bond) {
    return bond->getBondTypeAsDouble();
  }

  static void setBondType(ROMol &, Bond *bond, Bond::BondType type) {
    bond->setBondType(type);
  }

  static void setBeginAtom(ROMol &, Bond *bond, Atom *atom) {
    bond->setBeginAtom(atom);
  }

  static void setEndAtom(ROMol &, Bond *bond, Atom *atom) {
    bond->setEndAtom(atom);
  }

  static bool bondIsAromatic(const ROMol &, const Bond *bond) {
    return bond->getIsAromatic();
  }

  static void setBondIsAromatic(ROMol &, Bond *bond, bool aromatic) {
    bond->setIsAromatic(aromatic);
  }

  //! Whether the bond has a query that matches on bond type.
  static bool hasBondTypeQuery(const ROMol &, const Bond *bond) {
    return QueryOps::hasBondTypeQuery(*bond);
  }

  //! Whether the bond has a query that matches on bond order: a BondOrder
  //! query or a complex bond type query.
  static bool isBondOrderQuery(const ROMol &, const Bond *bond) {
    if (!bond->hasQuery()) {
      return false;
    }
    const auto q = dynamic_cast<const QueryBond *>(bond)->getQuery();
    return q->getTypeLabel() == "BondOrder" ||
           QueryOps::hasComplexBondTypeQuery(*q);
  }

  //! Whether the bond has a complex query, as isComplexQuery defines it.
  static bool isComplexBondQuery(const ROMol &, const Bond *bond) {
    return RDKit::isComplexQuery(bond);
  }

  static bool bondIsConjugated(const ROMol &, const Bond *bond) {
    return bond->getIsConjugated();
  }

  static void setBondIsConjugated(ROMol &, Bond *bond, bool conjugated) {
    bond->setIsConjugated(conjugated);
  }

  //! The bond's contribution to the atom's valence.
  static double valenceContrib(const ROMol &, const Bond *bond,
                               const Atom *atom) {
    return bond->getValenceContrib(atom);
  }

  static Bond::BondDir bondDir(const ROMol &, const Bond *bond) {
    return bond->getBondDir();
  }

  static void setBondDir(ROMol &, Bond *bond, Bond::BondDir dir) {
    bond->setBondDir(dir);
  }

  static Bond::BondStereo bondStereo(const ROMol &, const Bond *bond) {
    return bond->getStereo();
  }

  static void setBondStereo(ROMol &, Bond *bond, Bond::BondStereo stereo) {
    bond->setStereo(stereo);
  }

  //! The slot, 0 or 1, of \c atomIdx among the bond's stereo atoms, or -1.
  static int stereoAtomSlot(const ROMol &, const Bond *bond,
                            unsigned int atomIdx) {
    const auto &stereoAtoms = bond->getStereoAtoms();
    for (unsigned int slot = 0; slot < stereoAtoms.size(); ++slot) {
      if (stereoAtoms[slot] == static_cast<int>(atomIdx)) {
        return static_cast<int>(slot);
      }
    }
    return -1;
  }

  static void setStereoAtom(ROMol &, Bond *bond, int slot,
                            unsigned int atomIdx) {
    bond->getStereoAtoms()[slot] = static_cast<int>(atomIdx);
  }

  static void clearStereoAtoms(ROMol &, Bond *bond) {
    bond->getStereoAtoms().clear();
  }

  //! The indices of the bond's stereo atoms, or none.
  static const INT_VECT &stereoAtoms(const ROMol &, const Bond *bond) {
    return bond->getStereoAtoms();
  }

  static void setStereoAtoms(ROMol &, Bond *bond, unsigned int beginAtomIdx,
                             unsigned int endAtomIdx) {
    bond->setStereoAtoms(beginAtomIdx, endAtomIdx);
  }

  // Stereo groups, by index. The atoms and bonds of a group are descriptors.

  static unsigned int numStereoGroups(const ROMol &mol) {
    return mol.getStereoGroups().size();
  }

  static StereoGroupType stereoGroupType(const ROMol &mol,
                                         unsigned int groupIdx) {
    return mol.getStereoGroups()[groupIdx].getGroupType();
  }

  static unsigned int stereoGroupReadId(const ROMol &mol,
                                        unsigned int groupIdx) {
    return mol.getStereoGroups()[groupIdx].getReadId();
  }

  static unsigned int stereoGroupWriteId(const ROMol &mol,
                                         unsigned int groupIdx) {
    return mol.getStereoGroups()[groupIdx].getWriteId();
  }

  //! Assigns write IDs, as assignStereoGroupIds does, to groups of the given
  //! types whose write IDs are \c writeIds, in that order: a duplicate ID or
  //! a zero gets the next free one.
  static void assignStereoGroupWriteIds(
      const ROMol &, const std::vector<StereoGroupType> &types,
      std::vector<unsigned int> &writeIds) {
    std::vector<StereoGroup> groups;
    groups.reserve(types.size());
    for (unsigned int i = 0; i < types.size(); ++i) {
      groups.emplace_back(types[i], std::vector<Atom *>{},
                          std::vector<Bond *>{});
      groups.back().setWriteId(writeIds[i]);
    }
    assignStereoGroupIds(groups);
    for (unsigned int i = 0; i < groups.size(); ++i) {
      writeIds[i] = groups[i].getWriteId();
    }
  }

  static const std::vector<Atom *> &stereoGroupAtoms(const ROMol &mol,
                                                     unsigned int groupIdx) {
    return mol.getStereoGroups()[groupIdx].getAtoms();
  }

  static const std::vector<Bond *> &stereoGroupBonds(const ROMol &mol,
                                                     unsigned int groupIdx) {
    return mol.getStereoGroups()[groupIdx].getBonds();
  }

  //! An empty set of stereo groups for the molecule, which copyStereoGroup
  //! and addStereoGroup fill and setStereoGroups installs.
  static std::vector<StereoGroup> newStereoGroups(const ROMol &) { return {}; }

  //! Appends a copy of one of the molecule's stereo groups, IDs included.
  static void copyStereoGroup(const ROMol &mol, unsigned int groupIdx,
                              std::vector<StereoGroup> &groups) {
    groups.push_back(mol.getStereoGroups()[groupIdx]);
  }

  //! Appends a stereo group with the given read ID and no write ID.
  static void addStereoGroup(std::vector<StereoGroup> &groups,
                             StereoGroupType type, std::vector<Atom *> &&atoms,
                             std::vector<Bond *> &&bonds,
                             unsigned int readId = 0) {
    groups.emplace_back(type, std::move(atoms), std::move(bonds), readId);
  }

  //! Replaces the molecule's stereo groups.
  static void setStereoGroups(ROMol &mol, std::vector<StereoGroup> &&groups) {
    mol.setStereoGroups(std::move(groups));
  }

  // Conformers. v1 names one by pointer, null for none.

  static bool hasConformer(const ROMol &, const Conformer *conf) {
    return conf != nullptr;
  }

  static bool conformerIs3D(const ROMol &, const Conformer *conf) {
    return conf->is3D();
  }

  static const RDGeom::Point3D &conformerAtomPos(const ROMol &,
                                                 const Conformer *conf,
                                                 unsigned int atomIdx) {
    return conf->getAtomPos(atomIdx);
  }

  // The molecule

  static auto &substanceGroups(ROMol &mol) { return getSubstanceGroups(mol); }
  static auto &substanceGroups(const ROMol &mol) {
    return getSubstanceGroups(mol);
  }

  //! Removes common_properties::_isotopicHs from every atom.
  static void clearIsotopicHs(ROMol &mol) {
    for (auto atom : mol.atoms()) {
      if (atom->hasProp(common_properties::_isotopicHs)) {
        atom->clearProp(common_properties::_isotopicHs);
      }
    }
  }

  static void setIsotopicHs(ROMol &mol, unsigned int atomIdx,
                            const std::vector<unsigned int> &isotopes) {
    mol.getAtomWithIdx(atomIdx)->setProp(common_properties::_isotopicHs,
                                         isotopes);
  }

  static void clearComputedProps(ROMol &mol, bool includeRings) {
    mol.clearComputedProps(includeRings);
  }

  //! Whether the molecule as a whole has the property.
  static bool hasMolProp(const ROMol &mol, std::string_view key) {
    return mol.hasProp(key);
  }

  //! Reads the molecule's property into \c value, if it has it.
  template <class T>
  static bool molPropIfPresent(const ROMol &mol, std::string_view key,
                               T &value) {
    return mol.getPropIfPresent(key, value);
  }

  //! Sets a property of the molecule as a whole.
  template <class T>
  static void setMolProp(ROMol &mol, std::string_view key, const T &value,
                         bool computed) {
    mol.setProp(key, value, computed);
  }

  static void clearMolProp(ROMol &mol, std::string_view key) {
    mol.clearProp(key);
  }

  // Atom and bond properties

  static bool hasAtomProp(const ROMol &, const Atom *atom,
                          std::string_view key) {
    return atom->hasProp(key);
  }

  static bool hasBondProp(const ROMol &, const Bond *bond,
                          std::string_view key) {
    return bond->hasProp(key);
  }

  //! Reads the atom's property into \c value, if the atom has it.
  template <class T>
  static bool atomPropIfPresent(const ROMol &, const Atom *atom,
                                std::string_view key, T &value) {
    return atom->getPropIfPresent(key, value);
  }

  //! The names of the atom's properties that are neither private nor
  //! computed.
  static STR_VECT atomPropNames(const ROMol &, const Atom *atom) {
    bool includePrivate = false, includeComputed = false;
    return atom->getPropList(includePrivate, includeComputed);
  }

  //! The atom's property as a string, converting a value of another type.
  static std::string atomPropString(const ROMol &, const Atom *atom,
                                    const std::string &key) {
    return atom->getProp<std::string>(key);
  }

  //! Reads the bond's property into \c value, if the bond has it.
  template <class T>
  static bool bondPropIfPresent(const ROMol &, const Bond *bond,
                                std::string_view key, T &value) {
    return bond->getPropIfPresent(key, value);
  }

  template <class T>
  static void setAtomProp(ROMol &, Atom *atom, std::string_view key,
                          const T &value, bool computed) {
    atom->setProp(key, value, computed);
  }

  template <class T>
  static void setBondProp(ROMol &, Bond *bond, std::string_view key,
                          const T &value, bool computed) {
    bond->setProp(key, value, computed);
  }

  static void clearAtomProp(ROMol &, Atom *atom, std::string_view key) {
    atom->clearProp(key);
  }

  static void clearBondProp(ROMol &, Bond *bond, std::string_view key) {
    bond->clearProp(key);
  }

  //! Updates every atom's cached valences, checking them when \c strict.
  static void updatePropertyCaches(ROMol &mol, bool strict) {
    mol.updatePropertyCache(strict);
  }

  //! Whether any atom's cached valences are missing or stale.
  static bool needsUpdatePropertyCaches(const ROMol &mol) {
    return mol.needsUpdatePropertyCache();
  }

  //! A copy of the molecule that can be edited.
  static RWMol editableCopy(const ROMol &mol) { return RWMol(mol); }

  //! A copy without conformers, substance groups, bookmarks, or the
  //! molecule's properties: ROMol's quick copy.
  static ROMol quickCopy(const ROMol &mol) { return ROMol(mol, true); }

  //! A copy of each fragment, with \c atomMapping holding each fragment's
  //! atom indices in the molecule.
  static std::vector<boost::shared_ptr<ROMol>> fragmentCopies(
      const ROMol &mol, std::vector<std::vector<int>> &atomMapping) {
    return MolOps::getMolFrags(mol, false, nullptr, &atomMapping, false);
  }

  //! The number of fragments. Copies and sanitizes each fragment to count it.
  static unsigned int numFragments(const ROMol &mol) {
    return MolOps::getMolFrags(mol).size();
  }

  //! Whether the atom belongs to a molecule. SmilesWrite::GetAtomSmiles
  //! accepts atoms that do not.
  static bool atomHasOwningMol(const ROMol &, const Atom *atom) {
    return atom->hasOwningMol();
  }

  //! Whether the bond belongs to a molecule. SmilesWrite::GetBondSmiles
  //! accepts bonds that do not.
  static bool bondHasOwningMol(const ROMol &, const Bond *bond) {
    return bond->hasOwningMol();
  }

  //! Kekulizes a fragment that the SMILES writer copied with getMolFrags,
  //! which builds each fragment as an RWMol.
  static void kekulizeForWriting(ROMol &mol) {
    MolOps::Kekulize(static_cast<RWMol &>(mol));
  }

  //! Kekulizes the atoms and bonds in play of a copy that the SMILES writer
  //! made. TODO(skearnes/rdkit#92): MolFragmentToSmiles's copy is an ROMol,
  //! so this cast is undefined behavior.
  static void kekulizeFragmentForWriting(
      ROMol &mol, const boost::dynamic_bitset<> &atomsInPlay,
      const boost::dynamic_bitset<> &bondsInPlay) {
    MolOps::details::KekulizeFragment(static_cast<RWMol &>(mol), atomsInPlay,
                                      bondsInPlay);
  }

  static void canonicalizeEnhancedStereo(
      ROMol &mol, const std::vector<unsigned int> *atomRanks) {
    Canon::canonicalizeEnhancedStereo(mol, atomRanks);
  }

  // Other entry points

  static int findSSSR(const ROMol &mol) { return MolOps::findSSSR(mol); }

  static void fastFindRings(const ROMol &mol) { MolOps::fastFindRings(mol); }

  static int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                            MolOps::SymmetrizeSSSRAlgorithm algorithm,
                            bool recalcSSSR) {
    return MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
  }

  static int symmetrizeSSSR(ROMol &mol) { return MolOps::symmetrizeSSSR(mol); }

  //! Converts each ring from atom indices to bond indices.
  static void convertToBonds(const ROMol &mol, const VECT_INT_VECT &atomRings,
                             VECT_INT_VECT &bondRings) {
    RingUtils::convertToBonds(atomRings, bondRings, mol);
  }

  static void setConjugation(ROMol &mol) { MolOps::setConjugation(mol); }

  //! Whether stereochemistry has been assigned:
  //! common_properties::_StereochemDone.
  static bool isStereochemDone(const ROMol &mol) {
    return mol.hasProp(common_properties::_StereochemDone);
  }

  //! Marks stereochemistry as assigned, so that assignStereochemistry skips
  //! the molecule.
  static void setStereochemDone(ROMol &mol) {
    mol.setProp(common_properties::_StereochemDone, 1);
  }

  static void assignStereochemistry(ROMol &mol, bool cleanIt) {
    MolOps::assignStereochemistry(mol, cleanIt);
  }

  static void setHybridization(ROMol &mol) { MolOps::setHybridization(mol); }

  //! Ranks the atoms canonically.
  static void rankMolAtoms(const ROMol &mol, std::vector<unsigned int> &ranks) {
    Canon::rankMolAtoms(mol, ranks);
  }

  //! Ranks the atoms canonically, with the invariants the options choose.
  static void rankMolAtoms(const ROMol &mol, std::vector<unsigned int> &ranks,
                           bool breakTies, bool includeChirality,
                           bool includeIsotopes, bool includeAtomMaps,
                           bool includeChiralPresence, bool includeStereoGroups,
                           bool useNonStereoRanks) {
    Canon::rankMolAtoms(mol, ranks, breakTies, includeChirality,
                        includeIsotopes, includeAtomMaps, includeChiralPresence,
                        includeStereoGroups, useNonStereoRanks);
  }

  //! Ranks the atoms of a fragment canonically.
  static void rankFragmentAtoms(const ROMol &mol,
                                std::vector<unsigned int> &ranks,
                                const boost::dynamic_bitset<> &atomsInPlay,
                                const boost::dynamic_bitset<> &bondsInPlay) {
    Canon::rankFragmentAtoms(mol, ranks, atomsInPlay, bondsInPlay);
  }

  //! Ranks the atoms of a fragment canonically, with the invariants the
  //! options choose.
  static void rankFragmentAtoms(const ROMol &mol,
                                std::vector<unsigned int> &ranks,
                                const boost::dynamic_bitset<> &atomsInPlay,
                                const boost::dynamic_bitset<> &bondsInPlay,
                                const std::vector<std::string> *atomSymbols,
                                const std::vector<std::string> *bondSymbols,
                                bool breakTies, bool includeChirality,
                                bool includeIsotopes, bool includeAtomMaps,
                                bool includeChiralPresence,
                                bool includeRingStereo) {
    Canon::rankFragmentAtoms(mol, ranks, atomsInPlay, bondsInPlay, atomSymbols,
                             bondSymbols, breakTies, includeChirality,
                             includeIsotopes, includeAtomMaps,
                             includeChiralPresence, includeRingStereo);
  }

  static void cleanupAtropisomerStereoGroups(ROMol &mol) {
    Atropisomers::cleanupAtropisomerStereoGroups(mol);
  }

  static void wedgeBondsFromAtropisomers(
      ROMol &mol, const Conformer *conf,
      std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>> &wedgeBonds) {
    Atropisomers::wedgeBondsFromAtropisomers(mol, conf, wedgeBonds);
  }

  static std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>>
  pickBondsToWedge(ROMol &mol, const Conformer *conf) {
    return Chirality::pickBondsToWedge(mol, nullptr, conf);
  }

  static std::vector<JointRingConstraint> collectJRConstraints(
      const ROMol &mol) {
    return RDKit::collectJRConstraints(mol);
  }
};

template <>
struct MolAccessor<RWMol> : MolAccessor<ROMol> {
  //! Removes the atom and its bonds, leaving computed properties for the
  //! caller to clear.
  static void removeAtom(RWMol &mol, Atom *atom) {
    mol.removeAtom(atom, false);
  }

  static void sanitizeMol(RWMol &mol) { MolOps::sanitizeMol(mol); }
  static void sanitizeMol(RWMol &mol, unsigned int &operationThatFailed,
                          unsigned int sanitizeOps) {
    MolOps::sanitizeMol(mol, operationThatFailed, sanitizeOps);
  }

  static void Kekulize(RWMol &mol, bool markAtomsBonds, bool canonical) {
    MolOps::Kekulize(mol, markAtomsBonds, canonical);
  }

  static bool KekulizeIfPossible(RWMol &mol, bool markAtomsBonds,
                                 bool canonical) {
    return MolOps::KekulizeIfPossible(mol, markAtomsBonds, canonical);
  }

  static void setAromaticity(RWMol &mol) { MolOps::setAromaticity(mol); }

  static void cleanupChirality(RWMol &mol) { MolOps::cleanupChirality(mol); }

  static void cleanupAtropisomers(RWMol &mol) {
    MolOps::cleanupAtropisomers(mol);
  }
};

}  // namespace RDKit
#endif
