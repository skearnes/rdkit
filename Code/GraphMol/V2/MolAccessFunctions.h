//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/MolAccessFunctions.h
//! Free functions that read and edit ROMol and v2::RDMol alike, for the
//! algorithm bodies that are still templates in v1's own files. Bodies in
//! Shared/ use MolAccessor instead (skearnes/rdkit#47).
//!
//! Every function takes the molecule first. Atoms and bonds are passed as
//! descriptors: Atom* and Bond* for ROMol, indices for RDMol. The ranges
//! that atoms(), bonds(), and atomBonds() return yield descriptors, and
//! atomIndex() and bondIndex() turn one into an index. ROMol finds a bond by
//! index in linear time, so generic code walks descriptors rather than
//! indices.
//!
//! Enumerations are the AtomEnums and BondEnums types, which the v1 accessors
//! cast to and from Atom's and Bond's. RDMolConversion.cpp checks that their
//! values match.
#include <RDGeneral/export.h>
#ifndef RD_MOLACCESSFUNCTIONS_H
#define RD_MOLACCESSFUNCTIONS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/V2/GraphMolEnums.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SubstanceGroup.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <cstdint>
#include <limits>
#include <memory>
#include <ranges>
#include <span>
#include <string_view>
#include <vector>

namespace RDKit {
namespace MolAccess {
namespace AtomEnums = v2::AtomEnums;
namespace BondEnums = v2::BondEnums;
using v2::PropToken;

// Topology

inline auto atoms(ROMol &mol) { return mol.atoms(); }
inline auto atoms(const ROMol &mol) { return mol.atoms(); }
inline auto atoms(const v2::RDMol &mol) {
  return std::views::iota(atomindex_t(0), atomindex_t(mol.getNumAtoms()));
}

inline auto bonds(ROMol &mol) { return mol.bonds(); }
inline auto bonds(const ROMol &mol) { return mol.bonds(); }
inline auto bonds(const v2::RDMol &mol) {
  return std::views::iota(std::uint32_t(0), mol.getNumBonds());
}

inline unsigned int numAtoms(const ROMol &mol) { return mol.getNumAtoms(); }
inline unsigned int numAtoms(const v2::RDMol &mol) { return mol.getNumAtoms(); }

inline auto atomBonds(ROMol &mol, const Atom *atom) {
  return mol.atomBonds(atom);
}
inline auto atomBonds(const ROMol &mol, const Atom *atom) {
  return mol.atomBonds(atom);
}
inline std::span<const std::uint32_t> atomBonds(const v2::RDMol &mol,
                                                atomindex_t atomIdx) {
  auto [begin, end] = mol.getAtomBonds(atomIdx);
  return {begin, end};
}

inline unsigned int atomIndex(const ROMol &, const Atom *atom) {
  return atom->getIdx();
}
inline unsigned int atomIndex(const v2::RDMol &, atomindex_t atomIdx) {
  return atomIdx;
}

inline unsigned int otherAtomIndex(const ROMol &, const Bond *bond,
                                   unsigned int atomIdx) {
  return bond->getOtherAtomIdx(atomIdx);
}
inline unsigned int otherAtomIndex(const v2::RDMol &mol, std::uint32_t bondIdx,
                                   unsigned int atomIdx) {
  return mol.getBond(bondIdx).getOtherAtomIdx(atomIdx);
}

inline unsigned int endAtomIndex(const ROMol &, const Bond *bond) {
  return bond->getEndAtomIdx();
}
inline unsigned int endAtomIndex(const v2::RDMol &mol, std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getEndAtomIdx();
}

inline Atom *atomWithIndex(ROMol &mol, unsigned int atomIdx) {
  return mol.getAtomWithIdx(atomIdx);
}
inline const Atom *atomWithIndex(const ROMol &mol, unsigned int atomIdx) {
  return mol.getAtomWithIdx(atomIdx);
}
inline atomindex_t atomWithIndex(const v2::RDMol &, unsigned int atomIdx) {
  return atomIdx;
}

inline auto atomNeighbors(ROMol &mol, const Atom *atom) {
  return mol.atomNeighbors(atom);
}
inline auto atomNeighbors(const ROMol &mol, const Atom *atom) {
  return mol.atomNeighbors(atom);
}
inline std::span<const std::uint32_t> atomNeighbors(const v2::RDMol &mol,
                                                    atomindex_t atomIdx) {
  auto [begin, end] = mol.getAtomNeighbors(atomIdx);
  return {begin, end};
}

inline unsigned int bondIndex(const ROMol &, const Bond *bond) {
  return bond->getIdx();
}
inline unsigned int bondIndex(const v2::RDMol &, std::uint32_t bondIdx) {
  return bondIdx;
}

inline unsigned int beginAtomIndex(const ROMol &, const Bond *bond) {
  return bond->getBeginAtomIdx();
}
inline unsigned int beginAtomIndex(const v2::RDMol &mol,
                                   std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getBeginAtomIdx();
}

inline Atom *otherAtom(ROMol &, Bond *bond, const Atom *atom) {
  return bond->getOtherAtom(atom);
}
inline atomindex_t otherAtom(const v2::RDMol &mol, std::uint32_t bondIdx,
                             atomindex_t atomIdx) {
  return mol.getBond(bondIdx).getOtherAtomIdx(atomIdx);
}

//! The bond with index \c bondIdx. ROMol finds it in linear time.
inline Bond *bondWithIndex(ROMol &mol, unsigned int bondIdx) {
  return mol.getBondWithIdx(bondIdx);
}
inline const Bond *bondWithIndex(const ROMol &mol, unsigned int bondIdx) {
  return mol.getBondWithIdx(bondIdx);
}
inline std::uint32_t bondWithIndex(const v2::RDMol &, unsigned int bondIdx) {
  return bondIdx;
}

//! The bond between two atoms, or a descriptor that hasBond rejects.
inline Bond *bondBetween(ROMol &mol, unsigned int atom1, unsigned int atom2) {
  return mol.getBondBetweenAtoms(atom1, atom2);
}
inline const Bond *bondBetween(const ROMol &mol, unsigned int atom1,
                               unsigned int atom2) {
  return mol.getBondBetweenAtoms(atom1, atom2);
}
inline std::uint32_t bondBetween(const v2::RDMol &mol, unsigned int atom1,
                                 unsigned int atom2) {
  return mol.getBondIndexBetweenAtoms(atom1, atom2);
}
inline bool hasBond(const Bond *bond) { return bond != nullptr; }
inline bool hasBond(std::uint32_t bondIdx) {
  return bondIdx != std::numeric_limits<std::uint32_t>::max();
}

//! A bond descriptor that hasBond rejects.
inline Bond *noBond(ROMol &) { return nullptr; }
inline const Bond *noBond(const ROMol &) { return nullptr; }
inline std::uint32_t noBond(const v2::RDMol &) {
  return std::numeric_limits<std::uint32_t>::max();
}

//! The number of bonds in the graph, without implicit hydrogens.
inline unsigned int degree(const ROMol &, const Atom *atom) {
  return atom->getDegree();
}
inline unsigned int degree(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtomDegree(atomIdx, AtomEnums::NeighborType::EXPLICIT);
}

// Atom fields

inline int atomicNum(const ROMol &, const Atom *atom) {
  return atom->getAtomicNum();
}
inline int atomicNum(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getAtomicNum();
}

inline int formalCharge(const ROMol &, const Atom *atom) {
  return atom->getFormalCharge();
}
inline int formalCharge(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getFormalCharge();
}

inline void setFormalCharge(ROMol &, Atom *atom, int charge) {
  atom->setFormalCharge(charge);
}
inline void setFormalCharge(v2::RDMol &mol, atomindex_t atomIdx, int charge) {
  mol.getAtom(atomIdx).setFormalCharge(charge);
}

inline unsigned int numRadicalElectrons(const ROMol &, const Atom *atom) {
  return atom->getNumRadicalElectrons();
}
inline unsigned int numRadicalElectrons(const v2::RDMol &mol,
                                        atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getNumRadicalElectrons();
}

inline void setNumRadicalElectrons(ROMol &, Atom *atom, unsigned int num) {
  atom->setNumRadicalElectrons(num);
}
inline void setNumRadicalElectrons(v2::RDMol &mol, atomindex_t atomIdx,
                                   unsigned int num) {
  mol.getAtom(atomIdx).setNumRadicalElectrons(num);
}

//! The atom's own aromatic flag. isAromaticAtom also counts aromatic bonds.
inline bool atomIsAromatic(const ROMol &, const Atom *atom) {
  return atom->getIsAromatic();
}
inline bool atomIsAromatic(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getIsAromatic();
}

inline void setAtomIsAromatic(ROMol &, Atom *atom, bool aromatic) {
  atom->setIsAromatic(aromatic);
}
inline void setAtomIsAromatic(v2::RDMol &mol, atomindex_t atomIdx,
                              bool aromatic) {
  mol.getAtom(atomIdx).setIsAromatic(aromatic);
}

//! Whether the atom is a metal, by the definition of v1's \c M query.
inline bool isMetal(const ROMol &, const Atom *atom) {
  return QueryOps::isMetal(*atom);
}
inline bool isMetal(const v2::RDMol &mol, atomindex_t atomIdx) {
  return v2::QueryOps::isMetal(mol.getAtom(atomIdx));
}

inline AtomEnums::ChiralType chiralTag(const ROMol &, const Atom *atom) {
  return static_cast<AtomEnums::ChiralType>(atom->getChiralTag());
}
inline AtomEnums::ChiralType chiralTag(const v2::RDMol &mol,
                                       atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getChiralTag();
}

inline void setChiralTag(ROMol &, Atom *atom, AtomEnums::ChiralType tag) {
  atom->setChiralTag(static_cast<Atom::ChiralType>(tag));
}
inline void setChiralTag(v2::RDMol &mol, atomindex_t atomIdx,
                         AtomEnums::ChiralType tag) {
  mol.getAtom(atomIdx).setChiralTag(tag);
}

//! The atom's common_properties::_chiralPermutation, or 0 without one.
inline unsigned int chiralPermutation(const ROMol &, const Atom *atom) {
  unsigned int perm = 0;
  atom->getPropIfPresent(common_properties::_chiralPermutation, perm);
  return perm;
}
inline unsigned int chiralPermutation(const v2::RDMol &mol,
                                      atomindex_t atomIdx) {
  unsigned int perm = 0;
  mol.getAtomPropIfPresent(v2::common_properties::_chiralPermutationToken,
                           atomIdx, perm);
  return perm;
}

inline void setChiralPermutation(ROMol &, Atom *atom, unsigned int perm) {
  atom->setProp(common_properties::_chiralPermutation, perm);
}
inline void setChiralPermutation(v2::RDMol &mol, atomindex_t atomIdx,
                                 unsigned int perm) {
  mol.setSingleAtomProp(v2::common_properties::_chiralPermutationToken,
                        atomIdx, perm);
}

//! Whether the atom has square-planar, trigonal-bipyramidal, or octahedral
//! stereo.
inline bool hasNonTetrahedralStereo(const ROMol &, const Atom *atom) {
  return Chirality::hasNonTetrahedralStereo(atom);
}
inline bool hasNonTetrahedralStereo(const v2::RDMol &mol, atomindex_t atomIdx) {
  const auto tag = mol.getAtom(atomIdx).getChiralTag();
  return tag == AtomEnums::ChiralType::CHI_SQUAREPLANAR ||
         tag == AtomEnums::ChiralType::CHI_TRIGONALBIPYRAMIDAL ||
         tag == AtomEnums::ChiralType::CHI_OCTAHEDRAL;
}

inline AtomEnums::HybridizationType hybridization(const ROMol &,
                                                  const Atom *atom) {
  return static_cast<AtomEnums::HybridizationType>(atom->getHybridization());
}
inline AtomEnums::HybridizationType hybridization(const v2::RDMol &mol,
                                                  atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getHybridization();
}

inline void setHybridization(ROMol &, Atom *atom,
                             AtomEnums::HybridizationType hybridization) {
  atom->setHybridization(static_cast<Atom::HybridizationType>(hybridization));
}
inline void setHybridization(v2::RDMol &mol, atomindex_t atomIdx,
                             AtomEnums::HybridizationType hybridization) {
  mol.getAtom(atomIdx).setHybridization(hybridization);
}

inline unsigned int isotope(const ROMol &, const Atom *atom) {
  return atom->getIsotope();
}
inline unsigned int isotope(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getIsotope();
}

inline int atomMapNum(const ROMol &, const Atom *atom) {
  return atom->getAtomMapNum();
}
inline int atomMapNum(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtomMapNum(atomIdx);
}

inline bool hasQuery(const ROMol &, const Atom *atom) {
  return atom->hasQuery();
}
inline bool hasQuery(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.hasAtomQuery(atomIdx);
}

//! Whether the atom is a dummy: atomic number 0 without a query, or a query
//! that matches any atom.
inline bool isAtomDummy(const ROMol &, const Atom *atom) {
  return RDKit::isAtomDummy(atom);
}
inline bool isAtomDummy(const v2::RDMol &mol, atomindex_t atomIdx) {
  return v2::QueryOps::isAtomDummy(mol, atomIdx);
}

//! Whether the atom or one of its bonds is aromatic.
inline bool isAromaticAtom(const ROMol &, const Atom *atom) {
  return RDKit::isAromaticAtom(*atom);
}
inline bool isAromaticAtom(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.isAromaticAtom(atomIdx);
}

//! Whether the atom carries common_properties::isImplicit.
inline bool isImplicitHydrogen(const ROMol &, const Atom *atom) {
  return atom->hasProp(common_properties::isImplicit);
}
inline bool isImplicitHydrogen(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.hasAtomProp(PropToken(common_properties::isImplicit), atomIdx);
}

//! The number of swaps that turn \c probe into the order of the atom's
//! bonds.
inline int perturbationOrder(const ROMol &, const Atom *atom,
                             const INT_LIST &probe) {
  return atom->getPerturbationOrder(probe);
}
inline int perturbationOrder(const v2::RDMol &mol, atomindex_t atomIdx,
                             const INT_LIST &probe) {
  auto [begin, end] = mol.getAtomBonds(atomIdx);
  const INT_LIST ref(begin, end);
  return static_cast<int>(countSwapsToInterconvert(probe, ref));
}

inline void invertChirality(ROMol &, Atom *atom) { atom->invertChirality(); }
inline void invertChirality(v2::RDMol &mol, atomindex_t atomIdx) {
  mol.invertAtomChirality(atomIdx);
}

//! Marks the atom with common_properties::_UnknownStereo.
inline void setUnknownStereo(ROMol &, Atom *atom) {
  atom->setProp(common_properties::_UnknownStereo, 1);
}
inline void setUnknownStereo(v2::RDMol &mol, atomindex_t atomIdx) {
  mol.setSingleAtomProp(PropToken(common_properties::_UnknownStereo), atomIdx,
                        1);
}

//! Removes common_properties::_isotopicHs from every atom.
inline void clearIsotopicHs(ROMol &mol) {
  for (auto atom : mol.atoms()) {
    if (atom->hasProp(common_properties::_isotopicHs)) {
      atom->clearProp(common_properties::_isotopicHs);
    }
  }
}
inline void clearIsotopicHs(v2::RDMol &mol) {
  mol.clearAtomPropIfPresent(PropToken(common_properties::_isotopicHs));
}

inline void setIsotopicHs(ROMol &mol, unsigned int atomIdx,
                          const std::vector<unsigned int> &isotopes) {
  mol.getAtomWithIdx(atomIdx)->setProp(common_properties::_isotopicHs,
                                       isotopes);
}
inline void setIsotopicHs(v2::RDMol &mol, unsigned int atomIdx,
                          const std::vector<unsigned int> &isotopes) {
  mol.setSingleAtomProp(PropToken(common_properties::_isotopicHs),
                        atomindex_t(atomIdx), isotopes);
}

//! Updates the atom's cached valences without checking them.
inline void updatePropertyCache(ROMol &, Atom *atom) {
  atom->updatePropertyCache(false);
}
inline void updatePropertyCache(v2::RDMol &mol, atomindex_t atomIdx) {
  mol.updateAtomPropertyCache(atomIdx, false);
}

// Counts that include hydrogens: the graph's and the implicit ones.

inline unsigned int totalDegree(const ROMol &, const Atom *atom) {
  return atom->getTotalDegree();
}
inline unsigned int totalDegree(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtomDegree(atomIdx);
}

inline unsigned int totalValence(const ROMol &, const Atom *atom) {
  return atom->getTotalValence();
}
inline unsigned int totalValence(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtomValence(atomIdx);
}

//! The number of hydrogens on the atom that are not in the graph: v1's
//! explicit and implicit hydrogens, an RDMol's implicit count.
inline unsigned int totalNumHs(const ROMol &, const Atom *atom) {
  return atom->getTotalNumHs();
}
inline unsigned int totalNumHs(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtomNumHs(atomIdx, AtomEnums::NeighborType::IMPLICIT);
}

//! Recalculates the atom's implicit valence without checking it, and returns
//! it.
inline unsigned int calcImplicitValence(ROMol &, Atom *atom) {
  return atom->calcImplicitValence(false);
}
inline unsigned int calcImplicitValence(v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.calcAtomImplicitValence(atomIdx, false);
}

//! Whether the atom's hydrogen count is fixed rather than computed from the
//! valence model: v1's noImplicit.
inline bool hydrogenCountFixed(const ROMol &, const Atom *atom) {
  return atom->getNoImplicit();
}
inline bool hydrogenCountFixed(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getImplicitHsFixed();
}

//! v1's explicit-hydrogen count. For RDMol, its counterpart: the fixed
//! hydrogen count, or 0 when the count is computed.
inline unsigned int numExplicitHs(const ROMol &, const Atom *atom) {
  return atom->getNumExplicitHs();
}
inline unsigned int numExplicitHs(const v2::RDMol &mol, atomindex_t atomIdx) {
  const auto &atom = mol.getAtom(atomIdx);
  return atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0;
}

//! v1's explicit valence, which counts the explicit hydrogens. For RDMol, the
//! explicit valence plus numExplicitHs. Needs the explicit valence.
inline unsigned int explicitValence(const ROMol &, const Atom *atom) {
  return atom->getValence(Atom::ValenceType::EXPLICIT);
}
inline unsigned int explicitValence(const v2::RDMol &mol, atomindex_t atomIdx) {
  return v2::MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
}

//! Recalculates the atom's explicit valence without checking it, and returns
//! it as explicitValence does.
inline unsigned int calcExplicitValence(ROMol &, Atom *atom) {
  return atom->calcExplicitValence(false);
}
inline unsigned int calcExplicitValence(v2::RDMol &mol, atomindex_t atomIdx) {
  mol.calcAtomExplicitValence(atomIdx, false);
  return v2::MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
}

inline int countAtomElec(const ROMol &, const Atom *atom) {
  return MolOps::countAtomElec(atom);
}
inline int countAtomElec(const v2::RDMol &mol, atomindex_t atomIdx) {
  return v2::MolOps::countAtomElec(mol, atomIdx);
}

// Bond fields

inline BondEnums::BondType bondType(const ROMol &, const Bond *bond) {
  return static_cast<BondEnums::BondType>(bond->getBondType());
}
inline BondEnums::BondType bondType(const v2::RDMol &mol,
                                    std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getBondType();
}

inline void setBondType(ROMol &, Bond *bond, BondEnums::BondType bondType) {
  bond->setBondType(static_cast<Bond::BondType>(bondType));
}
inline void setBondType(v2::RDMol &mol, std::uint32_t bondIdx,
                        BondEnums::BondType bondType) {
  mol.getBond(bondIdx).setBondType(bondType);
}

inline void setBeginAtom(ROMol &, Bond *bond, Atom *atom) {
  bond->setBeginAtom(atom);
}
inline void setBeginAtom(v2::RDMol &mol, std::uint32_t bondIdx,
                         atomindex_t atomIdx) {
  mol.getBond(bondIdx).setBeginAtomIdx(atomIdx);
}

inline void setEndAtom(ROMol &, Bond *bond, Atom *atom) {
  bond->setEndAtom(atom);
}
inline void setEndAtom(v2::RDMol &mol, std::uint32_t bondIdx,
                       atomindex_t atomIdx) {
  mol.getBond(bondIdx).setEndAtomIdx(atomIdx);
}

inline bool bondIsAromatic(const ROMol &, const Bond *bond) {
  return bond->getIsAromatic();
}
inline bool bondIsAromatic(const v2::RDMol &mol, std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getIsAromatic();
}

inline void setBondIsAromatic(ROMol &, Bond *bond, bool aromatic) {
  bond->setIsAromatic(aromatic);
}
inline void setBondIsAromatic(v2::RDMol &mol, std::uint32_t bondIdx,
                              bool aromatic) {
  mol.getBond(bondIdx).setIsAromatic(aromatic);
}

//! Whether the bond has a query that matches on bond type.
inline bool hasBondTypeQuery(const ROMol &, const Bond *bond) {
  return QueryOps::hasBondTypeQuery(*bond);
}
inline bool hasBondTypeQuery(const v2::RDMol &mol, std::uint32_t bondIdx) {
  return v2::QueryOps::hasBondTypeQuery(mol.getBondQuery(bondIdx));
}

inline bool bondIsConjugated(const ROMol &, const Bond *bond) {
  return bond->getIsConjugated();
}
inline bool bondIsConjugated(const v2::RDMol &mol, std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getIsConjugated();
}

inline void setBondIsConjugated(ROMol &, Bond *bond, bool conjugated) {
  bond->setIsConjugated(conjugated);
}
inline void setBondIsConjugated(v2::RDMol &mol, std::uint32_t bondIdx,
                                bool conjugated) {
  mol.getBond(bondIdx).setIsConjugated(conjugated);
}

//! The bond's contribution to the atom's valence.
inline double valenceContrib(const ROMol &, const Bond *bond,
                             const Atom *atom) {
  return bond->getValenceContrib(atom);
}
inline double valenceContrib(const v2::RDMol &mol, std::uint32_t bondIdx,
                             atomindex_t atomIdx) {
  return mol.getBond(bondIdx).getValenceContrib(atomIdx);
}

inline BondEnums::BondDir bondDir(const ROMol &, const Bond *bond) {
  return static_cast<BondEnums::BondDir>(bond->getBondDir());
}
inline BondEnums::BondDir bondDir(const v2::RDMol &mol, std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getBondDir();
}

inline void setBondDir(ROMol &, Bond *bond, BondEnums::BondDir dir) {
  bond->setBondDir(static_cast<Bond::BondDir>(dir));
}
inline void setBondDir(v2::RDMol &mol, std::uint32_t bondIdx,
                       BondEnums::BondDir dir) {
  mol.getBond(bondIdx).setBondDir(dir);
}

inline BondEnums::BondStereo bondStereo(const ROMol &, const Bond *bond) {
  return static_cast<BondEnums::BondStereo>(bond->getStereo());
}
inline BondEnums::BondStereo bondStereo(const v2::RDMol &mol,
                                        std::uint32_t bondIdx) {
  return mol.getBond(bondIdx).getStereo();
}

inline void setBondStereo(ROMol &, Bond *bond, BondEnums::BondStereo stereo) {
  bond->setStereo(static_cast<Bond::BondStereo>(stereo));
}
inline void setBondStereo(v2::RDMol &mol, std::uint32_t bondIdx,
                          BondEnums::BondStereo stereo) {
  mol.getBond(bondIdx).setStereo(stereo);
}

//! The slot, 0 or 1, of \c atomIdx among the bond's stereo atoms, or -1.
inline int stereoAtomSlot(const ROMol &, const Bond *bond,
                          unsigned int atomIdx) {
  const auto &stereoAtoms = bond->getStereoAtoms();
  for (unsigned int slot = 0; slot < stereoAtoms.size(); ++slot) {
    if (stereoAtoms[slot] == static_cast<int>(atomIdx)) {
      return static_cast<int>(slot);
    }
  }
  return -1;
}
inline int stereoAtomSlot(const v2::RDMol &mol, std::uint32_t bondIdx,
                          unsigned int atomIdx) {
  if (!mol.hasBondStereoAtoms(bondIdx)) {
    return -1;
  }
  const atomindex_t *stereoAtoms = mol.getBondStereoAtoms(bondIdx);
  for (int slot = 0; slot < 2; ++slot) {
    if (stereoAtoms[slot] == atomIdx) {
      return slot;
    }
  }
  return -1;
}

inline void setStereoAtom(ROMol &, Bond *bond, int slot, unsigned int atomIdx) {
  bond->getStereoAtoms()[slot] = static_cast<int>(atomIdx);
}
inline void setStereoAtom(v2::RDMol &mol, std::uint32_t bondIdx, int slot,
                          unsigned int atomIdx) {
  const atomindex_t *stereoAtoms = mol.getBondStereoAtoms(bondIdx);
  atomindex_t updated[2] = {stereoAtoms[0], stereoAtoms[1]};
  updated[slot] = atomIdx;
  mol.setBondStereoAtoms(bondIdx, updated[0], updated[1]);
}

inline void clearStereoAtoms(ROMol &, Bond *bond) {
  bond->getStereoAtoms().clear();
}
inline void clearStereoAtoms(v2::RDMol &mol, std::uint32_t bondIdx) {
  mol.clearBondStereoAtoms(bondIdx);
}

// The molecule

inline auto &substanceGroups(ROMol &mol) { return getSubstanceGroups(mol); }
inline auto &substanceGroups(const ROMol &mol) {
  return getSubstanceGroups(mol);
}
inline auto &substanceGroups(v2::RDMol &mol) {
  return mol.getSubstanceGroups();
}
inline auto &substanceGroups(const v2::RDMol &mol) {
  return mol.getSubstanceGroups();
}

// Stereo groups, by index. The atoms and bonds of a group are descriptors.

inline unsigned int numStereoGroups(const ROMol &mol) {
  return mol.getStereoGroups().size();
}
inline unsigned int numStereoGroups(const v2::RDMol &mol) {
  const auto *groups = mol.getStereoGroups();
  return groups ? groups->getNumGroups() : 0;
}

inline StereoGroupType stereoGroupType(const ROMol &mol,
                                       unsigned int groupIdx) {
  return mol.getStereoGroups()[groupIdx].getGroupType();
}
inline StereoGroupType stereoGroupType(const v2::RDMol &mol,
                                       unsigned int groupIdx) {
  return mol.getStereoGroups()->getGroupType(groupIdx);
}

inline unsigned int stereoGroupReadId(const ROMol &mol,
                                      unsigned int groupIdx) {
  return mol.getStereoGroups()[groupIdx].getReadId();
}
inline unsigned int stereoGroupReadId(const v2::RDMol &mol,
                                      unsigned int groupIdx) {
  return mol.getStereoGroups()->getReadID(groupIdx);
}

inline const std::vector<Atom *> &stereoGroupAtoms(const ROMol &mol,
                                                   unsigned int groupIdx) {
  return mol.getStereoGroups()[groupIdx].getAtoms();
}
inline std::span<const std::uint32_t> stereoGroupAtoms(const v2::RDMol &mol,
                                                       unsigned int groupIdx) {
  auto [begin, end] = mol.getStereoGroups()->getAtoms(groupIdx);
  return {begin, end};
}

inline const std::vector<Bond *> &stereoGroupBonds(const ROMol &mol,
                                                   unsigned int groupIdx) {
  return mol.getStereoGroups()[groupIdx].getBonds();
}
inline std::span<const std::uint32_t> stereoGroupBonds(const v2::RDMol &mol,
                                                       unsigned int groupIdx) {
  auto [begin, end] = mol.getStereoGroups()->getBonds(groupIdx);
  return {begin, end};
}

//! An empty set of stereo groups for the molecule, which copyStereoGroup and
//! addStereoGroup fill and setStereoGroups installs.
inline std::vector<StereoGroup> newStereoGroups(const ROMol &) { return {}; }
inline std::unique_ptr<v2::StereoGroups> newStereoGroups(const v2::RDMol &) {
  return std::make_unique<v2::StereoGroups>();
}

//! Appends a copy of one of the molecule's stereo groups, IDs included.
inline void copyStereoGroup(const ROMol &mol, unsigned int groupIdx,
                            std::vector<StereoGroup> &groups) {
  groups.push_back(mol.getStereoGroups()[groupIdx]);
}
inline void copyStereoGroup(const v2::RDMol &mol, unsigned int groupIdx,
                            std::unique_ptr<v2::StereoGroups> &groups) {
  const auto &source = *mol.getStereoGroups();
  auto [atomBegin, atomEnd] = source.getAtoms(groupIdx);
  auto [bondBegin, bondEnd] = source.getBonds(groupIdx);
  groups->addGroup(source.getGroupType(groupIdx),
                   std::vector<std::uint32_t>(atomBegin, atomEnd),
                   std::vector<std::uint32_t>(bondBegin, bondEnd),
                   source.getReadID(groupIdx));
  groups->setWriteID(groups->getNumGroups() - 1, source.getWriteID(groupIdx));
}

//! Appends a stereo group with the given read ID and no write ID.
inline void addStereoGroup(std::vector<StereoGroup> &groups,
                           StereoGroupType type, std::vector<Atom *> &&atoms,
                           std::vector<Bond *> &&bonds,
                           unsigned int readId = 0) {
  groups.emplace_back(type, std::move(atoms), std::move(bonds), readId);
}
inline void addStereoGroup(std::unique_ptr<v2::StereoGroups> &groups,
                           StereoGroupType type,
                           std::vector<std::uint32_t> &&atoms,
                           std::vector<std::uint32_t> &&bonds,
                           unsigned int readId = 0) {
  groups->addGroup(type, atoms, bonds, readId);
}

//! Replaces the molecule's stereo groups.
inline void setStereoGroups(ROMol &mol, std::vector<StereoGroup> &&groups) {
  mol.setStereoGroups(std::move(groups));
}
inline void setStereoGroups(v2::RDMol &mol,
                            std::unique_ptr<v2::StereoGroups> &&groups) {
  mol.setStereoGroups(std::move(groups));
}

//! The ring information that ring finding fills. ROMol's is writable through
//! a const molecule, as v1's ring finding expects.
inline RingInfo *ringInfo(const ROMol &mol) { return mol.getRingInfo(); }
inline RingInfo *ringInfo(v2::RDMol &mol) { return &mol.getRingInfo(); }
inline const RingInfo *ringInfo(const v2::RDMol &mol) {
  return &mol.getRingInfo();
}

//! Whether the molecule as a whole has the property.
inline bool hasMolProp(const ROMol &mol, std::string_view key) {
  return mol.hasProp(key);
}
inline bool hasMolProp(const v2::RDMol &mol, std::string_view key) {
  return mol.hasProp(PropToken(key));
}

//! Sets a property of the molecule as a whole.
template <class T>
void setMolProp(ROMol &mol, std::string_view key, const T &value,
                bool computed) {
  mol.setProp(key, value, computed);
}
template <class T>
void setMolProp(v2::RDMol &mol, std::string_view key, const T &value,
                bool computed) {
  mol.setMolProp(PropToken(key), value, computed);
}

//! Removes the atom and its bonds, leaving computed properties for the
//! caller to clear.
inline void removeAtom(RWMol &mol, Atom *atom) { mol.removeAtom(atom, false); }
inline void removeAtom(v2::RDMol &mol, atomindex_t atomIdx) {
  mol.removeAtom(atomIdx, false);
}

inline void clearComputedProps(ROMol &mol, bool includeRings) {
  mol.clearComputedProps(includeRings);
}
inline void clearComputedProps(v2::RDMol &mol, bool includeRings) {
  mol.clearComputedProps(includeRings);
}

inline void sanitizeMol(RWMol &mol) { MolOps::sanitizeMol(mol); }
inline void sanitizeMol(v2::RDMol &mol) { v2::MolOps::sanitizeMol(mol); }

//! A copy of the molecule that can be edited.
inline RWMol editableCopy(const ROMol &mol) { return RWMol(mol); }
inline v2::RDMol editableCopy(const v2::RDMol &mol) { return v2::RDMol(mol); }

inline bool isDative(BondEnums::BondType bondType) {
  return RDKit::isDative(static_cast<Bond::BondType>(bondType));
}

}  // namespace MolAccess
}  // namespace RDKit
#endif
