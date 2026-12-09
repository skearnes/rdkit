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
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/SubstanceGroup.h>
#include <RDGeneral/types.h>

#include <vector>

namespace RDKit {

template <>
struct MolAccessor<ROMol> {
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

  static int formalCharge(const ROMol &, const Atom *atom) {
    return atom->getFormalCharge();
  }

  static unsigned int numRadicalElectrons(const ROMol &, const Atom *atom) {
    return atom->getNumRadicalElectrons();
  }

  static Atom::ChiralType chiralTag(const ROMol &, const Atom *atom) {
    return atom->getChiralTag();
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

  static int countAtomElec(const ROMol &, const Atom *atom) {
    return MolOps::countAtomElec(atom);
  }

  static unsigned int isotope(const ROMol &, const Atom *atom) {
    return atom->getIsotope();
  }

  static int atomMapNum(const ROMol &, const Atom *atom) {
    return atom->getAtomMapNum();
  }

  static bool hasQuery(const ROMol &, const Atom *atom) {
    return atom->hasQuery();
  }

  //! Whether the atom or one of its bonds is aromatic.
  static bool isAromaticAtom(const ROMol &, const Atom *atom) {
    return RDKit::isAromaticAtom(*atom);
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

  // Bond fields

  static Bond::BondType bondType(const ROMol &, const Bond *bond) {
    return bond->getBondType();
  }

  static bool bondIsAromatic(const ROMol &, const Bond *bond) {
    return bond->getIsAromatic();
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
};

template <>
struct MolAccessor<RWMol> : MolAccessor<ROMol> {
  //! Removes the atom and its bonds, leaving computed properties for the
  //! caller to clear.
  static void removeAtom(RWMol &mol, Atom *atom) {
    mol.removeAtom(atom, false);
  }

  static void sanitizeMol(RWMol &mol) { MolOps::sanitizeMol(mol); }
};

}  // namespace RDKit
#endif
