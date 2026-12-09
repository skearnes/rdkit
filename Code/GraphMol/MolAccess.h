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
#include <GraphMol/MolOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/Shared/MolAccessor.h>

namespace RDKit {

template <>
struct MolAccessor<ROMol> {
  // Topology

  static auto atoms(ROMol &mol) { return mol.atoms(); }
  static auto atoms(const ROMol &mol) { return mol.atoms(); }

  static auto bonds(ROMol &mol) { return mol.bonds(); }
  static auto bonds(const ROMol &mol) { return mol.bonds(); }

  static unsigned int numAtoms(const ROMol &mol) { return mol.getNumAtoms(); }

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
};

template <>
struct MolAccessor<RWMol> : MolAccessor<ROMol> {};

}  // namespace RDKit
#endif
