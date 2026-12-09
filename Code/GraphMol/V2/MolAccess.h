//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/MolAccess.h
//! MolAccessor for v2::RDMol, through which a V2/ file builds an algorithm
//! body from Shared/. Shared/MolAccessor.h describes the members.
//!
//! The members cast v2's AtomEnums and BondEnums to and from v1's enums,
//! which RDMolConversion.cpp checks have the same values.
#ifndef RD_V2_MOLACCESS_H
#define RD_V2_MOLACCESS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/details.h>

#include <cstdint>
#include <ranges>
#include <span>

namespace RDKit {

template <>
struct MolAccessor<v2::RDMol> {
  // Topology

  static auto atoms(const v2::RDMol &mol) {
    return std::views::iota(atomindex_t(0), atomindex_t(mol.getNumAtoms()));
  }

  static auto bonds(const v2::RDMol &mol) {
    return std::views::iota(std::uint32_t(0), mol.getNumBonds());
  }

  static unsigned int numAtoms(const v2::RDMol &mol) {
    return mol.getNumAtoms();
  }

  static std::span<const std::uint32_t> atomBonds(const v2::RDMol &mol,
                                                  atomindex_t atomIdx) {
    auto [begin, end] = mol.getAtomBonds(atomIdx);
    return {begin, end};
  }

  static unsigned int atomIndex(const v2::RDMol &, atomindex_t atomIdx) {
    return atomIdx;
  }

  static unsigned int otherAtomIndex(const v2::RDMol &mol,
                                     std::uint32_t bondIdx,
                                     unsigned int atomIdx) {
    return mol.getBond(bondIdx).getOtherAtomIdx(atomIdx);
  }

  static unsigned int endAtomIndex(const v2::RDMol &mol,
                                   std::uint32_t bondIdx) {
    return mol.getBond(bondIdx).getEndAtomIdx();
  }

  // Atom fields

  static int atomicNum(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getAtomicNum();
  }

  static int formalCharge(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getFormalCharge();
  }

  static unsigned int numRadicalElectrons(const v2::RDMol &mol,
                                          atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getNumRadicalElectrons();
  }

  static Atom::ChiralType chiralTag(const v2::RDMol &mol,
                                    atomindex_t atomIdx) {
    return static_cast<Atom::ChiralType>(mol.getAtom(atomIdx).getChiralTag());
  }

  static void setHybridization(v2::RDMol &mol, atomindex_t atomIdx,
                               Atom::HybridizationType hybridization) {
    mol.getAtom(atomIdx).setHybridization(
        static_cast<v2::AtomEnums::HybridizationType>(hybridization));
  }

  //! The number of bonds, counting implicit hydrogens.
  static unsigned int totalDegree(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtomDegree(atomIdx);
  }

  static unsigned int totalValence(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtomValence(atomIdx);
  }

  static int countAtomElec(const v2::RDMol &mol, atomindex_t atomIdx) {
    return v2::MolOps::countAtomElec(mol, atomIdx);
  }

  // Bond fields

  static Bond::BondType bondType(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return static_cast<Bond::BondType>(mol.getBond(bondIdx).getBondType());
  }

  static bool bondIsAromatic(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return mol.getBond(bondIdx).getIsAromatic();
  }

  static bool bondIsConjugated(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return mol.getBond(bondIdx).getIsConjugated();
  }

  static void setBondIsConjugated(v2::RDMol &mol, std::uint32_t bondIdx,
                                  bool conjugated) {
    mol.getBond(bondIdx).setIsConjugated(conjugated);
  }

  //! The bond's contribution to the atom's valence.
  static double valenceContrib(const v2::RDMol &mol, std::uint32_t bondIdx,
                               atomindex_t atomIdx) {
    return mol.getBond(bondIdx).getValenceContrib(atomIdx);
  }
};

}  // namespace RDKit
#endif
