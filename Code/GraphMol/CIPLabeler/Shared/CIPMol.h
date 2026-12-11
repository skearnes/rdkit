//
//
//  Copyright (C) 2020 Schrödinger, LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file CIPLabeler/Shared/CIPMol.h
//! The molecule CIPLabeler labels, as a template over the molecule type.
//! CIPMol is the only part of CIPLabeler that reads or writes the molecule:
//! the digraph, the rules and the configurations call its members.
//! CIPLabeler.cpp builds CIPLabeler for v1's molecules and
//! V2/CIPLabeler.cpp for v2's; each includes its handle specializations
//! first. The namespace is not Shared::CIPLabeler, which would hide
//! RDKit::CIPLabeler from the other Shared namespaces.
#ifndef RD_SHARED_CIPLABELER_CIPMOL_H
#define RD_SHARED_CIPLABELER_CIPMOL_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/Shared/Atropisomers.h>
#include <GraphMol/Shared/Chirality.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "Mancude.h"

namespace RDKit::Shared::CIPLabeling {
// Internal linkage, as for a class local to the file that includes this
// header, lets the compiler inline each member into its caller.
namespace {
//! The descriptors of an atom and a bond of a \c Mol that can be written.
template <class Mol>
using AtomRef = typename MolHandle<Mol>::AtomDescriptor;
template <class Mol>
using BondRef = typename MolHandle<Mol>::BondDescriptor;

template <class Mol>
class CIPMol {
 public:
  CIPMol() = delete;

  explicit CIPMol(Mol &mol) : d_mol{mol} {
    d_bonds.reserve(molecule().getNumBonds());
    for (const auto bond : molecule().bonds()) {
      d_bonds.push_back(bond.descriptor());
    }
  }

  // Average atomic number with other atoms that are in an
  // aromatic ring with this one. Computed for every atom on first use.
  const FractionalAtomicNum &getFractionalAtomicNum(AtomRef<Mol> atom) {
    PRECONDITION(atom != noAtom(), "bad atom")
    if (d_atomnums.empty()) {
      d_atomnums = calcFracAtomNums(*this);
    }
    return d_atomnums[atomIndex(atom)];
  }

  unsigned getNumAtoms() const { return molecule().getNumAtoms(); }

  unsigned getNumBonds() const { return molecule().getNumBonds(); }

  AtomRef<Mol> getAtom(int idx) const {
    return molecule().getAtomWithIdx(idx).descriptor();
  }

  //! The atoms, as descriptors.
  auto atoms() const {
    return molecule().atoms() | std::views::transform([](const auto atom) {
             return atom.descriptor();
           });
  }

  BondRef<Mol> getBond(int idx) const { return d_bonds[idx]; }

  auto getBonds(AtomRef<Mol> atom) const {
    PRECONDITION(atom != noAtom(), "bad atom")
    return AtomHandle<Mol>(d_mol, atom).bondDescriptors();
  }

  auto getNeighbors(AtomRef<Mol> atom) const {
    PRECONDITION(atom != noAtom(), "bad atom")
    return AtomHandle<Mol>(d_mol, atom).neighborDescriptors();
  }

  // Finds the rings first if the molecule has none.
  bool isInRing(BondRef<Mol> bond) {
    PRECONDITION(bond != noBond(), "bad bond")
    const auto rings = molecule().getRingInfo();

    if (!rings->isFindFastOrBetter()) {
      molecule().fastFindRings();
    }

    return rings->numBondRings(bondIndex(bond)) != 0u;
  }

  // Integer bond order of a kekulized molecule
  // Dative bonds get bond order 0.
  // Kekulizes a copy of the molecule on first use.
  int getBondOrder(BondRef<Mol> bond) {
    PRECONDITION(bond != noBond(), "bad bond")
    if (d_kekulized_bonds.empty()) {
      auto tmp = molecule().editableCopy();
      const MolHandle copy(tmp);
      try {
        copy.Kekulize(true, true);
      } catch (const MolSanitizeException &) {
      }
      d_kekulized_bonds.reserve(molecule().getNumBonds());
      for (const auto b : copy.bonds()) {
        d_kekulized_bonds.push_back(b.getBondType());
      }
    }

    const auto bond_type = d_kekulized_bonds.at(bondIndex(bond));

    // Dative bonds might need to be considered with a different bond order
    // for the end atom at the end of the bond.
    switch (bond_type) {
      case Bond::ZERO:
      case Bond::HYDROGEN:
      case Bond::DATIVE:
      case Bond::DATIVEL:
      case Bond::DATIVER:
        return 0;
      case Bond::SINGLE:
        return 1;
      case Bond::AROMATIC:
        BOOST_LOG(rdWarningLog)
            << "non kekulizable aromatic bond being treated as bond order 1"
            << std::endl;
        return 1;
      case Bond::DOUBLE:
        return 2;
      case Bond::TRIPLE:
        return 3;
      case Bond::QUADRUPLE:
        return 4;
      case Bond::QUINTUPLE:
        return 5;
      case Bond::HEXTUPLE:
        return 6;
      default:
        throw std::runtime_error("Non integer-order bonds are not allowed.");
    }
  }

  // The descriptors for no atom, as for an implicit hydrogen, and no bond.
  AtomRef<Mol> noAtom() const { return molecule().noAtom(); }
  BondRef<Mol> noBond() const { return molecule().noBond(); }

  unsigned int atomIndex(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).getIdx();
  }
  unsigned int bondIndex(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).getIdx();
  }
  AtomRef<Mol> otherAtom(BondRef<Mol> bond, AtomRef<Mol> atom) const {
    return BondHandle<Mol>(d_mol, bond)
        .getOtherAtom(AtomHandle<Mol>(d_mol, atom))
        .descriptor();
  }
  AtomRef<Mol> beginAtom(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).getBeginAtom().descriptor();
  }
  AtomRef<Mol> endAtom(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).getEndAtom().descriptor();
  }

  int atomicNum(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).getAtomicNum();
  }
  int formalCharge(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).getFormalCharge();
  }
  unsigned int isotope(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).getIsotope();
  }
  unsigned int totalNumHs(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).getTotalNumHs();
  }
  Atom::ChiralType chiralTag(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).getChiralTag();
  }
  Bond::BondType bondType(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).getBondType();
  }
  Bond::BondStereo bondStereo(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).getStereo();
  }

  //! The double bond's stereo atoms, as Chirality::findStereoAtoms finds them.
  INT_VECT findStereoAtoms(BondRef<Mol> bond) const {
    return StereoAtoms::findStereoAtoms(d_mol, bond);
  }

  //! The neighbor of each end of the atropisomer bond that anchors its
  //! configuration, or false if an end has no other neighbor.
  bool atropisomerAnchors(BondRef<Mol> bond, AtomRef<Mol> &anchor1,
                          AtomRef<Mol> &anchor2) const {
    std::pair<AtomRef<Mol>, std::vector<BondRef<Mol>>> atomAndBondVecs[2];
    if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(d_mol, bond,
                                                       atomAndBondVecs) ||
        atomAndBondVecs[0].second.empty() ||
        atomAndBondVecs[1].second.empty()) {
      return false;
    }
    anchor1 = otherAtom(atomAndBondVecs[0].second[0], atomAndBondVecs[0].first);
    anchor2 = otherAtom(atomAndBondVecs[1].second[0], atomAndBondVecs[1].first);
    return true;
  }

  void setBondStereo(BondRef<Mol> bond, Bond::BondStereo stereo) {
    BondHandle<Mol>(d_mol, bond).setStereo(stereo);
  }
  void setStereoAtoms(BondRef<Mol> bond, unsigned int beginAtomIdx,
                      unsigned int endAtomIdx) {
    BondHandle<Mol>(d_mol, bond).setStereoAtoms(beginAtomIdx, endAtomIdx);
  }

  bool hasAtomProp(AtomRef<Mol> atom, std::string_view key) const {
    return AtomHandle<Mol>(d_mol, atom).hasProp(key);
  }
  bool hasBondProp(BondRef<Mol> bond, std::string_view key) const {
    return BondHandle<Mol>(d_mol, bond).hasProp(key);
  }
  template <class T>
  void setAtomProp(AtomRef<Mol> atom, std::string_view key, const T &value,
                   bool computed) {
    AtomHandle<Mol>(d_mol, atom).setProp(key, value, computed);
  }
  template <class T>
  void setBondProp(BondRef<Mol> bond, std::string_view key, const T &value,
                   bool computed) {
    BondHandle<Mol>(d_mol, bond).setProp(key, value, computed);
  }
  void clearAtomProp(AtomRef<Mol> atom, std::string_view key) {
    AtomHandle<Mol>(d_mol, atom).clearProp(key);
  }
  void clearBondProp(BondRef<Mol> bond, std::string_view key) {
    BondHandle<Mol>(d_mol, bond).clearProp(key);
  }
  template <class T>
  void setMolProp(std::string_view key, const T &value, bool computed) {
    molecule().setProp(key, value, computed);
  }
  void clearMolProp(std::string_view key) { molecule().clearProp(key); }

 private:
  MolHandle<Mol> molecule() const { return MolHandle<Mol>(d_mol); }

  Mol &d_mol;
  std::vector<Bond::BondType> d_kekulized_bonds;
  std::vector<FractionalAtomicNum> d_atomnums;
  std::vector<BondRef<Mol>> d_bonds;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
