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
//! V2/CIPLabeler.cpp for v2's; each includes its MolAccessor specialization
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
#include <GraphMol/Shared/MolAccessor.h>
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
using AtomRef =
    decltype(MolAccessor<Mol>::atomWithIndex(std::declval<Mol &>(), 0u));
template <class Mol>
using BondRef =
    decltype(MolAccessor<Mol>::bondWithIndex(std::declval<Mol &>(), 0u));

template <class Mol>
class CIPMol {
  using A = MolAccessor<Mol>;

 public:
  CIPMol() = delete;

  explicit CIPMol(Mol &mol) : d_mol{mol} {
    d_bonds.reserve(A::numBonds(mol));
    for (const auto bond : A::bonds(mol)) {
      d_bonds.push_back(bond);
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

  unsigned getNumAtoms() const { return A::numAtoms(d_mol); }

  unsigned getNumBonds() const { return A::numBonds(d_mol); }

  AtomRef<Mol> getAtom(int idx) const {
    return atomAt(d_mol, idx).descriptor();
  }

  auto atoms() const { return A::atoms(d_mol); }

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
    const auto rings = A::ringInfo(d_mol);

    if (!rings->isFindFastOrBetter()) {
      A::fastFindRings(d_mol);
    }

    return rings->numBondRings(bondIndex(bond)) != 0u;
  }

  // Integer bond order of a kekulized molecule
  // Dative bonds get bond order 0.
  // Kekulizes a copy of the molecule on first use.
  int getBondOrder(BondRef<Mol> bond) {
    PRECONDITION(bond != noBond(), "bad bond")
    if (d_kekulized_bonds.empty()) {
      auto tmp = A::editableCopy(d_mol);
      using CopyAccessor = MolAccessor<decltype(tmp)>;
      try {
        CopyAccessor::Kekulize(tmp, true, true);
      } catch (const MolSanitizeException &) {
      }
      d_kekulized_bonds.reserve(A::numBonds(d_mol));
      for (const auto b : bondsOf(tmp)) {
        d_kekulized_bonds.push_back(b.bondType());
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
  AtomRef<Mol> noAtom() const { return A::noAtom(d_mol); }
  BondRef<Mol> noBond() const { return A::noBond(d_mol); }

  unsigned int atomIndex(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).index();
  }
  unsigned int bondIndex(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).index();
  }
  AtomRef<Mol> otherAtom(BondRef<Mol> bond, AtomRef<Mol> atom) const {
    return BondHandle<Mol>(d_mol, bond)
        .otherAtom(AtomHandle<Mol>(d_mol, atom))
        .descriptor();
  }
  AtomRef<Mol> beginAtom(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).beginAtom().descriptor();
  }
  AtomRef<Mol> endAtom(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).endAtom().descriptor();
  }

  int atomicNum(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).atomicNum();
  }
  int formalCharge(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).formalCharge();
  }
  unsigned int isotope(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).isotope();
  }
  unsigned int totalNumHs(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).totalNumHs();
  }
  Atom::ChiralType chiralTag(AtomRef<Mol> atom) const {
    return AtomHandle<Mol>(d_mol, atom).chiralTag();
  }
  Bond::BondType bondType(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).bondType();
  }
  Bond::BondStereo bondStereo(BondRef<Mol> bond) const {
    return BondHandle<Mol>(d_mol, bond).bondStereo();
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
    BondHandle<Mol>(d_mol, bond).setBondStereo(stereo);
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
    A::setMolProp(d_mol, key, value, computed);
  }
  void clearMolProp(std::string_view key) { A::clearMolProp(d_mol, key); }

 private:
  Mol &d_mol;
  std::vector<Bond::BondType> d_kekulized_bonds;
  std::vector<FractionalAtomicNum> d_atomnums;
  std::vector<BondRef<Mol>> d_bonds;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
