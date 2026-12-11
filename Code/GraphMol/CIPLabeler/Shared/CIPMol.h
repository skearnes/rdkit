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
//! CIPMol binds the molecule. The digraph, the rules and the configurations
//! read and label its atoms and bonds through the handles that atom() and
//! bond() return, and ask CIPMol for what a handle has no member for: the
//! kekulized bond orders, ring membership, and fractional atomic numbers.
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
    return d_atomnums[AtomHandle<Mol>(d_mol, atom).getIdx()];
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

    return rings->numBondRings(BondHandle<Mol>(d_mol, bond).getIdx()) != 0u;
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

    const auto bond_type =
        d_kekulized_bonds.at(BondHandle<Mol>(d_mol, bond).getIdx());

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

  //! The handles of an atom and a bond, through which the digraph, the rules,
  //! and the configurations read and label them.
  AtomHandle<Mol> atom(AtomRef<Mol> atom) const { return {d_mol, atom}; }
  BondHandle<Mol> bond(BondRef<Mol> bond) const { return {d_mol, bond}; }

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
    anchor1 =
        BondHandle<Mol>(d_mol, atomAndBondVecs[0].second[0])
            .getOtherAtom(AtomHandle<Mol>(d_mol, atomAndBondVecs[0].first))
            .descriptor();
    anchor2 =
        BondHandle<Mol>(d_mol, atomAndBondVecs[1].second[0])
            .getOtherAtom(AtomHandle<Mol>(d_mol, atomAndBondVecs[1].first))
            .descriptor();
    return true;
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
