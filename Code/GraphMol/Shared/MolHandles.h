//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/MolHandles.h
//! Atom and bond handles for the bodies in Shared/: each binds a
//! MolAccessor descriptor to its molecule, so a body reads atom.atomicNum()
//! for A::atomicNum(mol, atom). Every member forwards to the MolAccessor<Mol>
//! member of the same meaning, where each molecule type implements it and
//! documents it; a member drops the accessor name's atom or bond prefix
//! (A::atomIsAromatic is atom.isAromatic()).
//!
//! A handle holds a pointer to the molecule and the descriptor. A container
//! that outlives a loop holds descriptors, from descriptor(), or indices.
//! Handles of a const molecule have no mutators. Mutators are const members,
//! since they change the molecule and not the handle.
//!
//! atomsOf, bondsOf, atomAt, bondAt, and bondBetween make handles from a
//! molecule. Members of the molecule as a whole, and the descriptor members
//! that need no molecule (A::hasBond, A::atomHasOwningMol), stay on
//! MolAccessor.
#ifndef RD_SHARED_MOLHANDLES_H
#define RD_SHARED_MOLHANDLES_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/types.h>

#include <ranges>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace RDKit::Shared {
//! The accessor of a Mol, const or not.
template <class Mol>
using AccessorOf = MolAccessor<std::remove_const_t<Mol>>;

//! The atom and bond descriptors of a Mol, which point to const for a const
//! ROMol.
template <class Mol>
using AtomDescriptor =
    decltype(AccessorOf<Mol>::atomWithIndex(std::declval<Mol &>(), 0u));
template <class Mol>
using BondDescriptor =
    decltype(AccessorOf<Mol>::bondWithIndex(std::declval<Mol &>(), 0u));

template <class Mol>
class BondHandle;

template <class Mol>
class AtomHandle {
  using A = AccessorOf<Mol>;

 public:
  AtomHandle(Mol &mol, AtomDescriptor<Mol> atom) : d_mol(&mol), d_atom(atom) {}

  bool operator==(const AtomHandle &) const = default;

  Mol &mol() const { return *d_mol; }
  AtomDescriptor<Mol> descriptor() const { return d_atom; }
  unsigned int index() const { return A::atomIndex(*d_mol, d_atom); }

  // Element, charge, and mass.
  int atomicNum() const { return A::atomicNum(*d_mol, d_atom); }
  //! The element symbol, or a dummy atom's label.
  std::string symbol() const { return A::symbol(*d_mol, d_atom); }
  unsigned int isotope() const { return A::isotope(*d_mol, d_atom); }
  double mass() const { return A::mass(*d_mol, d_atom); }
  int formalCharge() const { return A::formalCharge(*d_mol, d_atom); }
  unsigned int numRadicalElectrons() const {
    return A::numRadicalElectrons(*d_mol, d_atom);
  }
  int countAtomElec() const { return A::countAtomElec(*d_mol, d_atom); }
  bool isMetal() const { return A::isMetal(*d_mol, d_atom); }
  bool isDummy() const { return A::isAtomDummy(*d_mol, d_atom); }
  int mapNum() const { return A::atomMapNum(*d_mol, d_atom); }

  // Degree, valence, and hydrogens.
  //! The number of bonds in the graph, without implicit hydrogens.
  unsigned int degree() const { return A::degree(*d_mol, d_atom); }
  //! The number of bonds, counting implicit hydrogens.
  unsigned int totalDegree() const { return A::totalDegree(*d_mol, d_atom); }
  //! The number of hydrogens on the atom that are not in the graph.
  unsigned int totalNumHs() const { return A::totalNumHs(*d_mol, d_atom); }
  //! totalNumHs plus the hydrogen atoms bonded to the atom in the graph.
  unsigned int totalNumHsWithNeighbors() const {
    return A::totalNumHsWithNeighbors(*d_mol, d_atom);
  }
  //! v1's explicit-hydrogen count.
  unsigned int numExplicitHs() const {
    return A::numExplicitHs(*d_mol, d_atom);
  }
  //! Whether the hydrogen count is fixed rather than computed: v1's
  //! noImplicit.
  bool hydrogenCountFixed() const {
    return A::hydrogenCountFixed(*d_mol, d_atom);
  }
  bool isImplicitHydrogen() const {
    return A::isImplicitHydrogen(*d_mol, d_atom);
  }
  unsigned int totalValence() const { return A::totalValence(*d_mol, d_atom); }
  //! Needs the explicit valence computed.
  unsigned int explicitValence() const {
    return A::explicitValence(*d_mol, d_atom);
  }
  //! v1's implicit valence. Needs the implicit valence computed.
  unsigned int implicitValence() const {
    return A::implicitValence(*d_mol, d_atom);
  }
  //! Whether the atom's cached valences are missing or stale.
  bool needsUpdatePropertyCache() const {
    return A::atomNeedsUpdatePropertyCache(*d_mol, d_atom);
  }

  // Aromaticity and hybridization.
  //! The atom's own aromatic flag.
  bool isAromatic() const { return A::atomIsAromatic(*d_mol, d_atom); }
  //! Whether the atom or one of its bonds is aromatic.
  bool isAromaticAtom() const { return A::isAromaticAtom(*d_mol, d_atom); }
  Atom::HybridizationType hybridization() const {
    return A::hybridization(*d_mol, d_atom);
  }

  // Stereo.
  Atom::ChiralType chiralTag() const { return A::chiralTag(*d_mol, d_atom); }
  bool hasNonTetrahedralStereo() const {
    return A::hasNonTetrahedralStereo(*d_mol, d_atom);
  }
  unsigned int chiralPermutation() const {
    return A::chiralPermutation(*d_mol, d_atom);
  }
  bool signedChiralPermutationIfPresent(int &perm) const {
    return A::signedChiralPermutationIfPresent(*d_mol, d_atom, perm);
  }
  unsigned int chiralPermutationForOrder(const INT_LIST &probe) const {
    return A::chiralPermutationForOrder(*d_mol, d_atom, probe);
  }
  //! The number of swaps that turn \c probe into the order of the atom's
  //! bonds.
  int perturbationOrder(const INT_LIST &probe) const {
    return A::perturbationOrder(*d_mol, d_atom, probe);
  }

  // Queries.
  bool hasQuery() const { return A::hasQuery(*d_mol, d_atom); }
  bool hasSingleHQuery() const { return A::hasSingleHQuery(*d_mol, d_atom); }
  bool isComplexQuery() const { return A::isComplexAtomQuery(*d_mol, d_atom); }

  // Properties.
  bool hasProp(std::string_view key) const {
    return A::hasAtomProp(*d_mol, d_atom, key);
  }
  template <class T>
  bool propIfPresent(std::string_view key, T &value) const {
    return A::atomPropIfPresent(*d_mol, d_atom, key, value);
  }
  std::string propString(const std::string &key) const {
    return A::atomPropString(*d_mol, d_atom, key);
  }
  STR_VECT propNames() const { return A::atomPropNames(*d_mol, d_atom); }

  // Mutators.
  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    A::setAtomIsAromatic(*d_mol, d_atom, aromatic);
  }
  void setHybridization(Atom::HybridizationType hybridization) const
    requires(!std::is_const_v<Mol>)
  {
    A::setHybridization(*d_mol, d_atom, hybridization);
  }
  void setFormalCharge(int charge) const
    requires(!std::is_const_v<Mol>)
  {
    A::setFormalCharge(*d_mol, d_atom, charge);
  }
  void setNumRadicalElectrons(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    A::setNumRadicalElectrons(*d_mol, d_atom, num);
  }
  void setMapNum(int mapNum) const
    requires(!std::is_const_v<Mol>)
  {
    A::setAtomMapNum(*d_mol, d_atom, mapNum);
  }
  void setChiralTag(Atom::ChiralType tag) const
    requires(!std::is_const_v<Mol>)
  {
    A::setChiralTag(*d_mol, d_atom, tag);
  }
  void invertChirality() const
    requires(!std::is_const_v<Mol>)
  {
    A::invertChirality(*d_mol, d_atom);
  }
  void setChiralPermutation(unsigned int perm) const
    requires(!std::is_const_v<Mol>)
  {
    A::setChiralPermutation(*d_mol, d_atom, perm);
  }
  void setSignedChiralPermutation(int perm) const
    requires(!std::is_const_v<Mol>)
  {
    A::setSignedChiralPermutation(*d_mol, d_atom, perm);
  }
  void setUnknownStereo() const
    requires(!std::is_const_v<Mol>)
  {
    A::setUnknownStereo(*d_mol, d_atom);
  }
  template <class T>
  void setProp(std::string_view key, const T &value, bool computed) const
    requires(!std::is_const_v<Mol>)
  {
    A::setAtomProp(*d_mol, d_atom, key, value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    A::clearAtomProp(*d_mol, d_atom, key);
  }
  //! Recomputes the explicit valence without checking it, and returns it.
  unsigned int calcExplicitValence() const
    requires(!std::is_const_v<Mol>)
  {
    return A::calcExplicitValence(*d_mol, d_atom);
  }
  //! Recomputes the implicit valence without checking it, and returns it.
  unsigned int calcImplicitValence() const
    requires(!std::is_const_v<Mol>)
  {
    return A::calcImplicitValence(*d_mol, d_atom);
  }
  //! Updates the atom's cached valences without checking them.
  void updatePropertyCache() const
    requires(!std::is_const_v<Mol>)
  {
    A::updatePropertyCache(*d_mol, d_atom);
  }

  // The graph.
  //! The atom's bonds, as handles.
  auto bonds() const {
    return A::atomBonds(*d_mol, d_atom) |
           std::views::transform([mol = d_mol](BondDescriptor<Mol> bond) {
             return BondHandle<Mol>(*mol, bond);
           });
  }
  //! The atom's neighbors in the graph, as handles.
  auto neighbors() const {
    return A::atomNeighbors(*d_mol, d_atom) |
           std::views::transform([mol = d_mol](AtomDescriptor<Mol> atom) {
             return AtomHandle(*mol, atom);
           });
  }

 private:
  Mol *d_mol;
  AtomDescriptor<Mol> d_atom;
};

template <class Mol>
class BondHandle {
  using A = AccessorOf<Mol>;

 public:
  BondHandle(Mol &mol, BondDescriptor<Mol> bond) : d_mol(&mol), d_bond(bond) {}

  bool operator==(const BondHandle &) const = default;

  //! False when bondBetween found no bond between its atoms.
  explicit operator bool() const { return A::hasBond(d_bond); }

  Mol &mol() const { return *d_mol; }
  BondDescriptor<Mol> descriptor() const { return d_bond; }
  unsigned int index() const { return A::bondIndex(*d_mol, d_bond); }

  // Atoms.
  AtomHandle<Mol> beginAtom() const {
    return {*d_mol, A::beginAtom(*d_mol, d_bond)};
  }
  AtomHandle<Mol> endAtom() const {
    return {*d_mol, A::endAtom(*d_mol, d_bond)};
  }
  AtomHandle<Mol> otherAtom(AtomHandle<Mol> atom) const {
    return {*d_mol, A::otherAtom(*d_mol, d_bond, atom.descriptor())};
  }
  unsigned int beginAtomIndex() const {
    return A::beginAtomIndex(*d_mol, d_bond);
  }
  unsigned int endAtomIndex() const { return A::endAtomIndex(*d_mol, d_bond); }
  unsigned int otherAtomIndex(unsigned int atomIdx) const {
    return A::otherAtomIndex(*d_mol, d_bond, atomIdx);
  }

  // Type, direction, aromaticity, and conjugation.
  Bond::BondType bondType() const { return A::bondType(*d_mol, d_bond); }
  double bondTypeAsDouble() const {
    return A::bondTypeAsDouble(*d_mol, d_bond);
  }
  //! The bond's contribution to the atom's valence.
  double valenceContrib(AtomHandle<Mol> atom) const {
    return A::valenceContrib(*d_mol, d_bond, atom.descriptor());
  }
  Bond::BondDir bondDir() const { return A::bondDir(*d_mol, d_bond); }
  bool isAromatic() const { return A::bondIsAromatic(*d_mol, d_bond); }
  bool isConjugated() const { return A::bondIsConjugated(*d_mol, d_bond); }

  // Stereo.
  Bond::BondStereo bondStereo() const { return A::bondStereo(*d_mol, d_bond); }
  //! The indices of the bond's stereo atoms, or none: a reference for an
  //! ROMol and a copy for an RDMol.
  decltype(auto) stereoAtoms() const { return A::stereoAtoms(*d_mol, d_bond); }
  //! The slot, 0 or 1, of \c atomIdx among the bond's stereo atoms, or -1.
  int stereoAtomSlot(unsigned int atomIdx) const {
    return A::stereoAtomSlot(*d_mol, d_bond, atomIdx);
  }

  // Queries.
  //! Whether the bond has a query that matches on bond type.
  bool hasBondTypeQuery() const { return A::hasBondTypeQuery(*d_mol, d_bond); }
  bool isBondOrderQuery() const { return A::isBondOrderQuery(*d_mol, d_bond); }
  bool isComplexQuery() const { return A::isComplexBondQuery(*d_mol, d_bond); }

  // Properties.
  bool hasProp(std::string_view key) const {
    return A::hasBondProp(*d_mol, d_bond, key);
  }
  template <class T>
  bool propIfPresent(std::string_view key, T &value) const {
    return A::bondPropIfPresent(*d_mol, d_bond, key, value);
  }

  // Mutators.
  void setBondType(Bond::BondType type) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBondType(*d_mol, d_bond, type);
  }
  void setBondDir(Bond::BondDir dir) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBondDir(*d_mol, d_bond, dir);
  }
  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBondIsAromatic(*d_mol, d_bond, aromatic);
  }
  void setIsConjugated(bool conjugated) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBondIsConjugated(*d_mol, d_bond, conjugated);
  }
  void setBondStereo(Bond::BondStereo stereo) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBondStereo(*d_mol, d_bond, stereo);
  }
  void setStereoAtom(int slot, unsigned int atomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    A::setStereoAtom(*d_mol, d_bond, slot, atomIdx);
  }
  void setStereoAtoms(unsigned int beginAtomIdx, unsigned int endAtomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    A::setStereoAtoms(*d_mol, d_bond, beginAtomIdx, endAtomIdx);
  }
  void clearStereoAtoms() const
    requires(!std::is_const_v<Mol>)
  {
    A::clearStereoAtoms(*d_mol, d_bond);
  }
  void setBeginAtom(AtomHandle<Mol> atom) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBeginAtom(*d_mol, d_bond, atom.descriptor());
  }
  void setEndAtom(AtomHandle<Mol> atom) const
    requires(!std::is_const_v<Mol>)
  {
    A::setEndAtom(*d_mol, d_bond, atom.descriptor());
  }
  template <class T>
  void setProp(std::string_view key, const T &value, bool computed) const
    requires(!std::is_const_v<Mol>)
  {
    A::setBondProp(*d_mol, d_bond, key, value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    A::clearBondProp(*d_mol, d_bond, key);
  }

 private:
  Mol *d_mol;
  BondDescriptor<Mol> d_bond;
};

//! The molecule's atoms, as handles.
template <class Mol>
auto atomsOf(Mol &mol) {
  return AccessorOf<Mol>::atoms(mol) |
         std::views::transform([m = &mol](AtomDescriptor<Mol> atom) {
           return AtomHandle<Mol>(*m, atom);
         });
}

//! The molecule's bonds, as handles.
template <class Mol>
auto bondsOf(Mol &mol) {
  return AccessorOf<Mol>::bonds(mol) |
         std::views::transform([m = &mol](BondDescriptor<Mol> bond) {
           return BondHandle<Mol>(*m, bond);
         });
}

template <class Mol>
AtomHandle<Mol> atomAt(Mol &mol, unsigned int atomIdx) {
  return {mol, AccessorOf<Mol>::atomWithIndex(mol, atomIdx)};
}

//! The bond with index \c bondIdx, which an ROMol finds in linear time.
template <class Mol>
BondHandle<Mol> bondAt(Mol &mol, unsigned int bondIdx) {
  return {mol, AccessorOf<Mol>::bondWithIndex(mol, bondIdx)};
}

//! The bond between two atoms, or a handle that tests false.
template <class Mol>
BondHandle<Mol> bondBetween(Mol &mol, unsigned int atom1, unsigned int atom2) {
  return {mol, AccessorOf<Mol>::bondBetween(mol, atom1, atom2)};
}
}  // namespace RDKit::Shared

#endif
