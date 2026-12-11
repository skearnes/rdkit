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
//! for A::atomicNum(mol, atom). Every member forwards to MolAccessor<Mol>,
//! which stays where each molecule type implements it.
//!
//! A handle holds a pointer to the molecule and the descriptor. A container
//! that outlives a loop holds descriptors, from descriptor(), or indices.
//! Handles of a const molecule have no mutators. Mutators are const members,
//! since they change the molecule and not the handle.
//!
//! atomsOf, bondsOf, atomAt, bondAt, and bondBetween make handles from a
//! molecule. Members of the molecule as a whole stay on MolAccessor.
#ifndef RD_SHARED_MOLHANDLES_H
#define RD_SHARED_MOLHANDLES_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>

#include <ranges>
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

  AtomDescriptor<Mol> descriptor() const { return d_atom; }
  unsigned int index() const { return A::atomIndex(*d_mol, d_atom); }

  int atomicNum() const { return A::atomicNum(*d_mol, d_atom); }
  int formalCharge() const { return A::formalCharge(*d_mol, d_atom); }
  unsigned int numRadicalElectrons() const {
    return A::numRadicalElectrons(*d_mol, d_atom);
  }

  //! The number of bonds in the graph, without implicit hydrogens.
  unsigned int degree() const { return A::degree(*d_mol, d_atom); }

  //! The hydrogens on the atom that are not in the graph.
  unsigned int totalNumHs() const { return A::totalNumHs(*d_mol, d_atom); }
  unsigned int totalValence() const { return A::totalValence(*d_mol, d_atom); }

  //! v1's explicit-hydrogen count, as MolAccessor::numExplicitHs gives it.
  unsigned int numExplicitHs() const {
    return A::numExplicitHs(*d_mol, d_atom);
  }

  //! v1's implicit valence, as MolAccessor::implicitValence gives it. Needs
  //! the implicit valence computed.
  unsigned int implicitValence() const {
    return A::implicitValence(*d_mol, d_atom);
  }

  //! Whether the hydrogen count is fixed rather than computed: v1's
  //! noImplicit.
  bool hydrogenCountFixed() const {
    return A::hydrogenCountFixed(*d_mol, d_atom);
  }

  //! The atom's own aromatic flag.
  bool isAromatic() const { return A::atomIsAromatic(*d_mol, d_atom); }

  //! Whether the atom or one of its bonds is aromatic.
  bool isAromaticAtom() const { return A::isAromaticAtom(*d_mol, d_atom); }

  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    A::setAtomIsAromatic(*d_mol, d_atom, aromatic);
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

  //! False for the handle bondBetween gives atoms without a bond.
  explicit operator bool() const { return A::hasBond(d_bond); }

  BondDescriptor<Mol> descriptor() const { return d_bond; }
  unsigned int index() const { return A::bondIndex(*d_mol, d_bond); }
  unsigned int beginAtomIndex() const {
    return A::beginAtomIndex(*d_mol, d_bond);
  }
  unsigned int endAtomIndex() const { return A::endAtomIndex(*d_mol, d_bond); }

  Bond::BondType bondType() const { return A::bondType(*d_mol, d_bond); }
  Bond::BondDir bondDir() const { return A::bondDir(*d_mol, d_bond); }
  bool isAromatic() const { return A::bondIsAromatic(*d_mol, d_bond); }

  //! Whether the bond has a query that matches on bond type.
  bool hasBondTypeQuery() const { return A::hasBondTypeQuery(*d_mol, d_bond); }

  //! The bond's contribution to the atom's valence.
  double valenceContrib(AtomHandle<Mol> atom) const {
    return A::valenceContrib(*d_mol, d_bond, atom.descriptor());
  }

  AtomHandle<Mol> otherAtom(AtomHandle<Mol> atom) const {
    return {*d_mol, A::otherAtom(*d_mol, d_bond, atom.descriptor())};
  }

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
