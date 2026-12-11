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
//! AtomHandle<Mol> and BondHandle<Mol>: how a body in Shared/ reads and edits
//! an atom or a bond. A handle binds a MolAccessor descriptor to its molecule,
//! so a body reads atom.atomicNum() and sets bond.setBondType(type).
//!
//! GraphMol/MolAccess.h specializes both for ROMol and RWMol, and
//! GraphMol/V2/MolAccess.h for v2's molecule, each for the const type too.
//! AtomHandleApi and BondHandleApi below list the members every
//! specialization has, with every type but the descriptors', and each
//! MolAccess.h checks its specializations against them. The specializations
//! document what a member means for their molecule type where the name leaves
//! it open.
//!
//! A handle holds a pointer to the molecule and the descriptor. A container
//! that outlives a loop holds descriptors, from descriptor(), or indices.
//! Handles of a const molecule have no mutators. Mutators are const members,
//! since they change the molecule and not the handle.
//!
//! atomsOf, bondsOf, atomAt, bondAt, and bondBetween make handles from a
//! molecule. Members of the molecule as a whole, and the descriptor members
//! that need no molecule (hasBond, noBond, noAtom, atomHasOwningMol,
//! bondHasOwningMol), belong to MolAccessor, as does removeAtom, which
//! invalidates the atom's handles.
#ifndef RD_SHARED_MOLHANDLES_H
#define RD_SHARED_MOLHANDLES_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/types.h>

#include <concepts>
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
class AtomHandle;
template <class Mol>
class BondHandle;

namespace detail {
//! What every handle holds: the molecule and the descriptor. \c Handle, the
//! derived handle, keeps handles of different kinds from comparing equal.
template <class Handle, class Mol, class Descriptor>
class HandleBase {
 public:
  HandleBase(Mol &mol, Descriptor descriptor)
      : d_mol(&mol), d_descriptor(descriptor) {}

  bool operator==(const HandleBase &) const = default;

  Mol &mol() const { return *d_mol; }
  Descriptor descriptor() const { return d_descriptor; }

 private:
  Mol *d_mol;
  Descriptor d_descriptor;
};
}  // namespace detail

//! The members of every atom handle. \c propIfPresent and \c setProp are
//! templates over the value type, checked here for int.
template <class H>
concept AtomHandleApi =
    requires(const H atom, const INT_LIST &probe, int &value,
             std::string_view key, const std::string &name) {
      { atom.descriptor() };
      { atom.index() } -> std::same_as<unsigned int>;
      // Element, charge, and mass.
      { atom.atomicNum() } -> std::same_as<int>;
      { atom.symbol() } -> std::same_as<std::string>;
      { atom.isotope() } -> std::same_as<unsigned int>;
      { atom.mass() } -> std::same_as<double>;
      { atom.formalCharge() } -> std::same_as<int>;
      { atom.numRadicalElectrons() } -> std::same_as<unsigned int>;
      { atom.countAtomElec() } -> std::same_as<int>;
      { atom.isMetal() } -> std::same_as<bool>;
      { atom.isDummy() } -> std::same_as<bool>;
      { atom.mapNum() } -> std::same_as<int>;
      // Degree, valence, and hydrogens.
      { atom.degree() } -> std::same_as<unsigned int>;
      { atom.totalDegree() } -> std::same_as<unsigned int>;
      { atom.totalNumHs() } -> std::same_as<unsigned int>;
      { atom.totalNumHsWithNeighbors() } -> std::same_as<unsigned int>;
      { atom.numExplicitHs() } -> std::same_as<unsigned int>;
      { atom.hydrogenCountFixed() } -> std::same_as<bool>;
      { atom.isImplicitHydrogen() } -> std::same_as<bool>;
      { atom.totalValence() } -> std::same_as<unsigned int>;
      { atom.explicitValence() } -> std::same_as<unsigned int>;
      { atom.implicitValence() } -> std::same_as<unsigned int>;
      { atom.needsUpdatePropertyCache() } -> std::same_as<bool>;
      // Aromaticity and hybridization.
      { atom.isAromatic() } -> std::same_as<bool>;
      { atom.isAromaticAtom() } -> std::same_as<bool>;
      { atom.hybridization() } -> std::same_as<Atom::HybridizationType>;
      // Stereo.
      { atom.chiralTag() } -> std::same_as<Atom::ChiralType>;
      { atom.hasNonTetrahedralStereo() } -> std::same_as<bool>;
      { atom.chiralPermutation() } -> std::same_as<unsigned int>;
      { atom.signedChiralPermutationIfPresent(value) } -> std::same_as<bool>;
      { atom.chiralPermutationForOrder(probe) } -> std::same_as<unsigned int>;
      { atom.perturbationOrder(probe) } -> std::same_as<int>;
      // Queries.
      { atom.hasQuery() } -> std::same_as<bool>;
      { atom.hasSingleHQuery() } -> std::same_as<bool>;
      { atom.isComplexQuery() } -> std::same_as<bool>;
      // Properties.
      { atom.hasProp(key) } -> std::same_as<bool>;
      { atom.propIfPresent(key, value) } -> std::same_as<bool>;
      { atom.propString(name) } -> std::same_as<std::string>;
      { atom.propNames() } -> std::same_as<STR_VECT>;
      // The graph, as handles.
      { atom.bonds() } -> std::ranges::input_range;
      { atom.neighbors() } -> std::ranges::input_range;
      // The graph, as descriptors.
      { atom.bondDescriptors() } -> std::ranges::input_range;
      { atom.neighborDescriptors() } -> std::ranges::input_range;
    };

//! The mutators of an atom handle of a molecule that is not const.
template <class H>
concept WritableAtomHandleApi =
    AtomHandleApi<H> &&
    requires(const H atom, Atom::HybridizationType hybridization,
             Atom::ChiralType tag, std::string_view key) {
      { atom.setIsAromatic(true) } -> std::same_as<void>;
      { atom.setHybridization(hybridization) } -> std::same_as<void>;
      { atom.setFormalCharge(0) } -> std::same_as<void>;
      { atom.setNumRadicalElectrons(0u) } -> std::same_as<void>;
      { atom.setMapNum(0) } -> std::same_as<void>;
      { atom.setChiralTag(tag) } -> std::same_as<void>;
      { atom.invertChirality() } -> std::same_as<void>;
      { atom.setChiralPermutation(0u) } -> std::same_as<void>;
      { atom.setSignedChiralPermutation(0) } -> std::same_as<void>;
      { atom.setUnknownStereo() } -> std::same_as<void>;
      { atom.setProp(key, 0, true) } -> std::same_as<void>;
      { atom.clearProp(key) } -> std::same_as<void>;
      { atom.calcExplicitValence() } -> std::same_as<unsigned int>;
      { atom.calcImplicitValence() } -> std::same_as<unsigned int>;
      { atom.updatePropertyCache() } -> std::same_as<void>;
    };

//! The members of every bond handle. It tests false when bondBetween found
//! no bond.
template <class H, class Atom>
concept BondHandleApi =
    requires(const H bond, const Atom atom, int &value, std::string_view key) {
      { bond.descriptor() };
      { static_cast<bool>(bond) };
      { bond.index() } -> std::same_as<unsigned int>;
      // Atoms.
      { bond.beginAtom() } -> std::same_as<Atom>;
      { bond.endAtom() } -> std::same_as<Atom>;
      { bond.otherAtom(atom) } -> std::same_as<Atom>;
      { bond.beginAtomIndex() } -> std::same_as<unsigned int>;
      { bond.endAtomIndex() } -> std::same_as<unsigned int>;
      { bond.otherAtomIndex(0u) } -> std::same_as<unsigned int>;
      { bond.beginAtomDescriptor() };
      { bond.endAtomDescriptor() };
      // Type, direction, aromaticity, and conjugation.
      { bond.bondType() } -> std::same_as<Bond::BondType>;
      { bond.bondTypeAsDouble() } -> std::same_as<double>;
      { bond.valenceContrib(atom) } -> std::same_as<double>;
      { bond.bondDir() } -> std::same_as<Bond::BondDir>;
      { bond.isAromatic() } -> std::same_as<bool>;
      { bond.isConjugated() } -> std::same_as<bool>;
      // Stereo.
      { bond.bondStereo() } -> std::same_as<Bond::BondStereo>;
      { bond.stereoAtoms() } -> std::convertible_to<INT_VECT>;
      { bond.stereoAtomSlot(0u) } -> std::same_as<int>;
      // Queries.
      { bond.hasBondTypeQuery() } -> std::same_as<bool>;
      { bond.isBondOrderQuery() } -> std::same_as<bool>;
      { bond.isComplexQuery() } -> std::same_as<bool>;
      // Properties.
      { bond.hasProp(key) } -> std::same_as<bool>;
      { bond.propIfPresent(key, value) } -> std::same_as<bool>;
    };

//! The mutators of a bond handle of a molecule that is not const.
template <class H, class Atom>
concept WritableBondHandleApi =
    BondHandleApi<H, Atom> &&
    requires(const H bond, const Atom atom, Bond::BondType type,
             Bond::BondDir dir, Bond::BondStereo stereo, std::string_view key) {
      { bond.setBondType(type) } -> std::same_as<void>;
      { bond.setBondDir(dir) } -> std::same_as<void>;
      { bond.setIsAromatic(true) } -> std::same_as<void>;
      { bond.setIsConjugated(true) } -> std::same_as<void>;
      { bond.setBondStereo(stereo) } -> std::same_as<void>;
      { bond.setStereoAtom(0, 0u) } -> std::same_as<void>;
      { bond.setStereoAtoms(0u, 0u) } -> std::same_as<void>;
      { bond.clearStereoAtoms() } -> std::same_as<void>;
      { bond.setBeginAtom(atom) } -> std::same_as<void>;
      { bond.setEndAtom(atom) } -> std::same_as<void>;
      { bond.setProp(key, 0, true) } -> std::same_as<void>;
      { bond.clearProp(key) } -> std::same_as<void>;
    };

//! Whether the handles of \c Mol have every member, and the handles of a
//! const \c Mol no mutators. Each MolAccess.h asserts it.
template <class Mol>
constexpr bool handlesComplete =
    WritableAtomHandleApi<AtomHandle<Mol>> &&
    WritableBondHandleApi<BondHandle<Mol>, AtomHandle<Mol>> &&
    AtomHandleApi<AtomHandle<const Mol>> &&
    BondHandleApi<BondHandle<const Mol>, AtomHandle<const Mol>> &&
    !requires(const AtomHandle<const Mol> atom) { atom.setIsAromatic(true); } &&
    !requires(const BondHandle<const Mol> bond) { bond.setIsAromatic(true); };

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
