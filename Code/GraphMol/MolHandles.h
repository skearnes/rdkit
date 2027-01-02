//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file MolHandles.h
//! MolHandle<Mol>, AtomHandle<Mol>, and BondHandle<Mol>: how an algorithm body
//! reads and edits a molecule of type Mol, so one body builds for ROMol and
//! for RDMol. An atom or bond handle dereferences to itself, so a body written
//! for Atom* and Bond* compiles with handles: atom->getAtomicNum(),
//! bond->setBondType(type).
//!
//! GraphMol/MolAccess.h specializes the handles for ROMol and RWMol, and
//! GraphMol/RDMolAccess.h for RDMol, each for the const type too. A file that
//! builds a body includes the specializations for the types it builds it for.
//! The concepts below list the members every specialization has, and each
//! MolAccess.h checks its specializations against them. The specializations
//! document what a member means for their molecule type where the name leaves
//! it open.
//!
//! An atom or bond handle holds a pointer to the molecule and a descriptor:
//! Atom* and Bond* for ROMol, indices for RDMol. ROMol finds a bond by index
//! in linear time, so a body walks mol.bonds() and mol.atomBonds(atom) rather
//! than indices.
//!
//! Handles of a const molecule have no mutators. Mutators are const members,
//! since they change the molecule and not the handle. MolHandle's removeAtom
//! invalidates the atom's handles.
//!
//! Enumerations are Atom's and Bond's: Atom::ChiralType,
//! Atom::HybridizationType, Bond::BondType, Bond::BondDir, and
//! Bond::BondStereo.
//!
//! MolHandle converts to Mol &, so a body runs another algorithm by passing
//! its handle to the function, which picks the overload for the molecule type.
//! hasLegacyModes says whether the type follows the legacy switches; a body
//! tests it with if constexpr around code that must not build for RDMol, which
//! has no legacy modes. A body reads a switch through MolHandle's static
//! member for it, such as useLegacyRingFinding(), which is false for RDMol.
#ifndef RD_SHARED_MOLHANDLES_H
#define RD_SHARED_MOLHANDLES_H

#include <Geometry/point.h>
#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Canon.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/StereoGroup.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <concepts>
#include <cstddef>
#include <map>
#include <memory>
#include <ranges>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit::Shared {
template <class Mol>
class MolHandle;
//! The atom and bond descriptors of a Mol, which point to const for a const
//! ROMol.
template <class Mol>
using AtomDescriptor = typename MolHandle<Mol>::AtomDescriptor;
template <class Mol>
using BondDescriptor = typename MolHandle<Mol>::BondDescriptor;
//! MolHandle molecule(mol) makes the handle of \c mol's type, const or not.
template <class Mol>
MolHandle(Mol &) -> MolHandle<Mol>;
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
  //! Whether this is the handle of no atom or bond.
  bool operator==(std::nullptr_t) const {
    return !static_cast<bool>(static_cast<const Handle &>(*this));
  }

  //! Orders the atoms or bonds of one molecule by descriptor.
  friend bool operator<(const Handle &a, const Handle &b) {
    return a.descriptor() < b.descriptor();
  }

  Mol &mol() const { return *d_mol; }
  //! The molecule, with ROMol's members.
  MolHandle<Mol> getOwningMol() const { return MolHandle<Mol>(mol()); }
  Descriptor descriptor() const { return d_descriptor; }

  //! A handle dereferences to itself, so a template reads the same as code on
  //! an Atom or Bond pointer.
  const Handle *operator->() const { return static_cast<const Handle *>(this); }
  const Handle &operator*() const { return static_cast<const Handle &>(*this); }

 protected:
  //! \c none is the descriptor of no atom or bond.
  explicit HandleBase(Descriptor none) : d_mol(nullptr), d_descriptor(none) {}

 private:
  Mol *d_mol;
  Descriptor d_descriptor;
};
}  // namespace detail

//! \name RDKit's functions of the same names, for a handle
//! @{
template <class Mol>
bool isAromaticAtom(const AtomHandle<Mol> &atom) {
  return atom.isAromaticAtom();
}
template <class Mol>
bool isAtomDummy(const AtomHandle<Mol> &atom) {
  return atom.isAtomDummy();
}
using QueryFunctions::queryIsAtomInNRings;
using QueryFunctions::queryIsAtomInRing;
using QueryFunctions::queryIsBondInRing;
template <class Mol>
bool isBondOrderQuery(const BondHandle<Mol> &bond) {
  return bond.isBondOrderQuery();
}
template <class Mol>
bool canHaveDirection(const BondHandle<Mol> &bond) {
  const auto bondType = bond.getBondType();
  return bondType == Bond::SINGLE || bondType == Bond::AROMATIC;
}
template <class Mol>
bool canSetDoubleBondStereo(const BondHandle<Mol> &bond) {
  return canHaveDirection(bond) || RDKit::isDative(bond.getBondType());
}
template <class Mol>
bool isDative(const BondHandle<Mol> &bond) {
  return RDKit::isDative(bond.getBondType());
}
template <class Mol>
decltype(auto) getSubstanceGroups(const MolHandle<Mol> &mol) {
  return mol.getSubstanceGroups();
}
//! @}

//! The descriptors of the atoms or bonds that handles name.
template <class Handle>
auto descriptorsOf(const std::vector<Handle> &handles) {
  std::vector<decltype(handles[0].descriptor())> res;
  res.reserve(handles.size());
  for (const auto &handle : handles) {
    res.push_back(handle.descriptor());
  }
  return res;
}

//! A stereo group of a molecule, with StereoGroup's member names.
template <class Mol>
class StereoGroupHandle {
 public:
  StereoGroupHandle(const MolHandle<Mol> &mol, unsigned int groupIdx)
      : d_mol(mol), d_groupIdx(groupIdx) {}

  StereoGroupType getGroupType() const {
    return d_mol.stereoGroupType(d_groupIdx);
  }
  unsigned int getReadId() const { return d_mol.stereoGroupReadId(d_groupIdx); }
  unsigned int getWriteId() const {
    return d_mol.stereoGroupWriteId(d_groupIdx);
  }
  //! The group's atoms, as handles.
  auto getAtoms() const {
    return d_mol.stereoGroupAtoms(d_groupIdx) |
           std::views::transform([m = &d_mol.mol()](auto atom) {
             return AtomHandle<Mol>(*m, atom);
           });
  }
  //! The group's bonds, as handles.
  auto getBonds() const {
    return d_mol.stereoGroupBonds(d_groupIdx) |
           std::views::transform([m = &d_mol.mol()](auto bond) {
             return BondHandle<Mol>(*m, bond);
           });
  }
  //! Appends a copy of the group to \c groups, IDs included.
  template <class StereoGroups>
  void copyTo(StereoGroups &groups) const {
    d_mol.copyStereoGroup(d_groupIdx, groups);
  }

 private:
  MolHandle<Mol> d_mol;
  unsigned int d_groupIdx;
};

//! The atom handle's members for ROMol's model: an explicit-hydrogen count
//! beside the computed one, and query atoms. RDMol's atom handle emulates them,
//! and a body that calls them has to change when ROMol is retired.
template <class H>
concept V1ModelAtomHandleApi = requires(const H atom, Atom::ValenceType which) {
  { atom.getNumExplicitHs() } -> std::same_as<unsigned int>;
  { atom.getNumImplicitHs() } -> std::same_as<unsigned int>;
  { atom.getNoImplicit() } -> std::same_as<bool>;
  { atom.getValence(which) } -> std::same_as<unsigned int>;
  { atom.hasSingleHQuery() } -> std::same_as<bool>;
};

//! The other members of every atom handle. \c getPropIfPresent and
//! \c setProp are templates over the value type, checked here for int.
template <class H>
concept AtomHandleApi = requires(
    const H atom, const INT_LIST &probe, int &value, std::string_view key,
    const std::string &name, const RingInfo &rings) {
  { atom.descriptor() };
  { atom.getIdx() } -> std::same_as<unsigned int>;
  // Element, charge, and mass.
  { atom.getAtomicNum() } -> std::same_as<int>;
  { atom.getSymbol() } -> std::same_as<std::string>;
  { atom.getIsotope() } -> std::same_as<unsigned int>;
  { atom.getMass() } -> std::same_as<double>;
  { atom.getFormalCharge() } -> std::same_as<int>;
  { atom.getNumRadicalElectrons() } -> std::same_as<unsigned int>;
  { atom.countAtomElec() } -> std::same_as<int>;
  { atom.atomHasConjugatedBond() } -> std::same_as<bool>;
  { atom.isMetal() } -> std::same_as<bool>;
  { atom.isAtomDummy() } -> std::same_as<bool>;
  { atom.getAtomMapNum() } -> std::same_as<int>;
  // Degree, valence, and hydrogens.
  { atom.getDegree() } -> std::same_as<unsigned int>;
  { atom.getTotalDegree() } -> std::same_as<unsigned int>;
  { atom.getTotalNumHs() } -> std::same_as<unsigned int>;
  { atom.getTotalNumHs(true) } -> std::same_as<unsigned int>;
  { atom.isImplicitHydrogen() } -> std::same_as<bool>;
  { atom.getTotalValence() } -> std::same_as<unsigned int>;
  { atom.needsUpdatePropertyCache() } -> std::same_as<bool>;
  // Aromaticity and hybridization.
  { atom.getIsAromatic() } -> std::same_as<bool>;
  { atom.isAromaticAtom() } -> std::same_as<bool>;
  { atom.getHybridization() } -> std::same_as<Atom::HybridizationType>;
  // Rings.
  { atom.queryIsAtomBridgehead(rings) } -> std::same_as<bool>;
  // Stereo.
  { atom.getChiralTag() } -> std::same_as<Atom::ChiralType>;
  { atom.hasNonTetrahedralStereo() } -> std::same_as<bool>;
  { atom.chiralPermutation() } -> std::same_as<unsigned int>;
  { atom.signedChiralPermutationIfPresent(value) } -> std::same_as<bool>;
  { atom.getChiralPermutation(probe) } -> std::same_as<unsigned int>;
  { atom.getPerturbationOrder(probe) } -> std::same_as<int>;
  // Queries.
  { atom.hasQuery() } -> std::same_as<bool>;
  { static_cast<bool>(atom.getQuery()) };
  { atom.isComplexQuery() } -> std::same_as<bool>;
  // Residue.
  { atom.getMonomerInfo() } -> std::convertible_to<const AtomMonomerInfo *>;
  // Properties.
  { atom.hasProp(key) } -> std::same_as<bool>;
  { atom.getPropIfPresent(key, value) } -> std::same_as<bool>;
  { atom.template getProp<int>(key) } -> std::same_as<int>;
  { atom.propString(name) } -> std::same_as<std::string>;
  { atom.getPropList(false, false) } -> std::same_as<STR_VECT>;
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
      { atom.setAtomicNum(0u) } -> std::same_as<void>;
      { atom.setIsotope(0u) } -> std::same_as<void>;
      { atom.getMonomerInfo() } -> std::same_as<AtomMonomerInfo *>;
      { atom.setMonomerInfo(nullptr) } -> std::same_as<void>;
      { atom.setAtomMapNum(0) } -> std::same_as<void>;
      { atom.setChiralTag(tag) } -> std::same_as<void>;
      { atom.invertChirality() } -> std::same_as<void>;
      { atom.setChiralPermutation(0u) } -> std::same_as<void>;
      { atom.setSignedChiralPermutation(0) } -> std::same_as<void>;
      { atom.setUnknownStereo() } -> std::same_as<void>;
      { atom.setProp(key, 0, true) } -> std::same_as<void>;
      { atom.clearProp(key) } -> std::same_as<void>;
      { atom.calcExplicitValence(false) } -> std::same_as<unsigned int>;
      { atom.calcImplicitValence(false) } -> std::same_as<unsigned int>;
      { atom.addExplicitHs(1u) } -> std::same_as<void>;
      { atom.setNumExplicitHs(1u) } -> std::same_as<void>;
      { atom.clearExplicitHs() } -> std::same_as<void>;
      { atom.setNoImplicit(true) } -> std::same_as<void>;
      { atom.updatePropertyCache(true) } -> std::same_as<void>;
    };

//! The members of every bond handle. It tests false when getBondBetweenAtoms
//! found no bond.
template <class H, class Atom>
concept BondHandleApi =
    requires(const H bond, const Atom atom, int &value, std::string_view key) {
      { bond.descriptor() };
      { static_cast<bool>(bond) };
      { bond.getIdx() } -> std::same_as<unsigned int>;
      // Atoms.
      { bond.getBeginAtom() } -> std::same_as<Atom>;
      { bond.getEndAtom() } -> std::same_as<Atom>;
      { bond.getOtherAtom(atom) } -> std::same_as<Atom>;
      { bond.getBeginAtomIdx() } -> std::same_as<unsigned int>;
      { bond.getEndAtomIdx() } -> std::same_as<unsigned int>;
      { bond.getOtherAtomIdx(0u) } -> std::same_as<unsigned int>;
      { bond.beginAtomDescriptor() };
      { bond.endAtomDescriptor() };
      // Type, direction, aromaticity, and conjugation.
      { bond.getBondType() } -> std::same_as<Bond::BondType>;
      { bond.getBondTypeAsDouble() } -> std::same_as<double>;
      { bond.getValenceContrib(atom) } -> std::same_as<double>;
      { bond.getBondDir() } -> std::same_as<Bond::BondDir>;
      { bond.getIsAromatic() } -> std::same_as<bool>;
      { bond.getIsConjugated() } -> std::same_as<bool>;
      // Stereo.
      { bond.getStereo() } -> std::same_as<Bond::BondStereo>;
      { bond.getStereoAtoms() } -> std::convertible_to<INT_VECT>;
      { bond.getStereoAtoms().size() } -> std::convertible_to<std::size_t>;
      { bond.getStereoAtoms()[0] } -> std::convertible_to<int>;
      { bond.stereoAtomSlot(0u) } -> std::same_as<int>;
      // Queries.
      { bond.hasQuery() } -> std::same_as<bool>;
      { static_cast<bool>(bond.getQuery()) };
      { bond.hasBondTypeQuery() } -> std::same_as<bool>;
      { bond.isBondOrderQuery() } -> std::same_as<bool>;
      { bond.isComplexQuery() } -> std::same_as<bool>;
      // Properties.
      { bond.hasProp(key) } -> std::same_as<bool>;
      { bond.getPropIfPresent(key, value) } -> std::same_as<bool>;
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
      { bond.setStereo(stereo) } -> std::same_as<void>;
      { bond.setStereoAtom(0, 0u) } -> std::same_as<void>;
      { bond.setStereoAtoms(0u, 0u) } -> std::same_as<void>;
      { bond.clearStereoAtoms() } -> std::same_as<void>;
      { bond.setBeginAtom(atom) } -> std::same_as<void>;
      { bond.setEndAtom(atom) } -> std::same_as<void>;
      { bond.setProp(key, 0, true) } -> std::same_as<void>;
      { bond.clearProp(key) } -> std::same_as<void>;
      { bond.updateProps(bond, true) } -> std::same_as<void>;
    };

//! The molecule handle's members for ROMol: its legacy switches, and atoms and
//! bonds without an owning molecule. RDMol's molecule handle answers them with
//! constants, and a body that calls them has to change when ROMol is retired.
template <class Mol>
concept V1ModelMolHandleApi = requires(const MolHandle<Mol> molecule) {
  typename std::bool_constant<MolHandle<Mol>::hasLegacyModes>;
  { MolHandle<Mol>::useLegacyRingFinding() } -> std::same_as<bool>;
  { MolHandle<Mol>::useLegacyStereoPerception() } -> std::same_as<bool>;
  { molecule.getAtomWithIdx(0u).hasOwningMol() } -> std::same_as<bool>;
  { molecule.getBondWithIdx(0u).hasOwningMol() } -> std::same_as<bool>;
};

//! The other members of every molecule handle, for a \c Mol that may be
//! const.
//! atoms, bonds, getAtomWithIdx, getBondWithIdx, and getBondBetweenAtoms
//! make atom and bond handles; noAtom, noBond, and the members for stereo
//! groups and conformers deal in descriptors and indices.
//! \c getPropIfPresent is a template over the value type, checked here for
//! int.
template <class Mol>
concept MolHandleApi = requires(
    const MolHandle<Mol> molecule, typename MolHandle<Mol>::ConformerRef conf,
    typename MolHandle<Mol>::StereoGroups &groups, int &value,
    std::string_view key, const std::vector<StereoGroupType> &types,
    std::vector<unsigned int> &ids, std::vector<std::vector<int>> &mapping,
    const boost::dynamic_bitset<> &bits,
    const std::vector<std::string> *symbols, const VECT_INT_VECT &atomRings,
    VECT_INT_VECT &bondRings) {
  { molecule.mol() } -> std::same_as<Mol &>;
  // Atoms and bonds, as handles.
  { molecule.getNumAtoms() } -> std::same_as<unsigned int>;
  { molecule.getNumBonds() } -> std::same_as<unsigned int>;
  { molecule.atoms() } -> std::ranges::input_range;
  { molecule.bonds() } -> std::ranges::input_range;
  { molecule.getAtomWithIdx(0u) } -> std::same_as<AtomHandle<Mol>>;
  { molecule.getBondWithIdx(0u) } -> std::same_as<BondHandle<Mol>>;
  {
    molecule.atomBonds(molecule.getAtomWithIdx(0u))
  } -> std::ranges::input_range;
  {
    molecule.atomNeighbors(molecule.getAtomWithIdx(0u))
  } -> std::ranges::input_range;
  { molecule.getBondBetweenAtoms(0u, 0u) } -> std::same_as<BondHandle<Mol>>;
  // Descriptors.
  {
    molecule.noAtom()
  } -> std::same_as<typename MolHandle<Mol>::AtomDescriptor>;
  {
    molecule.noBond()
  } -> std::same_as<typename MolHandle<Mol>::BondDescriptor>;
  // Rings.
  { molecule.getRingInfo() } -> std::convertible_to<const RingInfo *>;
  { molecule.convertToBonds(atomRings, bondRings) } -> std::same_as<void>;
  { molecule.collectJRConstraints() };
  // Stereo groups, by index.
  { molecule.numStereoGroups() } -> std::same_as<unsigned int>;
  { molecule.stereoGroupType(0u) } -> std::same_as<StereoGroupType>;
  { molecule.stereoGroupReadId(0u) } -> std::same_as<unsigned int>;
  { molecule.stereoGroupWriteId(0u) } -> std::same_as<unsigned int>;
  { molecule.stereoGroupAtoms(0u) } -> std::ranges::input_range;
  { molecule.stereoGroupBonds(0u) } -> std::ranges::input_range;
  {
    molecule.newStereoGroups()
  } -> std::same_as<typename MolHandle<Mol>::StereoGroups>;
  { molecule.copyStereoGroup(0u, groups) } -> std::same_as<void>;
  { molecule.isStereochemDone() } -> std::same_as<bool>;
  // Conformers.
  { molecule.getNumConformers() } -> std::same_as<unsigned int>;
  {
    molecule.getConformer(0)
  } -> std::same_as<typename MolHandle<Mol>::ConformerRef>;
  { molecule.hasConformer(conf) } -> std::same_as<bool>;
  { molecule.conformerIs3D(conf) } -> std::same_as<bool>;
  {
    molecule.conformerAtomPos(conf, 0u)
  } -> std::convertible_to<RDGeom::Point3D>;
  // Properties and caches.
  { molecule.getSubstanceGroups() };
  { molecule.hasProp(key) } -> std::same_as<bool>;
  { molecule.getPropIfPresent(key, value) } -> std::same_as<bool>;
  { molecule.propString(std::string(key)) } -> std::same_as<std::string>;
  { molecule.getPropList(false, false) } -> std::same_as<STR_VECT>;
  { molecule.needsUpdatePropertyCache() } -> std::same_as<bool>;
  { molecule.isInBatchEdit() } -> std::same_as<bool>;
  // Copies and fragments.
  { molecule.editableCopy() };
  { molecule.quickCopy() };
  { molecule.fragmentCopies(mapping) };
  { molecule.numFragments() } -> std::same_as<unsigned int>;
  // Canonical ranks.
  { molecule.rankMolAtoms(ids) } -> std::same_as<void>;
  {
    molecule.rankMolAtoms(ids, true, true, true, true, true, true, true)
  } -> std::same_as<void>;
  { molecule.rankFragmentAtoms(ids, bits, bits) } -> std::same_as<void>;
  {
    molecule.rankFragmentAtoms(ids, bits, bits, symbols, symbols, true, true,
                               true, true, true, true)
  } -> std::same_as<void>;
};

//! The mutators of a molecule handle, for a \c Mol that is not const.
template <class Mol>
concept WritableMolHandleApi =
    MolHandleApi<Mol> &&
    requires(const MolHandle<Mol> molecule,
             typename MolHandle<Mol>::ConformerRef conf,
             typename MolHandle<Mol>::StereoGroups &groups,
             std::vector<typename MolHandle<Mol>::AtomDescriptor> &&atoms,
             std::vector<typename MolHandle<Mol>::BondDescriptor> &&bonds,
             StereoGroupType type, std::string_view key,
             const std::string &sgroupType,
             const std::vector<unsigned int> &isotopes,
             const boost::dynamic_bitset<> &bits, VECT_INT_VECT &rings,
             MolOps::SymmetrizeSSSRAlgorithm algorithm) {
      // Stereo.
      {
        molecule.addStereoGroup(groups, type, std::move(atoms),
                                std::move(bonds), 0u)
      } -> std::same_as<void>;
      { molecule.setStereoGroups(std::move(groups)) } -> std::same_as<void>;
      { molecule.setStereochemDone() } -> std::same_as<void>;
      { molecule.clearStereochemDone() } -> std::same_as<void>;
      { molecule.assignStereochemistry(true) } -> std::same_as<void>;
      {
        molecule.findPotentialStereo(true, true)
      } -> std::same_as<std::vector<Chirality::StereoInfo>>;
      { molecule.cleanupAtropisomerStereoGroups() } -> std::same_as<void>;
      // Conformers.
      { (*molecule.beginConformers())->is3D() } -> std::same_as<bool>;
      {
        (*molecule.beginConformers())->getAtomPos(0u)
      } -> std::convertible_to<RDGeom::Point3D>;
      {
        (*molecule.beginConformers())->setAtomPos(0u, RDGeom::Point3D())
      } -> std::same_as<void>;
      {
        ++molecule.beginConformers() != molecule.endConformers()
      } -> std::same_as<bool>;
      { molecule.editableConformer(0u)->getId() } -> std::same_as<unsigned int>;
      {
        molecule.addConformer(0u, true)->getId()
      } -> std::same_as<unsigned int>;
      { molecule.clearConformers() } -> std::same_as<void>;
      { molecule.reserveConformers(0u) } -> std::same_as<void>;
      // Substance groups.
      {
        molecule.addSubstanceGroup(molecule.newSubstanceGroup(sgroupType))
      } -> std::same_as<void>;
      // Properties and caches.
      { molecule.clearIsotopicHs() } -> std::same_as<void>;
      { molecule.setIsotopicHs(0u, isotopes) } -> std::same_as<void>;
      { molecule.clearComputedProps(true) } -> std::same_as<void>;
      { molecule.setProp(key, 0, true) } -> std::same_as<void>;
      { molecule.clearProp(key) } -> std::same_as<void>;
      { molecule.updatePropertyCache(true) } -> std::same_as<void>;
      // Entry points.
      { molecule.kekulizeForWriting() } -> std::same_as<void>;
      { molecule.kekulizeFragmentForWriting(bits, bits) } -> std::same_as<void>;
      { molecule.findSSSR() } -> std::same_as<int>;
      { molecule.fastFindRings() } -> std::same_as<void>;
      { molecule.symmetrizeSSSR(rings, algorithm, true) } -> std::same_as<int>;
      { molecule.symmetrizeSSSR() } -> std::same_as<int>;
      { molecule.setConjugation() } -> std::same_as<void>;
      { molecule.setHybridization() } -> std::same_as<void>;
    };

//! The members of a molecule handle that edit the molecule's graph or run
//! the entry points that need an editable molecule: RWMol and RDMol, not
//! const.
template <class Mol>
concept EditableMolHandleApi =
    WritableMolHandleApi<Mol> &&
    requires(const MolHandle<Mol> molecule,
             typename MolHandle<Mol>::AtomDescriptor atom,
             unsigned int &operationThatFailed) {
      { molecule.hasAtomBookmark(1) } -> std::same_as<bool>;
      {
        molecule.getAllAtomsWithBookmark(1)
      } -> std::same_as<std::vector<AtomHandle<Mol>>>;
      {
        molecule.setAtomBookmark(molecule.getAtomWithIdx(0u), 1)
      } -> std::same_as<void>;
      { molecule.beginBatchEdit() } -> std::same_as<void>;
      { molecule.commitBatchEdit() } -> std::same_as<void>;
      { molecule.rollbackBatchEdit() } -> std::same_as<void>;
      { molecule.addAtom(1u) } -> std::same_as<unsigned int>;
      { molecule.addBond(0u, 1u, Bond::SINGLE) } -> std::same_as<void>;
      { molecule.removeBond(0u, 1u) } -> std::same_as<void>;
      { molecule.removeAtom(atom, false) } -> std::same_as<void>;
      { molecule.sanitizeMol() } -> std::same_as<void>;
      { molecule.sanitizeMol(operationThatFailed, 0u) } -> std::same_as<void>;
      { molecule.Kekulize(true, true) } -> std::same_as<void>;
      { molecule.KekulizeIfPossible(true, true) } -> std::same_as<bool>;
      { molecule.setAromaticity() } -> std::same_as<void>;
      { molecule.cleanupChirality() } -> std::same_as<void>;
      { molecule.cleanupAtropisomers() } -> std::same_as<void>;
    };

//! Whether the handles of \c Mol have every member, and the handles of a
//! const \c Mol no mutators. Each MolAccess.h asserts it.
template <class Mol>
constexpr bool handlesComplete =
    V1ModelMolHandleApi<Mol> && V1ModelMolHandleApi<const Mol> &&
    V1ModelAtomHandleApi<AtomHandle<Mol>> &&
    V1ModelAtomHandleApi<AtomHandle<const Mol>> && WritableMolHandleApi<Mol> &&
    MolHandleApi<const Mol> &&
    !requires(const MolHandle<const Mol> molecule) {
      molecule.setStereochemDone();
    } && WritableAtomHandleApi<AtomHandle<Mol>> &&
    WritableBondHandleApi<BondHandle<Mol>, AtomHandle<Mol>> &&
    AtomHandleApi<AtomHandle<const Mol>> &&
    BondHandleApi<BondHandle<const Mol>, AtomHandle<const Mol>> &&
    !requires(const AtomHandle<const Mol> atom) { atom.setIsAromatic(true); } &&
    !requires(const BondHandle<const Mol> bond) { bond.setIsAromatic(true); };
}  // namespace RDKit::Shared

namespace RDKit {
namespace QueryOps {
template <class Mol>
bool isMetal(const Shared::AtomHandle<Mol> &atom) {
  return atom.isMetal();
}
}  // namespace QueryOps
namespace Chirality {
template <class Mol>
bool hasNonTetrahedralStereo(const Shared::AtomHandle<Mol> &atom) {
  return atom.hasNonTetrahedralStereo();
}
}  // namespace Chirality
}  // namespace RDKit

#endif
