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
#include <GraphMol/V2/PropToken.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/Rings.h>
#include <GraphMol/details.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <cstdint>
#include <limits>
#include <ranges>
#include <span>
#include <string_view>
#include <vector>

namespace RDKit {
namespace v2::detail {
// MolAccessor converts between v1's enums and v2's by value, so each
// enumerator has the same value in both.
template <auto V1, auto V2>
inline constexpr bool sameEnumValue =
    static_cast<int>(V1) == static_cast<int>(V2);
static_assert(sameEnumValue<Atom::HybridizationType::UNSPECIFIED,
                            AtomEnums::HybridizationType::UNSPECIFIED> &&
              sameEnumValue<Atom::HybridizationType::S,
                            AtomEnums::HybridizationType::S> &&
              sameEnumValue<Atom::HybridizationType::SP,
                            AtomEnums::HybridizationType::SP> &&
              sameEnumValue<Atom::HybridizationType::SP2,
                            AtomEnums::HybridizationType::SP2> &&
              sameEnumValue<Atom::HybridizationType::SP3,
                            AtomEnums::HybridizationType::SP3> &&
              sameEnumValue<Atom::HybridizationType::SP2D,
                            AtomEnums::HybridizationType::SP2D> &&
              sameEnumValue<Atom::HybridizationType::SP3D,
                            AtomEnums::HybridizationType::SP3D> &&
              sameEnumValue<Atom::HybridizationType::SP3D2,
                            AtomEnums::HybridizationType::SP3D2> &&
              sameEnumValue<Atom::HybridizationType::OTHER,
                            AtomEnums::HybridizationType::OTHER>);
static_assert(sameEnumValue<Atom::ChiralType::CHI_UNSPECIFIED,
                            AtomEnums::ChiralType::CHI_UNSPECIFIED> &&
              sameEnumValue<Atom::ChiralType::CHI_TETRAHEDRAL_CW,
                            AtomEnums::ChiralType::CHI_TETRAHEDRAL_CW> &&
              sameEnumValue<Atom::ChiralType::CHI_TETRAHEDRAL_CCW,
                            AtomEnums::ChiralType::CHI_TETRAHEDRAL_CCW> &&
              sameEnumValue<Atom::ChiralType::CHI_OTHER,
                            AtomEnums::ChiralType::CHI_OTHER> &&
              sameEnumValue<Atom::ChiralType::CHI_TETRAHEDRAL,
                            AtomEnums::ChiralType::CHI_TETRAHEDRAL> &&
              sameEnumValue<Atom::ChiralType::CHI_ALLENE,
                            AtomEnums::ChiralType::CHI_ALLENE> &&
              sameEnumValue<Atom::ChiralType::CHI_SQUAREPLANAR,
                            AtomEnums::ChiralType::CHI_SQUAREPLANAR> &&
              sameEnumValue<Atom::ChiralType::CHI_TRIGONALBIPYRAMIDAL,
                            AtomEnums::ChiralType::CHI_TRIGONALBIPYRAMIDAL> &&
              sameEnumValue<Atom::ChiralType::CHI_OCTAHEDRAL,
                            AtomEnums::ChiralType::CHI_OCTAHEDRAL>);
static_assert(
    sameEnumValue<Bond::BondType::UNSPECIFIED,
                  BondEnums::BondType::UNSPECIFIED> &&
    sameEnumValue<Bond::BondType::SINGLE, BondEnums::BondType::SINGLE> &&
    sameEnumValue<Bond::BondType::DOUBLE, BondEnums::BondType::DOUBLE> &&
    sameEnumValue<Bond::BondType::TRIPLE, BondEnums::BondType::TRIPLE> &&
    sameEnumValue<Bond::BondType::QUADRUPLE, BondEnums::BondType::QUADRUPLE> &&
    sameEnumValue<Bond::BondType::QUINTUPLE, BondEnums::BondType::QUINTUPLE> &&
    sameEnumValue<Bond::BondType::HEXTUPLE, BondEnums::BondType::HEXTUPLE> &&
    sameEnumValue<Bond::BondType::ONEANDAHALF,
                  BondEnums::BondType::ONEANDAHALF> &&
    sameEnumValue<Bond::BondType::TWOANDAHALF,
                  BondEnums::BondType::TWOANDAHALF> &&
    sameEnumValue<Bond::BondType::THREEANDAHALF,
                  BondEnums::BondType::THREEANDAHALF> &&
    sameEnumValue<Bond::BondType::FOURANDAHALF,
                  BondEnums::BondType::FOURANDAHALF> &&
    sameEnumValue<Bond::BondType::FIVEANDAHALF,
                  BondEnums::BondType::FIVEANDAHALF> &&
    sameEnumValue<Bond::BondType::AROMATIC, BondEnums::BondType::AROMATIC> &&
    sameEnumValue<Bond::BondType::IONIC, BondEnums::BondType::IONIC> &&
    sameEnumValue<Bond::BondType::HYDROGEN, BondEnums::BondType::HYDROGEN> &&
    sameEnumValue<Bond::BondType::THREECENTER,
                  BondEnums::BondType::THREECENTER> &&
    sameEnumValue<Bond::BondType::DATIVEONE, BondEnums::BondType::DATIVEONE> &&
    sameEnumValue<Bond::BondType::DATIVE, BondEnums::BondType::DATIVE> &&
    sameEnumValue<Bond::BondType::DATIVEL, BondEnums::BondType::DATIVEL> &&
    sameEnumValue<Bond::BondType::DATIVER, BondEnums::BondType::DATIVER> &&
    sameEnumValue<Bond::BondType::OTHER, BondEnums::BondType::OTHER> &&
    sameEnumValue<Bond::BondType::ZERO, BondEnums::BondType::ZERO>);
static_assert(
    sameEnumValue<Bond::BondDir::NONE, BondEnums::BondDir::NONE> &&
    sameEnumValue<Bond::BondDir::BEGINWEDGE, BondEnums::BondDir::BEGINWEDGE> &&
    sameEnumValue<Bond::BondDir::BEGINDASH, BondEnums::BondDir::BEGINDASH> &&
    sameEnumValue<Bond::BondDir::ENDDOWNRIGHT,
                  BondEnums::BondDir::ENDDOWNRIGHT> &&
    sameEnumValue<Bond::BondDir::ENDUPRIGHT, BondEnums::BondDir::ENDUPRIGHT> &&
    sameEnumValue<Bond::BondDir::EITHERDOUBLE,
                  BondEnums::BondDir::EITHERDOUBLE> &&
    sameEnumValue<Bond::BondDir::UNKNOWN, BondEnums::BondDir::UNKNOWN>);
static_assert(
    sameEnumValue<Bond::BondStereo::STEREONONE,
                  BondEnums::BondStereo::STEREONONE> &&
    sameEnumValue<Bond::BondStereo::STEREOANY,
                  BondEnums::BondStereo::STEREOANY> &&
    sameEnumValue<Bond::BondStereo::STEREOZ, BondEnums::BondStereo::STEREOZ> &&
    sameEnumValue<Bond::BondStereo::STEREOE, BondEnums::BondStereo::STEREOE> &&
    sameEnumValue<Bond::BondStereo::STEREOCIS,
                  BondEnums::BondStereo::STEREOCIS> &&
    sameEnumValue<Bond::BondStereo::STEREOTRANS,
                  BondEnums::BondStereo::STEREOTRANS> &&
    sameEnumValue<Bond::BondStereo::STEREOATROPCW,
                  BondEnums::BondStereo::STEREOATROPCW> &&
    sameEnumValue<Bond::BondStereo::STEREOATROPCCW,
                  BondEnums::BondStereo::STEREOATROPCCW>);
}  // namespace v2::detail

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

  static unsigned int numBonds(const v2::RDMol &mol) {
    return mol.getNumBonds();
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

  static unsigned int beginAtomIndex(const v2::RDMol &mol,
                                     std::uint32_t bondIdx) {
    return mol.getBond(bondIdx).getBeginAtomIdx();
  }

  static unsigned int bondIndex(const v2::RDMol &, std::uint32_t bondIdx) {
    return bondIdx;
  }

  static atomindex_t atomWithIndex(const v2::RDMol &, unsigned int atomIdx) {
    return atomIdx;
  }

  static std::uint32_t bondWithIndex(const v2::RDMol &,
                                     unsigned int bondIdx) {
    return bondIdx;
  }

  static std::span<const std::uint32_t> atomNeighbors(const v2::RDMol &mol,
                                                      atomindex_t atomIdx) {
    auto [begin, end] = mol.getAtomNeighbors(atomIdx);
    return {begin, end};
  }

  static atomindex_t otherAtom(const v2::RDMol &mol, std::uint32_t bondIdx,
                               atomindex_t atomIdx) {
    return mol.getBond(bondIdx).getOtherAtomIdx(atomIdx);
  }

  //! The bond between two atoms, or a descriptor that hasBond rejects.
  static std::uint32_t bondBetween(const v2::RDMol &mol, unsigned int atom1,
                                   unsigned int atom2) {
    return mol.getBondIndexBetweenAtoms(atom1, atom2);
  }
  static bool hasBond(std::uint32_t bondIdx) {
    return bondIdx != std::numeric_limits<std::uint32_t>::max();
  }

  //! A bond descriptor that hasBond rejects.
  static std::uint32_t noBond(const v2::RDMol &) {
    return std::numeric_limits<std::uint32_t>::max();
  }

  static RingInfo *ringInfo(v2::RDMol &mol) { return &mol.getRingInfo(); }
  static const RingInfo *ringInfo(const v2::RDMol &mol) {
    return &mol.getRingInfo();
  }

  //! The number of bonds in the graph, without implicit hydrogens.
  static unsigned int degree(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtomDegree(atomIdx, v2::AtomEnums::NeighborType::EXPLICIT);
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

  static Atom::HybridizationType hybridization(const v2::RDMol &mol,
                                               atomindex_t atomIdx) {
    return static_cast<Atom::HybridizationType>(
        mol.getAtom(atomIdx).getHybridization());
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

  //! v1's explicit valence: the explicit valence plus numExplicitHs. Needs
  //! the explicit valence computed.
  static unsigned int explicitValence(const v2::RDMol &mol,
                                      atomindex_t atomIdx) {
    return v2::MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
  }

  //! Recomputes the explicit valence without checking it, and returns it as
  //! explicitValence does.
  static unsigned int calcExplicitValence(v2::RDMol &mol,
                                          atomindex_t atomIdx) {
    mol.calcAtomExplicitValence(atomIdx, false);
    return v2::MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
  }

  //! Recomputes the implicit valence without checking it, and returns it.
  static unsigned int calcImplicitValence(v2::RDMol &mol,
                                          atomindex_t atomIdx) {
    return mol.calcAtomImplicitValence(atomIdx, false);
  }

  //! v1's explicit-hydrogen count: the fixed hydrogen count, or 0 when the
  //! count is computed.
  static unsigned int numExplicitHs(const v2::RDMol &mol,
                                    atomindex_t atomIdx) {
    const auto &atom = mol.getAtom(atomIdx);
    return atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0;
  }

  //! Whether the hydrogen count is fixed rather than computed from the
  //! valence model: v1's noImplicit.
  static bool hydrogenCountFixed(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getImplicitHsFixed();
  }

  static void setFormalCharge(v2::RDMol &mol, atomindex_t atomIdx,
                              int charge) {
    mol.getAtom(atomIdx).setFormalCharge(charge);
  }

  static void setNumRadicalElectrons(v2::RDMol &mol, atomindex_t atomIdx,
                                     unsigned int num) {
    mol.getAtom(atomIdx).setNumRadicalElectrons(num);
  }

  static int countAtomElec(const v2::RDMol &mol, atomindex_t atomIdx) {
    return v2::MolOps::countAtomElec(mol, atomIdx);
  }

  static unsigned int isotope(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getIsotope();
  }

  static int atomMapNum(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtomMapNum(atomIdx);
  }

  static bool hasQuery(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.hasAtomQuery(atomIdx);
  }

  //! Whether the atom or one of its bonds is aromatic.
  static bool isAromaticAtom(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.isAromaticAtom(atomIdx);
  }

  //! The atom's own aromatic flag, which isAromaticAtom widens to its bonds.
  static bool atomIsAromatic(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtom(atomIdx).getIsAromatic();
  }

  static void setAtomIsAromatic(v2::RDMol &mol, atomindex_t atomIdx,
                                bool aromatic) {
    mol.getAtom(atomIdx).setIsAromatic(aromatic);
  }

  //! Whether the atom is a metal, by the definition of v1's \c M query.
  static bool isMetal(const v2::RDMol &mol, atomindex_t atomIdx) {
    return v2::QueryOps::isMetal(mol.getAtom(atomIdx));
  }

  //! Whether the atom is a dummy: atomic number 0 without a query, or a query
  //! that matches any atom.
  static bool isAtomDummy(const v2::RDMol &mol, atomindex_t atomIdx) {
    return v2::QueryOps::isAtomDummy(mol, atomIdx);
  }

  //! The number of hydrogens on the atom that are not in the graph: its
  //! implicit count.
  static unsigned int totalNumHs(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.getAtomNumHs(atomIdx, v2::AtomEnums::NeighborType::IMPLICIT);
  }

  //! Whether the atom carries common_properties::isImplicit.
  static bool isImplicitHydrogen(const v2::RDMol &mol, atomindex_t atomIdx) {
    return mol.hasAtomProp(v2::PropToken(common_properties::isImplicit),
                           atomIdx);
  }

  //! Whether the atom has square-planar, trigonal-bipyramidal, or octahedral
  //! stereo.
  static bool hasNonTetrahedralStereo(const v2::RDMol &mol,
                                      atomindex_t atomIdx) {
    using v2::AtomEnums::ChiralType;
    const auto tag = mol.getAtom(atomIdx).getChiralTag();
    return tag == ChiralType::CHI_SQUAREPLANAR ||
           tag == ChiralType::CHI_TRIGONALBIPYRAMIDAL ||
           tag == ChiralType::CHI_OCTAHEDRAL;
  }

  //! The number of swaps that turn \c probe into the order of the atom's
  //! bonds.
  static int perturbationOrder(const v2::RDMol &mol, atomindex_t atomIdx,
                               const INT_LIST &probe) {
    auto [begin, end] = mol.getAtomBonds(atomIdx);
    const INT_LIST ref(begin, end);
    return static_cast<int>(countSwapsToInterconvert(probe, ref));
  }

  static void invertChirality(v2::RDMol &mol, atomindex_t atomIdx) {
    mol.invertAtomChirality(atomIdx);
  }

  //! Marks the atom with common_properties::_UnknownStereo.
  static void setUnknownStereo(v2::RDMol &mol, atomindex_t atomIdx) {
    mol.setSingleAtomProp(v2::PropToken(common_properties::_UnknownStereo),
                          atomIdx, 1);
  }

  //! Updates the atom's cached valences without checking them.
  static void updatePropertyCache(v2::RDMol &mol, atomindex_t atomIdx) {
    mol.updateAtomPropertyCache(atomIdx, false);
  }

  // Bond fields

  static Bond::BondType bondType(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return static_cast<Bond::BondType>(mol.getBond(bondIdx).getBondType());
  }

  static void setBondType(v2::RDMol &mol, std::uint32_t bondIdx,
                          Bond::BondType type) {
    mol.getBond(bondIdx).setBondType(
        static_cast<v2::BondEnums::BondType>(type));
  }

  static void setBeginAtom(v2::RDMol &mol, std::uint32_t bondIdx,
                           atomindex_t atomIdx) {
    mol.getBond(bondIdx).setBeginAtomIdx(atomIdx);
  }

  static void setEndAtom(v2::RDMol &mol, std::uint32_t bondIdx,
                         atomindex_t atomIdx) {
    mol.getBond(bondIdx).setEndAtomIdx(atomIdx);
  }

  static bool bondIsAromatic(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return mol.getBond(bondIdx).getIsAromatic();
  }

  static void setBondIsAromatic(v2::RDMol &mol, std::uint32_t bondIdx,
                                bool aromatic) {
    mol.getBond(bondIdx).setIsAromatic(aromatic);
  }

  //! Whether the bond has a query that matches on bond type.
  static bool hasBondTypeQuery(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return v2::QueryOps::hasBondTypeQuery(mol.getBondQuery(bondIdx));
  }

  //! Whether the bond has a query that matches on bond order: a BondOrder
  //! query or a complex bond type query.
  static bool isBondOrderQuery(const v2::RDMol &mol, std::uint32_t bondIdx) {
    const auto q = mol.getBondQuery(bondIdx);
    return q && (q->getTypeLabel() == "BondOrder" ||
                 v2::QueryOps::hasComplexBondTypeQuery(q));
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

  static Bond::BondDir bondDir(const v2::RDMol &mol, std::uint32_t bondIdx) {
    return static_cast<Bond::BondDir>(mol.getBond(bondIdx).getBondDir());
  }

  static void setBondDir(v2::RDMol &mol, std::uint32_t bondIdx,
                         Bond::BondDir dir) {
    mol.getBond(bondIdx).setBondDir(static_cast<v2::BondEnums::BondDir>(dir));
  }

  static Bond::BondStereo bondStereo(const v2::RDMol &mol,
                                     std::uint32_t bondIdx) {
    return static_cast<Bond::BondStereo>(mol.getBond(bondIdx).getStereo());
  }

  static void setBondStereo(v2::RDMol &mol, std::uint32_t bondIdx,
                            Bond::BondStereo stereo) {
    mol.getBond(bondIdx).setStereo(
        static_cast<v2::BondEnums::BondStereo>(stereo));
  }

  //! The slot, 0 or 1, of \c atomIdx among the bond's stereo atoms, or -1.
  static int stereoAtomSlot(const v2::RDMol &mol, std::uint32_t bondIdx,
                            unsigned int atomIdx) {
    if (!mol.hasBondStereoAtoms(bondIdx)) {
      return -1;
    }
    const atomindex_t *stereoAtoms = mol.getBondStereoAtoms(bondIdx);
    for (int slot = 0; slot < 2; ++slot) {
      if (stereoAtoms[slot] == atomIdx) {
        return slot;
      }
    }
    return -1;
  }

  static void setStereoAtom(v2::RDMol &mol, std::uint32_t bondIdx, int slot,
                            unsigned int atomIdx) {
    const atomindex_t *stereoAtoms = mol.getBondStereoAtoms(bondIdx);
    atomindex_t updated[2] = {stereoAtoms[0], stereoAtoms[1]};
    updated[slot] = atomIdx;
    mol.setBondStereoAtoms(bondIdx, updated[0], updated[1]);
  }

  static void clearStereoAtoms(v2::RDMol &mol, std::uint32_t bondIdx) {
    mol.clearBondStereoAtoms(bondIdx);
  }

  // The molecule

  static auto &substanceGroups(v2::RDMol &mol) {
    return mol.getSubstanceGroups();
  }
  static auto &substanceGroups(const v2::RDMol &mol) {
    return mol.getSubstanceGroups();
  }

  //! Removes common_properties::_isotopicHs from every atom.
  static void clearIsotopicHs(v2::RDMol &mol) {
    mol.clearAtomPropIfPresent(v2::PropToken(common_properties::_isotopicHs));
  }

  static void setIsotopicHs(v2::RDMol &mol, unsigned int atomIdx,
                            const std::vector<unsigned int> &isotopes) {
    mol.setSingleAtomProp(v2::PropToken(common_properties::_isotopicHs),
                          atomindex_t(atomIdx), isotopes);
  }

  static void clearComputedProps(v2::RDMol &mol, bool includeRings) {
    mol.clearComputedProps(includeRings);
  }

  //! Whether the molecule as a whole has the property.
  static bool hasMolProp(const v2::RDMol &mol, std::string_view key) {
    return mol.hasProp(v2::PropToken(key));
  }

  //! Sets a property of the molecule as a whole.
  template <class T>
  static void setMolProp(v2::RDMol &mol, std::string_view key, const T &value,
                         bool computed) {
    mol.setMolProp(v2::PropToken(key), value, computed);
  }

  //! Updates every atom's cached valences, checking them when \c strict.
  static void updatePropertyCaches(v2::RDMol &mol, bool strict) {
    mol.updatePropertyCache(strict);
  }

  //! A copy of the molecule that can be edited.
  static v2::RDMol editableCopy(const v2::RDMol &mol) {
    return v2::RDMol(mol);
  }

  //! Removes the atom and its bonds, leaving computed properties for the
  //! caller to clear.
  static void removeAtom(v2::RDMol &mol, atomindex_t atomIdx) {
    mol.removeAtom(atomIdx, false);
  }


  // Other entry points

  static int findSSSR(v2::RDMol &mol) { return v2::MolOps::findSSSR(mol); }

  static int symmetrizeSSSR(v2::RDMol &mol, VECT_INT_VECT &res,
                            MolOps::SymmetrizeSSSRAlgorithm algorithm,
                            bool recalcSSSR) {
    return v2::MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
  }

  static int symmetrizeSSSR(v2::RDMol &mol) {
    return v2::MolOps::symmetrizeSSSR(mol);
  }

  //! Converts each ring from atom indices to bond indices.
  static void convertToBonds(const v2::RDMol &mol,
                             const VECT_INT_VECT &atomRings,
                             VECT_INT_VECT &bondRings) {
    RingUtils::convertToBonds(atomRings, bondRings, mol);
  }

  static void setConjugation(v2::RDMol &mol) {
    v2::MolOps::setConjugation(mol);
  }

  static void setHybridization(v2::RDMol &mol) {
    v2::MolOps::setHybridization(mol);
  }

  static void cleanupAtropisomerStereoGroups(v2::RDMol &mol) {
    v2::Atropisomers::cleanupAtropisomerStereoGroups(mol);
  }

  static void sanitizeMol(v2::RDMol &mol) { v2::MolOps::sanitizeMol(mol); }

  static void sanitizeMol(v2::RDMol &mol, unsigned int &operationThatFailed,
                          unsigned int sanitizeOps) {
    v2::MolOps::sanitizeMol(mol, operationThatFailed, sanitizeOps);
  }

  static void Kekulize(v2::RDMol &mol, bool markAtomsBonds, bool canonical) {
    v2::MolOps::Kekulize(mol, markAtomsBonds, canonical);
  }

  static bool KekulizeIfPossible(v2::RDMol &mol, bool markAtomsBonds,
                                 bool canonical) {
    return v2::MolOps::KekulizeIfPossible(mol, markAtomsBonds, canonical);
  }

  static void setAromaticity(v2::RDMol &mol) {
    v2::MolOps::setAromaticity(mol);
  }

  static void cleanupChirality(v2::RDMol &mol) {
    v2::MolOps::cleanupChirality(mol);
  }

  static void cleanupAtropisomers(v2::RDMol &mol) {
    v2::MolOps::cleanupAtropisomers(mol);
  }
};

}  // namespace RDKit
#endif
