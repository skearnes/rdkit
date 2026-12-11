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
#include <GraphMol/Chirality.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/Shared/MolHandles.h>
#include <GraphMol/V2/Canon.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/PropToken.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/Rings.h>
#include <GraphMol/V2/new_canon.h>
#include <GraphMol/details.h>
#include <Geometry/point.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit {
namespace v2::detail {
//! A conformer's positions and whether it is 3D. Null positions name none.
struct ConformerView {
  const double *positions = nullptr;
  bool is3D = false;
};

//! The molecule's first conformer, or none if it has no conformers.
inline ConformerView firstConformer(const RDMol &mol) {
  if (!mol.getNumConformers()) {
    return {};
  }
  const auto id = mol.getConformerId(0);
  return {mol.getConformerPositions(static_cast<int32_t>(id)),
          mol.is3DConformer(id)};
}

//! The body of Chirality::pickBondsToWedge: the bonds to wedge, by bond
//! index, with what each wedge marks. It finds rings, and sets the direction
//! of each bond it wedges for an atropisomer, starting the bond at the atom the
//! wedge starts from. V2/WedgeBonds.cpp builds it.
RDKIT_GRAPHMOLV2_EXPORT
std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
pickBondsToWedge(RDMol &mol, ConformerView conf);

//! The body of Atropisomers::wedgeBondsFromAtropisomers: for each atropisomer
//! bond, wedges a neighboring bond where it finds a good one, setting its
//! direction, and adds it to \c wedgeBonds. It finds rings. V2/WedgeBonds.cpp
//! builds it.
RDKIT_GRAPHMOLV2_EXPORT void wedgeBondsFromAtropisomers(
    RDMol &mol, ConformerView conf,
    std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds);

//! The body of collectJRConstraints. V2/JointRing.cpp builds it.
RDKIT_GRAPHMOLV2_EXPORT std::vector<JointRingConstraint> collectJRConstraints(
    const RDMol &mol);
}  // namespace v2::detail

template <>
struct MolAccessor<v2::RDMol> {
  static constexpr bool hasLegacyModes = false;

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

  static atomindex_t atomWithIndex(const v2::RDMol &, unsigned int atomIdx) {
    return atomIdx;
  }

  static std::uint32_t bondWithIndex(const v2::RDMol &,
                                     unsigned int bondIdx) {
    return bondIdx;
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

  //! An atom descriptor for no atom, as for an implicit hydrogen.
  static atomindex_t noAtom(const v2::RDMol &) {
    return std::numeric_limits<atomindex_t>::max();
  }

  static RingInfo *ringInfo(v2::RDMol &mol) { return &mol.getRingInfo(); }
  static const RingInfo *ringInfo(const v2::RDMol &mol) {
    return &mol.getRingInfo();
  }

  //! Whether the atom is a bridgehead, as queryIsAtomBridgehead decides, in
  //! \c rings, which must hold the symmetrized SSSR. Defined in
  //! V2/Chirality.cpp, which builds the shared bridgehead finder.
  static bool isAtomBridgehead(const v2::RDMol &mol, const RingInfo &rings,
                               atomindex_t atomIdx);

  // Stereo groups, by index. The atoms and bonds of a group are descriptors.

  static unsigned int numStereoGroups(const v2::RDMol &mol) {
    const auto *groups = mol.getStereoGroups();
    return groups ? groups->getNumGroups() : 0;
  }

  static StereoGroupType stereoGroupType(const v2::RDMol &mol,
                                         unsigned int groupIdx) {
    return mol.getStereoGroups()->getGroupType(groupIdx);
  }

  static unsigned int stereoGroupReadId(const v2::RDMol &mol,
                                        unsigned int groupIdx) {
    return mol.getStereoGroups()->getReadID(groupIdx);
  }

  static unsigned int stereoGroupWriteId(const v2::RDMol &mol,
                                         unsigned int groupIdx) {
    return mol.getStereoGroups()->getWriteID(groupIdx);
  }

  //! Assigns write IDs, as StereoGroups::assignStereoGroupIds does, to groups
  //! of the given types whose write IDs are \c writeIds, in that order: a
  //! duplicate ID or a zero gets the next free one.
  static void assignStereoGroupWriteIds(
      const v2::RDMol &, const std::vector<StereoGroupType> &types,
      std::vector<unsigned int> &writeIds) {
    v2::StereoGroups groups;
    for (unsigned int i = 0; i < types.size(); ++i) {
      groups.addGroup(types[i], {}, {});
      groups.setWriteID(i, writeIds[i]);
    }
    groups.assignStereoGroupIds();
    for (unsigned int i = 0; i < types.size(); ++i) {
      writeIds[i] = groups.getWriteID(i);
    }
  }

  static std::span<const std::uint32_t> stereoGroupAtoms(
      const v2::RDMol &mol, unsigned int groupIdx) {
    auto [begin, end] = mol.getStereoGroups()->getAtoms(groupIdx);
    return {begin, end};
  }

  static std::span<const std::uint32_t> stereoGroupBonds(
      const v2::RDMol &mol, unsigned int groupIdx) {
    auto [begin, end] = mol.getStereoGroups()->getBonds(groupIdx);
    return {begin, end};
  }

  //! An empty set of stereo groups for the molecule, which copyStereoGroup
  //! and addStereoGroup fill and setStereoGroups installs.
  static std::unique_ptr<v2::StereoGroups> newStereoGroups(const v2::RDMol &) {
    return std::make_unique<v2::StereoGroups>();
  }

  //! Appends a copy of one of the molecule's stereo groups, IDs included.
  static void copyStereoGroup(const v2::RDMol &mol, unsigned int groupIdx,
                              std::unique_ptr<v2::StereoGroups> &groups) {
    const auto &source = *mol.getStereoGroups();
    auto [atomBegin, atomEnd] = source.getAtoms(groupIdx);
    auto [bondBegin, bondEnd] = source.getBonds(groupIdx);
    groups->addGroup(source.getGroupType(groupIdx),
                     std::vector<std::uint32_t>(atomBegin, atomEnd),
                     std::vector<std::uint32_t>(bondBegin, bondEnd),
                     source.getReadID(groupIdx));
    groups->setWriteID(groups->getNumGroups() - 1, source.getWriteID(groupIdx));
  }

  //! Appends a stereo group with the given read ID and no write ID.
  static void addStereoGroup(std::unique_ptr<v2::StereoGroups> &groups,
                             StereoGroupType type,
                             std::vector<std::uint32_t> &&atoms,
                             std::vector<std::uint32_t> &&bonds,
                             unsigned int readId = 0) {
    groups->addGroup(type, atoms, bonds, readId);
  }

  //! Replaces the molecule's stereo groups.
  static void setStereoGroups(v2::RDMol &mol,
                              std::unique_ptr<v2::StereoGroups> &&groups) {
    mol.setStereoGroups(std::move(groups));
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

  //! Reads the molecule's property into \c value, if it has it.
  template <class T>
  static bool molPropIfPresent(const v2::RDMol &mol, std::string_view key,
                               T &value) {
    return mol.getMolPropIfPresent(v2::PropToken(key), value);
  }

  //! Sets a property of the molecule as a whole.
  template <class T>
  static void setMolProp(v2::RDMol &mol, std::string_view key, const T &value,
                         bool computed) {
    mol.setMolProp(v2::PropToken(key), value, computed);
  }

  static void clearMolProp(v2::RDMol &mol, std::string_view key) {
    mol.clearMolPropIfPresent(v2::PropToken(key));
  }

  //! Updates every atom's cached valences, checking them when \c strict.
  static void updatePropertyCaches(v2::RDMol &mol, bool strict) {
    mol.updatePropertyCache(strict);
  }

  //! Whether any atom's cached valences are missing or stale.
  static bool needsUpdatePropertyCaches(const v2::RDMol &mol) {
    return mol.needsUpdatePropertyCache();
  }

  // Conformers. v2 names one by its positions, null for none.

  static bool hasConformer(const v2::RDMol &, v2::detail::ConformerView conf) {
    return conf.positions != nullptr;
  }

  static bool conformerIs3D(const v2::RDMol &, v2::detail::ConformerView conf) {
    return conf.is3D;
  }

  static RDGeom::Point3D conformerAtomPos(const v2::RDMol &,
                                          v2::detail::ConformerView conf,
                                          atomindex_t atomIdx) {
    const double *pos = conf.positions + std::size_t(3) * atomIdx;
    return {pos[0], pos[1], pos[2]};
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

  // SMILES writing

  using MolStack = std::vector<v2::detail::MolStackElem>;

  //! Whether stereochemistry has been assigned.
  static bool isStereochemDone(const v2::RDMol &mol) {
    return mol.getIsStereochemDone();
  }

  //! Marks stereochemistry as assigned, so that assignStereochemistry skips
  //! the molecule.
  static void setStereochemDone(v2::RDMol &mol) {
    mol.setIsStereochemDone(true);
  }

  static void assignStereochemistry(v2::RDMol &mol, bool cleanIt) {
    v2::MolOps::assignStereochemistry(mol, cleanIt);
  }

  //! The writer's working copy: the whole molecule without its conformers.
  //! RDMol's quick copy, unlike v1's, drops the atoms' and bonds' properties.
  static v2::RDMol quickCopy(const v2::RDMol &mol) {
    v2::RDMol res(mol);
    res.clearConformers();
    return res;
  }

  //! Fills \c fragmentOf with each atom's fragment, numbered in the order of
  //! the fragments' first atoms, and returns the number of fragments.
  static unsigned int fragmentIndices(const v2::RDMol &mol,
                                      std::vector<int> &fragmentOf) {
    fragmentOf.assign(mol.getNumAtoms(), -1);
    int numFragments = 0;
    std::vector<atomindex_t> toVisit;
    for (atomindex_t start = 0; start < mol.getNumAtoms(); ++start) {
      if (fragmentOf[start] >= 0) {
        continue;
      }
      fragmentOf[start] = numFragments;
      toVisit.push_back(start);
      while (!toVisit.empty()) {
        const atomindex_t atomIdx = toVisit.back();
        toVisit.pop_back();
        auto [bondsBegin, bondsEnd] = mol.getAtomBonds(atomIdx);
        for (const auto bondIdx : std::span(bondsBegin, bondsEnd)) {
          const auto nbrIdx = mol.getBond(bondIdx).getOtherAtomIdx(atomIdx);
          if (fragmentOf[nbrIdx] < 0) {
            fragmentOf[nbrIdx] = numFragments;
            toVisit.push_back(nbrIdx);
          }
        }
      }
      ++numFragments;
    }
    return numFragments;
  }

  //! A copy of each fragment, with \c atomMapping holding each fragment's
  //! atom indices in the molecule. The copies have no conformers. As v1's
  //! MolOps::getMolFrags does, a molecule with more than one fragment gives
  //! copies without computed properties, which RDMol::removeAtom clears, or
  //! the mark that stereochemistry is assigned.
  static std::vector<std::unique_ptr<v2::RDMol>> fragmentCopies(
      const v2::RDMol &mol, std::vector<std::vector<int>> &atomMapping) {
    std::vector<int> fragmentOf;
    const unsigned int numFragments = fragmentIndices(mol, fragmentOf);
    atomMapping.assign(numFragments, {});
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      atomMapping[fragmentOf[atomIdx]].push_back(atomIdx);
    }
    std::vector<std::unique_ptr<v2::RDMol>> res;
    res.reserve(numFragments);
    for (unsigned int fragIdx = 0; fragIdx < numFragments; ++fragIdx) {
      // TODO(skearnes/rdkit#98): each copy removes the other fragments'
      // atoms one at a time, which is quadratic in the number of atoms.
      auto &frag = *res.emplace_back(std::make_unique<v2::RDMol>(mol));
      frag.clearConformers();
      if (numFragments == 1) {
        break;
      }
      frag.beginBatchEdit();
      for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
        if (fragmentOf[atomIdx] != static_cast<int>(fragIdx)) {
          frag.removeAtom(atomIdx);
        }
      }
      frag.commitBatchEdit();
      frag.setIsStereochemDone(false);
    }
    return res;
  }

  //! The number of fragments.
  static unsigned int numFragments(const v2::RDMol &mol) {
    std::vector<int> fragmentOf;
    return fragmentIndices(mol, fragmentOf);
  }

  //! Atoms always belong to a molecule in v2.
  static bool atomHasOwningMol(const v2::RDMol &, atomindex_t) { return true; }

  //! Bonds always belong to a molecule in v2.
  static bool bondHasOwningMol(const v2::RDMol &, std::uint32_t) {
    return true;
  }

  static void kekulizeForWriting(v2::RDMol &mol) { v2::MolOps::Kekulize(mol); }

  static void kekulizeFragmentForWriting(
      v2::RDMol &mol, const boost::dynamic_bitset<> &atomsInPlay,
      const boost::dynamic_bitset<> &bondsInPlay) {
    v2::MolOps::details::KekulizeFragment(mol, atomsInPlay, bondsInPlay);
  }

  static void canonicalizeEnhancedStereo(
      v2::RDMol &mol, const std::vector<unsigned int> *atomRanks) {
    v2::Canon::canonicalizeEnhancedStereo(mol, atomRanks);
  }

  // Other entry points

  static int findSSSR(v2::RDMol &mol) { return v2::MolOps::findSSSR(mol); }

  static std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>>
  pickBondsToWedge(v2::RDMol &mol, v2::detail::ConformerView conf) {
    return v2::detail::pickBondsToWedge(mol, conf);
  }

  static void wedgeBondsFromAtropisomers(
      v2::RDMol &mol, v2::detail::ConformerView conf,
      std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>> &wedgeBonds) {
    v2::detail::wedgeBondsFromAtropisomers(mol, conf, wedgeBonds);
  }

  static std::vector<JointRingConstraint> collectJRConstraints(
      const v2::RDMol &mol) {
    return v2::detail::collectJRConstraints(mol);
  }

  static void fastFindRings(v2::RDMol &mol) { v2::MolOps::fastFindRings(mol); }

  static int symmetrizeSSSR(v2::RDMol &mol, VECT_INT_VECT &res,
                            MolOps::SymmetrizeSSSRAlgorithm algorithm,
                            bool recalcSSSR) {
    return v2::MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
  }

  static int symmetrizeSSSR(v2::RDMol &mol) {
    return v2::MolOps::symmetrizeSSSR(mol);
  }

  //! Ranks the atoms canonically.
  static void rankMolAtoms(const v2::RDMol &mol,
                           std::vector<unsigned int> &ranks) {
    v2::Canon::rankMolAtoms(mol, ranks);
  }

  //! Ranks the atoms canonically, with the invariants the options choose.
  static void rankMolAtoms(const v2::RDMol &mol,
                           std::vector<unsigned int> &ranks, bool breakTies,
                           bool includeChirality, bool includeIsotopes,
                           bool includeAtomMaps, bool includeChiralPresence,
                           bool includeStereoGroups, bool useNonStereoRanks) {
    v2::Canon::rankMolAtoms(mol, ranks, breakTies, includeChirality,
                            includeIsotopes, includeAtomMaps,
                            includeChiralPresence, includeStereoGroups,
                            useNonStereoRanks);
  }

  //! Ranks the atoms of a fragment canonically.
  static void rankFragmentAtoms(const v2::RDMol &mol,
                                std::vector<unsigned int> &ranks,
                                const boost::dynamic_bitset<> &atomsInPlay,
                                const boost::dynamic_bitset<> &bondsInPlay) {
    v2::Canon::rankFragmentAtoms(mol, ranks, atomsInPlay, bondsInPlay);
  }

  //! Ranks the atoms of a fragment canonically, with the invariants the
  //! options choose.
  static void rankFragmentAtoms(const v2::RDMol &mol,
                                std::vector<unsigned int> &ranks,
                                const boost::dynamic_bitset<> &atomsInPlay,
                                const boost::dynamic_bitset<> &bondsInPlay,
                                const std::vector<std::string> *atomSymbols,
                                const std::vector<std::string> *bondSymbols,
                                bool breakTies, bool includeChirality,
                                bool includeIsotopes, bool includeAtomMaps,
                                bool includeChiralPresence,
                                bool includeRingStereo) {
    v2::Canon::rankFragmentAtoms(
        mol, ranks, atomsInPlay, bondsInPlay, atomSymbols, bondSymbols,
        breakTies, includeChirality, includeIsotopes, includeAtomMaps,
        includeChiralPresence, includeRingStereo);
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

namespace Shared {
//! v2's molecule, const or not.
template <class Mol>
  requires std::same_as<std::remove_const_t<Mol>, v2::RDMol>
class MolHandle<Mol> {
 public:
  using AtomDescriptor = atomindex_t;
  using BondDescriptor = std::uint32_t;
  //! A conformer's positions, null for none.
  using ConformerRef = v2::detail::ConformerView;
  //! Stereo groups that newStereoGroups starts and setStereoGroups installs.
  using StereoGroups = std::unique_ptr<v2::StereoGroups>;
  //! The canonical traversal's stack.
  using MolStack = std::vector<v2::detail::MolStackElem>;

  static constexpr bool hasLegacyModes = false;

  explicit MolHandle(Mol &mol) : d_mol(&mol) {}

  Mol &mol() const { return *d_mol; }

  // Atoms and bonds.
  unsigned int numAtoms() const { return constMol().getNumAtoms(); }
  unsigned int numBonds() const { return constMol().getNumBonds(); }
  //! The atoms, as handles.
  auto atoms() const {
    return std::views::iota(atomindex_t(0),
                            atomindex_t(constMol().getNumAtoms())) |
           std::views::transform([m = d_mol](atomindex_t atom) {
             return AtomHandle<Mol>(*m, atom);
           });
  }
  //! The bonds, as handles.
  auto bonds() const {
    return std::views::iota(std::uint32_t(0), constMol().getNumBonds()) |
           std::views::transform([m = d_mol](std::uint32_t bond) {
             return BondHandle<Mol>(*m, bond);
           });
  }
  AtomHandle<Mol> atom(unsigned int atomIdx) const { return {mol(), atomIdx}; }
  BondHandle<Mol> bond(unsigned int bondIdx) const { return {mol(), bondIdx}; }
  //! The bond between two atoms, or a handle that tests false.
  BondHandle<Mol> bondBetween(unsigned int atom1, unsigned int atom2) const {
    return {mol(), constMol().getBondIndexBetweenAtoms(atom1, atom2)};
  }

  // Descriptors.
  //! An atom descriptor for no atom, as for an implicit hydrogen.
  static AtomDescriptor noAtom() {
    return std::numeric_limits<atomindex_t>::max();
  }
  //! A bond descriptor that hasBond rejects.
  static BondDescriptor noBond() {
    return std::numeric_limits<std::uint32_t>::max();
  }
  static bool hasBond(std::uint32_t bondIdx) {
    return bondIdx != std::numeric_limits<std::uint32_t>::max();
  }
  //! Atoms always belong to a molecule in v2.
  static bool atomHasOwningMol(atomindex_t) { return true; }
  //! Bonds always belong to a molecule in v2.
  static bool bondHasOwningMol(std::uint32_t) { return true; }

  // Rings.
  //! The ring information, const for a const molecule.
  auto *ringInfo() const { return &mol().getRingInfo(); }
  //! Converts each ring from atom indices to bond indices.
  void convertToBonds(const VECT_INT_VECT &atomRings,
                      VECT_INT_VECT &bondRings) const {
    RingUtils::convertToBonds(atomRings, bondRings, constMol());
  }
  std::vector<JointRingConstraint> collectJRConstraints() const {
    return v2::detail::collectJRConstraints(constMol());
  }
  int findSSSR() const
    requires(!std::is_const_v<Mol>)
  {
    return v2::MolOps::findSSSR(mol());
  }
  void fastFindRings() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::fastFindRings(mol());
  }
  int symmetrizeSSSR(VECT_INT_VECT &res,
                     MolOps::SymmetrizeSSSRAlgorithm algorithm,
                     bool recalcSSSR) const
    requires(!std::is_const_v<Mol>)
  {
    return v2::MolOps::symmetrizeSSSR(mol(), res, algorithm, recalcSSSR);
  }
  int symmetrizeSSSR() const
    requires(!std::is_const_v<Mol>)
  {
    return v2::MolOps::symmetrizeSSSR(mol());
  }

  // Stereo groups, by index. The atoms and bonds of a group are descriptors.
  unsigned int numStereoGroups() const {
    const auto *groups = constMol().getStereoGroups();
    return groups ? groups->getNumGroups() : 0;
  }
  StereoGroupType stereoGroupType(unsigned int groupIdx) const {
    return constMol().getStereoGroups()->getGroupType(groupIdx);
  }
  unsigned int stereoGroupReadId(unsigned int groupIdx) const {
    return constMol().getStereoGroups()->getReadID(groupIdx);
  }
  unsigned int stereoGroupWriteId(unsigned int groupIdx) const {
    return constMol().getStereoGroups()->getWriteID(groupIdx);
  }
  //! Assigns write IDs, as StereoGroups::assignStereoGroupIds does, to groups
  //! of the given types whose write IDs are \c writeIds, in that order: a
  //! duplicate ID or a zero gets the next free one.
  static void assignStereoGroupWriteIds(
      const std::vector<StereoGroupType> &types,
      std::vector<unsigned int> &writeIds) {
    v2::StereoGroups groups;
    for (unsigned int i = 0; i < types.size(); ++i) {
      groups.addGroup(types[i], {}, {});
      groups.setWriteID(i, writeIds[i]);
    }
    groups.assignStereoGroupIds();
    for (unsigned int i = 0; i < types.size(); ++i) {
      writeIds[i] = groups.getWriteID(i);
    }
  }
  std::span<const std::uint32_t> stereoGroupAtoms(unsigned int groupIdx) const {
    auto [begin, end] = constMol().getStereoGroups()->getAtoms(groupIdx);
    return {begin, end};
  }
  std::span<const std::uint32_t> stereoGroupBonds(unsigned int groupIdx) const {
    auto [begin, end] = constMol().getStereoGroups()->getBonds(groupIdx);
    return {begin, end};
  }
  //! An empty set of stereo groups, which copyStereoGroup and addStereoGroup
  //! fill and setStereoGroups installs.
  static StereoGroups newStereoGroups() {
    return std::make_unique<v2::StereoGroups>();
  }
  //! Appends a copy of one of the molecule's stereo groups, IDs included.
  void copyStereoGroup(unsigned int groupIdx, StereoGroups &groups) const {
    const auto &source = *constMol().getStereoGroups();
    auto [atomBegin, atomEnd] = source.getAtoms(groupIdx);
    auto [bondBegin, bondEnd] = source.getBonds(groupIdx);
    groups->addGroup(source.getGroupType(groupIdx),
                     std::vector<std::uint32_t>(atomBegin, atomEnd),
                     std::vector<std::uint32_t>(bondBegin, bondEnd),
                     source.getReadID(groupIdx));
    groups->setWriteID(groups->getNumGroups() - 1, source.getWriteID(groupIdx));
  }
  //! Appends a stereo group with the given read ID and no write ID.
  static void addStereoGroup(StereoGroups &groups, StereoGroupType type,
                             std::vector<std::uint32_t> &&atoms,
                             std::vector<std::uint32_t> &&bonds,
                             unsigned int readId = 0) {
    groups->addGroup(type, atoms, bonds, readId);
  }
  //! Replaces the molecule's stereo groups.
  void setStereoGroups(StereoGroups &&groups) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setStereoGroups(std::move(groups));
  }
  //! Whether stereochemistry has been assigned.
  bool isStereochemDone() const { return constMol().getIsStereochemDone(); }
  //! Marks stereochemistry as assigned, so that assignStereochemistry skips
  //! the molecule.
  void setStereochemDone() const
    requires(!std::is_const_v<Mol>)
  {
    mol().setIsStereochemDone(true);
  }
  void assignStereochemistry(bool cleanIt) const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::assignStereochemistry(mol(), cleanIt);
  }
  void canonicalizeEnhancedStereo(
      const std::vector<unsigned int> *atomRanks) const
    requires(!std::is_const_v<Mol>)
  {
    v2::Canon::canonicalizeEnhancedStereo(mol(), atomRanks);
  }
  void cleanupAtropisomerStereoGroups() const
    requires(!std::is_const_v<Mol>)
  {
    v2::Atropisomers::cleanupAtropisomerStereoGroups(mol());
  }

  // Conformers.
  static bool hasConformer(ConformerRef conf) {
    return conf.positions != nullptr;
  }
  static bool conformerIs3D(ConformerRef conf) { return conf.is3D; }
  static RDGeom::Point3D conformerAtomPos(ConformerRef conf,
                                          atomindex_t atomIdx) {
    const double *pos = conf.positions + std::size_t(3) * atomIdx;
    return {pos[0], pos[1], pos[2]};
  }
  void wedgeBondsFromAtropisomers(
      ConformerRef conf,
      std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>> &wedgeBonds)
      const
    requires(!std::is_const_v<Mol>)
  {
    v2::detail::wedgeBondsFromAtropisomers(mol(), conf, wedgeBonds);
  }
  std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>> pickBondsToWedge(
      ConformerRef conf) const
    requires(!std::is_const_v<Mol>)
  {
    return v2::detail::pickBondsToWedge(mol(), conf);
  }

  // Properties and caches.
  auto &substanceGroups() const { return mol().getSubstanceGroups(); }
  //! Whether the molecule as a whole has the property.
  bool hasProp(std::string_view key) const {
    return constMol().hasProp(v2::PropToken(key));
  }
  //! Reads the molecule's property into \c value, if it has it.
  template <class T>
  bool propIfPresent(std::string_view key, T &value) const {
    return constMol().getMolPropIfPresent(v2::PropToken(key), value);
  }
  template <class T>
  void setProp(std::string_view key, const T &value, bool computed) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setMolProp(v2::PropToken(key), value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearMolPropIfPresent(v2::PropToken(key));
  }
  void clearComputedProps(bool includeRings) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearComputedProps(includeRings);
  }
  //! Removes common_properties::_isotopicHs from every atom.
  void clearIsotopicHs() const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearAtomPropIfPresent(v2::PropToken(common_properties::_isotopicHs));
  }
  void setIsotopicHs(unsigned int atomIdx,
                     const std::vector<unsigned int> &isotopes) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleAtomProp(v2::PropToken(common_properties::_isotopicHs),
                            atomindex_t(atomIdx), isotopes);
  }
  //! Updates every atom's cached valences, checking them when \c strict.
  void updatePropertyCaches(bool strict) const
    requires(!std::is_const_v<Mol>)
  {
    mol().updatePropertyCache(strict);
  }
  //! Whether any atom's cached valences are missing or stale.
  bool needsUpdatePropertyCaches() const {
    return constMol().needsUpdatePropertyCache();
  }

  // Copies and fragments.
  //! A copy of the molecule that can be edited.
  v2::RDMol editableCopy() const { return v2::RDMol(constMol()); }
  //! The SMILES writer's working copy: the whole molecule without its
  //! conformers. RDMol's quick copy, unlike v1's, drops the atoms' and bonds'
  //! properties.
  v2::RDMol quickCopy() const {
    v2::RDMol res(constMol());
    res.clearConformers();
    return res;
  }
  //! A copy of each fragment, with \c atomMapping holding each fragment's
  //! atom indices in the molecule. The copies have no conformers. As v1's
  //! MolOps::getMolFrags does, a molecule with more than one fragment gives
  //! copies without computed properties, which RDMol::removeAtom clears, or
  //! the mark that stereochemistry is assigned.
  std::vector<std::unique_ptr<v2::RDMol>> fragmentCopies(
      std::vector<std::vector<int>> &atomMapping) const {
    const auto &mol = constMol();
    std::vector<int> fragmentOf;
    const unsigned int numFragments = fragmentIndices(fragmentOf);
    atomMapping.assign(numFragments, {});
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      atomMapping[fragmentOf[atomIdx]].push_back(atomIdx);
    }
    std::vector<std::unique_ptr<v2::RDMol>> res;
    res.reserve(numFragments);
    for (unsigned int fragIdx = 0; fragIdx < numFragments; ++fragIdx) {
      // TODO(skearnes/rdkit#98): each copy removes the other fragments'
      // atoms one at a time, which is quadratic in the number of atoms.
      auto &frag = *res.emplace_back(std::make_unique<v2::RDMol>(mol));
      frag.clearConformers();
      if (numFragments == 1) {
        break;
      }
      frag.beginBatchEdit();
      for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
        if (fragmentOf[atomIdx] != static_cast<int>(fragIdx)) {
          frag.removeAtom(atomIdx);
        }
      }
      frag.commitBatchEdit();
      frag.setIsStereochemDone(false);
    }
    return res;
  }
  //! The number of fragments.
  unsigned int numFragments() const {
    std::vector<int> fragmentOf;
    return fragmentIndices(fragmentOf);
  }

  // Canonical ranks.
  void rankMolAtoms(std::vector<unsigned int> &ranks) const {
    v2::Canon::rankMolAtoms(constMol(), ranks);
  }
  //! Ranks the atoms canonically, with the invariants the options choose.
  void rankMolAtoms(std::vector<unsigned int> &ranks, bool breakTies,
                    bool includeChirality, bool includeIsotopes,
                    bool includeAtomMaps, bool includeChiralPresence,
                    bool includeStereoGroups, bool useNonStereoRanks) const {
    v2::Canon::rankMolAtoms(constMol(), ranks, breakTies, includeChirality,
                            includeIsotopes, includeAtomMaps,
                            includeChiralPresence, includeStereoGroups,
                            useNonStereoRanks);
  }
  void rankFragmentAtoms(std::vector<unsigned int> &ranks,
                         const boost::dynamic_bitset<> &atomsInPlay,
                         const boost::dynamic_bitset<> &bondsInPlay) const {
    v2::Canon::rankFragmentAtoms(constMol(), ranks, atomsInPlay, bondsInPlay);
  }
  //! Ranks the atoms of a fragment canonically, with the invariants the
  //! options choose.
  void rankFragmentAtoms(std::vector<unsigned int> &ranks,
                         const boost::dynamic_bitset<> &atomsInPlay,
                         const boost::dynamic_bitset<> &bondsInPlay,
                         const std::vector<std::string> *atomSymbols,
                         const std::vector<std::string> *bondSymbols,
                         bool breakTies, bool includeChirality,
                         bool includeIsotopes, bool includeAtomMaps,
                         bool includeChiralPresence,
                         bool includeRingStereo) const {
    v2::Canon::rankFragmentAtoms(
        constMol(), ranks, atomsInPlay, bondsInPlay, atomSymbols, bondSymbols,
        breakTies, includeChirality, includeIsotopes, includeAtomMaps,
        includeChiralPresence, includeRingStereo);
  }

  // Entry points.
  void kekulizeForWriting() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::Kekulize(mol());
  }
  void kekulizeFragmentForWriting(
      const boost::dynamic_bitset<> &atomsInPlay,
      const boost::dynamic_bitset<> &bondsInPlay) const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::details::KekulizeFragment(mol(), atomsInPlay, bondsInPlay);
  }
  void setConjugation() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::setConjugation(mol());
  }
  void setHybridization() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::setHybridization(mol());
  }

  // Editing.
  //! Removes the atom and its bonds, leaving computed properties for the
  //! caller to clear.
  void removeAtom(atomindex_t atomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    mol().removeAtom(atomIdx, false);
  }
  void sanitizeMol() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::sanitizeMol(mol());
  }
  void sanitizeMol(unsigned int &operationThatFailed,
                   unsigned int sanitizeOps) const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::sanitizeMol(mol(), operationThatFailed, sanitizeOps);
  }
  void Kekulize(bool markAtomsBonds, bool canonical) const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::Kekulize(mol(), markAtomsBonds, canonical);
  }
  bool KekulizeIfPossible(bool markAtomsBonds, bool canonical) const
    requires(!std::is_const_v<Mol>)
  {
    return v2::MolOps::KekulizeIfPossible(mol(), markAtomsBonds, canonical);
  }
  void setAromaticity() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::setAromaticity(mol());
  }
  void cleanupChirality() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::cleanupChirality(mol());
  }
  void cleanupAtropisomers() const
    requires(!std::is_const_v<Mol>)
  {
    v2::MolOps::cleanupAtropisomers(mol());
  }

 private:
  //! The molecule, for members that only read it.
  const v2::RDMol &constMol() const { return *d_mol; }

  //! Fills \c fragmentOf with each atom's fragment, numbered in the order of
  //! the fragments' first atoms, and returns the number of fragments.
  unsigned int fragmentIndices(std::vector<int> &fragmentOf) const {
    const auto &mol = constMol();
    fragmentOf.assign(mol.getNumAtoms(), -1);
    int numFragments = 0;
    std::vector<atomindex_t> toVisit;
    for (atomindex_t start = 0; start < mol.getNumAtoms(); ++start) {
      if (fragmentOf[start] >= 0) {
        continue;
      }
      fragmentOf[start] = numFragments;
      toVisit.push_back(start);
      while (!toVisit.empty()) {
        const atomindex_t atomIdx = toVisit.back();
        toVisit.pop_back();
        auto [begin, end] = mol.getAtomBonds(atomIdx);
        for (auto bondIdx = begin; bondIdx != end; ++bondIdx) {
          const auto nbrIdx = mol.getBond(*bondIdx).getOtherAtomIdx(atomIdx);
          if (fragmentOf[nbrIdx] < 0) {
            fragmentOf[nbrIdx] = numFragments;
            toVisit.push_back(nbrIdx);
          }
        }
      }
      ++numFragments;
    }
    return numFragments;
  }

  Mol *d_mol;
};

//! An atom of v2's molecule, const or not.
template <class Mol>
  requires std::same_as<std::remove_const_t<Mol>, v2::RDMol>
class AtomHandle<Mol>
    : public detail::HandleBase<AtomHandle<Mol>, Mol, AtomDescriptor<Mol>> {
  using Base = detail::HandleBase<AtomHandle<Mol>, Mol, AtomDescriptor<Mol>>;

 public:
  using Base::Base;
  using Base::descriptor;
  using Base::mol;

  unsigned int index() const { return descriptor(); }

  // Element, charge, and mass.
  int atomicNum() const { return atomData().getAtomicNum(); }
  //! The element symbol, or a dummy atom's label.
  std::string symbol() const {
    const int atomicNum = atomData().getAtomicNum();
    std::string res;
    if (atomicNum != 0 ||
        !constMol().getAtomPropIfPresent(
            v2::PropToken(RDKit::common_properties::dummyLabel), descriptor(),
            res)) {
      res = PeriodicTable::getTable()->getElementSymbol(atomicNum);
    }
    return res;
  }
  unsigned int isotope() const { return atomData().getIsotope(); }
  //! The isotope's mass, or the element's atomic weight without an isotope.
  double mass() const { return atomData().getMass(); }
  int formalCharge() const { return atomData().getFormalCharge(); }
  unsigned int numRadicalElectrons() const {
    return atomData().getNumRadicalElectrons();
  }
  int countAtomElec() const {
    return v2::MolOps::countAtomElec(constMol(), descriptor());
  }
  //! Whether the atom is a metal, by the definition of v1's \c M query.
  bool isMetal() const { return v2::QueryOps::isMetal(atomData()); }
  //! Whether the atom is a dummy: atomic number 0 without a query, or a query
  //! that matches any atom.
  bool isDummy() const {
    return v2::QueryOps::isAtomDummy(constMol(), descriptor());
  }
  int mapNum() const { return constMol().getAtomMapNum(descriptor()); }

  // Degree, valence, and hydrogens.
  //! The number of bonds in the graph, without implicit hydrogens.
  unsigned int degree() const {
    return constMol().getAtomDegree(descriptor(),
                                    v2::AtomEnums::NeighborType::EXPLICIT);
  }
  //! The number of bonds, counting implicit hydrogens.
  unsigned int totalDegree() const {
    return constMol().getAtomDegree(descriptor());
  }
  //! The number of hydrogens on the atom that are not in the graph: its
  //! implicit count.
  unsigned int totalNumHs() const {
    return constMol().getAtomNumHs(descriptor(),
                                   v2::AtomEnums::NeighborType::IMPLICIT);
  }
  //! totalNumHs plus the hydrogen atoms bonded to the atom in the graph.
  unsigned int totalNumHsWithNeighbors() const {
    return constMol().getAtomNumHs(descriptor(),
                                   v2::AtomEnums::NeighborType::ALL);
  }
  //! v1's explicit-hydrogen count: the fixed hydrogen count, or 0 when the
  //! count is computed.
  unsigned int numExplicitHs() const {
    const auto &atom = atomData();
    return atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0;
  }
  //! Whether the hydrogen count is fixed rather than computed from the
  //! valence model: v1's noImplicit.
  bool hydrogenCountFixed() const { return atomData().getImplicitHsFixed(); }
  //! Whether the atom carries common_properties::isImplicit.
  bool isImplicitHydrogen() const {
    return constMol().hasAtomProp(
        v2::PropToken(RDKit::common_properties::isImplicit), descriptor());
  }
  unsigned int totalValence() const {
    return constMol().getAtomValence(descriptor());
  }
  //! v1's explicit valence: the explicit valence plus numExplicitHs. Needs
  //! the explicit valence computed.
  unsigned int explicitValence() const {
    return v2::MolOps::details::explicitValenceWithFixedHs(constMol(),
                                                           descriptor());
  }
  //! v1's implicit valence: the computed hydrogen count, or 0 when the
  //! count is fixed. Needs the cached valences.
  unsigned int implicitValence() const {
    const auto &atom = atomData();
    return atom.getImplicitHsFixed() ? 0 : atom.getNumImplicitHs();
  }
  //! Whether the atom's cached valences are missing or stale.
  bool needsUpdatePropertyCache() const {
    return atomData().needsUpdatePropertyCache();
  }

  // Aromaticity and hybridization.
  //! The atom's own aromatic flag, which isAromaticAtom widens to its bonds.
  bool isAromatic() const { return atomData().getIsAromatic(); }
  //! Whether the atom or one of its bonds is aromatic.
  bool isAromaticAtom() const {
    return constMol().isAromaticAtom(descriptor());
  }
  Atom::HybridizationType hybridization() const {
    return static_cast<Atom::HybridizationType>(atomData().getHybridization());
  }

  // Rings.
  //! Whether the atom is a bridgehead, as queryIsAtomBridgehead decides, in
  //! \c rings, which must hold the symmetrized SSSR.
  bool isBridgehead(const RingInfo &rings) const {
    return MolAccessor<v2::RDMol>::isAtomBridgehead(constMol(), rings,
                                                    descriptor());
  }

  // Stereo.
  Atom::ChiralType chiralTag() const {
    return static_cast<Atom::ChiralType>(atomData().getChiralTag());
  }
  //! Whether the atom has square-planar, trigonal-bipyramidal, or octahedral
  //! stereo.
  bool hasNonTetrahedralStereo() const {
    using v2::AtomEnums::ChiralType;
    const auto tag = atomData().getChiralTag();
    return tag == ChiralType::CHI_SQUAREPLANAR ||
           tag == ChiralType::CHI_TRIGONALBIPYRAMIDAL ||
           tag == ChiralType::CHI_OCTAHEDRAL;
  }
  //! The atom's common_properties::_chiralPermutation, or 0 without one.
  unsigned int chiralPermutation() const {
    unsigned int perm = 0;
    constMol().getAtomPropIfPresent(
        v2::common_properties::_chiralPermutationToken, descriptor(), perm);
    return perm;
  }
  //! Reads the atom's permutation as an int, if the atom has one. v2 stores
  //! it unsigned.
  bool signedChiralPermutationIfPresent(int &perm) const {
    unsigned int value = 0;
    if (!constMol().getAtomPropIfPresent(
            v2::common_properties::_chiralPermutationToken, descriptor(),
            value)) {
      return false;
    }
    perm = static_cast<int>(value);
    return true;
  }
  //! The permutation of a non-tetrahedral center's bonds for writing them in
  //! the order of \c probe, as v1's Chirality::getChiralPermutation.
  unsigned int chiralPermutationForOrder(const INT_LIST &probe) const {
    return RDKit::Chirality::detail::chiralPermutationForOrder(
        chiralTag(), chiralPermutation(), bondDescriptors(), probe);
  }
  //! The number of swaps that turn \c probe into the order of the atom's
  //! bonds.
  int perturbationOrder(const INT_LIST &probe) const {
    auto [begin, end] = constMol().getAtomBonds(descriptor());
    const INT_LIST ref(begin, end);
    return static_cast<int>(countSwapsToInterconvert(probe, ref));
  }

  // Queries.
  bool hasQuery() const { return constMol().hasAtomQuery(descriptor()); }
  //! Whether the atom's query requires exactly one hydrogen. v2's SMILES
  //! writer, the caller, rejects query atoms, so this requires an atom
  //! without a query.
  bool hasSingleHQuery() const {
    PRECONDITION(!constMol().hasAtomQuery(descriptor()),
                 "query atoms are not supported");
    return false;
  }
  //! Whether the atom has a complex query, as v2::QueryOps::isComplexQuery
  //! defines it.
  bool isComplexQuery() const {
    return v2::QueryOps::isComplexQuery(constMol().getAtomQuery(descriptor()));
  }

  // Properties.
  bool hasProp(std::string_view key) const {
    return constMol().hasAtomProp(v2::PropToken(key), descriptor());
  }
  //! Reads the atom's property into \c value, if the atom has it.
  template <class T>
  bool propIfPresent(std::string_view key, T &value) const {
    return constMol().getAtomPropIfPresent(v2::PropToken(key), descriptor(),
                                           value);
  }
  //! The atom's property as a string, converting a value of another type.
  std::string propString(const std::string &key) const {
    return constMol().template getAtomProp<std::string>(v2::PropToken(key),
                                                        descriptor());
  }
  //! The names of the atom's properties that are neither private nor
  //! computed.
  STR_VECT propNames() const {
    bool includePrivate = false, includeComputed = false;
    return constMol().getPropList(includePrivate, includeComputed,
                                  v2::RDProperties::Scope::ATOM, descriptor());
  }

  // Mutators.
  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getAtom(descriptor()).setIsAromatic(aromatic);
  }
  void setHybridization(Atom::HybridizationType hybridization) const
    requires(!std::is_const_v<Mol>)
  {
    mol()
        .getAtom(descriptor())
        .setHybridization(
            static_cast<v2::AtomEnums::HybridizationType>(hybridization));
  }
  void setFormalCharge(int charge) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getAtom(descriptor()).setFormalCharge(charge);
  }
  void setNumRadicalElectrons(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getAtom(descriptor()).setNumRadicalElectrons(num);
  }
  //! Sets the atom's map number, clearing it for 0.
  void setMapNum(int mapNum) const
    requires(!std::is_const_v<Mol>)
  {
    if (mapNum) {
      mol().setSingleAtomProp(v2::common_properties::molAtomMapNumberToken,
                              descriptor(), mapNum);
    } else {
      mol().clearSingleAtomProp(v2::common_properties::molAtomMapNumberToken,
                                descriptor());
    }
  }
  void setChiralTag(Atom::ChiralType tag) const
    requires(!std::is_const_v<Mol>)
  {
    mol()
        .getAtom(descriptor())
        .setChiralTag(static_cast<v2::AtomEnums::ChiralType>(tag));
  }
  void invertChirality() const
    requires(!std::is_const_v<Mol>)
  {
    mol().invertAtomChirality(descriptor());
  }
  void setChiralPermutation(unsigned int perm) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleAtomProp(v2::common_properties::_chiralPermutationToken,
                            descriptor(), perm);
  }
  //! Stores a permutation that is not negative.
  void setSignedChiralPermutation(int perm) const
    requires(!std::is_const_v<Mol>)
  {
    PRECONDITION(perm >= 0, "negative chiral permutation");
    setChiralPermutation(static_cast<unsigned int>(perm));
  }
  //! Marks the atom with common_properties::_UnknownStereo.
  void setUnknownStereo() const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleAtomProp(
        v2::PropToken(RDKit::common_properties::_UnknownStereo), descriptor(),
        1);
  }
  template <class T>
  void setProp(std::string_view key, const T &value, bool computed) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleAtomProp(v2::PropToken(key), descriptor(), value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearSingleAtomProp(v2::PropToken(key), descriptor());
  }
  //! Recomputes the explicit valence without checking it, and returns it as
  //! explicitValence does.
  unsigned int calcExplicitValence() const
    requires(!std::is_const_v<Mol>)
  {
    mol().calcAtomExplicitValence(descriptor(), false);
    return v2::MolOps::details::explicitValenceWithFixedHs(mol(), descriptor());
  }
  //! Recomputes the implicit valence without checking it, and returns it.
  unsigned int calcImplicitValence() const
    requires(!std::is_const_v<Mol>)
  {
    return mol().calcAtomImplicitValence(descriptor(), false);
  }
  //! Updates the atom's cached valences without checking them.
  void updatePropertyCache() const
    requires(!std::is_const_v<Mol>)
  {
    mol().updateAtomPropertyCache(descriptor(), false);
  }

  // The graph.
  //! The atom's bonds, as handles.
  auto bonds() const {
    return bondDescriptors() |
           std::views::transform([m = &mol()](std::uint32_t bond) {
             return BondHandle<Mol>(*m, bond);
           });
  }
  //! The atom's neighbors in the graph, as handles.
  auto neighbors() const {
    return neighborDescriptors() |
           std::views::transform(
               [m = &mol()](atomindex_t atom) { return AtomHandle(*m, atom); });
  }
  //! The indices of the atom's bonds.
  std::span<const std::uint32_t> bondDescriptors() const {
    auto [begin, end] = constMol().getAtomBonds(descriptor());
    return {begin, end};
  }
  //! The indices of the atom's neighbors.
  std::span<const std::uint32_t> neighborDescriptors() const {
    auto [begin, end] = constMol().getAtomNeighbors(descriptor());
    return {begin, end};
  }

 private:
  //! The molecule, for members that only read it.
  const v2::RDMol &constMol() const { return mol(); }

  const v2::AtomData &atomData() const {
    return constMol().getAtom(descriptor());
  }

};

//! A bond of v2's molecule, const or not.
template <class Mol>
  requires std::same_as<std::remove_const_t<Mol>, v2::RDMol>
class BondHandle<Mol>
    : public detail::HandleBase<BondHandle<Mol>, Mol, BondDescriptor<Mol>> {
  using Base = detail::HandleBase<BondHandle<Mol>, Mol, BondDescriptor<Mol>>;

 public:
  using Base::Base;
  using Base::descriptor;
  using Base::mol;

  //! False when bondBetween found no bond between its atoms.
  explicit operator bool() const {
    return descriptor() != std::numeric_limits<std::uint32_t>::max();
  }

  unsigned int index() const { return descriptor(); }

  // Atoms.
  AtomHandle<Mol> beginAtom() const {
    return {mol(), bondData().getBeginAtomIdx()};
  }
  AtomHandle<Mol> endAtom() const {
    return {mol(), bondData().getEndAtomIdx()};
  }
  AtomHandle<Mol> otherAtom(AtomHandle<Mol> atom) const {
    return {mol(), bondData().getOtherAtomIdx(atom.descriptor())};
  }
  unsigned int beginAtomIndex() const { return bondData().getBeginAtomIdx(); }
  unsigned int endAtomIndex() const { return bondData().getEndAtomIdx(); }
  unsigned int otherAtomIndex(unsigned int atomIdx) const {
    return bondData().getOtherAtomIdx(atomIdx);
  }
  atomindex_t beginAtomDescriptor() const {
    return bondData().getBeginAtomIdx();
  }
  atomindex_t endAtomDescriptor() const { return bondData().getEndAtomIdx(); }

  // Type, direction, aromaticity, and conjugation.
  Bond::BondType bondType() const {
    return static_cast<Bond::BondType>(bondData().getBondType());
  }
  double bondTypeAsDouble() const {
    return 0.5 * v2::getTwiceBondType(bondData().getBondType());
  }
  //! The bond's contribution to the atom's valence.
  double valenceContrib(AtomHandle<Mol> atom) const {
    return bondData().getValenceContrib(atom.descriptor());
  }
  Bond::BondDir bondDir() const {
    return static_cast<Bond::BondDir>(bondData().getBondDir());
  }
  bool isAromatic() const { return bondData().getIsAromatic(); }
  bool isConjugated() const { return bondData().getIsConjugated(); }

  // Stereo.
  Bond::BondStereo bondStereo() const {
    return static_cast<Bond::BondStereo>(bondData().getStereo());
  }
  //! The indices of the bond's stereo atoms, or none.
  INT_VECT stereoAtoms() const {
    if (!constMol().hasBondStereoAtoms(descriptor())) {
      return {};
    }
    const atomindex_t *atoms = constMol().getBondStereoAtoms(descriptor());
    return {static_cast<int>(atoms[0]), static_cast<int>(atoms[1])};
  }
  //! The slot, 0 or 1, of \c atomIdx among the bond's stereo atoms, or -1.
  int stereoAtomSlot(unsigned int atomIdx) const {
    if (!constMol().hasBondStereoAtoms(descriptor())) {
      return -1;
    }
    const atomindex_t *atoms = constMol().getBondStereoAtoms(descriptor());
    for (int slot = 0; slot < 2; ++slot) {
      if (atoms[slot] == atomIdx) {
        return slot;
      }
    }
    return -1;
  }

  // Queries.
  //! Whether the bond has a query that matches on bond type.
  bool hasBondTypeQuery() const {
    return v2::QueryOps::hasBondTypeQuery(
        constMol().getBondQuery(descriptor()));
  }
  //! Whether the bond has a query that matches on bond order: a BondOrder
  //! query or a complex bond type query.
  bool isBondOrderQuery() const {
    const auto q = constMol().getBondQuery(descriptor());
    return q && (q->getTypeLabel() == "BondOrder" ||
                 v2::QueryOps::hasComplexBondTypeQuery(q));
  }
  //! Whether the bond has a complex query, as v2::QueryOps::isComplexQuery
  //! defines it.
  bool isComplexQuery() const {
    return v2::QueryOps::isComplexQuery(constMol().getBondQuery(descriptor()));
  }

  // Properties.
  bool hasProp(std::string_view key) const {
    return constMol().hasBondProp(v2::PropToken(key), descriptor());
  }
  //! Reads the bond's property into \c value, if the bond has it.
  template <class T>
  bool propIfPresent(std::string_view key, T &value) const {
    return constMol().getBondPropIfPresent(v2::PropToken(key), descriptor(),
                                           value);
  }

  // Mutators.
  void setBondType(Bond::BondType type) const
    requires(!std::is_const_v<Mol>)
  {
    mol()
        .getBond(descriptor())
        .setBondType(static_cast<v2::BondEnums::BondType>(type));
  }
  void setBondDir(Bond::BondDir dir) const
    requires(!std::is_const_v<Mol>)
  {
    mol()
        .getBond(descriptor())
        .setBondDir(static_cast<v2::BondEnums::BondDir>(dir));
  }
  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setIsAromatic(aromatic);
  }
  void setIsConjugated(bool conjugated) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setIsConjugated(conjugated);
  }
  void setBondStereo(Bond::BondStereo stereo) const
    requires(!std::is_const_v<Mol>)
  {
    mol()
        .getBond(descriptor())
        .setStereo(static_cast<v2::BondEnums::BondStereo>(stereo));
  }
  void setStereoAtom(int slot, unsigned int atomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    const atomindex_t *atoms = mol().getBondStereoAtoms(descriptor());
    atomindex_t updated[2] = {atoms[0], atoms[1]};
    updated[slot] = atomIdx;
    mol().setBondStereoAtoms(descriptor(), updated[0], updated[1]);
  }
  void setStereoAtoms(unsigned int beginAtomIdx, unsigned int endAtomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setBondStereoAtoms(descriptor(), beginAtomIdx, endAtomIdx);
  }
  void clearStereoAtoms() const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearBondStereoAtoms(descriptor());
  }
  void setBeginAtom(AtomHandle<Mol> atom) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setBeginAtomIdx(atom.descriptor());
  }
  void setEndAtom(AtomHandle<Mol> atom) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setEndAtomIdx(atom.descriptor());
  }
  template <class T>
  void setProp(std::string_view key, const T &value, bool computed) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleBondProp(v2::PropToken(key), descriptor(), value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearSingleBondProp(v2::PropToken(key), descriptor());
  }

 private:
  //! The molecule, for members that only read it.
  const v2::RDMol &constMol() const { return mol(); }

  const v2::BondData &bondData() const {
    return constMol().getBond(descriptor());
  }
};

static_assert(handlesComplete<v2::RDMol>);
static_assert(EditableMolHandleApi<v2::RDMol>);
}  // namespace Shared

}  // namespace RDKit
#endif
