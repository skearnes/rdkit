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
//! The handles of v2::RDMol, through which a V2/ file builds an algorithm
//! body from Shared/. Shared/MolHandles.h describes the members.
//!
//! Include it to use the handles that RDMol::atoms(), bonds(),
//! atomNeighbors(), and atomBonds() return, whose members have v1's names.
#ifndef RD_V2_MOLACCESS_H
#define RD_V2_MOLACCESS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolHandles.h>
#include <GraphMol/V2/Canon.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/Rings.h>
#include <GraphMol/V2/SubstanceGroup.h>
#include <GraphMol/V2/new_canon.h>
#include <GraphMol/details.h>
#include <Geometry/point.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/types.h>
#include <RDGeneral/utils.h>

#include <array>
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
RDKIT_GRAPHMOL_EXPORT
std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
pickBondsToWedge(RDMol &mol, ConformerView conf);

//! The body of Atropisomers::wedgeBondsFromAtropisomers: for each atropisomer
//! bond, wedges a neighboring bond where it finds a good one, setting its
//! direction, and adds it to \c wedgeBonds. It finds rings. V2/WedgeBonds.cpp
//! builds it.
RDKIT_GRAPHMOL_EXPORT void wedgeBondsFromAtropisomers(
    RDMol &mol, ConformerView conf,
    std::map<int, std::unique_ptr<RDKit::Chirality::WedgeInfoBase>>
        &wedgeBonds);

//! The body of collectJRConstraints. JointRing.cpp builds it.
RDKIT_GRAPHMOL_EXPORT std::vector<JointRingConstraint> collectJRConstraints(
    const RDMol &mol);

//! Whether the atom is a bridgehead, as queryIsAtomBridgehead decides, in
//! \c rings, which must hold the symmetrized SSSR. Defined in
//! V2/Chirality.cpp, which builds the shared bridgehead finder.
bool isAtomBridgehead(const RDMol &mol, const RingInfo &rings,
                      atomindex_t atomIdx);

//! A double bond's stereo atoms, none or two, as a range of atom indices that
//! converts to v1's INT_VECT.
class BondStereoAtoms {
 public:
  BondStereoAtoms() = default;
  BondStereoAtoms(atomindex_t first, atomindex_t second)
      : d_atoms{static_cast<int>(first), static_cast<int>(second)}, d_size(2) {}

  const int *begin() const { return d_atoms.data(); }
  const int *end() const { return d_atoms.data() + d_size; }
  std::size_t size() const { return d_size; }
  bool empty() const { return d_size == 0; }
  int operator[](std::size_t i) const {
    PRECONDITION(i < d_size, "bad stereo atom index");
    return d_atoms[i];
  }
  operator INT_VECT() const { return {begin(), end()}; }

 private:
  std::array<int, 2> d_atoms{};
  std::size_t d_size = 0;
};
}  // namespace v2::detail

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
  //! v1's legacy switches, which are always off for v2.
  static constexpr bool useLegacyRingFinding() { return false; }
  static constexpr bool useLegacyStereoPerception() { return false; }

  explicit MolHandle(Mol &mol) : d_mol(&mol) {}

  Mol &mol() const { return *d_mol; }
  //! The molecule, so that a template can pass its handle to a function with
  //! an overload for each molecule type.
  operator Mol &() const { return *d_mol; }

  // Atoms and bonds.
  unsigned int getNumAtoms() const { return constMol().getNumAtoms(); }
  unsigned int getNumBonds() const { return constMol().getNumBonds(); }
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
  AtomHandle<Mol> getAtomWithIdx(unsigned int atomIdx) const {
    return {mol(), atomIdx};
  }
  BondHandle<Mol> getBondWithIdx(unsigned int bondIdx) const {
    return {mol(), bondIdx};
  }
  //! An atom's bonds and neighbors, as handles.
  static auto atomBonds(AtomHandle<Mol> atom) { return atom.bonds(); }
  static auto atomNeighbors(AtomHandle<Mol> atom) { return atom.neighbors(); }
  //! The bond between two atoms, or a handle that tests false.
  BondHandle<Mol> getBondBetweenAtoms(unsigned int atom1,
                                      unsigned int atom2) const {
    return {mol(), constMol().getBondIndexBetweenAtoms(atom1, atom2)};
  }

  // Descriptors.
  //! An atom descriptor for no atom, as for an implicit hydrogen.
  static AtomDescriptor noAtom() {
    return std::numeric_limits<atomindex_t>::max();
  }
  //! A bond descriptor for no bond.
  static BondDescriptor noBond() {
    return std::numeric_limits<std::uint32_t>::max();
  }
  //! Atoms always belong to a molecule in v2.
  static bool atomHasOwningMol(atomindex_t) { return true; }
  //! Bonds always belong to a molecule in v2.
  static bool bondHasOwningMol(std::uint32_t) { return true; }

  // Rings.
  //! The ring information, const for a const molecule.
  auto *getRingInfo() const { return &mol().getRingInfo(); }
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
    return symmetrizeSSSROn(mol());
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
    setStereoGroupsOn(mol(), std::move(groups));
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
  //! v2's Chirality::findPotentialStereo, which reads the molecule's own
  //! rings.
  std::vector<Chirality::StereoInfo> findPotentialStereo(
      bool cleanIt, bool flagPossible) const
    requires(!std::is_const_v<Mol>)
  {
    return v2::Chirality::findPotentialStereo(mol(), cleanIt, flagPossible);
  }
  void cleanupAtropisomerStereoGroups() const
    requires(!std::is_const_v<Mol>)
  {
    v2::Atropisomers::cleanupAtropisomerStereoGroups(mol());
  }

  // Conformers.
  unsigned int getNumConformers() const {
    return constMol().getNumConformers();
  }
  //! The conformer with the ID, or the first for a negative ID. Throws
  //! ConformerException if there is no such conformer.
  ConformerRef getConformer(int confId) const {
    const auto &m = constMol();
    const double *positions = m.getConformerPositions(confId);
    const std::uint32_t id =
        confId < 0 ? m.getConformerId(0) : static_cast<std::uint32_t>(confId);
    return {positions, m.is3DConformer(id)};
  }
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

  // Substance groups.
  auto &getSubstanceGroups() const { return mol().getSubstanceGroups(); }
  //! A substance group of the type for the molecule, which addSubstanceGroup
  //! adds to it.
  v2::SubstanceGroup newSubstanceGroup(const std::string &type) const
    requires(!std::is_const_v<Mol>)
  {
    return v2::SubstanceGroup(&mol(), type);
  }
  void addSubstanceGroup(v2::SubstanceGroup &&sgroup) const
    requires(!std::is_const_v<Mol>)
  {
    v2::addSubstanceGroup(mol(), std::move(sgroup));
  }

  // Properties and caches.
  //! Whether the molecule as a whole has the property.
  bool hasProp(std::string_view key) const { return constMol().hasProp(key); }
  //! Reads the molecule's property into \c value, if it has it.
  template <class T>
  bool getPropIfPresent(std::string_view key, T &value) const {
    return constMol().getMolPropIfPresent(key, value);
  }
  template <class T>
  void setProp(std::string_view key, const T &value,
               bool computed = false) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setMolProp(key, value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearMolPropIfPresent(key);
  }
  void clearComputedProps(bool includeRings = true) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearComputedProps(includeRings);
  }
  //! Removes common_properties::_isotopicHs from every atom.
  void clearIsotopicHs() const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearAtomPropIfPresent(common_properties::_isotopicHs);
  }
  void setIsotopicHs(unsigned int atomIdx,
                     const std::vector<unsigned int> &isotopes) const
    requires(!std::is_const_v<Mol>)
  {
    setIsotopicHsOn(mol(), atomIdx, isotopes);
  }
  //! Updates every atom's cached valences, checking them when \c strict.
  void updatePropertyCache(bool strict = true) const
    requires(!std::is_const_v<Mol>)
  {
    mol().updatePropertyCache(strict);
  }
  //! Whether any atom's cached valences are missing or stale.
  bool needsUpdatePropertyCache() const {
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
    if (numFragments) {
      auto copy = std::make_unique<v2::RDMol>(mol);
      copy->clearConformers();
      splitFragments(std::move(copy), std::move(fragmentOf), 0, numFragments,
                     res);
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
  //! v2's Canon::canonicalizeFragment over the atoms in \c atomsInPlay.
  void canonicalizeFragment(int atomIdx,
                            std::vector<RDKit::Canon::AtomColors> &colors,
                            const std::vector<unsigned int> &ranks,
                            MolStack &molStack,
                            const boost::dynamic_bitset<> *atomsInPlay,
                            const boost::dynamic_bitset<> *bondsInPlay,
                            const std::vector<std::string> *bondSymbols,
                            bool doIsomericSmiles, bool doRandom,
                            bool doChiralInversions) const
    requires(!std::is_const_v<Mol>)
  {
    v2::Canon::canonicalizeFragment(
        mol(), atomIdx, colors, ranks, molStack, atomsInPlay, bondsInPlay,
        bondSymbols, doIsomericSmiles, doRandom, doChiralInversions);
  }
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
    kekulizeFragmentForWritingOn(mol(), atomsInPlay, bondsInPlay);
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
  bool isInBatchEdit() const { return constMol().isInBatchEdit(); }
  //! Starts a batch edit, in which removeAtom marks the atom for removal
  //! by commitBatchEdit.
  void beginBatchEdit() const
    requires(!std::is_const_v<Mol>)
  {
    mol().beginBatchEdit();
  }
  void commitBatchEdit() const
    requires(!std::is_const_v<Mol>)
  {
    mol().commitBatchEdit();
  }
  void rollbackBatchEdit() const
    requires(!std::is_const_v<Mol>)
  {
    mol().rollbackBatchEdit();
  }
  //! Removes the atom and its bonds.
  void removeAtom(atomindex_t atomIdx, bool clearProps) const
    requires(!std::is_const_v<Mol>)
  {
    mol().removeAtom(atomIdx, clearProps);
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

  // The bodies of members the compiler may keep out of line. A static
  // member takes the molecule in a register, where a member would take the
  // handle by address and make each caller store it on the stack.
  static int symmetrizeSSSROn(Mol &mol) {
    return v2::MolOps::symmetrizeSSSR(mol);
  }
  static void setStereoGroupsOn(Mol &mol, StereoGroups &&groups) {
    mol.setStereoGroups(std::move(groups));
  }
  static void setIsotopicHsOn(Mol &mol, unsigned int atomIdx,
                              const std::vector<unsigned int> &isotopes) {
    mol.setSingleAtomProp(common_properties::_isotopicHs, atomindex_t(atomIdx),
                          isotopes);
  }
  static void kekulizeFragmentForWritingOn(
      Mol &mol, const boost::dynamic_bitset<> &atomsInPlay,
      const boost::dynamic_bitset<> &bondsInPlay) {
    v2::MolOps::details::KekulizeFragment(mol, atomsInPlay, bondsInPlay);
  }

  //! Appends to \c res each of the fragments in [first, last), which \c part
  //! holds; \c fragmentOf gives the fragment of each of its atoms.
  /*!
    Halves the range until a part holds one fragment, so each atom is copied
    once per halving rather than once per fragment.
  */
  static void splitFragments(std::unique_ptr<v2::RDMol> part,
                             std::vector<int> fragmentOf, int first, int last,
                             std::vector<std::unique_ptr<v2::RDMol>> &res) {
    if (last - first == 1) {
      res.push_back(std::move(part));
      return;
    }
    const int middle = first + (last - first) / 2;
    auto upper = std::make_unique<v2::RDMol>(*part);
    const auto keep = [&fragmentOf](v2::RDMol &half, auto inHalf) {
      std::vector<int> kept;
      half.beginBatchEdit();
      for (atomindex_t atomIdx = 0; atomIdx < fragmentOf.size(); ++atomIdx) {
        if (inHalf(fragmentOf[atomIdx])) {
          kept.push_back(fragmentOf[atomIdx]);
        } else {
          half.removeAtom(atomIdx);
        }
      }
      half.commitBatchEdit();
      return kept;
    };
    auto lowerFragmentOf =
        keep(*part, [middle](int fragment) { return fragment < middle; });
    auto upperFragmentOf =
        keep(*upper, [middle](int fragment) { return fragment >= middle; });
    splitFragments(std::move(part), std::move(lowerFragmentOf), first, middle,
                   res);
    splitFragments(std::move(upper), std::move(upperFragmentOf), middle, last,
                   res);
  }

  //! Fills \c fragmentOf with each atom's fragment, numbered in the order of
  //! the fragments' first atoms, and returns the number of fragments.
  unsigned int fragmentIndices(std::vector<int> &fragmentOf) const {
    return v2::MolOps::getMolFrags(constMol(), fragmentOf);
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
  //! The handle of no atom, which tests false.
  AtomHandle(std::nullptr_t = nullptr) : Base(MolHandle<Mol>::noAtom()) {}
  using Base::descriptor;
  using Base::mol;

  //! False for no atom, as from noAtom.
  explicit operator bool() const {
    return descriptor() != std::numeric_limits<atomindex_t>::max();
  }

  unsigned int getIdx() const { return descriptor(); }

  // Element, charge, and mass.
  int getAtomicNum() const { return atomData().getAtomicNum(); }
  //! The element symbol, or a dummy atom's label.
  std::string getSymbol() const {
    const int atomicNum = atomData().getAtomicNum();
    std::string res;
    if (atomicNum != 0 ||
        !constMol().getAtomPropIfPresent(RDKit::common_properties::dummyLabel,
                                         descriptor(), res)) {
      res = PeriodicTable::getTable()->getElementSymbol(atomicNum);
    }
    return res;
  }
  unsigned int getIsotope() const { return atomData().getIsotope(); }
  //! The isotope's mass, or the element's atomic weight without an isotope.
  double getMass() const { return atomData().getMass(); }
  int getFormalCharge() const { return atomData().getFormalCharge(); }
  unsigned int getNumRadicalElectrons() const {
    return atomData().getNumRadicalElectrons();
  }
  int countAtomElec() const {
    return v2::MolOps::countAtomElec(constMol(), descriptor());
  }
  //! Whether any of the atom's bonds is conjugated.
  bool atomHasConjugatedBond() const {
    return v2::MolOps::atomHasConjugatedBond(constMol(), descriptor());
  }
  //! Whether the atom is a metal, by the definition of v1's \c M query.
  bool isMetal() const { return v2::QueryOps::isMetal(atomData()); }
  //! Whether the atom is a dummy: atomic number 0 without a query, or a query
  //! that matches any atom.
  bool isAtomDummy() const {
    return v2::QueryOps::isAtomDummy(constMol(), descriptor());
  }
  int getAtomMapNum() const { return constMol().getAtomMapNum(descriptor()); }

  // Degree, valence, and hydrogens.
  //! The number of bonds in the graph, without implicit hydrogens.
  unsigned int getDegree() const {
    return constMol().getAtomDegree(descriptor(),
                                    v2::AtomEnums::NeighborType::EXPLICIT);
  }
  //! The number of bonds, counting implicit hydrogens.
  unsigned int getTotalDegree() const {
    return constMol().getAtomDegree(descriptor(),
                                    v2::AtomEnums::NeighborType::ALL);
  }
  //! The number of hydrogens on the atom that are not in the graph, its
  //! implicit count, plus, with \c includeNeighbors, the hydrogen atoms
  //! bonded to it in the graph.
  unsigned int getTotalNumHs(bool includeNeighbors = false) const {
    return constMol().getAtomNumHs(
        descriptor(), includeNeighbors ? v2::AtomEnums::NeighborType::ALL
                                       : v2::AtomEnums::NeighborType::IMPLICIT);
  }
  //! v1's explicit-hydrogen count: the fixed hydrogen count, or 0 when the
  //! count is computed.
  unsigned int getNumExplicitHs() const {
    const auto &atom = atomData();
    return atom.getImplicitHsFixed() ? atom.getNumImplicitHs() : 0;
  }
  //! The computed hydrogen count, or 0 when the count is fixed.
  unsigned int getNumImplicitHs() const {
    return getNoImplicit() ? 0 : atomData().getNumImplicitHs();
  }
  //! Whether the hydrogen count is fixed rather than computed from the
  //! valence model: v1's noImplicit.
  bool getNoImplicit() const { return atomData().getImplicitHsFixed(); }
  //! Whether the atom carries common_properties::isImplicit.
  bool isImplicitHydrogen() const {
    return constMol().hasAtomProp(RDKit::common_properties::isImplicit,
                                  descriptor());
  }
  unsigned int getTotalValence() const {
    return constMol().getAtomValence(descriptor(),
                                     v2::AtomEnums::NeighborType::ALL);
  }
  //! v1's valences. The explicit valence is v2's plus getNumExplicitHs, and
  //! needs the explicit valence computed. The implicit valence is the
  //! computed hydrogen count, or 0 when the count is fixed, and needs the
  //! cached valences.
  unsigned int getValence(Atom::ValenceType which) const {
    if (which == Atom::ValenceType::EXPLICIT) {
      return constMol().getAtomValence(descriptor(),
                                       v2::AtomEnums::NeighborType::EXPLICIT) +
             getNumExplicitHs();
    }
    const auto &atom = atomData();
    return atom.getImplicitHsFixed() ? 0 : atom.getNumImplicitHs();
  }
  //! Whether the atom's cached valences are missing or stale.
  bool needsUpdatePropertyCache() const {
    return atomData().needsUpdatePropertyCache();
  }

  // Aromaticity and hybridization.
  //! The atom's own aromatic flag, which isAromaticAtom widens to its bonds.
  bool getIsAromatic() const { return atomData().getIsAromatic(); }
  //! Whether the atom or one of its bonds is aromatic.
  bool isAromaticAtom() const {
    return constMol().isAromaticAtom(descriptor());
  }
  Atom::HybridizationType getHybridization() const {
    return atomData().getHybridization();
  }

  // Rings.
  //! Whether the atom is a bridgehead, as queryIsAtomBridgehead decides, in
  //! \c rings, which must hold the symmetrized SSSR.
  bool queryIsAtomBridgehead(const RingInfo &rings) const {
    return v2::detail::isAtomBridgehead(constMol(), rings, descriptor());
  }

  // Stereo.
  Atom::ChiralType getChiralTag() const { return atomData().getChiralTag(); }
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
    constMol().getAtomPropIfPresent(common_properties::_chiralPermutation,
                                    descriptor(), perm);
    return perm;
  }
  //! Reads the atom's permutation as an int, if the atom has one. v2 stores
  //! it unsigned.
  bool signedChiralPermutationIfPresent(int &perm) const {
    unsigned int value = 0;
    if (!constMol().getAtomPropIfPresent(common_properties::_chiralPermutation,
                                         descriptor(), value)) {
      return false;
    }
    perm = static_cast<int>(value);
    return true;
  }
  //! The permutation of a non-tetrahedral center's bonds for writing them in
  //! the order of \c probe, as v1's Chirality::getChiralPermutation.
  unsigned int getChiralPermutation(const INT_LIST &probe) const {
    return RDKit::Chirality::detail::chiralPermutationForOrder(
        getChiralTag(), chiralPermutation(), bondDescriptors(), probe);
  }
  //! The number of swaps that turn \c probe into the order of the atom's
  //! bonds.
  int getPerturbationOrder(const INT_LIST &probe) const {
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
    return constMol().hasAtomProp(key, descriptor());
  }
  //! Reads the atom's property into \c value, if the atom has it.
  template <class T>
  bool getPropIfPresent(std::string_view key, T &value) const {
    return constMol().getAtomPropIfPresent(key, descriptor(), value);
  }
  //! The atom's property as a string, converting a value of another type.
  std::string propString(const std::string &key) const {
    return constMol().template getAtomProp<std::string>(key, descriptor());
  }
  STR_VECT getPropList(bool includePrivate = true,
                       bool includeComputed = true) const {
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
    mol().getAtom(descriptor()).setHybridization(hybridization);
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
  void setAtomMapNum(int mapNum) const
    requires(!std::is_const_v<Mol>)
  {
    if (mapNum) {
      mol().setSingleAtomProp(common_properties::molAtomMapNumber, descriptor(),
                              mapNum);
    } else {
      mol().clearSingleAtomProp(common_properties::molAtomMapNumber,
                                descriptor());
    }
  }
  void setChiralTag(Atom::ChiralType tag) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getAtom(descriptor()).setChiralTag(tag);
  }
  void invertChirality() const
    requires(!std::is_const_v<Mol>)
  {
    mol().invertAtomChirality(descriptor());
  }
  void setChiralPermutation(unsigned int perm) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleAtomProp(common_properties::_chiralPermutation, descriptor(),
                            perm);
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
    mol().setSingleAtomProp(RDKit::common_properties::_UnknownStereo,
                            descriptor(), 1);
  }
  template <class T>
  void setProp(std::string_view key, const T &value,
               bool computed = false) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleAtomProp(key, descriptor(), value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearSingleAtomProp(key, descriptor());
  }
  //! Recomputes the explicit valence, and returns it as
  //! getValence(Atom::ValenceType::EXPLICIT) does.
  unsigned int calcExplicitValence(bool strict) const
    requires(!std::is_const_v<Mol>)
  {
    mol().calcAtomExplicitValence(descriptor(), strict);
    return getValence(Atom::ValenceType::EXPLICIT);
  }
  //! Recomputes the implicit valence, and returns it.
  unsigned int calcImplicitValence(bool strict) const
    requires(!std::is_const_v<Mol>)
  {
    return mol().calcAtomImplicitValence(descriptor(), strict);
  }
  //! Adds to the hydrogens the atom keeps whatever its valence, by fixing its
  //! count.
  void addExplicitHs(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    setNumExplicitHs(atomData().getNumImplicitHs() + num);
  }
  //! Sets the hydrogens the atom keeps whatever its valence, by fixing its
  //! count.
  void setNumExplicitHs(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getAtom(descriptor()).setNumImplicitHs(num);
  }
  //! Makes the atom's hydrogen count computed rather than fixed.
  void clearExplicitHs() const
    requires(!std::is_const_v<Mol>)
  {
    mol().getAtom(descriptor()).setImplicitHsFixed(false);
  }
  //! Updates the atom's cached valences.
  void updatePropertyCache(bool strict) const
    requires(!std::is_const_v<Mol>)
  {
    mol().updateAtomPropertyCache(descriptor(), strict);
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
  //! The handle of no bond, which tests false.
  BondHandle(std::nullptr_t = nullptr) : Base(MolHandle<Mol>::noBond()) {}
  using Base::descriptor;
  using Base::mol;

  //! False when getBondBetweenAtoms found no bond between its atoms.
  explicit operator bool() const {
    return descriptor() != std::numeric_limits<std::uint32_t>::max();
  }

  unsigned int getIdx() const { return descriptor(); }

  // Atoms.
  AtomHandle<Mol> getBeginAtom() const {
    return {mol(), bondData().getBeginAtomIdx()};
  }
  AtomHandle<Mol> getEndAtom() const {
    return {mol(), bondData().getEndAtomIdx()};
  }
  AtomHandle<Mol> getOtherAtom(AtomHandle<Mol> atom) const {
    return {mol(), bondData().getOtherAtomIdx(atom.descriptor())};
  }
  unsigned int getBeginAtomIdx() const { return bondData().getBeginAtomIdx(); }
  unsigned int getEndAtomIdx() const { return bondData().getEndAtomIdx(); }
  unsigned int getOtherAtomIdx(unsigned int atomIdx) const {
    return bondData().getOtherAtomIdx(atomIdx);
  }
  atomindex_t beginAtomDescriptor() const {
    return bondData().getBeginAtomIdx();
  }
  atomindex_t endAtomDescriptor() const { return bondData().getEndAtomIdx(); }

  // Type, direction, aromaticity, and conjugation.
  Bond::BondType getBondType() const { return bondData().getBondType(); }
  double getBondTypeAsDouble() const {
    return 0.5 * v2::getTwiceBondType(bondData().getBondType());
  }
  //! The bond's contribution to the atom's valence.
  double getValenceContrib(AtomHandle<Mol> atom) const {
    return bondData().getValenceContrib(atom.descriptor());
  }
  Bond::BondDir getBondDir() const { return bondData().getBondDir(); }
  bool getIsAromatic() const { return bondData().getIsAromatic(); }
  bool getIsConjugated() const { return bondData().getIsConjugated(); }

  // Stereo.
  Bond::BondStereo getStereo() const { return bondData().getStereo(); }
  //! The indices of the bond's stereo atoms, or none.
  v2::detail::BondStereoAtoms getStereoAtoms() const {
    if (!constMol().hasBondStereoAtoms(descriptor())) {
      return {};
    }
    const atomindex_t *atoms = constMol().getBondStereoAtoms(descriptor());
    return {atoms[0], atoms[1]};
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
    return constMol().hasBondProp(key, descriptor());
  }
  //! Reads the bond's property into \c value, if the bond has it.
  template <class T>
  bool getPropIfPresent(std::string_view key, T &value) const {
    return constMol().getBondPropIfPresent(key, descriptor(), value);
  }

  // Mutators.
  void setBondType(Bond::BondType type) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setBondType(type);
  }
  void setBondDir(Bond::BondDir dir) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setBondDir(dir);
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
  void setStereo(Bond::BondStereo stereo) const
    requires(!std::is_const_v<Mol>)
  {
    mol().getBond(descriptor()).setStereo(stereo);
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
  void setProp(std::string_view key, const T &value,
               bool computed = false) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setSingleBondProp(key, descriptor(), value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearSingleBondProp(key, descriptor());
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
