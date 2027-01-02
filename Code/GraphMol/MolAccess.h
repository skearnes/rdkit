//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file MolAccess.h
//! The handles of ROMol and RWMol, through which a file builds a shared
//! algorithm body. MolHandles.h describes the members.
#ifndef RD_MOLACCESS_H
#define RD_MOLACCESS_H

#include <GraphMol/Atom.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Canon.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Rings.h>
#include <GraphMol/MolHandles.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/SubstanceGroup.h>
#include <GraphMol/new_canon.h>
#include <RDGeneral/types.h>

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

namespace RDKit {
namespace Canon::details {
// Defined in Canon.cpp.
RDKIT_GRAPHMOL_EXPORT bool hasSingleHQuery(const Atom::QUERYATOM_QUERY *q);
}  // namespace Canon::details

namespace Shared {
namespace detail {
//! The bodies of MolHandle members the compiler may keep out of line, shared
//! by ROMol and RWMol. A static member takes the molecule in a register, where
//! a handle member would take the handle by address and make each caller
//! store it on the stack.
struct MolHandleBodies {
  static int symmetrizeSSSR(ROMol &mol) { return MolOps::symmetrizeSSSR(mol); }
  static void setStereoGroups(ROMol &mol, std::vector<StereoGroup> &&groups) {
    mol.setStereoGroups(std::move(groups));
  }
  static void setIsotopicHs(ROMol &mol, unsigned int atomIdx,
                            const std::vector<unsigned int> &isotopes) {
    mol.getAtomWithIdx(atomIdx)->setProp(common_properties::_isotopicHs,
                                         isotopes);
  }
  //! TODO(skearnes/rdkit#92): MolFragmentToSmiles's copy is an ROMol, so
  //! this cast is undefined behavior.
  static void kekulizeFragmentForWriting(
      ROMol &mol, const boost::dynamic_bitset<> &atomsInPlay,
      const boost::dynamic_bitset<> &bondsInPlay) {
    MolOps::details::KekulizeFragment(static_cast<RWMol &>(mol), atomsInPlay,
                                      bondsInPlay);
  }
};

// An unnamed namespace, as around the shared bodies, gives each file that
// calls it its own empty molecule.
namespace {
//! The molecule an atom or bond belongs to, or an empty one when it belongs
//! to none, for the entry points whose bodies then read nothing from it.
template <class T>
const ROMol &owningMolOrEmpty(const T *obj) {
  static const ROMol noMol;
  return obj->hasOwningMol() ? obj->getOwningMol() : noMol;
}
}  // namespace
}  // namespace detail

//! An ROMol or RWMol, const or not.
template <class Mol>
  requires std::derived_from<std::remove_const_t<Mol>, ROMol>
class MolHandle<Mol> {
  //! Whether the molecule's graph can be edited: an RWMol, not const.
  static constexpr bool isEditable =
      !std::is_const_v<Mol> && std::derived_from<Mol, RWMol>;

 public:
  using AtomDescriptor =
      std::conditional_t<std::is_const_v<Mol>, const Atom *, Atom *>;
  using BondDescriptor =
      std::conditional_t<std::is_const_v<Mol>, const Bond *, Bond *>;
  //! A conformer, or null for none.
  using ConformerRef = const Conformer *;
  //! Stereo groups that newStereoGroups starts and setStereoGroups installs.
  using StereoGroups = std::vector<StereoGroup>;

  static constexpr bool hasLegacyModes = true;
  //! The legacy switches.
  static bool useLegacyRingFinding() {
    return MolOps::getUseLegacyRingFinding();
  }
  static bool useLegacyStereoPerception() {
    return Chirality::getUseLegacyStereoPerception();
  }

  explicit MolHandle(Mol &mol) : d_mol(&mol) {}

  Mol &mol() const { return *d_mol; }
  //! The molecule, so that a template can pass its handle to a function with
  //! an overload for each molecule type.
  operator Mol &() const { return *d_mol; }
  //! A handle dereferences to itself, so a template reads the same as code on
  //! an ROMol pointer.
  const MolHandle *operator->() const { return this; }
  const MolHandle &operator*() const { return *this; }

  // Atoms and bonds.
  unsigned int getNumAtoms() const { return constMol().getNumAtoms(); }
  unsigned int getNumBonds() const { return constMol().getNumBonds(); }
  //! The atoms, as handles.
  auto atoms() const {
    return mol().atoms() |
           std::views::transform([m = d_mol](AtomDescriptor atom) {
             return AtomHandle<Mol>(*m, atom);
           });
  }
  //! The bonds, as handles.
  auto bonds() const {
    return mol().bonds() |
           std::views::transform([m = d_mol](BondDescriptor bond) {
             return BondHandle<Mol>(*m, bond);
           });
  }
  AtomHandle<Mol> getAtomWithIdx(unsigned int atomIdx) const {
    return {mol(), mol().getAtomWithIdx(atomIdx)};
  }
  //! The bond with index \c bondIdx, found in linear time.
  BondHandle<Mol> getBondWithIdx(unsigned int bondIdx) const {
    return {mol(), mol().getBondWithIdx(bondIdx)};
  }
  //! An atom's bonds and neighbors, as handles.
  static auto atomBonds(AtomHandle<Mol> atom) { return atom.bonds(); }
  static auto atomNeighbors(AtomHandle<Mol> atom) { return atom.neighbors(); }
  //! The bond between two atoms, or a handle that tests false.
  BondHandle<Mol> getBondBetweenAtoms(unsigned int atom1,
                                      unsigned int atom2) const {
    return {mol(), mol().getBondBetweenAtoms(atom1, atom2)};
  }

  // Descriptors.
  //! An atom descriptor for no atom, as for an implicit hydrogen.
  static AtomDescriptor noAtom() { return nullptr; }
  //! A bond descriptor for no bond.
  static BondDescriptor noBond() { return nullptr; }

  // Rings.
  //! The ring information, writable even through a const ROMol.
  RingInfo *getRingInfo() const { return constMol().getRingInfo(); }
  //! Converts each ring from atom indices to bond indices.
  void convertToBonds(const VECT_INT_VECT &atomRings,
                      VECT_INT_VECT &bondRings) const {
    RingUtils::convertToBonds(atomRings, bondRings, constMol());
  }
  std::vector<JointRingConstraint> collectJRConstraints() const {
    return RDKit::collectJRConstraints(constMol());
  }
  int findSSSR() const { return MolOps::findSSSR(constMol()); }
  void fastFindRings() const { MolOps::fastFindRings(constMol()); }
  int symmetrizeSSSR(VECT_INT_VECT &res,
                     MolOps::SymmetrizeSSSRAlgorithm algorithm,
                     bool recalcSSSR) const
    requires(!std::is_const_v<Mol>)
  {
    return MolOps::symmetrizeSSSR(mol(), res, algorithm, recalcSSSR);
  }
  int symmetrizeSSSR() const
    requires(!std::is_const_v<Mol>)
  {
    return detail::MolHandleBodies::symmetrizeSSSR(mol());
  }

  // Stereo groups, by index. The atoms and bonds of a group are descriptors.
  unsigned int numStereoGroups() const {
    return constMol().getStereoGroups().size();
  }
  //! The molecule's stereo groups, as handles.
  auto getStereoGroups() const {
    return std::views::iota(0u, numStereoGroups()) |
           std::views::transform([handle = *this](unsigned int groupIdx) {
             return StereoGroupHandle<Mol>(handle, groupIdx);
           });
  }
  StereoGroupType stereoGroupType(unsigned int groupIdx) const {
    return constMol().getStereoGroups()[groupIdx].getGroupType();
  }
  unsigned int stereoGroupReadId(unsigned int groupIdx) const {
    return constMol().getStereoGroups()[groupIdx].getReadId();
  }
  unsigned int stereoGroupWriteId(unsigned int groupIdx) const {
    return constMol().getStereoGroups()[groupIdx].getWriteId();
  }
  const std::vector<Atom *> &stereoGroupAtoms(unsigned int groupIdx) const {
    return constMol().getStereoGroups()[groupIdx].getAtoms();
  }
  const std::vector<Bond *> &stereoGroupBonds(unsigned int groupIdx) const {
    return constMol().getStereoGroups()[groupIdx].getBonds();
  }
  //! An empty set of stereo groups, which copyStereoGroup and addStereoGroup
  //! fill and setStereoGroups installs.
  static StereoGroups newStereoGroups() { return {}; }
  //! Appends a copy of one of the molecule's stereo groups, IDs included.
  void copyStereoGroup(unsigned int groupIdx, StereoGroups &groups) const {
    groups.push_back(constMol().getStereoGroups()[groupIdx]);
  }
  //! Appends a stereo group with the given read ID and no write ID.
  static void addStereoGroup(StereoGroups &groups, StereoGroupType type,
                             std::vector<Atom *> &&atoms,
                             std::vector<Bond *> &&bonds,
                             unsigned int readId = 0) {
    groups.emplace_back(type, std::move(atoms), std::move(bonds), readId);
  }
  //! Replaces the molecule's stereo groups.
  void setStereoGroups(StereoGroups &&groups) const
    requires(!std::is_const_v<Mol>)
  {
    detail::MolHandleBodies::setStereoGroups(mol(), std::move(groups));
  }
  //! Whether stereochemistry has been assigned:
  //! common_properties::_StereochemDone.
  bool isStereochemDone() const {
    return constMol().hasProp(common_properties::_StereochemDone);
  }
  //! Marks stereochemistry as assigned, so that assignStereochemistry skips
  //! the molecule.
  void setStereochemDone() const
    requires(!std::is_const_v<Mol>)
  {
    mol().setProp(common_properties::_StereochemDone, 1);
  }
  void clearStereochemDone() const
    requires(!std::is_const_v<Mol>)
  {
    if (isStereochemDone()) {
      mol().clearProp(common_properties::_StereochemDone);
    }
  }
  void assignStereochemistry(bool cleanIt) const
    requires(!std::is_const_v<Mol>)
  {
    MolOps::assignStereochemistry(mol(), cleanIt);
  }
  //! Chirality::findPotentialStereo, which reads the molecule's own rings.
  std::vector<Chirality::StereoInfo> findPotentialStereo(
      bool cleanIt, bool flagPossible) const
    requires(!std::is_const_v<Mol>)
  {
    return Chirality::findPotentialStereo(mol(), cleanIt, flagPossible);
  }
  void cleanupAtropisomerStereoGroups() const
    requires(!std::is_const_v<Mol>)
  {
    Atropisomers::cleanupAtropisomerStereoGroups(mol());
  }

  // Conformers.
  unsigned int getNumConformers() const {
    return constMol().getNumConformers();
  }
  //! The conformer with the ID, or the first for a negative ID. Throws
  //! ConformerException if there is no such conformer.
  ConformerRef getConformer(int confId) const {
    return &constMol().getConformer(confId);
  }
  static bool hasConformer(ConformerRef conf) { return conf != nullptr; }
  static bool conformerIs3D(ConformerRef conf) { return conf->is3D(); }
  static const RDGeom::Point3D &conformerAtomPos(ConformerRef conf,
                                                 unsigned int atomIdx) {
    return conf->getAtomPos(atomIdx);
  }

  //! \name The conformers, to change unless the molecule is const, as
  //! iterators to pointers
  //! @{
  auto beginConformers() const { return mol().beginConformers(); }
  auto endConformers() const { return mol().endConformers(); }
  //! @}
  //! The first conformer with the ID, to change. Throws ConformerException if
  //! there is no such conformer.
  Conformer *editableConformer(unsigned int confId) const
    requires(!std::is_const_v<Mol>)
  {
    return &mol().getConformer(static_cast<int>(confId));
  }
  //! Adds a conformer with every atom at the origin.
  Conformer *addConformer(unsigned int confId, bool is3D) const
    requires(!std::is_const_v<Mol>)
  {
    auto *conf = new Conformer(mol().getNumAtoms());
    conf->setId(confId);
    conf->set3D(is3D);
    mol().addConformer(conf, false);
    return conf;
  }
  void clearConformers() const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearConformers();
  }
  //! Allocates space for the positions of \c numAtoms atoms.
  void reserveConformers(unsigned int numAtoms) const
    requires(!std::is_const_v<Mol>)
  {
    for (auto conf = beginConformers(); conf != endConformers(); ++conf) {
      (*conf)->reserve(numAtoms);
    }
  }

  // Substance groups.
  auto &getSubstanceGroups() const { return RDKit::getSubstanceGroups(mol()); }
  //! A substance group of the type for the molecule, which addSubstanceGroup
  //! adds to it.
  SubstanceGroup newSubstanceGroup(const std::string &type) const
    requires(!std::is_const_v<Mol>)
  {
    return SubstanceGroup(&mol(), type);
  }
  void addSubstanceGroup(SubstanceGroup &&sgroup) const
    requires(!std::is_const_v<Mol>)
  {
    RDKit::addSubstanceGroup(mol(), std::move(sgroup));
  }

  // Properties and caches.
  //! Whether the molecule as a whole has the property.
  bool hasProp(std::string_view key) const { return constMol().hasProp(key); }
  //! Reads the molecule's property into \c value, if it has it.
  template <class T>
  bool getPropIfPresent(std::string_view key, T &value) const {
    return constMol().getPropIfPresent(key, value);
  }
  //! The molecule's property as a string, converting a value of another type.
  std::string propString(const std::string &key) const {
    return constMol().template getProp<std::string>(key);
  }
  //! The names of the molecule's own properties.
  STR_VECT getPropList(bool includePrivate = true,
                       bool includeComputed = true) const {
    return constMol().getPropList(includePrivate, includeComputed);
  }
  template <class T>
  void setProp(std::string_view key, const T &value,
               bool computed = false) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setProp(key, value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    mol().clearProp(key);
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
    for (auto atom : mol().atoms()) {
      if (atom->hasProp(common_properties::_isotopicHs)) {
        atom->clearProp(common_properties::_isotopicHs);
      }
    }
  }
  void setIsotopicHs(unsigned int atomIdx,
                     const std::vector<unsigned int> &isotopes) const
    requires(!std::is_const_v<Mol>)
  {
    detail::MolHandleBodies::setIsotopicHs(mol(), atomIdx, isotopes);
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
  RWMol editableCopy() const { return RWMol(constMol()); }
  //! A copy without conformers, substance groups, bookmarks, or the
  //! molecule's properties: ROMol's quick copy.
  ROMol quickCopy() const { return ROMol(constMol(), true); }
  //! A copy of each fragment, with \c atomMapping holding each fragment's
  //! atom indices in the molecule.
  std::vector<boost::shared_ptr<ROMol>> fragmentCopies(
      std::vector<std::vector<int>> &atomMapping) const {
    return MolOps::getMolFrags(constMol(), false, nullptr, &atomMapping, false);
  }
  //! The number of fragments. Copies and sanitizes each fragment to count it.
  unsigned int numFragments() const {
    return MolOps::getMolFrags(constMol()).size();
  }

  // Canonical ranks.
  void rankMolAtoms(std::vector<unsigned int> &ranks) const {
    Canon::rankMolAtoms(constMol(), ranks);
  }
  //! Ranks the atoms canonically, with the invariants the options choose.
  void rankMolAtoms(std::vector<unsigned int> &ranks, bool breakTies,
                    bool includeChirality, bool includeIsotopes,
                    bool includeAtomMaps, bool includeChiralPresence,
                    bool includeStereoGroups, bool useNonStereoRanks) const {
    Canon::rankMolAtoms(constMol(), ranks, breakTies, includeChirality,
                        includeIsotopes, includeAtomMaps, includeChiralPresence,
                        includeStereoGroups, useNonStereoRanks);
  }
  void rankFragmentAtoms(std::vector<unsigned int> &ranks,
                         const boost::dynamic_bitset<> &atomsInPlay,
                         const boost::dynamic_bitset<> &bondsInPlay) const {
    Canon::rankFragmentAtoms(constMol(), ranks, atomsInPlay, bondsInPlay);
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
    Canon::rankFragmentAtoms(constMol(), ranks, atomsInPlay, bondsInPlay,
                             atomSymbols, bondSymbols, breakTies,
                             includeChirality, includeIsotopes, includeAtomMaps,
                             includeChiralPresence, includeRingStereo);
  }

  // Entry points.
  //! Kekulizes a writer's copy, which is an RWMol: the mol block writer's
  //! copy, or a fragment that the SMILES writer copied with getMolFrags.
  void kekulizeForWriting() const
    requires(!std::is_const_v<Mol>)
  {
    MolOps::Kekulize(static_cast<RWMol &>(mol()));
  }
  //! Kekulizes the atoms and bonds in play of a copy that the SMILES writer
  //! made.
  void kekulizeFragmentForWriting(
      const boost::dynamic_bitset<> &atomsInPlay,
      const boost::dynamic_bitset<> &bondsInPlay) const
    requires(!std::is_const_v<Mol>)
  {
    detail::MolHandleBodies::kekulizeFragmentForWriting(mol(), atomsInPlay,
                                                        bondsInPlay);
  }
  void setConjugation() const
    requires(!std::is_const_v<Mol>)
  {
    MolOps::setConjugation(mol());
  }
  void setHybridization() const
    requires(!std::is_const_v<Mol>)
  {
    MolOps::setHybridization(mol());
  }

  // Bookmarks.
  bool hasAtomBookmark(int mark) const {
    return constMol().hasAtomBookmark(mark);
  }
  //! The atoms with the mark, in the order they got it, as handles.
  std::vector<AtomHandle<Mol>> getAllAtomsWithBookmark(int mark) const
    requires(!std::is_const_v<Mol>)
  {
    std::vector<AtomHandle<Mol>> res;
    for (auto atom : mol().getAllAtomsWithBookmark(mark)) {
      res.emplace_back(mol(), atom);
    }
    return res;
  }
  void setAtomBookmark(AtomHandle<Mol> atom, int mark) const
    requires(!std::is_const_v<Mol>)
  {
    mol().setAtomBookmark(atom.descriptor(), mark);
  }

  // Editing an RWMol.
  //! Whether the molecule is an RWMol with a batch edit in progress.
  bool isInBatchEdit() const {
    const auto *rwmol = dynamic_cast<const RWMol *>(&constMol());
    return rwmol && rwmol->isInBatchEdit();
  }
  //! Starts a batch edit, in which removeAtom marks the atom for removal
  //! by commitBatchEdit.
  void beginBatchEdit() const
    requires(isEditable)
  {
    mol().beginBatchEdit();
  }
  void commitBatchEdit() const
    requires(isEditable)
  {
    mol().commitBatchEdit();
  }
  void rollbackBatchEdit() const
    requires(isEditable)
  {
    mol().rollbackBatchEdit();
  }
  //! Adds an atom of the element and returns its index.
  unsigned int addAtom(unsigned int atomicNum) const
    requires(isEditable)
  {
    return mol().addAtom(new Atom(atomicNum), false, true);
  }
  void addBond(unsigned int beginAtomIdx, unsigned int endAtomIdx,
               Bond::BondType type) const
    requires(isEditable)
  {
    mol().addBond(beginAtomIdx, endAtomIdx, type);
  }
  //! Removes the bond between two atoms, if there is one. In a batch edit,
  //! marks it for removal.
  void removeBond(unsigned int beginAtomIdx, unsigned int endAtomIdx) const
    requires(isEditable)
  {
    mol().removeBond(beginAtomIdx, endAtomIdx);
  }
  //! Removes the atom and its bonds.
  void removeAtom(AtomDescriptor atom, bool clearProps) const
    requires(isEditable)
  {
    mol().removeAtom(atom, clearProps);
  }
  void sanitizeMol() const
    requires(isEditable)
  {
    MolOps::sanitizeMol(mol());
  }
  void sanitizeMol(unsigned int &operationThatFailed,
                   unsigned int sanitizeOps) const
    requires(isEditable)
  {
    MolOps::sanitizeMol(mol(), operationThatFailed, sanitizeOps);
  }
  void Kekulize(bool markAtomsBonds, bool canonical) const
    requires(isEditable)
  {
    MolOps::Kekulize(mol(), markAtomsBonds, canonical);
  }
  bool KekulizeIfPossible(bool markAtomsBonds, bool canonical) const
    requires(isEditable)
  {
    return MolOps::KekulizeIfPossible(mol(), markAtomsBonds, canonical);
  }
  void setAromaticity() const
    requires(isEditable)
  {
    MolOps::setAromaticity(mol());
  }
  void cleanupChirality() const
    requires(isEditable)
  {
    MolOps::cleanupChirality(mol());
  }
  void cleanupAtropisomers() const
    requires(isEditable)
  {
    MolOps::cleanupAtropisomers(mol());
  }

 private:
  //! The molecule, for members that only read it.
  const ROMol &constMol() const { return *d_mol; }

  Mol *d_mol;
};

//! An atom of an ROMol or RWMol, const or not.
template <class Mol>
  requires std::derived_from<std::remove_const_t<Mol>, ROMol>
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
  explicit operator bool() const { return descriptor() != nullptr; }
  //! Whether the atom belongs to a molecule. SmilesWrite::GetAtomSmiles
  //! accepts atoms that do not.
  bool hasOwningMol() const { return atom()->hasOwningMol(); }

  unsigned int getIdx() const { return atom()->getIdx(); }

  // Element, charge, and mass.
  int getAtomicNum() const { return atom()->getAtomicNum(); }
  //! The element symbol, or a dummy atom's label.
  std::string getSymbol() const { return atom()->getSymbol(); }
  unsigned int getIsotope() const { return atom()->getIsotope(); }
  //! The isotope's mass, or the element's atomic weight without an isotope.
  double getMass() const { return atom()->getMass(); }
  int getFormalCharge() const { return atom()->getFormalCharge(); }
  unsigned int getNumRadicalElectrons() const {
    return atom()->getNumRadicalElectrons();
  }
  int countAtomElec() const { return RDKit::MolOps::countAtomElec(atom()); }
  //! Whether any of the atom's bonds is conjugated.
  bool atomHasConjugatedBond() const {
    return RDKit::MolOps::atomHasConjugatedBond(atom());
  }
  //! Whether the atom is a metal, by the definition of the \c M query.
  bool isMetal() const { return RDKit::QueryOps::isMetal(*atom()); }
  //! Whether the atom is a dummy: atomic number 0 without a query, or a query
  //! that matches any atom.
  bool isAtomDummy() const { return RDKit::isAtomDummy(atom()); }
  int getAtomMapNum() const { return atom()->getAtomMapNum(); }

  // Degree, valence, and hydrogens.
  //! The number of bonds in the graph, without implicit hydrogens.
  unsigned int getDegree() const { return atom()->getDegree(); }
  //! The number of bonds, counting implicit hydrogens.
  unsigned int getTotalDegree() const { return atom()->getTotalDegree(); }
  //! The number of hydrogens on the atom that are not in the graph: the
  //! explicit and implicit hydrogens, plus, with \c includeNeighbors, the
  //! hydrogen atoms bonded to it in the graph.
  unsigned int getTotalNumHs(bool includeNeighbors = false) const {
    return atom()->getTotalNumHs(includeNeighbors);
  }
  unsigned int getNumExplicitHs() const { return atom()->getNumExplicitHs(); }
  //! The computed hydrogen count, or 0 when the count is fixed.
  unsigned int getNumImplicitHs() const { return atom()->getNumImplicitHs(); }
  //! Whether the hydrogen count is fixed rather than computed from the
  //! valence model: noImplicit.
  bool getNoImplicit() const { return atom()->getNoImplicit(); }
  //! Whether the atom carries common_properties::isImplicit.
  bool isImplicitHydrogen() const {
    return atom()->hasProp(RDKit::common_properties::isImplicit);
  }
  unsigned int getTotalValence() const { return atom()->getTotalValence(); }
  //! The explicit valence, counting explicit hydrogens, or the implicit
  //! valence. Needs that valence computed.
  unsigned int getValence(Atom::ValenceType which) const {
    return atom()->getValence(which);
  }
  //! Whether the atom's cached valences are missing or stale.
  bool needsUpdatePropertyCache() const {
    return atom()->needsUpdatePropertyCache();
  }

  // Aromaticity and hybridization.
  //! The atom's own aromatic flag, which isAromaticAtom widens to its bonds.
  bool getIsAromatic() const { return atom()->getIsAromatic(); }
  //! Whether the atom or one of its bonds is aromatic.
  bool isAromaticAtom() const { return RDKit::isAromaticAtom(*atom()); }
  Atom::HybridizationType getHybridization() const {
    return atom()->getHybridization();
  }

  // Rings.
  //! Whether the atom is a bridgehead, found in the molecule's own rings,
  //! which queryIsAtomBridgehead symmetrizes first if needed. \c rings, the
  //! same rings, goes unused.
  bool queryIsAtomBridgehead(const RingInfo &) const {
    return RDKit::queryIsAtomBridgehead(atom());
  }

  // Stereo.
  Atom::ChiralType getChiralTag() const { return atom()->getChiralTag(); }
  //! Whether the atom has square-planar, trigonal-bipyramidal, or octahedral
  //! stereo.
  bool hasNonTetrahedralStereo() const {
    return RDKit::Chirality::hasNonTetrahedralStereo(atom());
  }
  //! The atom's common_properties::_chiralPermutation, or 0 without one.
  unsigned int chiralPermutation() const {
    unsigned int perm = 0;
    atom()->getPropIfPresent(RDKit::common_properties::_chiralPermutation,
                             perm);
    return perm;
  }
  //! Reads the atom's common_properties::_chiralPermutation as an int, which
  //! a caller may have set negative, if the atom has one.
  bool signedChiralPermutationIfPresent(int &perm) const {
    return atom()->getPropIfPresent(
        RDKit::common_properties::_chiralPermutation, perm);
  }
  //! The permutation that describes the atom's non-tetrahedral stereo with
  //! its bonds in the order of \c probe, or 0 without one.
  unsigned int getChiralPermutation(const INT_LIST &probe) const {
    return RDKit::Chirality::getChiralPermutation(atom(), probe);
  }
  //! The number of swaps that turn \c probe into the order of the atom's
  //! bonds.
  int getPerturbationOrder(const INT_LIST &probe) const {
    return atom()->getPerturbationOrder(probe);
  }

  // Queries.
  bool hasQuery() const { return atom()->hasQuery(); }
  //! The atom's query, or null if it has none.
  const Atom::QUERYATOM_QUERY *getQuery() const {
    return hasQuery() ? atom()->getQuery() : nullptr;
  }
  //! Whether the atom's query requires exactly one hydrogen, as the SMARTS
  //! [C;H1] does.
  bool hasSingleHQuery() const {
    return atom()->hasQuery() &&
           RDKit::Canon::details::hasSingleHQuery(atom()->getQuery());
  }
  //! Whether the atom has a complex query, as isComplexQuery defines it.
  bool isComplexQuery() const { return RDKit::isComplexQuery(atom()); }

  //! The atom's monomer information, or null.
  auto *getMonomerInfo() const { return descriptor()->getMonomerInfo(); }

  // Properties.
  bool hasProp(std::string_view key) const { return atom()->hasProp(key); }
  //! Reads the atom's property into \c value, if the atom has it.
  template <class T>
  bool getPropIfPresent(std::string_view key, T &value) const {
    return atom()->getPropIfPresent(key, value);
  }
  //! The atom's property, by value even for a \c T that is a reference.
  //! \throws KeyErrorException if the atom does not have it.
  template <class T>
  std::remove_cvref_t<T> getProp(std::string_view key) const {
    return atom()->template getProp<std::remove_cvref_t<T>>(key);
  }
  //! The atom's property as a string, converting a value of another type.
  std::string propString(const std::string &key) const {
    return atom()->template getProp<std::string>(key);
  }
  STR_VECT getPropList(bool includePrivate = true,
                       bool includeComputed = true) const {
    return atom()->getPropList(includePrivate, includeComputed);
  }

  // Mutators.
  void setAtomicNum(unsigned int atomicNum) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setAtomicNum(atomicNum);
  }
  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setIsAromatic(aromatic);
  }
  void setHybridization(Atom::HybridizationType hybridization) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setHybridization(hybridization);
  }
  void setFormalCharge(int charge) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setFormalCharge(charge);
  }
  void setNumRadicalElectrons(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setNumRadicalElectrons(num);
  }
  void setIsotope(unsigned int isotope) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setIsotope(isotope);
  }
  void setMonomerInfo(std::unique_ptr<AtomMonomerInfo> info) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setMonomerInfo(info.release());
  }
  void setAtomMapNum(int mapNum) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setAtomMapNum(mapNum);
  }
  void setChiralTag(Atom::ChiralType tag) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setChiralTag(tag);
  }
  void invertChirality() const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->invertChirality();
  }
  void setChiralPermutation(unsigned int perm) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setProp(RDKit::common_properties::_chiralPermutation, perm);
  }
  //! Stores the permutation as an int.
  void setSignedChiralPermutation(int perm) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setProp(RDKit::common_properties::_chiralPermutation, perm);
  }
  //! Marks the atom with common_properties::_UnknownStereo.
  void setUnknownStereo() const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setProp(RDKit::common_properties::_UnknownStereo, 1);
  }
  template <class T>
  void setProp(std::string_view key, const T &value,
               bool computed = false) const
    requires(!std::is_const_v<Mol>)
  {
    setPropOn(descriptor(), key, value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->clearProp(key);
  }
  //! Recomputes the explicit valence, and returns it as
  //! getValence(Atom::ValenceType::EXPLICIT) does.
  unsigned int calcExplicitValence(bool strict) const
    requires(!std::is_const_v<Mol>)
  {
    return descriptor()->calcExplicitValence(strict);
  }
  //! Recomputes the implicit valence, and returns it.
  unsigned int calcImplicitValence(bool strict) const
    requires(!std::is_const_v<Mol>)
  {
    return descriptor()->calcImplicitValence(strict);
  }
  //! Adds to the hydrogens the atom keeps whatever its valence.
  void addExplicitHs(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setNumExplicitHs(descriptor()->getNumExplicitHs() + num);
  }
  //! Sets the hydrogens the atom keeps whatever its valence.
  void setNumExplicitHs(unsigned int num) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setNumExplicitHs(num);
  }
  //! Drops the atom's stored hydrogens, so that its count is computed.
  void clearExplicitHs() const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setNoImplicit(false);
    descriptor()->setNumExplicitHs(0);
  }
  //! Sets whether the atom has only its stored hydrogens.
  void setNoImplicit(bool noImplicit) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setNoImplicit(noImplicit);
  }
  //! Updates the atom's cached valences.
  void updatePropertyCache(bool strict = true) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->updatePropertyCache(strict);
  }

  // The graph.
  //! The atom's bonds, as handles.
  auto bonds() const {
    return mol().atomBonds(atom()) |
           std::views::transform([m = &mol()](BondDescriptor<Mol> bond) {
             return BondHandle<Mol>(*m, bond);
           });
  }
  //! The atom's neighbors in the graph, as handles.
  auto neighbors() const {
    return mol().atomNeighbors(atom()) |
           std::views::transform([m = &mol()](AtomDescriptor<Mol> atom) {
             return AtomHandle(*m, atom);
           });
  }
  //! The atom's bonds as descriptors, as ROMol::atomBonds yields them:
  //! writable pointers even from a const molecule.
  auto bondDescriptors() const { return mol().atomBonds(atom()); }
  //! The atom's neighbors as descriptors, as ROMol::atomNeighbors yields
  //! them: writable pointers even from a const molecule.
  auto neighborDescriptors() const { return mol().atomNeighbors(atom()); }

 private:
  //! The atom, for members that only read it.
  const Atom *atom() const { return descriptor(); }

  //! setProp's body. A static member takes the atom in a register when the
  //! compiler keeps it out of line, where a member would take the handle by
  //! address and make each caller store it on the stack.
  template <class T>
  static void setPropOn(Atom *atom, std::string_view key, const T &value,
                        bool computed) {
    atom->setProp(key, value, computed);
  }
};

//! A bond of an ROMol or RWMol, const or not.
template <class Mol>
  requires std::derived_from<std::remove_const_t<Mol>, ROMol>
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
  explicit operator bool() const { return descriptor() != nullptr; }
  //! Whether the bond belongs to a molecule. SmilesWrite::GetBondSmiles
  //! accepts bonds that do not.
  bool hasOwningMol() const { return bond()->hasOwningMol(); }

  unsigned int getIdx() const { return bond()->getIdx(); }

  // Atoms.
  AtomHandle<Mol> getBeginAtom() const {
    return {mol(), bond()->getBeginAtom()};
  }
  AtomHandle<Mol> getEndAtom() const { return {mol(), bond()->getEndAtom()}; }
  AtomHandle<Mol> getOtherAtom(AtomHandle<Mol> atom) const {
    return {mol(), bond()->getOtherAtom(atom.descriptor())};
  }
  unsigned int getBeginAtomIdx() const { return bond()->getBeginAtomIdx(); }
  unsigned int getEndAtomIdx() const { return bond()->getEndAtomIdx(); }
  unsigned int getOtherAtomIdx(unsigned int atomIdx) const {
    return bond()->getOtherAtomIdx(atomIdx);
  }
  //! The begin atom as a descriptor, as Bond::getBeginAtom gives it: a
  //! writable pointer even from a const molecule.
  Atom *beginAtomDescriptor() const { return bond()->getBeginAtom(); }
  //! The end atom as a descriptor, as Bond::getEndAtom gives it.
  Atom *endAtomDescriptor() const { return bond()->getEndAtom(); }

  // Type, direction, aromaticity, and conjugation.
  Bond::BondType getBondType() const { return bond()->getBondType(); }
  double getBondTypeAsDouble() const { return bond()->getBondTypeAsDouble(); }
  //! The bond's contribution to the atom's valence.
  double getValenceContrib(AtomHandle<Mol> atom) const {
    return bond()->getValenceContrib(atom.descriptor());
  }
  Bond::BondDir getBondDir() const { return bond()->getBondDir(); }
  bool getIsAromatic() const { return bond()->getIsAromatic(); }
  bool getIsConjugated() const { return bond()->getIsConjugated(); }

  // Stereo.
  Bond::BondStereo getStereo() const { return bond()->getStereo(); }
  //! The indices of the bond's stereo atoms, or none.
  const INT_VECT &getStereoAtoms() const { return bond()->getStereoAtoms(); }
  //! The slot, 0 or 1, of \c atomIdx among the bond's stereo atoms, or -1.
  int stereoAtomSlot(unsigned int atomIdx) const {
    const auto &atoms = getStereoAtoms();
    for (unsigned int slot = 0; slot < atoms.size(); ++slot) {
      if (atoms[slot] == static_cast<int>(atomIdx)) {
        return static_cast<int>(slot);
      }
    }
    return -1;
  }

  // Queries.
  bool hasQuery() const { return bond()->hasQuery(); }
  //! The bond's query, or null if it has none.
  const Bond::QUERYBOND_QUERY *getQuery() const {
    return hasQuery() ? bond()->getQuery() : nullptr;
  }
  //! Whether the bond has a query that matches on bond type.
  bool hasBondTypeQuery() const {
    return RDKit::QueryOps::hasBondTypeQuery(*bond());
  }
  //! Whether the bond has a query that matches on bond order: a BondOrder
  //! query or a complex bond type query.
  bool isBondOrderQuery() const {
    if (!bond()->hasQuery()) {
      return false;
    }
    const auto q = dynamic_cast<const QueryBond *>(bond())->getQuery();
    return q->getTypeLabel() == "BondOrder" ||
           RDKit::QueryOps::hasComplexBondTypeQuery(*q);
  }
  //! Whether the bond has a complex query, as isComplexQuery defines it.
  bool isComplexQuery() const { return RDKit::isComplexQuery(bond()); }

  // Properties.
  bool hasProp(std::string_view key) const { return bond()->hasProp(key); }
  //! Reads the bond's property into \c value, if the bond has it.
  template <class T>
  bool getPropIfPresent(std::string_view key, T &value) const {
    return bond()->getPropIfPresent(key, value);
  }

  // Mutators.
  void setBondType(Bond::BondType type) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setBondType(type);
  }
  void setBondDir(Bond::BondDir dir) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setBondDir(dir);
  }
  void setIsAromatic(bool aromatic) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setIsAromatic(aromatic);
  }
  void setIsConjugated(bool conjugated) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setIsConjugated(conjugated);
  }
  void setStereo(Bond::BondStereo stereo) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setStereo(stereo);
  }
  //! Swaps an atropisomer's two configurations.
  void invertChirality() const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->invertChirality();
  }
  void setStereoAtom(int slot, unsigned int atomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->getStereoAtoms()[slot] = static_cast<int>(atomIdx);
  }
  void setStereoAtoms(unsigned int beginAtomIdx, unsigned int endAtomIdx) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setStereoAtoms(beginAtomIdx, endAtomIdx);
  }
  void clearStereoAtoms() const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->getStereoAtoms().clear();
  }
  void setBeginAtom(AtomHandle<Mol> atom) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setBeginAtom(atom.descriptor());
  }
  void setEndAtom(AtomHandle<Mol> atom) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->setEndAtom(atom.descriptor());
  }
  template <class T>
  void setProp(std::string_view key, const T &value,
               bool computed = false) const
    requires(!std::is_const_v<Mol>)
  {
    setPropOn(descriptor(), key, value, computed);
  }
  void clearProp(std::string_view key) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->clearProp(key);
  }
  //! Gives the bond the properties of \c other, which may be of another
  //! molecule. The bond keeps its others only with \c preserveExisting.
  template <class OtherMol>
  void updateProps(BondHandle<OtherMol> other,
                   bool preserveExisting = false) const
    requires(!std::is_const_v<Mol>)
  {
    descriptor()->updateProps(*other.descriptor(), preserveExisting);
  }

 private:
  //! The bond, for members that only read it.
  const Bond *bond() const { return descriptor(); }

  //! setProp's body. A static member takes the bond in a register when the
  //! compiler keeps it out of line, where a member would take the handle by
  //! address and make each caller store it on the stack.
  template <class T>
  static void setPropOn(Bond *bond, std::string_view key, const T &value,
                        bool computed) {
    bond->setProp(key, value, computed);
  }
};

static_assert(handlesComplete<ROMol>);
static_assert(handlesComplete<RWMol>);
static_assert(EditableMolHandleApi<RWMol>);
static_assert(!EditableMolHandleApi<ROMol>);

namespace detail {
//! The handle of an Atom, which must belong to a molecule.
inline AtomHandle<const ROMol> handleOf(const Atom *atom) {
  PRECONDITION(atom, "bad atom");
  return {atom->getOwningMol(), atom};
}
//! The handle of a Bond. A bond that belongs to no molecule raises when
//! its atoms are read, but has a type, stereo, and properties.
inline BondHandle<const ROMol> handleOf(const Bond *bond) {
  PRECONDITION(bond, "bad bond");
  return {owningMolOrEmpty(bond), bond};
}
}  // namespace detail
}  // namespace Shared

}  // namespace RDKit
#endif
