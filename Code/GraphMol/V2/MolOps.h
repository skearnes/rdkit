//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file V2/MolOps.h

  \brief Molecule operations on RDMol.

  Ports of v1's MolOps functions. Each fills an RDMol as its v1 counterpart
  fills an ROMol. Functions that store results on the molecule, such as ring
  information, take a non-const RDMol.
*/
#include <RDGeneral/export.h>
#ifndef RD_RDMOLOPS_H
#define RD_RDMOLOPS_H

#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>

#include <boost/dynamic_bitset.hpp>

#include <vector>

namespace RDKit {
namespace v2 {
class RDMol;

namespace MolOps {

//! \name Ring finding and SSSR
//! @{

using RDKit::MolOps::SymmetrizeSSSRAlgorithm;

//! Finds a molecule's Smallest Set of Smallest Rings with RingDecomposerLib.
/*!
  Resets the molecule's ring information and fills it with the SSSR and the
  ring families.

  \param mol the molecule of interest
  \param res used to return the rings, each a vector of atom indices, sorted
      by size and then by atom indices
  \param includeDativeBonds whether dative bonds can close rings
  \param includeHydrogenBonds whether hydrogen bonds can close rings

  \return the number of rings found

  Zero-order bonds never close rings.
*/
RDKIT_GRAPHMOLV2_EXPORT int findSSSR(RDMol &mol,
                                   std::vector<std::vector<int>> &res,
                                   bool includeDativeBonds = false,
                                   bool includeHydrogenBonds = false);
//! \overload
RDKIT_GRAPHMOLV2_EXPORT int findSSSR(RDMol &mol,
                                   std::vector<std::vector<int>> *res = nullptr,
                                   bool includeDativeBonds = false,
                                   bool includeHydrogenBonds = false);

//! Uses a depth-first search to find the molecule's ring atoms and bonds.
/*!
  The rings it stores are reliable only for whether an atom or bond is in a
  ring: \c numAtomRings and \c numBondRings are nonzero exactly for ring atoms
  and bonds. All bonds count, whatever their type.
*/
RDKIT_GRAPHMOLV2_EXPORT void fastFindRings(RDMol &mol);

//! Finds the molecule's ring families with RingDecomposerLib.
/*!
  Does nothing if the ring families are already found. Otherwise initializes
  the ring information if needed, keeping any rings it holds.
*/
RDKIT_GRAPHMOLV2_EXPORT void findRingFamilies(RDMol &mol,
                                            bool includeDativeBonds = false,
                                            bool includeHydrogenBonds = false);

//! Finds a symmetrized SSSR: the SSSR plus rings that can replace one of its
//! rings.
/*!
  The SSSR is not always unique; cubane's has five rings, not six. The
  symmetrized set adds rings so that equivalent atoms are in the same number
  of rings.

  \param mol the molecule of interest
  \param res used to return the rings, each a vector of atom indices
  \param algorithm \c RDL or \c DEFAULT, which take RingDecomposerLib's
      relevant cycles whatever \c RDKit::MolOps::getUseLegacyRingFinding()
      says. v2 has no legacy ring finding, so \c LEGACY raises
      ValueErrorException.
  \param recalcSSSR whether to discard ring families already found. If false,
      \c RDL reuses them.
  \param includeDativeBonds whether dative bonds can close rings
  \param includeHydrogenBonds whether hydrogen bonds can close rings

  \return the number of rings found
*/
RDKIT_GRAPHMOLV2_EXPORT int symmetrizeSSSR(
    RDMol &mol, std::vector<std::vector<int>> &res,
    SymmetrizeSSSRAlgorithm algorithm = SymmetrizeSSSRAlgorithm::DEFAULT,
    bool recalcSSSR = true, bool includeDativeBonds = false,
    bool includeHydrogenBonds = false);
//! \overload
inline int symmetrizeSSSR(
    RDMol &mol,
    SymmetrizeSSSRAlgorithm algorithm = SymmetrizeSSSRAlgorithm::DEFAULT,
    bool recalcSSSR = true, bool includeDativeBonds = false,
    bool includeHydrogenBonds = false) {
  std::vector<std::vector<int>> res;
  return symmetrizeSSSR(mol, res, algorithm, recalcSSSR, includeDativeBonds,
                        includeHydrogenBonds);
}
//! \overload
inline int symmetrizeSSSR(RDMol &mol, std::vector<std::vector<int>> &res,
                          bool includeDativeBonds,
                          bool includeHydrogenBonds = false) {
  return symmetrizeSSSR(mol, res, SymmetrizeSSSRAlgorithm::DEFAULT, true,
                        includeDativeBonds, includeHydrogenBonds);
}
//! \overload
inline int symmetrizeSSSR(RDMol &mol, bool includeDativeBonds,
                          bool includeHydrogenBonds = false) {
  std::vector<std::vector<int>> res;
  return symmetrizeSSSR(mol, res, SymmetrizeSSSRAlgorithm::DEFAULT, true,
                        includeDativeBonds, includeHydrogenBonds);
}

//! @}

//! \name Sanitization steps
//! @{

//! Rewrites hypervalent nitro, azide, phosphorus oxide, and halogen oxide
//! groups in charge-separated form.
/*!
  For example, CN(=O)=O becomes C[N+](=O)[O-] and C-N=N#N becomes
  C-N=[N+]=[N-]. Only groups whose central atom is neutral change.
*/
RDKIT_GRAPHMOLV2_EXPORT void cleanUp(RDMol &mol);

//! Turns single bonds from hypervalent non-metals to metals into dative
//! bonds.
/*!
  An atom with single bonds to several metals gets one dative bond, to the
  metal with the fewest dative bonds; canonical rank breaks ties. Hydrogen,
  helium, fluorine, and neon keep their single bonds.
*/
RDKIT_GRAPHMOLV2_EXPORT void cleanUpOrganometallics(RDMol &mol);

//! Sets the radical electrons of atoms with a fixed hydrogen count from their
//! valence and charge.
/*!
  Atoms with a computed count are skipped, as v1 skips atoms without
  \c noImplicit. An atom of an element with no default valence gets
  radicals only when it has no bonds.
*/
RDKIT_GRAPHMOLV2_EXPORT void assignRadicals(RDMol &mol);

//! Keeps the hydrogens that aromaticity perception would take away.
/*!
  An atom whose computed hydrogen count drops when its valences are
  recalculated has its count fixed at the old value, where v1 raises its
  explicit-hydrogen count. Needs the counts from before perception, from a
  call to RDMol::updatePropertyCache.
*/
RDKIT_GRAPHMOLV2_EXPORT void adjustHs(RDMol &mol);

//! Marks aromatic bonds and bonds in conjugated systems as conjugated.
/*!
  Needs the property cache.
*/
RDKIT_GRAPHMOLV2_EXPORT void setConjugation(RDMol &mol);

//! Sets each atom's hybridization from its chiral tag or its bonds and lone
//! pairs.
/*!
  Needs the property cache and conjugation, from setConjugation.
*/
RDKIT_GRAPHMOLV2_EXPORT void setHybridization(RDMol &mol);

//! Returns whether any of the atom's bonds is conjugated.
RDKIT_GRAPHMOLV2_EXPORT bool atomHasConjugatedBond(const RDMol &mol,
                                                 unsigned int atomIdx);

//! Returns the number of electrons an atom can donate to an aromatic or
//! conjugated system, or -1 if it can join neither.
/*!
  Needs the property cache.
*/
RDKIT_GRAPHMOLV2_EXPORT int countAtomElec(const RDMol &mol,
                                        unsigned int atomIdx);

//! @}

//! \name Kekulization
//! @{

//! Assigns single and double bonds to the molecule's aromatic bonds.
/*!
  \param mol the molecule of interest
  \param markAtomsBonds whether to clear the aromatic flags of the atoms and
      bonds in play afterward. Aromatic bond types change either way.
  \param canonical whether to visit atoms in canonical rank order, so that
      the result does not depend on atom order, rather than in index order.
  \param maxBackTracks the number of times the search may undo an earlier
      choice of double bond before it gives up

  Throws KekulizeException when a ring system cannot be kekulized, and, with
  \c markAtomsBonds, AtomKekulizeException for an aromatic atom outside a
  ring. Bonds with bond order queries, and rings that contain them, keep
  their types. A neutral N or P that loses its aromatic flag with one fixed
  hydrogen gets a computed count, as v1 clears its explicit hydrogen.
*/
RDKIT_GRAPHMOLV2_EXPORT void Kekulize(RDMol &mol, bool markAtomsBonds = true,
                                    bool canonical = true,
                                    unsigned int maxBackTracks = 100);

//! Kekulizes the molecule as Kekulize does, or leaves its aromatic flags and
//! bond types as they were if it cannot.
/*!
  \return whether Kekulization succeeded
*/
RDKIT_GRAPHMOLV2_EXPORT bool KekulizeIfPossible(RDMol &mol,
                                              bool markAtomsBonds = true,
                                              bool canonical = true,
                                              unsigned int maxBackTracks = 100);

//! @}

//! \name Aromaticity
//! @{

using RDKit::MolOps::AromaticityModel;

//! Marks the atoms and bonds of the rings that an aromaticity model finds
//! aromatic.
/*!
  \param mol the molecule of interest
  \param model the aromaticity model, as for v1's \c setAromaticity
  \param func the function that \c AROMATICITY_CUSTOM calls

  \return the number of aromatic rings, or for \c AROMATICITY_CUSTOM what \c
      func returns. As in v1, \c AROMATICITY_MMFF94 returns one more than the
      number of rings whose atoms are all aromatic.

  Finds the symmetrized SSSR if the molecule has no ring information. Needs
  the property cache. Leaves aromatic flags already set in place. The RDKit,
  simple, and MDL models store the count as the \c numArom property. The
  MMFF94 model first kekulizes a molecule with aromatic atoms that lacks the
  \c _MMFFSanitized property, which it then sets; see setMMFFAromaticity.
  Throws Invar::Invariant for \c AROMATICITY_CUSTOM without \c func, and
  ValueErrorException for an unknown model.
*/
RDKIT_GRAPHMOLV2_EXPORT int setAromaticity(
    RDMol &mol, AromaticityModel model = AromaticityModel::AROMATICITY_DEFAULT,
    int (*func)(RDMol &) = nullptr);

//! Marks the atoms and bonds of the rings that MMFF94 finds aromatic.
/*!
  Needs the property cache, ring information, and hybridization. A ring
  atom other than carbon in an aromatic ring that computes hydrogens gets a
  fixed count of the hydrogens it computed before the ring's bonds became
  aromatic, where v1 sets its explicit-hydrogen count.
*/
RDKIT_GRAPHMOLV2_EXPORT void setMMFFAromaticity(RDMol &mol);

//! @}

//! \name Stereochemistry cleanup
//! @{

//! Removes chiral tags that an atom's hybridization or degree rules out.
/*!
  A tetrahedral tag needs an sp3 atom. A square planar, trigonal bipyramidal,
  or octahedral tag needs a total degree, implicit hydrogens included, from 2
  up to 4, 5, or 6. A generic tetrahedral, square planar, trigonal
  bipyramidal, or octahedral tag that stays has its permutation reset to 0
  when it is above 2, 3, 20, or 30. When a tetrahedral tag goes,
  Chirality::cleanupStereoGroups updates the stereo groups. Needs
  hybridization and the property cache.
*/
RDKIT_GRAPHMOLV2_EXPORT void cleanupChirality(RDMol &mol);

//! Removes atropisomer stereo from bonds that cannot be atropisomeric.
/*!
  A bond keeps \c STEREOATROPCW or \c STEREOATROPCCW only between two sp2
  atoms and outside rings smaller than
  RDKit::Chirality::minRingSizeForDoubleBondStereo. Hybridizations come from
  the molecule when its first atom has one, and otherwise from a copy given
  conjugation and hybridization, as v1's MolOps::Hybridizations does. Finds
  the SSSR when the ring information is not SSSR or better. When a bond
  loses its stereo, Atropisomers::cleanupAtropisomerStereoGroups updates the
  stereo groups.
*/
RDKIT_GRAPHMOLV2_EXPORT void cleanupAtropisomers(RDMol &mol);

//! Finds the molecule's stereo atoms and bonds and assigns their stereo, as
//! v1's assignStereochemistry does without legacy perception.
/*!
  Sets cis or trans on double bonds from the directions of their neighboring
  bonds, finds the potential stereo atoms and bonds, and detects atropisomers
  from the wedges and the first conformer. v2 has no legacy perception, so
  RDKit::Chirality::setUseLegacyStereoPerception changes nothing here.

  \param mol the molecule of interest
  \param cleanIt whether to clear every \c _CIPCode and
      \c _ChiralityPossible first, and then stereo from atoms and bonds that
      cannot have it
  \param force whether to run when RDMol::getIsStereochemDone holds, which
      this sets
  \param flagPossibleStereoCenters whether to set \c _ChiralityPossible on
      atoms that could be stereocenters

  Updates the property cache when it needs it, and symmetrizes the SSSR when
  the ring information holds anything else.
*/
RDKIT_GRAPHMOLV2_EXPORT void assignStereochemistry(
    RDMol &mol, bool cleanIt = false, bool force = false,
    bool flagPossibleStereoCenters = false);

//! Sets cis or trans on each double bond from the directions of its
//! neighboring bonds, and sets its stereo atoms to their other atoms.
/*!
  At each end, reads the first neighboring bond that is not double and has
  \c ENDUPRIGHT or \c ENDDOWNRIGHT. Skips double bonds with \c STEREOANY or
  without such a bond at both ends.
*/
RDKIT_GRAPHMOLV2_EXPORT void setBondStereoFromDirections(RDMol &mol);

//! @}

//! \name Sanitization
//! @{

using RDKit::MolOps::SanitizeFlags;

//! Cleans up a molecule and perceives its chemistry, as v1's sanitizeMol
//! does.
/*!
  Clears computed properties and ring information, then runs the steps that
  \c sanitizeOps selects, in order: cleanUp, cleanUpOrganometallics, a strict
  property cache, Kekulize, symmetrizeSSSR, assignRadicals, setAromaticity,
  setConjugation, setHybridization, cleanupAtropisomers, cleanupChirality,
  adjustHs, and a strict property cache again. Without \c SANITIZE_PROPERTIES,
  the property cache is computed once, non-strictly, before Kekulization.

  Kekulization visits atoms in index order and, if that fails, in canonical
  order. When adjustHs runs with Kekulize or setAromaticity, it visits only
  the atoms that are aromatic, or on an aromatic bond, before Kekulization or
  after aromaticity perception.

  \param mol the molecule to sanitize
  \param operationThatFailed set to the flag of the step that throws, or to
      \c SANITIZE_NONE on success
  \param sanitizeOps the \c SanitizeFlags of the steps to run

  Throws the MolSanitizeException of the step that fails.
*/
RDKIT_GRAPHMOLV2_EXPORT void sanitizeMol(
    RDMol &mol, unsigned int &operationThatFailed,
    unsigned int sanitizeOps = SanitizeFlags::SANITIZE_ALL);
//! \overload
RDKIT_GRAPHMOLV2_EXPORT void sanitizeMol(RDMol &mol);

//! @}

//! \name Hydrogens
//! @{

using RDKit::MolOps::RemoveHsParameters;

//! Removes hydrogen atoms from the graph, as v1's removeHs does.
/*!
  \param mol the molecule to remove hydrogens from
  \param ps which hydrogens to remove, as for v1
  \param sanitize whether to sanitize the molecule afterward, which happens
      only with \c ps.removeNonimplicit

  A heavy atom keeps a removed hydrogen in a fixed count where v1 raises its
  explicit-hydrogen count: with \c ps.updateExplicitCount, on an atom whose
  count was fixed or that has a chiral tag, on an aromatic N or P, on an
  aromatic atom in valence 3 with one single and two aromatic bonds, and on an
  atom outside its default valence. A chiral atom whose count was computed
  and that keeps more than one hydrogen this way gets a computed count at the
  end, as v1 clears its explicit-hydrogen count. Throws the
  MolSanitizeException of a failed sanitization, and a ValueErrorException
  if a batch edit is in progress.
*/
RDKIT_GRAPHMOLV2_EXPORT void removeHs(
    RDMol &mol, const RemoveHsParameters &ps = RemoveHsParameters(),
    bool sanitize = true);

//! Removes every hydrogen atom that removeHs can, as v1's removeAllHs does.
/*!
  Runs removeHs with each removal option on and without warnings.
*/
RDKIT_GRAPHMOLV2_EXPORT void removeAllHs(RDMol &mol, bool sanitize = true);

//! @}

//! \name Matrices
//! @{

//! Returns the topological distance matrix, as v1's getDistanceMat does.
/*!
  \param mol the molecule
  \param useBO whether a bond's length is the inverse of its order, or 2/3
      for an aromatic bond, rather than 1
  \param useAtomWts whether each diagonal entry is 6 over the atom's atomic
      number rather than 0

  The result holds an entry for each pair of atoms, row by row. Atoms that no
  path joins are 1e8 apart. The matrix is computed on each call and never
  stored on the molecule, where v1 caches it as a property.
*/
RDKIT_GRAPHMOLV2_EXPORT std::vector<double> getDistanceMat(
    const RDMol &mol, bool useBO = false, bool useAtomWts = false);

//! Returns the distances between a conformer's atoms, as v1's
//! get3DDistanceMat does.
/*!
  \param mol the molecule
  \param confId the conformer's ID, or -1 for the first conformer
  \param useAtomWts whether each diagonal entry is 6 over the atom's atomic
      number rather than 0

  The result holds an entry for each pair of atoms, row by row. It raises
  ConformerException if the molecule has no conformer with that ID. The
  matrix is computed on each call and never stored on the molecule, where
  v1 caches it as a property.
*/
RDKIT_GRAPHMOLV2_EXPORT std::vector<double> get3DDistanceMat(
    const RDMol &mol, int confId = -1, bool useAtomWts = false);

//! @}

namespace details {
//! Kekulizes the rings whose atoms and bonds are all in play, as Kekulize
//! does for the whole molecule.
/*!
  \c atomsToUse and \c bondsToUse have one bit per atom and per bond. An
  aromatic atom outside a ring throws only when every atom and bond is in
  play.
*/
RDKIT_GRAPHMOLV2_EXPORT void KekulizeFragment(
    RDMol &mol, const boost::dynamic_bitset<> &atomsToUse,
    boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds = true,
    bool canonical = true, unsigned int maxBackTracks = 100);

//! Returns an atom's explicit valence plus its fixed hydrogen count, if any.
/*!
  v1's explicit valence counts the atom's explicit-hydrogen count, and a
  fixed count is its counterpart, so ported code that compares an explicit
  valence with allowed valences uses this. Needs the explicit valence, from
  RDMol::calcAtomExplicitValence or RDMol::updatePropertyCache.
*/
RDKIT_GRAPHMOLV2_EXPORT unsigned int explicitValenceWithFixedHs(
    const RDMol &mol, unsigned int atomIdx);
}  // namespace details

}  // namespace MolOps

namespace Chirality {
//! Removes atoms without a chiral tag, and bonds without atropisomer stereo,
//! from stereo groups.
/*!
  A group that loses atoms or bonds goes if it has no atoms left, and
  otherwise keeps its read ID only. A group that loses nothing keeps its read
  and write IDs.
*/
RDKIT_GRAPHMOLV2_EXPORT void cleanupStereoGroups(RDMol &mol);

//! Finds the atoms and bonds that are or could be stereo centers, as v1's
//! findPotentialStereo(ROMol &, false, flagPossible) does, leaving the
//! molecule as it is.
/*!
  Takes the arguments of the overload for a molecule that can change, so a
  call means the same for either.

  \param mol the molecule of interest. Its rings are read when they are the
      symmetrized SSSR, and otherwise found for the call.
  \param cleanIt must be false: cleaning changes the molecule
  \param flagPossible whether to include atoms and bonds that could be stereo
      centers but have no stereo specified

  Unlike v1's overload, it sets no properties.

  \throws ValueErrorException if \c cleanIt is true or the property cache
      needs updating.
*/
RDKIT_GRAPHMOLV2_EXPORT std::vector<RDKit::Chirality::StereoInfo>
findPotentialStereo(const RDMol &mol, bool cleanIt = false,
                    bool flagPossible = true);

//! Finds the atoms and bonds that are or could be stereo centers, as v1's
//! findPotentialStereo(ROMol &, bool, bool) does.
/*!
  \param mol the molecule of interest. Its SSSR is symmetrized and its
      property cache updated when they need it.
  \param cleanIt whether to clear stereo from atoms and bonds that cannot
      have it
  \param flagPossible whether to include atoms and bonds that could be stereo
      centers but have no stereo specified

  Sets each atom's \c _ChiralAtomRank, and \c _ringStereochemCand,
  \c _ringStereoAtoms, and \c _ringStereoOtherAtom on the ring atoms it
  examines. Unlike v1, it does not store the result as a property.
*/
RDKIT_GRAPHMOLV2_EXPORT std::vector<RDKit::Chirality::StereoInfo>
findPotentialStereo(RDMol &mol, bool cleanIt, bool flagPossible = true);
}  // namespace Chirality

namespace Atropisomers {
//! Moves the atoms of atropisomer bonds out of stereo groups, putting the
//! bonds in their place.
/*!
  A group with an atom on a \c STEREOATROPCW or \c STEREOATROPCCW bond is
  rewritten to hold those bonds and its other atoms, with no read or write
  ID. Other groups stay as they are.
*/
RDKIT_GRAPHMOLV2_EXPORT void cleanupAtropisomerStereoGroups(RDMol &mol);
}  // namespace Atropisomers

}  // namespace v2
}  // namespace RDKit

#endif
