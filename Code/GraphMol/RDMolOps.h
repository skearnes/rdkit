//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file RDMolOps.h

  \brief Molecule operations on RDMol.

  Ports of v1's MolOps functions. Each fills an RDMol as its v1 counterpart
  fills an ROMol. Functions that store results on the molecule, such as ring
  information, take a non-const RDMol.
*/
#include <RDGeneral/export.h>
#ifndef RD_RDMOLOPS_H
#define RD_RDMOLOPS_H

#include <GraphMol/MolOps.h>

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
RDKIT_GRAPHMOL_EXPORT int findSSSR(RDMol &mol,
                                   std::vector<std::vector<int>> &res,
                                   bool includeDativeBonds = false,
                                   bool includeHydrogenBonds = false);
//! \overload
RDKIT_GRAPHMOL_EXPORT int findSSSR(RDMol &mol,
                                   std::vector<std::vector<int>> *res = nullptr,
                                   bool includeDativeBonds = false,
                                   bool includeHydrogenBonds = false);

//! Uses a depth-first search to find the molecule's ring atoms and bonds.
/*!
  The rings it stores are reliable only for whether an atom or bond is in a
  ring: \c numAtomRings and \c numBondRings are nonzero exactly for ring atoms
  and bonds. All bonds count, whatever their type.
*/
RDKIT_GRAPHMOL_EXPORT void fastFindRings(RDMol &mol);

//! Finds the molecule's ring families with RingDecomposerLib.
/*!
  Does nothing if the ring families are already found. Otherwise initializes
  the ring information if needed, keeping any rings it holds.
*/
RDKIT_GRAPHMOL_EXPORT void findRingFamilies(RDMol &mol,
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
  \param algorithm \c RDL takes RingDecomposerLib's relevant cycles. \c LEGACY
      adds to the SSSR each ring the Figueras algorithm finds that could
      replace an SSSR ring of its size: it shares a bond with that ring and
      has every bond that only that ring has. \c DEFAULT is \c LEGACY when
      \c RDKit::MolOps::getUseLegacyRingFinding() is true and \c RDL
      otherwise.
  \param recalcSSSR whether to discard ring families already found. If false,
      \c RDL reuses them.
  \param includeDativeBonds whether dative bonds can close rings
  \param includeHydrogenBonds whether hydrogen bonds can close rings

  \return the number of rings found
*/
RDKIT_GRAPHMOL_EXPORT int symmetrizeSSSR(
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

}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit

#endif
