//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "ROMol.h"
#include "RWMol.h"
#include "Atom.h"
#include "Bond.h"
#include <GraphMol/V2/MolAccessFunctions.h>
#include "MolOps.h"
#include "PeriodicTable.h"
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/V2/MolOps.h>

#include <span>
#include <vector>

namespace RDKit {
// local utility namespace:
namespace {
using namespace MolAccess;
using v2::AtomEnums::ChiralType;
using v2::AtomEnums::HybridizationType;
using v2::BondEnums::BondType;

struct ConjAtomInfo {
  unsigned int numSubstituents;
  bool isCandidate;
};

template <class Mol, class AtomRef>
bool isAtomConjugCand(const Mol &mol, AtomRef at) {
  const auto atomicNumber = atomicNum(mol, at);
  // return false for neutral atoms where the current valence exceeds the
  // minimal valence for the atom. logic: if we're hypervalent we aren't
  // conjugated
  const auto &vals = PeriodicTable::getTable()->getValenceList(atomicNumber);
  if (!formalCharge(mol, at) && vals.front() >= 0 &&
      totalValence(mol, at) > static_cast<unsigned int>(vals.front())) {
    return false;
  }
  // the second check here is for Issue211, where the c-P bonds in
  // Pc1ccccc1 were being marked as conjugated.  This caused the P atom
  // itself to be SP2 hybridized.  This is wrong.  For now we'll do a quick
  // hack and forbid this check from adding conjugation to anything out of
  // the first row of the periodic table.  (Conjugation in aromatic rings
  // has already been attended to, so this is safe.)
  int nouter = PeriodicTable::getTable()->getNouterElecs(atomicNumber);
  return ((atomicNumber <= 10) || (nouter != 5 && nouter != 6) ||
          (nouter == 6 && totalDegree(mol, at) < 2u)) &&
         countAtomElec(mol, at) > 0;
}

template <class Mol>
std::vector<ConjAtomInfo> conjAtomInfo(const Mol &mol) {
  std::vector<ConjAtomInfo> atomInfo;
  atomInfo.reserve(numAtoms(mol));
  for (const auto atom : atoms(mol)) {
    const auto isCandidate = isAtomConjugCand(mol, atom);
    atomInfo.push_back(
        {isCandidate ? totalDegree(mol, atom) : 0u, isCandidate});
  }
  return atomInfo;
}

template <class Mol, class AtomRef>
void markConjAtomBonds(Mol &mol, AtomRef at,
                       const std::span<const ConjAtomInfo> atomInfo) {
  const auto atx = atomIndex(mol, at);
  const auto &info = atomInfo[atx];
  if (!info.isCandidate) {
    return;
  }

  // make sure that have either 2 or 3 substitutions on this atom
  if ((info.numSubstituents < 2) || (info.numSubstituents > 3)) {
    return;
  }

  for (const auto bnd1 : atomBonds(mol, at)) {
    if (valenceContrib(mol, bnd1, at) < 1.5 ||
        !atomInfo[otherAtomIndex(mol, bnd1, atx)].isCandidate) {
      continue;
    }
    for (const auto bnd2 : atomBonds(mol, at)) {
      if (bnd1 == bnd2) {
        continue;
      }
      const auto &at2Info = atomInfo[otherAtomIndex(mol, bnd2, atx)];
      if (at2Info.numSubstituents > 3) {
        continue;
      }
      if (at2Info.isCandidate) {
        setBondIsConjugated(mol, bnd1, true);
        setBondIsConjugated(mol, bnd2, true);
      }
    }
  }
}

// Kept for the Java Atom wrapper, which exposes this atom-level helper.
// MolOps::setConjugation() builds this cache once for the entire molecule.
[[maybe_unused]] void markConjAtomBonds(Atom *at) {
  PRECONDITION(at, "bad atom");
  auto &mol = at->getOwningMol();
  markConjAtomBonds(mol, at, conjAtomInfo(mol));
}

template <class Mol, class AtomRef>
int numBondsPlusLonePairs(const Mol &mol, AtomRef at) {
  int deg = totalDegree(mol, at);
  const auto atx = atomIndex(mol, at);
  for (const auto bond : atomBonds(mol, at)) {
    const auto bt = bondType(mol, bond);
    if (bt == BondType::ZERO ||
        (isDative(bt) && atx != endAtomIndex(mol, bond))) {
      --deg;
    }
  }

  const auto atomicNumber = atomicNum(mol, at);
  if (atomicNumber <= 1) {
    return deg;
  }
  int nouter = PeriodicTable::getTable()->getNouterElecs(atomicNumber);
  int totalVal = totalValence(mol, at);
  int chg = formalCharge(mol, at);

  int numFreeElectrons = nouter - (totalVal + chg);
  if (totalVal + nouter - chg < 8) {
    // we're below an octet, so we need to think
    // about radicals:
    int numRadicals = numRadicalElectrons(mol, at);
    int numLonePairs = (numFreeElectrons - numRadicals) / 2;
    return deg + numLonePairs + numRadicals;
  } else {
    int numLonePairs = numFreeElectrons / 2;
    return deg + numLonePairs;
  }
}

template <class Mol, class AtomRef>
bool atomHasConjugatedBond(const Mol &mol, AtomRef at) {
  for (const auto bnd : atomBonds(mol, at)) {
    if (bondIsConjugated(mol, bnd)) {
      return true;
    }
  }
  return false;
}

template <class Mol>
void setConjugation(Mol &mol) {
  // start with all bonds being marked unconjugated
  // except for aromatic bonds
  for (const auto bond : bonds(mol)) {
    setBondIsConjugated(mol, bond, bondIsAromatic(mol, bond));
  }

  const auto atomInfo = conjAtomInfo(mol);

  // loop over each atom and check if the bonds connecting to it can
  // be conjugated
  for (const auto atom : atoms(mol)) {
    markConjAtomBonds(mol, atom, atomInfo);
  }
}

template <class Mol>
void setHybridization(Mol &mol) {
  for (const auto atom : atoms(mol)) {
    if (atomicNum(mol, atom) == 0) {
      MolAccess::setHybridization(mol, atom, HybridizationType::UNSPECIFIED);
    } else {
      // if the stereo spec matches the coordination number, this is easy
      switch (chiralTag(mol, atom)) {
        case ChiralType::CHI_TETRAHEDRAL:
        case ChiralType::CHI_TETRAHEDRAL_CW:
        case ChiralType::CHI_TETRAHEDRAL_CCW:
          if (totalDegree(mol, atom) == 4) {
            MolAccess::setHybridization(mol, atom, HybridizationType::SP3);
            continue;
          }
          break;
        case ChiralType::CHI_SQUAREPLANAR:
          if (totalDegree(mol, atom) <= 4 && totalDegree(mol, atom) >= 2) {
            MolAccess::setHybridization(mol, atom, HybridizationType::SP2D);
            continue;
          }
          break;
        case ChiralType::CHI_TRIGONALBIPYRAMIDAL:
          if (totalDegree(mol, atom) <= 5 && totalDegree(mol, atom) >= 2) {
            MolAccess::setHybridization(mol, atom, HybridizationType::SP3D);
            continue;
          }
          break;
        case ChiralType::CHI_OCTAHEDRAL:
          if (totalDegree(mol, atom) <= 6 && totalDegree(mol, atom) >= 2) {
            MolAccess::setHybridization(mol, atom, HybridizationType::SP3D2);
            continue;
          }
          break;
        default:
          break;
      }
      // otherwise we have to do some work
      int norbs;
      // try to be smart for early elements, but for later
      // ones just use the degree
      // FIX: we should probably also be using the degree for metals
      if (atomicNum(mol, atom) < 89) {
        norbs = numBondsPlusLonePairs(mol, atom);
      } else {
        norbs = totalDegree(mol, atom);
      }
      switch (norbs) {
        case 0:
          // This occurs for things like Na+
          MolAccess::setHybridization(mol, atom, HybridizationType::S);
          break;
        case 1:
          MolAccess::setHybridization(mol, atom, HybridizationType::S);
          break;
        case 2:
          MolAccess::setHybridization(mol, atom, HybridizationType::SP);
          break;
        case 3:
          MolAccess::setHybridization(mol, atom, HybridizationType::SP2);
          break;
        case 4:
          // potentially SP3, but we'll set it down to SP2
          // if we have a conjugated bond (like the second O
          // in O=CO)
          // we'll also avoid setting the hybridization down to
          // SP2 in the case of an atom with degree higher than 3
          // (e.g. things like CP1(C)=CC=CN=C1C, where the P
          //   has norbs = 4, and a conjugated bond, but clearly should
          //   not be SP2)
          // This is Issue276
          if (totalDegree(mol, atom) > 3 || !atomHasConjugatedBond(mol, atom)) {
            MolAccess::setHybridization(mol, atom, HybridizationType::SP3);
          } else {
            MolAccess::setHybridization(mol, atom, HybridizationType::SP2);
          }
          break;
        case 5:
          MolAccess::setHybridization(mol, atom, HybridizationType::SP3D);
          break;
        case 6:
          MolAccess::setHybridization(mol, atom, HybridizationType::SP3D2);
          break;
        default:
          MolAccess::setHybridization(mol, atom,
                                      HybridizationType::UNSPECIFIED);
      }
    }
  }
}
}  // namespace

namespace MolOps {
bool atomHasConjugatedBond(const Atom *at) {
  PRECONDITION(at, "bad atom");
  return RDKit::atomHasConjugatedBond(at->getOwningMol(), at);
}

void setConjugation(ROMol &mol) { RDKit::setConjugation(mol); }

void setHybridization(ROMol &mol) { RDKit::setHybridization(mol); }
}  // end of namespace MolOps

namespace v2 {
namespace MolOps {
bool atomHasConjugatedBond(const RDMol &mol, unsigned int atomIdx) {
  return RDKit::atomHasConjugatedBond(mol, atomindex_t(atomIdx));
}

void setConjugation(RDMol &mol) { RDKit::setConjugation(mol); }

void setHybridization(RDMol &mol) { RDKit::setHybridization(mol); }
}  // namespace MolOps
}  // namespace v2
}  // end of namespace RDKit
