//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDMolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/PeriodicTable.h>

#include <cstdint>
#include <span>
#include <vector>

namespace RDKit {
namespace v2 {
// local utility namespace:
namespace {
using AtomEnums::ChiralType;
using AtomEnums::HybridizationType;
using BondEnums::BondType;

struct ConjAtomInfo {
  unsigned int numSubstituents;
  bool isCandidate;
};

std::span<const uint32_t> atomBonds(const RDMol &mol, uint32_t atomIdx) {
  auto [begin, end] = mol.getAtomBonds(atomIdx);
  return {begin, end};
}

bool isDative(BondType bt) {
  return bt == BondType::DATIVE || bt == BondType::DATIVEL ||
         bt == BondType::DATIVER || bt == BondType::DATIVEONE;
}

bool isAtomConjugCand(const RDMol &mol, uint32_t atomIdx) {
  const AtomData &at = mol.getAtom(atomIdx);
  // return false for neutral atoms where the current valence exceeds the
  // minimal valence for the atom. logic: if we're hypervalent we aren't
  // conjugated
  const auto &vals =
      PeriodicTable::getTable()->getValenceList(at.getAtomicNum());
  if (!at.getFormalCharge() && vals.front() >= 0 &&
      mol.getAtomValence(atomIdx) > static_cast<unsigned int>(vals.front())) {
    return false;
  }
  // the second check here is for Issue211, where the c-P bonds in
  // Pc1ccccc1 were being marked as conjugated.  This caused the P atom
  // itself to be SP2 hybridized.  This is wrong.  For now we'll do a quick
  // hack and forbid this check from adding conjugation to anything out of
  // the first row of the periodic table.  (Conjugation in aromatic rings
  // has already been attended to, so this is safe.)
  int nouter = PeriodicTable::getTable()->getNouterElecs(at.getAtomicNum());
  return ((at.getAtomicNum() <= 10) || (nouter != 5 && nouter != 6) ||
          (nouter == 6 && mol.getAtomDegree(atomIdx) < 2u)) &&
         MolOps::countAtomElec(mol, atomIdx) > 0;
}

void markConjAtomBonds(RDMol &mol, uint32_t atomIdx,
                       const std::span<const ConjAtomInfo> atomInfo) {
  const auto &info = atomInfo[atomIdx];
  if (!info.isCandidate) {
    return;
  }

  // make sure that have either 2 or 3 substitutions on this atom
  if ((info.numSubstituents < 2) || (info.numSubstituents > 3)) {
    return;
  }

  const auto bonds = atomBonds(mol, atomIdx);
  for (const auto bondIdx1 : bonds) {
    BondData &bnd1 = mol.getBond(bondIdx1);
    if (bnd1.getTwiceValenceContrib(atomIdx) < 3 ||
        !atomInfo[bnd1.getOtherAtomIdx(atomIdx)].isCandidate) {
      continue;
    }
    for (const auto bondIdx2 : bonds) {
      if (bondIdx1 == bondIdx2) {
        continue;
      }
      BondData &bnd2 = mol.getBond(bondIdx2);
      const auto &at2Info = atomInfo[bnd2.getOtherAtomIdx(atomIdx)];
      if (at2Info.numSubstituents > 3) {
        continue;
      }
      if (at2Info.isCandidate) {
        bnd1.setIsConjugated(true);
        bnd2.setIsConjugated(true);
      }
    }
  }
}

int numBondsPlusLonePairs(const RDMol &mol, uint32_t atomIdx) {
  const AtomData &atom = mol.getAtom(atomIdx);
  int deg = mol.getAtomDegree(atomIdx);

  for (const auto bondIdx : atomBonds(mol, atomIdx)) {
    const BondData &bond = mol.getBond(bondIdx);
    if (bond.getBondType() == BondType::ZERO ||
        (isDative(bond.getBondType()) && atomIdx != bond.getEndAtomIdx())) {
      --deg;
    }
  }

  if (atom.getAtomicNum() <= 1) {
    return deg;
  }
  int nouter = PeriodicTable::getTable()->getNouterElecs(atom.getAtomicNum());
  int totalValence = mol.getAtomValence(atomIdx);
  int chg = atom.getFormalCharge();

  int numFreeElectrons = nouter - (totalValence + chg);
  if (totalValence + nouter - chg < 8) {
    // we're below an octet, so we need to think
    // about radicals:
    int numRadicals = atom.getNumRadicalElectrons();
    int numLonePairs = (numFreeElectrons - numRadicals) / 2;
    return deg + numLonePairs + numRadicals;
  } else {
    int numLonePairs = numFreeElectrons / 2;
    return deg + numLonePairs;
  }
}
}  // namespace

namespace MolOps {
bool atomHasConjugatedBond(const RDMol &mol, unsigned int atomIdx) {
  for (const auto bondIdx : atomBonds(mol, atomIdx)) {
    if (mol.getBond(bondIdx).getIsConjugated()) {
      return true;
    }
  }
  return false;
}

void setConjugation(RDMol &mol) {
  // start with all bonds being marked unconjugated
  // except for aromatic bonds
  for (BondData &bond : mol.getBondDataVector()) {
    bond.setIsConjugated(bond.getIsAromatic());
  }

  std::vector<ConjAtomInfo> atomInfo;
  atomInfo.reserve(mol.getNumAtoms());
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    const auto isCandidate = isAtomConjugCand(mol, atomIdx);
    atomInfo.push_back(
        {isCandidate ? mol.getAtomDegree(atomIdx) : 0u, isCandidate});
  }

  // loop over each atom and check if the bonds connecting to it can
  // be conjugated
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    markConjAtomBonds(mol, atomIdx, atomInfo);
  }
}

void setHybridization(RDMol &mol) {
  for (uint32_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
    AtomData &atom = mol.getAtom(atomIdx);
    if (atom.getAtomicNum() == 0) {
      atom.setHybridization(HybridizationType::UNSPECIFIED);
      continue;
    }
    // if the stereo spec matches the coordination number, this is easy
    const auto totalDegree = mol.getAtomDegree(atomIdx);
    switch (atom.getChiralTag()) {
      case ChiralType::CHI_TETRAHEDRAL:
      case ChiralType::CHI_TETRAHEDRAL_CW:
      case ChiralType::CHI_TETRAHEDRAL_CCW:
        if (totalDegree == 4) {
          atom.setHybridization(HybridizationType::SP3);
          continue;
        }
        break;
      case ChiralType::CHI_SQUAREPLANAR:
        if (totalDegree <= 4 && totalDegree >= 2) {
          atom.setHybridization(HybridizationType::SP2D);
          continue;
        }
        break;
      case ChiralType::CHI_TRIGONALBIPYRAMIDAL:
        if (totalDegree <= 5 && totalDegree >= 2) {
          atom.setHybridization(HybridizationType::SP3D);
          continue;
        }
        break;
      case ChiralType::CHI_OCTAHEDRAL:
        if (totalDegree <= 6 && totalDegree >= 2) {
          atom.setHybridization(HybridizationType::SP3D2);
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
    if (atom.getAtomicNum() < 89) {
      norbs = numBondsPlusLonePairs(mol, atomIdx);
    } else {
      norbs = totalDegree;
    }
    switch (norbs) {
      case 0:
        // This occurs for things like Na+
        atom.setHybridization(HybridizationType::S);
        break;
      case 1:
        atom.setHybridization(HybridizationType::S);
        break;
      case 2:
        atom.setHybridization(HybridizationType::SP);
        break;
      case 3:
        atom.setHybridization(HybridizationType::SP2);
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
        if (totalDegree > 3 || !atomHasConjugatedBond(mol, atomIdx)) {
          atom.setHybridization(HybridizationType::SP3);
        } else {
          atom.setHybridization(HybridizationType::SP2);
        }
        break;
      case 5:
        atom.setHybridization(HybridizationType::SP3D);
        break;
      case 6:
        atom.setHybridization(HybridizationType::SP3D2);
        break;
      default:
        atom.setHybridization(HybridizationType::UNSPECIFIED);
    }
  }
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
