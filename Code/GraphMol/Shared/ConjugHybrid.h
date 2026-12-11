//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/ConjugHybrid.h
//! The bodies of setConjugation, setHybridization, and atomHasConjugatedBond,
//! templates over the molecule type. ConjugHybrid.cpp builds them for ROMol
//! and V2/ConjugHybrid.cpp for v2's molecule, each after including its
//! handle specializations.
#ifndef RD_SHARED_CONJUGHYBRID_H
#define RD_SHARED_CONJUGHYBRID_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Shared/MolHandles.h>

#include <span>
#include <vector>

namespace RDKit::Shared::ConjugHybrid {
using ChiralType = Atom::ChiralType;
using HybridizationType = Atom::HybridizationType;
using BondType = Bond::BondType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

struct ConjAtomInfo {
  unsigned int numSubstituents;
  bool isCandidate;
};

template <class Mol, class AtomRef>
bool isAtomConjugCand(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> at(mol, atomRef);
  const auto atomicNumber = at.getAtomicNum();
  // return false for neutral atoms where the current valence exceeds the
  // minimal valence for the atom. logic: if we're hypervalent we aren't
  // conjugated
  const auto &vals = PeriodicTable::getTable()->getValenceList(atomicNumber);
  if (!at.getFormalCharge() && vals.front() >= 0 &&
      at.getTotalValence() > static_cast<unsigned int>(vals.front())) {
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
          (nouter == 6 && at.getTotalDegree() < 2u)) &&
         at.countAtomElec() > 0;
}

template <class Mol>
std::vector<ConjAtomInfo> conjAtomInfo(const Mol &mol) {
  const MolHandle molecule(mol);
  std::vector<ConjAtomInfo> atomInfo;
  atomInfo.reserve(molecule.getNumAtoms());
  for (const auto atom : molecule.atoms()) {
    const auto isCandidate = isAtomConjugCand(mol, atom.descriptor());
    atomInfo.push_back({isCandidate ? atom.getTotalDegree() : 0u, isCandidate});
  }
  return atomInfo;
}

template <class Mol, class AtomRef>
void markConjAtomBonds(Mol &mol, AtomRef atomRef,
                       const std::span<const ConjAtomInfo> atomInfo) {
  const AtomHandle<Mol> at(mol, atomRef);
  const auto atx = at.getIdx();
  const auto &info = atomInfo[atx];
  if (!info.isCandidate) {
    return;
  }

  // make sure that have either 2 or 3 substitutions on this atom
  if ((info.numSubstituents < 2) || (info.numSubstituents > 3)) {
    return;
  }

  for (const auto bnd1 : at.bonds()) {
    if (bnd1.getValenceContrib(at) < 1.5 ||
        !atomInfo[bnd1.getOtherAtomIdx(atx)].isCandidate) {
      continue;
    }
    for (const auto bnd2 : at.bonds()) {
      if (bnd1 == bnd2) {
        continue;
      }
      const auto &at2Info = atomInfo[bnd2.getOtherAtomIdx(atx)];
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

template <class Mol, class AtomRef>
int numBondsPlusLonePairs(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> at(mol, atomRef);
  int deg = at.getTotalDegree();
  const auto atx = at.getIdx();
  for (const auto bond : at.bonds()) {
    const auto bt = bond.getBondType();
    if (bt == BondType::ZERO || (isDative(bt) && atx != bond.getEndAtomIdx())) {
      --deg;
    }
  }

  const auto atomicNumber = at.getAtomicNum();
  if (atomicNumber <= 1) {
    return deg;
  }
  int nouter = PeriodicTable::getTable()->getNouterElecs(atomicNumber);
  int totalVal = at.getTotalValence();
  int chg = at.getFormalCharge();

  int numFreeElectrons = nouter - (totalVal + chg);
  if (totalVal + nouter - chg < 8) {
    // we're below an octet, so we need to think
    // about radicals:
    int numRadicals = at.getNumRadicalElectrons();
    int numLonePairs = (numFreeElectrons - numRadicals) / 2;
    return deg + numLonePairs + numRadicals;
  } else {
    int numLonePairs = numFreeElectrons / 2;
    return deg + numLonePairs;
  }
}

template <class Mol, class AtomRef>
bool atomHasConjugatedBond(const Mol &mol, AtomRef atomRef) {
  const AtomHandle<const Mol> at(mol, atomRef);
  for (const auto bnd : at.bonds()) {
    if (bnd.getIsConjugated()) {
      return true;
    }
  }
  return false;
}

template <class Mol>
void setConjugation(Mol &mol) {
  const MolHandle molecule(mol);
  // start with all bonds being marked unconjugated
  // except for aromatic bonds
  for (const auto bond : molecule.bonds()) {
    bond.setIsConjugated(bond.getIsAromatic());
  }

  const auto atomInfo = conjAtomInfo(mol);

  // loop over each atom and check if the bonds connecting to it can
  // be conjugated
  for (const auto atom : molecule.atoms()) {
    markConjAtomBonds(mol, atom.descriptor(), atomInfo);
  }
}

template <class Mol>
void setHybridization(Mol &mol) {
  const MolHandle molecule(mol);
  for (const auto atom : molecule.atoms()) {
    if (atom.getAtomicNum() == 0) {
      atom.setHybridization(HybridizationType::UNSPECIFIED);
    } else {
      // if the stereo spec matches the coordination number, this is easy
      switch (atom.getChiralTag()) {
        case ChiralType::CHI_TETRAHEDRAL:
        case ChiralType::CHI_TETRAHEDRAL_CW:
        case ChiralType::CHI_TETRAHEDRAL_CCW:
          if (atom.getTotalDegree() == 4) {
            atom.setHybridization(HybridizationType::SP3);
            continue;
          }
          break;
        case ChiralType::CHI_SQUAREPLANAR:
          if (atom.getTotalDegree() <= 4 && atom.getTotalDegree() >= 2) {
            atom.setHybridization(HybridizationType::SP2D);
            continue;
          }
          break;
        case ChiralType::CHI_TRIGONALBIPYRAMIDAL:
          if (atom.getTotalDegree() <= 5 && atom.getTotalDegree() >= 2) {
            atom.setHybridization(HybridizationType::SP3D);
            continue;
          }
          break;
        case ChiralType::CHI_OCTAHEDRAL:
          if (atom.getTotalDegree() <= 6 && atom.getTotalDegree() >= 2) {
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
        norbs = numBondsPlusLonePairs(mol, atom.descriptor());
      } else {
        norbs = atom.getTotalDegree();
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
          if (atom.getTotalDegree() > 3 ||
              !atomHasConjugatedBond(mol, atom.descriptor())) {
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
}
}  // namespace
}  // namespace RDKit::Shared::ConjugHybrid

#endif
