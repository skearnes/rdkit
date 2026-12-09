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
//! MolAccessor specialization.
#ifndef RD_SHARED_CONJUGHYBRID_H
#define RD_SHARED_CONJUGHYBRID_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Shared/MolAccessor.h>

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
bool isAtomConjugCand(const Mol &mol, AtomRef at) {
  using A = MolAccessor<Mol>;
  const auto atomicNumber = A::atomicNum(mol, at);
  // return false for neutral atoms where the current valence exceeds the
  // minimal valence for the atom. logic: if we're hypervalent we aren't
  // conjugated
  const auto &vals = PeriodicTable::getTable()->getValenceList(atomicNumber);
  if (!A::formalCharge(mol, at) && vals.front() >= 0 &&
      A::totalValence(mol, at) > static_cast<unsigned int>(vals.front())) {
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
          (nouter == 6 && A::totalDegree(mol, at) < 2u)) &&
         A::countAtomElec(mol, at) > 0;
}

template <class Mol>
std::vector<ConjAtomInfo> conjAtomInfo(const Mol &mol) {
  using A = MolAccessor<Mol>;
  std::vector<ConjAtomInfo> atomInfo;
  atomInfo.reserve(A::numAtoms(mol));
  for (const auto atom : A::atoms(mol)) {
    const auto isCandidate = isAtomConjugCand(mol, atom);
    atomInfo.push_back(
        {isCandidate ? A::totalDegree(mol, atom) : 0u, isCandidate});
  }
  return atomInfo;
}

template <class Mol, class AtomRef>
void markConjAtomBonds(Mol &mol, AtomRef at,
                       const std::span<const ConjAtomInfo> atomInfo) {
  using A = MolAccessor<Mol>;
  const auto atx = A::atomIndex(mol, at);
  const auto &info = atomInfo[atx];
  if (!info.isCandidate) {
    return;
  }

  // make sure that have either 2 or 3 substitutions on this atom
  if ((info.numSubstituents < 2) || (info.numSubstituents > 3)) {
    return;
  }

  for (const auto bnd1 : A::atomBonds(mol, at)) {
    if (A::valenceContrib(mol, bnd1, at) < 1.5 ||
        !atomInfo[A::otherAtomIndex(mol, bnd1, atx)].isCandidate) {
      continue;
    }
    for (const auto bnd2 : A::atomBonds(mol, at)) {
      if (bnd1 == bnd2) {
        continue;
      }
      const auto &at2Info = atomInfo[A::otherAtomIndex(mol, bnd2, atx)];
      if (at2Info.numSubstituents > 3) {
        continue;
      }
      if (at2Info.isCandidate) {
        A::setBondIsConjugated(mol, bnd1, true);
        A::setBondIsConjugated(mol, bnd2, true);
      }
    }
  }
}

template <class Mol, class AtomRef>
int numBondsPlusLonePairs(const Mol &mol, AtomRef at) {
  using A = MolAccessor<Mol>;
  int deg = A::totalDegree(mol, at);
  const auto atx = A::atomIndex(mol, at);
  for (const auto bond : A::atomBonds(mol, at)) {
    const auto bt = A::bondType(mol, bond);
    if (bt == BondType::ZERO ||
        (isDative(bt) && atx != A::endAtomIndex(mol, bond))) {
      --deg;
    }
  }

  const auto atomicNumber = A::atomicNum(mol, at);
  if (atomicNumber <= 1) {
    return deg;
  }
  int nouter = PeriodicTable::getTable()->getNouterElecs(atomicNumber);
  int totalVal = A::totalValence(mol, at);
  int chg = A::formalCharge(mol, at);

  int numFreeElectrons = nouter - (totalVal + chg);
  if (totalVal + nouter - chg < 8) {
    // we're below an octet, so we need to think
    // about radicals:
    int numRadicals = A::numRadicalElectrons(mol, at);
    int numLonePairs = (numFreeElectrons - numRadicals) / 2;
    return deg + numLonePairs + numRadicals;
  } else {
    int numLonePairs = numFreeElectrons / 2;
    return deg + numLonePairs;
  }
}

template <class Mol, class AtomRef>
bool atomHasConjugatedBond(const Mol &mol, AtomRef at) {
  using A = MolAccessor<Mol>;
  for (const auto bnd : A::atomBonds(mol, at)) {
    if (A::bondIsConjugated(mol, bnd)) {
      return true;
    }
  }
  return false;
}

template <class Mol>
void setConjugation(Mol &mol) {
  using A = MolAccessor<Mol>;
  // start with all bonds being marked unconjugated
  // except for aromatic bonds
  for (const auto bond : A::bonds(mol)) {
    A::setBondIsConjugated(mol, bond, A::bondIsAromatic(mol, bond));
  }

  const auto atomInfo = conjAtomInfo(mol);

  // loop over each atom and check if the bonds connecting to it can
  // be conjugated
  for (const auto atom : A::atoms(mol)) {
    markConjAtomBonds(mol, atom, atomInfo);
  }
}

template <class Mol>
void setHybridization(Mol &mol) {
  using A = MolAccessor<Mol>;
  for (const auto atom : A::atoms(mol)) {
    if (A::atomicNum(mol, atom) == 0) {
      A::setHybridization(mol, atom, HybridizationType::UNSPECIFIED);
    } else {
      // if the stereo spec matches the coordination number, this is easy
      switch (A::chiralTag(mol, atom)) {
        case ChiralType::CHI_TETRAHEDRAL:
        case ChiralType::CHI_TETRAHEDRAL_CW:
        case ChiralType::CHI_TETRAHEDRAL_CCW:
          if (A::totalDegree(mol, atom) == 4) {
            A::setHybridization(mol, atom, HybridizationType::SP3);
            continue;
          }
          break;
        case ChiralType::CHI_SQUAREPLANAR:
          if (A::totalDegree(mol, atom) <= 4 &&
              A::totalDegree(mol, atom) >= 2) {
            A::setHybridization(mol, atom, HybridizationType::SP2D);
            continue;
          }
          break;
        case ChiralType::CHI_TRIGONALBIPYRAMIDAL:
          if (A::totalDegree(mol, atom) <= 5 &&
              A::totalDegree(mol, atom) >= 2) {
            A::setHybridization(mol, atom, HybridizationType::SP3D);
            continue;
          }
          break;
        case ChiralType::CHI_OCTAHEDRAL:
          if (A::totalDegree(mol, atom) <= 6 &&
              A::totalDegree(mol, atom) >= 2) {
            A::setHybridization(mol, atom, HybridizationType::SP3D2);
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
      if (A::atomicNum(mol, atom) < 89) {
        norbs = numBondsPlusLonePairs(mol, atom);
      } else {
        norbs = A::totalDegree(mol, atom);
      }
      switch (norbs) {
        case 0:
          // This occurs for things like Na+
          A::setHybridization(mol, atom, HybridizationType::S);
          break;
        case 1:
          A::setHybridization(mol, atom, HybridizationType::S);
          break;
        case 2:
          A::setHybridization(mol, atom, HybridizationType::SP);
          break;
        case 3:
          A::setHybridization(mol, atom, HybridizationType::SP2);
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
          if (A::totalDegree(mol, atom) > 3 ||
              !atomHasConjugatedBond(mol, atom)) {
            A::setHybridization(mol, atom, HybridizationType::SP3);
          } else {
            A::setHybridization(mol, atom, HybridizationType::SP2);
          }
          break;
        case 5:
          A::setHybridization(mol, atom, HybridizationType::SP3D);
          break;
        case 6:
          A::setHybridization(mol, atom, HybridizationType::SP3D2);
          break;
        default:
          A::setHybridization(mol, atom, HybridizationType::UNSPECIFIED);
      }
    }
  }
}
}  // namespace
}  // namespace RDKit::Shared::ConjugHybrid

#endif
