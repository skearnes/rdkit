//
//  Copyright (C) 2012-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/Invariant.h>
#include <GraphMol/GraphMol.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Subgraphs/Subgraphs.h>
#include "MolDescriptors.h"
#include "ConnectivityDescriptors.h"
#include "DescriptorTemplates.h"

namespace RDKit {
using Shared::AtomHandle;
using Shared::MolHandle;
namespace Descriptors {
namespace detail {
template <class Mol>
void hkDeltas(MolHandle<Mol> mol, std::vector<double> &deltas, bool force) {
  PRECONDITION(deltas.size() >= mol.getNumAtoms(), "bad vector size");
  if constexpr (storesResults<Mol>) {
    if (!force && mol.hasProp(common_properties::_connectivityHKDeltas)) {
      mol.mol().getProp(common_properties::_connectivityHKDeltas, deltas);
      return;
    }
  }
  const PeriodicTable *tbl = PeriodicTable::getTable();
  for (const auto at : mol.atoms()) {
    unsigned int n = at->getAtomicNum();
    if (n <= 1) {
      deltas[at->getIdx()] = 0;
    } else if (n <= 10) {
      deltas[at->getIdx()] = tbl->getNouterElecs(n) - at->getTotalNumHs();
    } else {
      deltas[at->getIdx()] =
          double(tbl->getNouterElecs(n) - at->getTotalNumHs()) /
          (n - tbl->getNouterElecs(n) - 1);
    }
    if (deltas[at->getIdx()] != 0.0) {
      deltas[at->getIdx()] = 1. / sqrt(deltas[at->getIdx()]);
    }
  }
  if constexpr (storesResults<Mol>) {
    mol.mol().setProp(common_properties::_connectivityHKDeltas, deltas, true);
  }
}

template <class Mol>
void nVals(MolHandle<Mol> mol, std::vector<double> &nVs, bool force) {
  PRECONDITION(nVs.size() >= mol.getNumAtoms(), "bad vector size");
  if constexpr (storesResults<Mol>) {
    if (!force && mol.hasProp(common_properties::_connectivityNVals)) {
      mol.mol().getProp(common_properties::_connectivityNVals, nVs);
      return;
    }
  }
  const PeriodicTable *tbl = PeriodicTable::getTable();
  for (const auto at : mol.atoms()) {
    double v = tbl->getNouterElecs(at->getAtomicNum()) - at->getTotalNumHs();
    if (v != 0.0) {
      v = 1. / sqrt(v);
    }
    nVs[at->getIdx()] = v;
  }
  if constexpr (storesResults<Mol>) {
    mol.mol().setProp(common_properties::_connectivityNVals, nVs, true);
  }
}

void hkDeltas(const ROMol &mol, std::vector<double> &deltas, bool force) {
  hkDeltas(MolHandle(mol), deltas, force);
}

template <class Mol>
double getAlpha(const AtomHandle<Mol> atom, bool &found) {
  double res = 0.0;
  found = false;
  switch (atom.getAtomicNum()) {
    case 1:
      res = 0.0;
      found = true;
      break;
    case 6:
      switch (atom.getHybridization()) {
        case Atom::SP:
          res = -0.22;
          found = true;
          break;
        case Atom::SP2:
          res = -0.13;
          found = true;
          break;
        default:
          res = 0.00;
          found = true;
      };
      break;
    case 7:
      switch (atom.getHybridization()) {
        case Atom::SP:
          res = -0.29;
          found = true;
          break;
        case Atom::SP2:
          res = -0.20;
          found = true;
          break;
        default:
          res = -0.04;
          found = true;
          break;
      };
      break;
    case 8:
      switch (atom.getHybridization()) {
        case Atom::SP2:
          res = -0.20;
          found = true;
          break;
        default:
          res = -0.04;
          found = true;
          break;
      };
      break;
    case 9:
      res = -0.07;
      found = true;
      break;
    case 15:
      switch (atom.getHybridization()) {
        case Atom::SP2:
          res = 0.30;
          found = true;
          break;
        default:
          res = 0.43;
          found = true;
          break;
      };
      break;
    case 16:
      switch (atom.getHybridization()) {
        case Atom::SP2:
          res = 0.22;
          found = true;
          break;
        default:
          res = 0.35;
          found = true;
          break;
      };
      break;
    case 17:
      res = 0.29;
      found = true;
      break;
    case 35:
      res = 0.48;
      found = true;
      break;
    case 53:
      res = 0.73;
      found = true;
      break;
    default:
      break;
  }
  return res;
}
}  // namespace detail

namespace {
template <class Mol>
double calcChiNv(MolHandle<Mol> mol, unsigned int n, bool force) {
  std::vector<double> hkDs(mol.getNumAtoms());
  detail::hkDeltas(mol, hkDs, force);
  PATH_LIST ps = findAllPathsOfLengthN(mol.mol(), n + 1, false);
  double res = 0.0;
  for (const auto &p : ps) {
    TEST_ASSERT(p.size() == n + 1);
    double accum = 1.0;
    for (unsigned int i = 0; i < n; ++i) {
      accum *= hkDs[p[i]];
    }
    // only push on the last element if this isn't a ring; this was github 463:
    if (p[n] != p[0]) {
      accum *= hkDs[p[n]];
    }
    res += accum;
  }
  return res;
}
template <class Mol>
double calcChiNn(MolHandle<Mol> mol, unsigned int n, bool force) {
  std::vector<double> nVs(mol.getNumAtoms());
  detail::nVals(mol, nVs, force);
  PATH_LIST ps = findAllPathsOfLengthN(mol.mol(), n + 1, false);
  double res = 0.0;
  for (const auto &p : ps) {
    TEST_ASSERT(p.size() == n + 1);
    double accum = 1.0;
    for (unsigned int i = 0; i < n; ++i) {
      accum *= nVs[p[i]];
    }
    // only push on the last element if this isn't a ring; this was github 463:
    if (p[n] != p[0]) {
      accum *= nVs[p[n]];
    }

    res += accum;
  }
  return res;
}

template <class Mol>
double calcChi0v(MolHandle<Mol> mol, bool force) {
  std::vector<double> hkDs(mol.getNumAtoms());
  detail::hkDeltas(mol, hkDs, force);
  return std::accumulate(hkDs.begin(), hkDs.end(), 0.0);
}
template <class Mol>
double calcChi1v(MolHandle<Mol> mol, bool force) {
  std::vector<double> hkDs(mol.getNumAtoms());
  detail::hkDeltas(mol, hkDs, force);

  double res = 0.0;
  for (const auto bond : mol.bonds()) {
    res += hkDs[bond->getBeginAtomIdx()] * hkDs[bond->getEndAtomIdx()];
  }
  return res;
}
template <class Mol>
double calcChi2v(MolHandle<Mol> mol, bool force) {
  return calcChiNv(mol, 2, force);
}
template <class Mol>
double calcChi3v(MolHandle<Mol> mol, bool force) {
  return calcChiNv(mol, 3, force);
}
template <class Mol>
double calcChi4v(MolHandle<Mol> mol, bool force) {
  return calcChiNv(mol, 4, force);
}

template <class Mol>
double calcChi0n(MolHandle<Mol> mol, bool force) {
  std::vector<double> nVs(mol.getNumAtoms());
  detail::nVals(mol, nVs, force);
  return std::accumulate(nVs.begin(), nVs.end(), 0.0);
}
template <class Mol>
double calcChi1n(MolHandle<Mol> mol, bool force) {
  std::vector<double> nVs(mol.getNumAtoms());
  detail::nVals(mol, nVs, force);

  double res = 0.0;
  for (const auto bond : mol.bonds()) {
    res += nVs[bond->getBeginAtomIdx()] * nVs[bond->getEndAtomIdx()];
  }
  return res;
}
template <class Mol>
double calcChi2n(MolHandle<Mol> mol, bool force) {
  return calcChiNn(mol, 2, force);
}
template <class Mol>
double calcChi3n(MolHandle<Mol> mol, bool force) {
  return calcChiNn(mol, 3, force);
}
template <class Mol>
double calcChi4n(MolHandle<Mol> mol, bool force) {
  return calcChiNn(mol, 4, force);
}

template <class Mol>
double calcHallKierAlpha(MolHandle<Mol> mol,
                         std::vector<double> *atomContribs) {
  PRECONDITION(!atomContribs || atomContribs->size() >= mol.getNumAtoms(),
               "bad atomContribs vector");
  const PeriodicTable *tbl = PeriodicTable::getTable();
  double alphaSum = 0.0;
  double rC = tbl->getRb0(6);
  for (const auto at : mol.atoms()) {
    unsigned int n = at->getAtomicNum();
    if (!n) {
      continue;
    }
    bool found;
    double alpha = detail::getAlpha(at, found);
    if (!found) {
      double rA = tbl->getRb0(n);
      alpha = rA / rC - 1.0;
    }
    alphaSum += alpha;
    if (atomContribs) {
      (*atomContribs)[at->getIdx()] = alpha;
    }
  }
  return alphaSum;
}

double kappa1Helper(double P1, double A, double alpha) {
  double denom = P1 + alpha;
  double kappa = 0.0;
  if (denom) {
    kappa = (A + alpha) * (A + alpha - 1) * (A + alpha - 1) / (denom * denom);
  }
  return kappa;
}
double kappa2Helper(double P2, double A, double alpha) {
  double denom = (P2 + alpha) * (P2 + alpha);
  double kappa = 0.0;
  if (denom) {
    kappa = (A + alpha - 1) * (A + alpha - 2) * (A + alpha - 2) / denom;
  }
  return kappa;
}
double kappa3Helper(double P3, int A, double alpha) {
  double denom = (P3 + alpha) * (P3 + alpha);
  double kappa = 0.0;
  if (denom) {
    if (A % 2) {
      kappa = (A + alpha - 1) * (A + alpha - 3) * (A + alpha - 3) / denom;
    } else {
      kappa = (A + alpha - 2) * (A + alpha - 3) * (A + alpha - 3) / denom;
    }
  }
  return kappa;
}

template <class Mol>
double calcKappa1(MolHandle<Mol> mol) {
  double P1 = mol.getNumBonds();
  double A = mol.mol().getNumHeavyAtoms();
  double alpha = calcHallKierAlpha(mol, nullptr);
  double kappa = kappa1Helper(P1, A, alpha);
  return kappa;
}
template <class Mol>
double calcKappa2(MolHandle<Mol> mol) {
  PATH_LIST ps = findAllPathsOfLengthN(mol.mol(), 2);
  double P2 = ps.size();
  double A = mol.mol().getNumHeavyAtoms();
  double alpha = calcHallKierAlpha(mol, nullptr);
  double kappa = kappa2Helper(P2, A, alpha);
  return kappa;
}
template <class Mol>
double calcKappa3(MolHandle<Mol> mol) {
  double P3 = findAllPathsOfLengthN(mol.mol(), 3).size();
  int A = mol.mol().getNumHeavyAtoms();
  double alpha = calcHallKierAlpha(mol, nullptr);
  double kappa = kappa3Helper(P3, A, alpha);
  return kappa;
}
template <class Mol>
double calcPhi(MolHandle<Mol> mol) {
  if (!mol.mol().getNumHeavyAtoms()) {
    return 0.0;
  }
  auto alpha = calcHallKierAlpha(mol, nullptr);
  auto P1 = mol.getNumBonds();
  auto A = mol.mol().getNumHeavyAtoms();
  auto kappa1 = kappa1Helper(P1, A, alpha);
  auto P2 = findAllPathsOfLengthN(mol.mol(), 2).size();
  auto kappa2 = kappa2Helper(P2, A, alpha);
  auto Phi = kappa1 * kappa2 / A;
  return Phi;
}
}  // end of anonymous namespace

double calcChi0v(const ROMol &mol, bool force) {
  return calcChi0v(MolHandle(mol), force);
}
double calcChi0v(const RDMol &mol, bool force) {
  return calcChi0v(MolHandle(mol), force);
}

double calcChi1v(const ROMol &mol, bool force) {
  return calcChi1v(MolHandle(mol), force);
}
double calcChi1v(const RDMol &mol, bool force) {
  return calcChi1v(MolHandle(mol), force);
}

double calcChi2v(const ROMol &mol, bool force) {
  return calcChi2v(MolHandle(mol), force);
}
double calcChi2v(const RDMol &mol, bool force) {
  return calcChi2v(MolHandle(mol), force);
}

double calcChi3v(const ROMol &mol, bool force) {
  return calcChi3v(MolHandle(mol), force);
}
double calcChi3v(const RDMol &mol, bool force) {
  return calcChi3v(MolHandle(mol), force);
}

double calcChi4v(const ROMol &mol, bool force) {
  return calcChi4v(MolHandle(mol), force);
}
double calcChi4v(const RDMol &mol, bool force) {
  return calcChi4v(MolHandle(mol), force);
}

double calcChiNv(const ROMol &mol, unsigned int n, bool force) {
  return calcChiNv(MolHandle(mol), n, force);
}
double calcChiNv(const RDMol &mol, unsigned int n, bool force) {
  return calcChiNv(MolHandle(mol), n, force);
}

double calcChi0n(const ROMol &mol, bool force) {
  return calcChi0n(MolHandle(mol), force);
}
double calcChi0n(const RDMol &mol, bool force) {
  return calcChi0n(MolHandle(mol), force);
}

double calcChi1n(const ROMol &mol, bool force) {
  return calcChi1n(MolHandle(mol), force);
}
double calcChi1n(const RDMol &mol, bool force) {
  return calcChi1n(MolHandle(mol), force);
}

double calcChi2n(const ROMol &mol, bool force) {
  return calcChi2n(MolHandle(mol), force);
}
double calcChi2n(const RDMol &mol, bool force) {
  return calcChi2n(MolHandle(mol), force);
}

double calcChi3n(const ROMol &mol, bool force) {
  return calcChi3n(MolHandle(mol), force);
}
double calcChi3n(const RDMol &mol, bool force) {
  return calcChi3n(MolHandle(mol), force);
}

double calcChi4n(const ROMol &mol, bool force) {
  return calcChi4n(MolHandle(mol), force);
}
double calcChi4n(const RDMol &mol, bool force) {
  return calcChi4n(MolHandle(mol), force);
}

double calcChiNn(const ROMol &mol, unsigned int n, bool force) {
  return calcChiNn(MolHandle(mol), n, force);
}
double calcChiNn(const RDMol &mol, unsigned int n, bool force) {
  return calcChiNn(MolHandle(mol), n, force);
}

double calcHallKierAlpha(const ROMol &mol, std::vector<double> *atomContribs) {
  return calcHallKierAlpha(MolHandle(mol), atomContribs);
}
double calcHallKierAlpha(const RDMol &mol, std::vector<double> *atomContribs) {
  return calcHallKierAlpha(MolHandle(mol), atomContribs);
}

double calcKappa1(const ROMol &mol) { return calcKappa1(MolHandle(mol)); }
double calcKappa1(const RDMol &mol) { return calcKappa1(MolHandle(mol)); }

double calcKappa2(const ROMol &mol) { return calcKappa2(MolHandle(mol)); }
double calcKappa2(const RDMol &mol) { return calcKappa2(MolHandle(mol)); }

double calcKappa3(const ROMol &mol) { return calcKappa3(MolHandle(mol)); }
double calcKappa3(const RDMol &mol) { return calcKappa3(MolHandle(mol)); }

double calcPhi(const ROMol &mol) { return calcPhi(MolHandle(mol)); }
double calcPhi(const RDMol &mol) { return calcPhi(MolHandle(mol)); }
}  // end of namespace Descriptors
}  // namespace RDKit
