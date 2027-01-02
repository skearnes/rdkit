//
//  Copyright (C) 2026 Glysade LLC and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include "DescriptorTemplates.h"
#include "EState.h"
#include "MolSurf.h"

#include <algorithm>
#include <cmath>

namespace RDKit {
using Shared::MolHandle;
namespace Descriptors {

// These default bins were chosen using the PP3K solubility data set so that
// each bin has approximately the same number of atoms.
const std::vector<double> estateBins = {-0.390, 0.290, 0.717, 1.165, 1.540,
                                        1.807,  2.05,  4.69,  9.17,  15.0};
const std::vector<double> vsaEStateBins = {4.78, 5.00, 5.410, 5.740, 6.00,
                                           6.07, 6.45, 7.00,  11.0};

namespace {
unsigned int principalQuantumNumber(unsigned int atNum) {
  if (atNum <= 2) {
    return 1;
  } else if (atNum <= 10) {
    return 2;
  } else if (atNum <= 18) {
    return 3;
  } else if (atNum <= 36) {
    return 4;
  } else if (atNum <= 54) {
    return 5;
  } else if (atNum <= 86) {
    return 6;
  }
  return 7;
}

template <class Mol>
std::vector<double> labuteContribs(const Mol &mol) {
  std::vector<double> Vi(mol.getNumAtoms(), 0.0);
  double hContrib = 0.0;
  getLabuteAtomContribs(mol, Vi, hContrib, true, true);
  return Vi;
}

template <class Mol>
std::vector<double> calcEStateIndices(MolHandle<Mol> mol) {
  const unsigned int nAtoms = mol.getNumAtoms();
  std::vector<double> Is(nAtoms, 0.0);
  if (!nAtoms) {
    return Is;
  }
  const auto *tbl = PeriodicTable::getTable();
  for (const auto at : mol.atoms()) {
    auto d = at->getDegree();
    if (d > 0) {
      auto atNum = at->getAtomicNum();
      double dv = static_cast<int>(tbl->getNouterElecs(atNum)) -
                  static_cast<int>(at->getTotalNumHs());
      double N = principalQuantumNumber(atNum);
      Is[at->getIdx()] = (4. / (N * N) * dv + 1) / d;
    }
  }
  const bool useBO = false;
  std::vector<double> matrix;
  const double *dists = detail::getDistanceMat(mol, useBO, nullptr, matrix);
  std::vector<double> accum(nAtoms, 0.0);
  for (unsigned int i = 0; i < nAtoms; ++i) {
    for (unsigned int j = i + 1; j < nAtoms; ++j) {
      double p = dists[i * nAtoms + j] + 1;
      if (p < 1e6) {
        double tmp = (Is[i] - Is[j]) / (p * p);
        accum[i] += tmp;
        accum[j] -= tmp;
      }
    }
  }
  for (unsigned int i = 0; i < nAtoms; ++i) {
    accum[i] += Is[i];
  }
  return accum;
}

template <class Mol>
EStates calcEStates(MolHandle<Mol> mol) {
  auto estates = calcEStateIndices(mol);

  if(estates.empty()) {
    return {};
  }

  EStates res { estates, estates[0], estates[0], std::fabs(estates[0]), std::fabs(estates[0]) };
  
  for(auto estate : estates) {
    res.maxEState = std::max(res.maxEState, estate);
    res.minEState = std::min(res.minEState, estate);
    estate = std::fabs(estate);
    res.maxAbsEState = std::max(res.maxAbsEState, estate);
    res.minAbsEState = std::min(res.minAbsEState, estate);
  }
  return res;
}

template <class Mol>
double calcMaxEStateIndex(MolHandle<Mol> mol) {
  auto vals = calcEStateIndices(mol);
  if (vals.empty()) {
    return 0.0;
  }
  return *std::max_element(vals.begin(), vals.end());
}

template <class Mol>
double calcMinEStateIndex(MolHandle<Mol> mol) {
  auto vals = calcEStateIndices(mol);
  if (vals.empty()) {
    return 0.0;
  }
  return *std::min_element(vals.begin(), vals.end());
}

template <class Mol>
double calcMaxAbsEStateIndex(MolHandle<Mol> mol) {
  auto vals = calcEStateIndices(mol);
  if (vals.empty()) {
    return 0.0;
  }
  double res = std::fabs(vals[0]);
  for (auto v : vals) {
    res = std::max(res, std::fabs(v));
  }
  return res;
}

template <class Mol>
double calcMinAbsEStateIndex(MolHandle<Mol> mol) {
  auto vals = calcEStateIndices(mol);
  if (vals.empty()) {
    return 0.0;
  }
  double res = std::fabs(vals[0]);
  for (auto v : vals) {
    res = std::min(res, std::fabs(v));
  }
  return res;
}

template <class Mol>
std::vector<double> calcEState_VSA(MolHandle<Mol> mol,
                                   const std::vector<double> *bins) {
  if (!bins) {
    bins = &estateBins;
  }
  auto propContribs = calcEStateIndices(mol);
  auto volContribs = labuteContribs(mol.mol());
  std::vector<double> res(bins->size() + 1, 0.0);
  for (unsigned int i = 0; i < propContribs.size(); ++i) {
    auto nbin = std::upper_bound(bins->begin(), bins->end(), propContribs[i]) -
                bins->begin();
    res[nbin] += volContribs[i];
  }
  return res;
}

template <class Mol>
std::vector<double> calcVSA_EState(MolHandle<Mol> mol,
                                   const std::vector<double> *bins) {
  if (!bins) {
    bins = &vsaEStateBins;
  }
  auto propContribs = calcEStateIndices(mol);
  auto volContribs = labuteContribs(mol.mol());
  std::vector<double> res(bins->size() + 1, 0.0);
  for (unsigned int i = 0; i < propContribs.size(); ++i) {
    auto nbin = std::upper_bound(bins->begin(), bins->end(), volContribs[i]) -
                bins->begin();
    res[nbin] += propContribs[i];
  }
  return res;
}
}  // namespace

std::vector<double> calcEStateIndices(const ROMol &mol) {
  return calcEStateIndices(MolHandle(mol));
}
std::vector<double> calcEStateIndices(const RDMol &mol) {
  return calcEStateIndices(MolHandle(mol));
}

EStates calcEStates(const ROMol &mol) { return calcEStates(MolHandle(mol)); }
EStates calcEStates(const RDMol &mol) { return calcEStates(MolHandle(mol)); }

double calcMaxEStateIndex(const ROMol &mol) {
  return calcMaxEStateIndex(MolHandle(mol));
}
double calcMaxEStateIndex(const RDMol &mol) {
  return calcMaxEStateIndex(MolHandle(mol));
}

double calcMinEStateIndex(const ROMol &mol) {
  return calcMinEStateIndex(MolHandle(mol));
}
double calcMinEStateIndex(const RDMol &mol) {
  return calcMinEStateIndex(MolHandle(mol));
}

double calcMaxAbsEStateIndex(const ROMol &mol) {
  return calcMaxAbsEStateIndex(MolHandle(mol));
}
double calcMaxAbsEStateIndex(const RDMol &mol) {
  return calcMaxAbsEStateIndex(MolHandle(mol));
}

double calcMinAbsEStateIndex(const ROMol &mol) {
  return calcMinAbsEStateIndex(MolHandle(mol));
}
double calcMinAbsEStateIndex(const RDMol &mol) {
  return calcMinAbsEStateIndex(MolHandle(mol));
}

std::vector<double> calcEState_VSA(const ROMol &mol,
                                   const std::vector<double> *bins) {
  return calcEState_VSA(MolHandle(mol), bins);
}
std::vector<double> calcEState_VSA(const RDMol &mol,
                                   const std::vector<double> *bins) {
  return calcEState_VSA(MolHandle(mol), bins);
}

std::vector<double> calcVSA_EState(const ROMol &mol,
                                   const std::vector<double> *bins) {
  return calcVSA_EState(MolHandle(mol), bins);
}
std::vector<double> calcVSA_EState(const RDMol &mol,
                                   const std::vector<double> *bins) {
  return calcVSA_EState(MolHandle(mol), bins);
}

}  // namespace Descriptors
}  // namespace RDKit
