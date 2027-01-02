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
#include <GraphMol/MolAccess.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/PartialCharges/GasteigerCharges.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include "MolDescriptors.h"
#include "MiscDescriptors.h"

#include <cmath>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit {
using Shared::MolHandle;
namespace Descriptors {

double calcHeavyAtomMolWt(const ROMol &mol) { return calcAMW(mol, true); }
double calcHeavyAtomMolWt(const RDMol &mol) { return calcAMW(mol, true); }

namespace {
template <class Mol>
int calcNumValenceElectrons(MolHandle<Mol> mol) {
  const auto *tbl = PeriodicTable::getTable();
  int res = 0;
  for (const auto atom : mol.atoms()) {
    res += tbl->getNouterElecs(atom->getAtomicNum()) - atom->getFormalCharge() +
           static_cast<int>(atom->getTotalNumHs());
  }
  return res;
}

template <class Mol>
unsigned int calcNumRadicalElectrons(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto atom : mol.atoms()) {
    res += atom->getNumRadicalElectrons();
  }
  return res;
}

template <class Mol>
PartialCharges calcPartialCharges(MolHandle<Mol> mol) {
  if(mol.getNumAtoms() == 0) {
    return {{}, -500, 500, 500, 500};
  }
  
  PartialCharges charges { {}, -500, 500, 500, 500 };
  std::vector<double> chgs(mol.getNumAtoms(), 0.0);
  computeGasteigerCharges(mol.mol(), chgs);

  for (auto chg : chgs) {
    if(!std::isnan(chg)) { // retain nans
      charges.minPartialCharge = std::min(charges.minPartialCharge, chg);
      charges.maxPartialCharge = std::max(charges.maxPartialCharge, chg); 
    } else {
      charges.minPartialCharge = chg;
      charges.maxPartialCharge = chg;
    }
  }
  
  charges.charges.swap(chgs);
  double v1 = std::fabs(charges.minPartialCharge);
  double v2 = std::fabs(charges.maxPartialCharge);
  charges.maxAbsPartialCharge = std::max(v1,v2);
  charges.minAbsPartialCharge = std::min(v1,v2);
  return charges;
}
}  // namespace

int calcNumValenceElectrons(const ROMol &mol) {
  return calcNumValenceElectrons(MolHandle(mol));
}
int calcNumValenceElectrons(const RDMol &mol) {
  return calcNumValenceElectrons(MolHandle(mol));
}

unsigned int calcNumRadicalElectrons(const ROMol &mol) {
  return calcNumRadicalElectrons(MolHandle(mol));
}
unsigned int calcNumRadicalElectrons(const RDMol &mol) {
  return calcNumRadicalElectrons(MolHandle(mol));
}

PartialCharges calcPartialCharges(const ROMol &mol) {
  return calcPartialCharges(MolHandle(mol));
}
PartialCharges calcPartialCharges(const RDMol &mol) {
  return calcPartialCharges(MolHandle(mol));
}

double calcMaxPartialCharge(const ROMol &mol) {
  return calcPartialCharges(mol).maxPartialCharge;
}
double calcMaxPartialCharge(const RDMol &mol) {
  return calcPartialCharges(mol).maxPartialCharge;
}

double calcMinPartialCharge(const ROMol &mol) {
  return calcPartialCharges(mol).minPartialCharge;
}
double calcMinPartialCharge(const RDMol &mol) {
  return calcPartialCharges(mol).minPartialCharge;
}

double calcMaxAbsPartialCharge(const ROMol &mol) {
  return calcPartialCharges(mol).maxAbsPartialCharge;
}
double calcMaxAbsPartialCharge(const RDMol &mol) {
  return calcPartialCharges(mol).maxAbsPartialCharge;
}

double calcMinAbsPartialCharge(const ROMol &mol) {
  return calcPartialCharges(mol).minAbsPartialCharge;
}
double calcMinAbsPartialCharge(const RDMol &mol) {
  return calcPartialCharges(mol).minAbsPartialCharge;
}

namespace {
template <class Mol>
double calcFpDensityMorgan(MolHandle<Mol> mol, unsigned int radius) {
  auto numHeavyAtoms = mol.mol().getNumHeavyAtoms();
  if (!numHeavyAtoms) {
    return 0.0;
  }
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(radius));
  std::unique_ptr<SparseIntVect<std::uint64_t>> fp(
      fpg->getSparseCountFingerprint(mol.mol()));
  return static_cast<double>(fp->getNonzeroElements().size()) / numHeavyAtoms;
}
}  // namespace

double calcFpDensityMorgan(const ROMol &mol, unsigned int radius) {
  return calcFpDensityMorgan(MolHandle(mol), radius);
}
double calcFpDensityMorgan(const RDMol &mol, unsigned int radius) {
  return calcFpDensityMorgan(MolHandle(mol), radius);
}

}  // namespace Descriptors
}  // namespace RDKit
