//  Copyright (C) 2014-2025 Greg Landrum and other RDKit contributors

//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <cmath>

#include <RDGeneral/Invariant.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConformer.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/ForceFieldHelpers/TorsionBonds.h>
#include <ForceField/MMFF/Params.h>
#include <ForceField/MMFF/Contribs.h>
#include "AtomTyper.h"
#include "Builder.h"

namespace RDKit {
using Shared::AtomHandle;
using Shared::MolHandle;
namespace MMFF {
using namespace ForceFields::MMFF;

namespace Tools {
namespace {
// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
template <class Mol>
void addBonds(MolHandle<Mol> mol, MMFFMolProperties *mmffMolProperties,
              ForceFields::ForceField *field) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  double totalBondStretchEnergy = 0.0;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "B O N D   S T R E T C H I N G\n\n"
                 "------ATOMS------   ATOM TYPES   FF     BOND     IDEAL       "
                 "                 FORCE\n"
                 "  I        J          I    J   CLASS   LENGTH   LENGTH    "
                 "DIFF.    ENERGY   CONSTANT\n"
                 "-------------------------------------------------------------"
                 "------------------------"
              << std::endl;
    }
  }

  auto contrib = std::make_unique<BondStretchContrib>(field);
  bool hasContrib = false;
  for (const auto bond : mol.bonds()) {
    unsigned int idx1 = bond->getBeginAtomIdx();
    unsigned int idx2 = bond->getEndAtomIdx();
    unsigned int bondType;
    MMFFBond mmffBondParams;
    if (mmffMolProperties->getMMFFBondStretchParams(mol.mol(), idx1, idx2,
                                                    bondType, mmffBondParams)) {
      contrib->addTerm(idx1, idx2, &mmffBondParams);
      hasContrib = true;
      if (mmffMolProperties->getMMFFVerbosity()) {
        unsigned int iAtomType = mmffMolProperties->getMMFFAtomType(idx1);
        unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(idx2);
        const auto iAtom = bond->getBeginAtom();
        const auto jAtom = bond->getEndAtom();
        const double dist = field->distance(idx1, idx2);
        const double bondStretchEnergy = MMFF::Utils::calcBondStretchEnergy(
            mmffBondParams.r0, mmffBondParams.kb, dist);
        if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
          oStream << std::left << std::setw(2) << iAtom->getSymbol() << " #"
                  << std::setw(5) << idx1 + 1 << std::setw(2)
                  << jAtom->getSymbol() << " #" << std::setw(5) << idx2 + 1
                  << std::right << std::setw(5) << iAtomType << std::setw(5)
                  << jAtomType << std::setw(6) << bondType << "  " << std::fixed
                  << std::setprecision(3) << std::setw(9) << dist
                  << std::setw(9) << mmffBondParams.r0 << std::setw(9)
                  << dist - mmffBondParams.r0 << std::setw(10)
                  << bondStretchEnergy << std::setw(10) << mmffBondParams.kb
                  << std::endl;
        }
        totalBondStretchEnergy += bondStretchEnergy;
      }
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL BOND STRETCH ENERGY      =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalBondStretchEnergy
            << std::endl;
  }
  if (hasContrib) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

}  // namespace

void addBonds(const ROMol &mol, MMFFMolProperties *mmffMolProperties,
              ForceFields::ForceField *field) {
  addBonds(MolHandle(mol), mmffMolProperties, field);
}
void addBonds(const RDMol &mol, MMFFMolProperties *mmffMolProperties,
              ForceFields::ForceField *field) {
  addBonds(MolHandle(mol), mmffMolProperties, field);
}

unsigned int twoBitCellPos(unsigned int N, int i, int j) {
  if (j < i) {
    std::swap(i, j);
  }

  return i * (N - 1) - (i - 1) * i / 2 + j;
}

void setTwoBitCell(boost::shared_array<std::uint8_t> &res, unsigned int pos,
                   std::uint8_t value) {
  res[pos] = value;
}

std::uint8_t getTwoBitCell(boost::shared_array<std::uint8_t> &res,
                           unsigned int pos) {
  return res[pos];
}

namespace {
// ------------------------------------------------------------------------
//
// the two-bit matrix returned by this contains:
//   0: if atoms i and j are directly connected
//   1: if atoms i and j are connected via an atom
//   2: if atoms i and j are in a 1,4 relationship
//   3: otherwise
//
// ------------------------------------------------------------------------
template <class Mol>
boost::shared_array<std::uint8_t> buildNeighborMatrix(MolHandle<Mol> mol) {
  const std::uint8_t RELATION_1_X_INIT = RELATION_1_X | (RELATION_1_X << 2) |
                                         (RELATION_1_X << 4) |
                                         (RELATION_1_X << 6);
  unsigned int nAtoms = mol.getNumAtoms();
  unsigned nTwoBitCells = nAtoms * (nAtoms + 1) / 2;
  boost::shared_array<std::uint8_t> res(new std::uint8_t[nTwoBitCells]);
  std::memset(res.get(), RELATION_1_X_INIT, nTwoBitCells);

  constexpr bool useBO = false;
  constexpr bool useAtomWts = false;
  auto dmat = MolOps::getDistanceMat(mol, useBO, useAtomWts);
  for (unsigned i = 0; i < nAtoms; ++i) {
    setTwoBitCell(res, twoBitCellPos(nAtoms, i, i), RELATION_1_X);
    for (unsigned j = i + 1; j < nAtoms; ++j) {
      if (dmat[i * nAtoms + j] == 1.0) {
        setTwoBitCell(res, twoBitCellPos(nAtoms, i, j), RELATION_1_2);
      } else if (dmat[i * nAtoms + j] == 2.0) {
        setTwoBitCell(res, twoBitCellPos(nAtoms, i, j), RELATION_1_3);
      } else if (dmat[i * nAtoms + j] == 3.0) {
        setTwoBitCell(res, twoBitCellPos(nAtoms, i, j), RELATION_1_4);
      } else if (dmat[i * nAtoms + j] < 1e7) {
        // the distance matrix sets the distance to 1e8 for atoms that have no
        // connecting path, so here we know that there's at least a connection
        setTwoBitCell(res, twoBitCellPos(nAtoms, i, j), RELATION_1_X);
      }
    }
  }
  return res;
}

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
template <class Mol>
void addAngles(MolHandle<Mol> mol, MMFFMolProperties *mmffMolProperties,
               ForceFields::ForceField *field) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  unsigned int idx[3];
  const MMFFPropCollection *mmffProp = DefaultParameters::getMMFFProp();

  unsigned int nAtoms = mol.getNumAtoms();
  double totalAngleBendEnergy = 0.0;
  RDGeom::PointPtrVect points;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "A N G L E   B E N D I N G\n\n"
                 "-----------ATOMS-----------    ATOM TYPES      FF    VALENCE "
                 "   IDEAL                          FORCE\n"
                 "  I        J        K          I    J    K   CLASS    ANGLE  "
                 "   ANGLE      DIFF.    ENERGY   CONSTANT\n"
                 "-------------------------------------------------------------"
                 "-----------------------------------------"
              << std::endl;
    }
    points = field->positions();
  }
  auto contrib = std::make_unique<AngleBendContrib>(field);
  bool hasContrib = false;
  for (idx[1] = 0; idx[1] < nAtoms; ++idx[1]) {
    const auto jAtom = mol.getAtomWithIdx(idx[1]);
    if (jAtom->getDegree() == 1) {
      continue;
    }
    unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(idx[1]);
    const MMFFProp *mmffPropParamsCentralAtom = (*mmffProp)(jAtomType);
    auto nbrs = mol.atomNeighbors(jAtom);
    for (auto nbr1 = nbrs.begin(); nbr1 != nbrs.end(); ++nbr1) {
      const auto iAtom = *nbr1;
      idx[0] = iAtom->getIdx();
      for (auto nbr2 = std::ranges::next(nbr1); nbr2 != nbrs.end(); ++nbr2) {
        const auto kAtom = *nbr2;
        idx[2] = kAtom->getIdx();
        unsigned int angleType;
        MMFFAngle mmffAngleParams;
        if (mmffMolProperties->getMMFFAngleBendParams(mol.mol(), idx[0], idx[1],
                                                      idx[2], angleType,
                                                      mmffAngleParams)) {
          hasContrib = true;
          contrib->addTerm(idx[0], idx[1], idx[2], &mmffAngleParams,
                           mmffPropParamsCentralAtom);
          if (mmffMolProperties->getMMFFVerbosity()) {
            unsigned int iAtomType = mmffMolProperties->getMMFFAtomType(idx[0]);
            unsigned int kAtomType = mmffMolProperties->getMMFFAtomType(idx[2]);
            const RDGeom::Point3D p1((*(points[idx[0]]))[0],
                                     (*(points[idx[0]]))[1],
                                     (*(points[idx[0]]))[2]);
            const RDGeom::Point3D p2((*(points[idx[1]]))[0],
                                     (*(points[idx[1]]))[1],
                                     (*(points[idx[1]]))[2]);
            const RDGeom::Point3D p3((*(points[idx[2]]))[0],
                                     (*(points[idx[2]]))[1],
                                     (*(points[idx[2]]))[2]);
            const double cosTheta = MMFF::Utils::calcCosTheta(
                p1, p2, p3, field->distance(idx[0], idx[1]),
                field->distance(idx[1], idx[2]));
            const double theta = RAD2DEG * acos(cosTheta);
            const double angleBendEnergy = MMFF::Utils::calcAngleBendEnergy(
                mmffAngleParams.theta0, mmffAngleParams.ka,
                mmffPropParamsCentralAtom->linh, cosTheta);
            if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
              oStream << std::left << std::setw(2) << iAtom->getSymbol() << " #"
                      << std::setw(5) << idx[0] + 1 << std::setw(2)
                      << jAtom->getSymbol() << " #" << std::setw(5)
                      << idx[1] + 1 << std::setw(2) << kAtom->getSymbol()
                      << " #" << std::setw(5) << idx[2] + 1 << std::right
                      << std::setw(5) << iAtomType << std::setw(5) << jAtomType
                      << std::setw(5) << kAtomType << std::setw(6) << angleType
                      << "  " << std::fixed << std::setprecision(3)
                      << std::setw(10) << theta << std::setw(10)
                      << mmffAngleParams.theta0 << std::setw(10)
                      << theta - mmffAngleParams.theta0 << std::setw(10)
                      << angleBendEnergy << std::setw(10) << mmffAngleParams.ka
                      << std::endl;
            }
            totalAngleBendEnergy += angleBendEnergy;
          }
        }
      }
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL ANGLE BEND ENERGY        =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalAngleBendEnergy
            << std::endl;
  }
  if (hasContrib) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
template <class Mol>
void addStretchBend(MolHandle<Mol> mol, MMFFMolProperties *mmffMolProperties,
                    ForceFields::ForceField *field) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  unsigned int idx[3];
  const MMFFPropCollection *mmffProp = DefaultParameters::getMMFFProp();

  unsigned int nAtoms = mol.getNumAtoms();
  double totalStretchBendEnergy = 0.0;
  RDGeom::PointPtrVect points;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "S T R E T C H   B E N D I N G\n\n"
                 "-----------ATOMS-----------    ATOM TYPES      FF    VALENCE "
                 "    DELTA     DELTA     DELTA               F CON\n"
                 "  I        J        K          I    J    K   CLASS    ANGLE  "
                 "    ANGLE     R(I,J)    R(J,K)   ENERGY    I-J (J-K)\n"
                 "-------------------------------------------------------------"
                 "-----------------------------------------------------"
              << std::endl;
    }
    points = field->positions();
  }

  auto contrib = std::make_unique<StretchBendContrib>(field);
  bool contribAdded = false;

  for (idx[1] = 0; idx[1] < nAtoms; ++idx[1]) {
    const auto jAtom = mol.getAtomWithIdx(idx[1]);
    if (jAtom->getDegree() == 1) {
      continue;
    }
    unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(idx[1]);
    const MMFFProp *mmffPropParamsCentralAtom = (*mmffProp)(jAtomType);
    if (mmffPropParamsCentralAtom->linh) {
      continue;
    }
    unsigned int i = 0;
    for (const auto iAtom : mol.atomNeighbors(jAtom)) {
      unsigned int j = 0;
      for (const auto kAtom : mol.atomNeighbors(jAtom)) {
        if (j < (i + 1)) {
          ++j;
          continue;
        }
        idx[0] = iAtom->getIdx();
        idx[2] = kAtom->getIdx();
        unsigned int stretchBendType;
        MMFFStbn mmffStbnParams;
        MMFFBond mmffBondParams[2];
        MMFFAngle mmffAngleParams;
        if (mmffMolProperties->getMMFFStretchBendParams(
                mol.mol(), idx[0], idx[1], idx[2], stretchBendType,
                mmffStbnParams, mmffBondParams, mmffAngleParams)) {
          contribAdded = true;
          contrib->addTerm(idx[0], idx[1], idx[2], &mmffStbnParams,
                           &mmffAngleParams, &mmffBondParams[0],
                           &mmffBondParams[1]);
          if (mmffMolProperties->getMMFFVerbosity()) {
            unsigned int iAtomType = mmffMolProperties->getMMFFAtomType(idx[0]);
            unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(idx[1]);
            unsigned int kAtomType = mmffMolProperties->getMMFFAtomType(idx[2]);
            const double dist1 = field->distance(idx[0], idx[1]);
            const double dist2 = field->distance(idx[1], idx[2]);
            const RDGeom::Point3D p1((*(points[idx[0]]))[0],
                                     (*(points[idx[0]]))[1],
                                     (*(points[idx[0]]))[2]);
            const RDGeom::Point3D p2((*(points[idx[1]]))[0],
                                     (*(points[idx[1]]))[1],
                                     (*(points[idx[1]]))[2]);
            const RDGeom::Point3D p3((*(points[idx[2]]))[0],
                                     (*(points[idx[2]]))[1],
                                     (*(points[idx[2]]))[2]);
            const double cosTheta =
                MMFF::Utils::calcCosTheta(p1, p2, p3, dist1, dist2);
            const double theta = RAD2DEG * acos(cosTheta);
            const std::pair<double, double> forceConstants =
                MMFF::Utils::calcStbnForceConstants(&mmffStbnParams);
            const std::pair<double, double> stretchBendEnergies =
                MMFF::Utils::calcStretchBendEnergy(
                    dist1 - mmffBondParams[0].r0, dist2 - mmffBondParams[1].r0,
                    theta - mmffAngleParams.theta0, forceConstants);
            if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
              if (!isDoubleZero(forceConstants.first)) {
                oStream << std::left << std::setw(2) << iAtom->getSymbol()
                        << " #" << std::setw(5) << idx[0] + 1 << std::setw(2)
                        << jAtom->getSymbol() << " #" << std::setw(5)
                        << idx[1] + 1 << std::setw(2) << kAtom->getSymbol()
                        << " #" << std::setw(5) << idx[2] + 1 << std::right
                        << std::setw(5) << iAtomType << std::setw(5)
                        << jAtomType << std::setw(5) << kAtomType
                        << std::setw(6) << stretchBendType << "  " << std::fixed
                        << std::setprecision(3) << std::setw(10) << theta
                        << std::setw(10) << theta - mmffAngleParams.theta0
                        << std::setw(10) << dist1 - mmffBondParams[0].r0
                        << std::setw(10) << dist2 - mmffBondParams[1].r0
                        << std::setw(10) << stretchBendEnergies.first
                        << std::setw(10) << mmffStbnParams.kbaIJK << std::endl;
              }
              if (!isDoubleZero(forceConstants.second)) {
                oStream << std::left << std::setw(2) << kAtom->getSymbol()
                        << " #" << std::setw(5) << idx[2] + 1 << std::setw(2)
                        << jAtom->getSymbol() << " #" << std::setw(5)
                        << idx[1] + 1 << std::setw(2) << iAtom->getSymbol()
                        << " #" << std::setw(5) << idx[0] + 1 << std::right
                        << std::setw(5) << kAtomType << std::setw(5)
                        << jAtomType << std::setw(5) << iAtomType
                        << std::setw(6) << stretchBendType << "  " << std::fixed
                        << std::setprecision(3) << std::setw(10) << theta
                        << std::setw(10) << theta - mmffAngleParams.theta0
                        << std::setw(10) << dist1 - mmffBondParams[0].r0
                        << std::setw(10) << dist2 - mmffBondParams[1].r0
                        << std::setw(10) << stretchBendEnergies.second
                        << std::setw(10) << mmffStbnParams.kbaKJI << std::endl;
              }
            }
            totalStretchBendEnergy +=
                (stretchBendEnergies.first + stretchBendEnergies.second);
          }
        }
        ++j;
      }
      ++i;
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL STRETCH-BEND ENERGY      =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalStretchBendEnergy
            << std::endl;
  }
  if (contribAdded) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

template <class Mol>
void addOop(MolHandle<Mol> mol, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  unsigned int idx[4];
  unsigned int atomType[4];
  unsigned int n[4];
  AtomHandle<Mol> atom[4];

  double totalOopBendEnergy = 0.0;
  RDGeom::PointPtrVect points;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "O U T - O F - P L A N E   B E N D I N G\n\n"
                 "--------------ATOMS---------------         ATOM TYPES        "
                 " OOP                FORCE\n"
                 "  I        J        K        L          I    J    K    L     "
                 "ANGLE    ENERGY   CONSTANT\n"
                 "-------------------------------------------------------------"
                 "-----------------------------"
              << std::endl;
    }
    points = field->positions();
  }
  bool hasContrib = false;
  auto contrib = std::make_unique<OopBendContrib>(field);
  for (idx[1] = 0; idx[1] < mol.getNumAtoms(); ++idx[1]) {
    atom[1] = mol.getAtomWithIdx(idx[1]);
    if (atom[1]->getDegree() != 3) {
      continue;
    }
    atomType[1] = mmffMolProperties->getMMFFAtomType(idx[1]);
    unsigned int i = 0;
    for (const auto nbr : mol.atomNeighbors(atom[1])) {
      atom[i] = nbr;
      idx[i] = atom[i]->getIdx();
      atomType[i] = mmffMolProperties->getMMFFAtomType(idx[i]);
      if (!i) {
        ++i;
      }
      ++i;
    }
    MMFFOop mmffOopParams;
    // if no parameters could be found, we exclude this term (SURDOX02)
    if (!(mmffMolProperties->getMMFFOopBendParams(
            mol.mol(), idx[0], idx[1], idx[2], idx[3], mmffOopParams))) {
      continue;
    }
    for (unsigned int i = 0; i < 3; ++i) {
      n[1] = 1;
      switch (i) {
        case 0:
          n[0] = 0;
          n[2] = 2;
          n[3] = 3;
          break;

        case 1:
          n[0] = 0;
          n[2] = 3;
          n[3] = 2;
          break;

        case 2:
          n[0] = 2;
          n[2] = 3;
          n[3] = 0;
          break;
      }
      contrib->addTerm(idx[n[0]], idx[n[1]], idx[n[2]], idx[n[3]],
                       &mmffOopParams);
      hasContrib = true;
      if (mmffMolProperties->getMMFFVerbosity()) {
        const RDGeom::Point3D p1((*(points[idx[n[0]]]))[0],
                                 (*(points[idx[n[0]]]))[1],
                                 (*(points[idx[n[0]]]))[2]);
        const RDGeom::Point3D p2((*(points[idx[n[1]]]))[0],
                                 (*(points[idx[n[1]]]))[1],
                                 (*(points[idx[n[1]]]))[2]);
        const RDGeom::Point3D p3((*(points[idx[n[2]]]))[0],
                                 (*(points[idx[n[2]]]))[1],
                                 (*(points[idx[n[2]]]))[2]);
        const RDGeom::Point3D p4((*(points[idx[n[3]]]))[0],
                                 (*(points[idx[n[3]]]))[1],
                                 (*(points[idx[n[3]]]))[2]);
        const double chi = MMFF::Utils::calcOopChi(p1, p2, p3, p4);
        const double oopBendEnergy =
            MMFF::Utils::calcOopBendEnergy(chi, mmffOopParams.koop);
        if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
          oStream << std::left << std::setw(2) << atom[0]->getSymbol() << " #"
                  << std::setw(5) << idx[n[0]] + 1 << std::setw(2)
                  << atom[1]->getSymbol() << " #" << std::setw(5)
                  << idx[n[1]] + 1 << std::setw(2) << atom[2]->getSymbol()
                  << " #" << std::setw(5) << idx[n[2]] + 1 << std::setw(2)
                  << atom[3]->getSymbol() << " #" << std::setw(5)
                  << idx[n[3]] + 1 << std::right << std::setw(5)
                  << atomType[n[0]] << std::setw(5) << atomType[n[1]]
                  << std::setw(5) << atomType[n[2]] << std::setw(5)
                  << atomType[n[3]] << std::fixed << std::setprecision(3)
                  << std::setw(10) << chi << std::setw(10) << oopBendEnergy
                  << std::setw(10) << mmffOopParams.koop << std::endl;
        }
        totalOopBendEnergy += oopBendEnergy;
      }
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL OUT-OF-PLANE BEND ENERGY =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalOopBendEnergy
            << std::endl;
  }
  if (hasContrib) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

}  // namespace

boost::shared_array<std::uint8_t> buildNeighborMatrix(const ROMol &mol) {
  return buildNeighborMatrix(MolHandle(mol));
}
boost::shared_array<std::uint8_t> buildNeighborMatrix(const RDMol &mol) {
  return buildNeighborMatrix(MolHandle(mol));
}

void addAngles(const ROMol &mol, MMFFMolProperties *mmffMolProperties,
               ForceFields::ForceField *field) {
  addAngles(MolHandle(mol), mmffMolProperties, field);
}
void addAngles(const RDMol &mol, MMFFMolProperties *mmffMolProperties,
               ForceFields::ForceField *field) {
  addAngles(MolHandle(mol), mmffMolProperties, field);
}

void addStretchBend(const ROMol &mol, MMFFMolProperties *mmffMolProperties,
                    ForceFields::ForceField *field) {
  addStretchBend(MolHandle(mol), mmffMolProperties, field);
}
void addStretchBend(const RDMol &mol, MMFFMolProperties *mmffMolProperties,
                    ForceFields::ForceField *field) {
  addStretchBend(MolHandle(mol), mmffMolProperties, field);
}

void addOop(const ROMol &mol, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field) {
  addOop(MolHandle(mol), mmffMolProperties, field);
}
void addOop(const RDMol &mol, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field) {
  addOop(MolHandle(mol), mmffMolProperties, field);
}

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
const std::string DefaultTorsionBondSmarts::ds_string =
    "[!$(*#*)&!D1]~[!$(*#*)&!D1]";
boost::scoped_ptr<const ROMol> DefaultTorsionBondSmarts::ds_instance;

void DefaultTorsionBondSmarts::create() {
  ds_instance.reset(SmartsToMol(ds_string));
}

#ifdef RDK_BUILD_THREADSAFE_SSS
std::once_flag DefaultTorsionBondSmarts::ds_flag;
#endif
const ROMol *DefaultTorsionBondSmarts::query() {
#ifdef RDK_BUILD_THREADSAFE_SSS
  std::call_once(ds_flag, create);
#else
  static bool created = false;
  if (!created) {
    created = true;
    create();
  }
#endif
  return ds_instance.get();
}

namespace {
template <class Mol>
void addTorsions(MolHandle<Mol> mol, MMFFMolProperties *mmffMolProperties,
                 ForceFields::ForceField *field,
                 const std::string &torsionBondSmarts) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  double totalTorsionEnergy = 0.0;
  RDGeom::PointPtrVect points;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "T O R S I O N A L\n\n"
                 "--------------ATOMS---------------      ---ATOM TYPES---     "
                 "FF     TORSION              -----FORCE Params-----\n"
                 "  I        J        K        L          I    J    K    L   "
                 "CLASS     ANGLE    ENERGY       V1        V2        V3\n"
                 "-------------------------------------------------------------"
                 "-----------------------------------------------------"
              << std::endl;
    }
    points = field->positions();
  }
  auto contrib = std::make_unique<TorsionAngleContrib>(field);
  bool contribAdded = false;

  for (const auto &match :
       ForceFieldsHelper::findTorsionBonds<DefaultTorsionBondSmarts>(
           mol, torsionBondSmarts)) {
    TEST_ASSERT(match.size() == 2);
    int idx2 = match[0].second;
    int idx3 = match[1].second;
    const auto bond = mol.getBondBetweenAtoms(idx2, idx3);
    TEST_ASSERT(bond);
    const auto jAtom = mol.getAtomWithIdx(idx2);
    const auto kAtom = mol.getAtomWithIdx(idx3);
    if (((jAtom->getHybridization() == Atom::SP2) ||
         (jAtom->getHybridization() == Atom::SP3)) &&
        ((kAtom->getHybridization() == Atom::SP2) ||
         (kAtom->getHybridization() == Atom::SP3))) {
      for (const auto tBond1 : mol.atomBonds(jAtom)) {
        if (tBond1 != bond) {
          int idx1 = tBond1->getOtherAtomIdx(idx2);
          for (const auto tBond2 : mol.atomBonds(kAtom)) {
            if ((tBond2 != bond) && (tBond2 != tBond1)) {
              int idx4 = tBond2->getOtherAtomIdx(idx3);
              // make sure this isn't a three-membered ring:
              if (idx4 != idx1) {
                // we now have a torsion involving atoms (bonds):
                //  bIdx - (tBond1) - idx1 - (bond) - idx2 - (tBond2) - eIdx
                unsigned int torType;
                MMFFTor mmffTorParams;
                if (mmffMolProperties->getMMFFTorsionParams(
                        mol.mol(), idx1, idx2, idx3, idx4, torType,
                        mmffTorParams)) {
                  contrib->addTerm(idx1, idx2, idx3, idx4, &mmffTorParams);
                  contribAdded = true;
                  if (mmffMolProperties->getMMFFVerbosity()) {
                    const auto iAtom = mol.getAtomWithIdx(idx1);
                    const auto lAtom = mol.getAtomWithIdx(idx4);
                    unsigned int iAtomType =
                        mmffMolProperties->getMMFFAtomType(idx1);
                    unsigned int jAtomType =
                        mmffMolProperties->getMMFFAtomType(idx2);
                    unsigned int kAtomType =
                        mmffMolProperties->getMMFFAtomType(idx3);
                    unsigned int lAtomType =
                        mmffMolProperties->getMMFFAtomType(idx4);
                    const RDGeom::Point3D p1((*(points[idx1]))[0],
                                             (*(points[idx1]))[1],
                                             (*(points[idx1]))[2]);
                    const RDGeom::Point3D p2((*(points[idx2]))[0],
                                             (*(points[idx2]))[1],
                                             (*(points[idx2]))[2]);
                    const RDGeom::Point3D p3((*(points[idx3]))[0],
                                             (*(points[idx3]))[1],
                                             (*(points[idx3]))[2]);
                    const RDGeom::Point3D p4((*(points[idx4]))[0],
                                             (*(points[idx4]))[1],
                                             (*(points[idx4]))[2]);
                    const double cosPhi =
                        MMFF::Utils::calcTorsionCosPhi(p1, p2, p3, p4);
                    const double torsionEnergy = MMFF::Utils::calcTorsionEnergy(
                        mmffTorParams.V1, mmffTorParams.V2, mmffTorParams.V3,
                        cosPhi);
                    if (mmffMolProperties->getMMFFVerbosity() ==
                        MMFF_VERBOSITY_HIGH) {
                      oStream
                          << std::left << std::setw(2) << iAtom->getSymbol()
                          << " #" << std::setw(5) << idx1 + 1 << std::setw(2)
                          << jAtom->getSymbol() << " #" << std::setw(5)
                          << idx2 + 1 << std::setw(2) << kAtom->getSymbol()
                          << " #" << std::setw(5) << idx3 + 1 << std::setw(2)
                          << lAtom->getSymbol() << " #" << std::setw(5)
                          << idx4 + 1 << std::right << std::setw(5) << iAtomType
                          << std::setw(5) << jAtomType << std::setw(5)
                          << kAtomType << std::setw(5) << lAtomType
                          << std::setw(6) << torType << "  " << std::fixed
                          << std::setprecision(3) << std::setw(10)
                          << RAD2DEG * acos(cosPhi) << std::setw(10)
                          << torsionEnergy << std::setw(10) << mmffTorParams.V1
                          << std::setw(10) << mmffTorParams.V2 << std::setw(10)
                          << mmffTorParams.V3 << std::endl;
                    }
                    totalTorsionEnergy += torsionEnergy;
                  }
                }
              }
            }
          }
        }
      }
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL TORSIONAL ENERGY         =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalTorsionEnergy
            << std::endl;
  }
  if (contribAdded) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
template <class Mol>
void addVdW(MolHandle<Mol> mol, int confId,
            MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field,
            boost::shared_array<std::uint8_t> neighborMatrix,
            double nonBondedThresh, bool ignoreInterfragInteractions) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  INT_VECT fragMapping;
  if (ignoreInterfragInteractions) {
    MolOps::getMolFrags(mol, fragMapping);
  }

  unsigned int nAtoms = mol.getNumAtoms();
  double totalVdWEnergy = 0.0;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "V A N   D E R   W A A L S\n\n"
                 "------ATOMS------   ATOM TYPES                               "
                 "  WELL\n"
                 "  I        J          I    J    DISTANCE   ENERGY     R*     "
                 " DEPTH\n"
                 "-------------------------------------------------------------"
                 "-------"
              << std::endl;
    }
  }
  const auto conf = mol.getConformer(confId);
  auto contrib = std::make_unique<VdWContrib>(field);
  bool hasContrib = false;
  for (unsigned int i = 0; i < nAtoms; ++i) {
    for (unsigned int j = i + 1; j < nAtoms; ++j) {
      if (ignoreInterfragInteractions && (fragMapping[i] != fragMapping[j])) {
        continue;
      }
      if (getTwoBitCell(neighborMatrix, twoBitCellPos(nAtoms, i, j)) >=
          RELATION_1_4) {
        double dist = (conf->getAtomPos(i) - conf->getAtomPos(j)).length();
        if (dist > nonBondedThresh) {
          continue;
        }
        MMFFVdWRijstarEps mmffVdWConstants;
        if (mmffMolProperties->getMMFFVdWParams(i, j, mmffVdWConstants)) {
          contrib->addTerm(i, j, &mmffVdWConstants);
          hasContrib = true;
          if (mmffMolProperties->getMMFFVerbosity()) {
            const auto iAtom = mol.getAtomWithIdx(i);
            const auto jAtom = mol.getAtomWithIdx(j);
            const double vdWEnergy = MMFF::Utils::calcVdWEnergy(
                dist, mmffVdWConstants.R_ij_star, mmffVdWConstants.epsilon);
            if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
              unsigned int iAtomType = mmffMolProperties->getMMFFAtomType(i);
              unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(j);
              oStream << std::left << std::setw(2) << iAtom->getSymbol() << " #"
                      << std::setw(5) << i + 1 << std::setw(2)
                      << jAtom->getSymbol() << " #" << std::setw(5) << j + 1
                      << std::right << std::setw(5) << iAtomType << std::setw(5)
                      << jAtomType << "  " << std::fixed << std::setprecision(3)
                      << std::setw(9) << dist << std::setw(10) << vdWEnergy
                      << std::setw(9) << mmffVdWConstants.R_ij_star
                      << std::setw(9) << mmffVdWConstants.epsilon << std::endl;
            }
            totalVdWEnergy += vdWEnergy;
          }
        }
      }
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL VAN DER WAALS ENERGY     =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalVdWEnergy
            << std::endl;
  }
  if (hasContrib) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
template <class Mol>
void addEle(MolHandle<Mol> mol, int confId,
            MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field,
            boost::shared_array<std::uint8_t> neighborMatrix,
            double nonBondedThresh, bool ignoreInterfragInteractions) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  INT_VECT fragMapping;
  if (ignoreInterfragInteractions) {
    MolOps::getMolFrags(mol, fragMapping);
  }
  unsigned int nAtoms = mol.getNumAtoms();
  double totalEleEnergy = 0.0;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << "\n"
                 "E L E C T R O S T A T I C\n\n"
                 "------ATOMS------   ATOM TYPES\n"
                 "  I        J          I    J    DISTANCE   ENERGY\n"
                 "--------------------------------------------------"
              << std::endl;
    }
  }
  const auto conf = mol.getConformer(confId);
  double dielConst = mmffMolProperties->getMMFFDielectricConstant();
  std::uint8_t dielModel = mmffMolProperties->getMMFFDielectricModel();
  auto contrib = std::make_unique<EleContrib>(field);
  bool hasContrib = false;
  for (unsigned int i = 0; i < nAtoms; ++i) {
    for (unsigned int j = i + 1; j < nAtoms; ++j) {
      if (ignoreInterfragInteractions && (fragMapping[i] != fragMapping[j])) {
        continue;
      }
      std::uint8_t cell =
          getTwoBitCell(neighborMatrix, twoBitCellPos(nAtoms, i, j));
      bool is1_4 = (cell == RELATION_1_4);
      if (cell >= RELATION_1_4) {
        if (isDoubleZero(mmffMolProperties->getMMFFPartialCharge(i)) ||
            isDoubleZero(mmffMolProperties->getMMFFPartialCharge(j))) {
          continue;
        }
        double dist = (conf->getAtomPos(i) - conf->getAtomPos(j)).length();
        if (dist > nonBondedThresh) {
          continue;
        }
        double chargeTerm = mmffMolProperties->getMMFFPartialCharge(i) *
                            mmffMolProperties->getMMFFPartialCharge(j) /
                            dielConst;
        contrib->addTerm(i, j, chargeTerm, dielModel, is1_4);
        hasContrib = true;

        if (mmffMolProperties->getMMFFVerbosity()) {
          const unsigned int iAtomType = mmffMolProperties->getMMFFAtomType(i);
          const unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(j);
          const auto iAtom = mol.getAtomWithIdx(i);
          const auto jAtom = mol.getAtomWithIdx(j);
          const double eleEnergy = MMFF::Utils::calcEleEnergy(
              i, j, dist, chargeTerm, dielModel, is1_4);
          if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
            oStream << std::left << std::setw(2) << iAtom->getSymbol() << " #"
                    << std::setw(5) << i + 1 << std::setw(2)
                    << jAtom->getSymbol() << " #" << std::setw(5) << j + 1
                    << std::right << std::setw(5) << iAtomType << std::setw(5)
                    << jAtomType << "  " << std::fixed << std::setprecision(3)
                    << std::setw(9) << dist << std::setw(10) << eleEnergy
                    << std::endl;
          }
          totalEleEnergy += eleEnergy;
        }
      }
    }
  }
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL ELECTROSTATIC ENERGY     =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalEleEnergy
            << std::endl;
  }
  if (hasContrib) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }
}

template <class Mol>
void addNonbonded(MolHandle<Mol> mol, int confId,
                  MMFFMolProperties *mmffMolProperties,
                  ForceFields::ForceField *field,
                  boost::shared_array<std::uint8_t> neighborMatrix,
                  double nonBondedThresh, bool ignoreInterfragInteractions) {
  PRECONDITION(field, "bad ForceField");
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");

  INT_VECT fragMapping;
  if (ignoreInterfragInteractions) {
    MolOps::getMolFrags(mol, fragMapping);
  }

  unsigned int nAtoms = mol.getNumAtoms();
  // FIX: need a solution for the verbosity here
  // std::ostream &oStream = mmffMolProperties->getMMFFOStream();
  std::stringstream vdwStream;
  std::stringstream eleStream;
  double totalVdWEnergy = 0.0;
  double totalEleEnergy = 0.0;
  if (mmffMolProperties->getMMFFVerbosity()) {
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      vdwStream
          << "\n"
             "V A N   D E R   W A A L S\n\n"
             "------ATOMS------   ATOM TYPES                               "
             "  WELL\n"
             "  I        J          I    J    DISTANCE   ENERGY     R*     "
             " DEPTH\n"
             "-------------------------------------------------------------"
             "-------"
          << std::endl;
    }
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      eleStream << "\n"
                   "E L E C T R O S T A T I C\n\n"
                   "------ATOMS------   ATOM TYPES\n"
                   "  I        J          I    J    DISTANCE   ENERGY\n"
                   "--------------------------------------------------"
                << std::endl;
    }
  }
  const auto conf = mol.getConformer(confId);
  auto contrib = std::make_unique<NonbondedContrib>(field);
  bool hasContrib = false;
  for (unsigned int i = 0; i < nAtoms; ++i) {
    for (unsigned int j = i + 1; j < nAtoms; ++j) {
      std::uint8_t cell =
          getTwoBitCell(neighborMatrix, twoBitCellPos(nAtoms, i, j));
#if 1
      if (ignoreInterfragInteractions && (fragMapping[i] != fragMapping[j])) {
        continue;
      }
#else
      if (ignoreInterfragInteractions && cell) {
        continue;
      }

#endif
      if (cell >= RELATION_1_4) {
        bool is1_4 = (cell == RELATION_1_4);
        double dist = (conf->getAtomPos(i) - conf->getAtomPos(j)).length();
        if (dist > nonBondedThresh) {
          continue;
        }
        MMFFVdWRijstarEps *vdwConstants = nullptr;
        MMFFVdWRijstarEps mmffVdWConstants;
        if (mmffMolProperties->getMMFFVdWTerm() &&
            mmffMolProperties->getMMFFVdWParams(i, j, mmffVdWConstants)) {
          vdwConstants = &mmffVdWConstants;
          hasContrib = true;
          if (mmffMolProperties->getMMFFVerbosity()) {
            const auto iAtom = mol.getAtomWithIdx(i);
            const auto jAtom = mol.getAtomWithIdx(j);
            const double vdWEnergy = MMFF::Utils::calcVdWEnergy(
                dist, mmffVdWConstants.R_ij_star, mmffVdWConstants.epsilon);
            if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
              unsigned int iAtomType = mmffMolProperties->getMMFFAtomType(i);
              unsigned int jAtomType = mmffMolProperties->getMMFFAtomType(j);
              vdwStream << std::left << std::setw(2) << iAtom->getSymbol()
                        << " #" << std::setw(5) << i + 1 << std::setw(2)
                        << jAtom->getSymbol() << " #" << std::setw(5) << j + 1
                        << std::right << std::setw(5) << iAtomType
                        << std::setw(5) << jAtomType << "  " << std::fixed
                        << std::setprecision(3) << std::setw(9) << dist
                        << std::setw(10) << vdWEnergy << std::setw(9)
                        << mmffVdWConstants.R_ij_star << std::setw(9)
                        << mmffVdWConstants.epsilon << std::endl;
            }
            totalVdWEnergy += vdWEnergy;
          }
        }

        bool hasEle = false;
        double dielConst = 0;
        std::uint8_t dielModel = 0;
        double chargeTerm = 0.0;

        if (mmffMolProperties->getMMFFEleTerm() &&
            !isDoubleZero(mmffMolProperties->getMMFFPartialCharge(i)) &&
            !isDoubleZero(mmffMolProperties->getMMFFPartialCharge(j))) {
          dielConst = mmffMolProperties->getMMFFDielectricConstant();
          dielModel = mmffMolProperties->getMMFFDielectricModel();
          chargeTerm = mmffMolProperties->getMMFFPartialCharge(i) *
                       mmffMolProperties->getMMFFPartialCharge(j) / dielConst;
          hasEle = true;
          hasContrib = true;

          if (mmffMolProperties->getMMFFVerbosity()) {
            const unsigned int iAtomType =
                mmffMolProperties->getMMFFAtomType(i);
            const unsigned int jAtomType =
                mmffMolProperties->getMMFFAtomType(j);
            const auto iAtom = mol.getAtomWithIdx(i);
            const auto jAtom = mol.getAtomWithIdx(j);
            const double eleEnergy = MMFF::Utils::calcEleEnergy(
                i, j, dist, chargeTerm, dielModel, is1_4);
            if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
              eleStream << std::left << std::setw(2) << iAtom->getSymbol()
                        << " #" << std::setw(5) << i + 1 << std::setw(2)
                        << jAtom->getSymbol() << " #" << std::setw(5) << j + 1
                        << std::right << std::setw(5) << iAtomType
                        << std::setw(5) << jAtomType << "  " << std::fixed
                        << std::setprecision(3) << std::setw(9) << dist
                        << std::setw(10) << eleEnergy << std::endl;
            }
            totalEleEnergy += eleEnergy;
          }
        }
        if (vdwConstants || hasEle) {
          contrib->addTerm(i, j, vdwConstants, hasEle, chargeTerm, dielModel,
                           is1_4);
        }
      }
    }
  }
  if (hasContrib) {
    field->contribs().push_back(ForceFields::ContribPtr(contrib.release()));
  }

  if (mmffMolProperties->getMMFFVerbosity()) {
    std::ostream &oStream = mmffMolProperties->getMMFFOStream();
    oStream << vdwStream.str();
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL VAN DER WAALS ENERGY     =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalVdWEnergy
            << std::endl;

    oStream << eleStream.str();
    if (mmffMolProperties->getMMFFVerbosity() == MMFF_VERBOSITY_HIGH) {
      oStream << std::endl;
    }
    oStream << "TOTAL ELECTROSTATIC ENERGY     =" << std::right << std::setw(16)
            << std::fixed << std::setprecision(4) << totalEleEnergy
            << std::endl;
  }
}

}  // namespace

void addTorsions(const ROMol &mol, MMFFMolProperties *mmffMolProperties,
                 ForceFields::ForceField *field,
                 const std::string &torsionBondSmarts) {
  addTorsions(MolHandle(mol), mmffMolProperties, field, torsionBondSmarts);
}
void addTorsions(const RDMol &mol, MMFFMolProperties *mmffMolProperties,
                 ForceFields::ForceField *field,
                 const std::string &torsionBondSmarts) {
  addTorsions(MolHandle(mol), mmffMolProperties, field, torsionBondSmarts);
}

void addVdW(const ROMol &mol, int confId, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field,
            boost::shared_array<std::uint8_t> neighborMatrix,
            double nonBondedThresh, bool ignoreInterfragInteractions) {
  addVdW(MolHandle(mol), confId, mmffMolProperties, field, neighborMatrix,
         nonBondedThresh, ignoreInterfragInteractions);
}
void addVdW(const RDMol &mol, int confId, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field,
            boost::shared_array<std::uint8_t> neighborMatrix,
            double nonBondedThresh, bool ignoreInterfragInteractions) {
  addVdW(MolHandle(mol), confId, mmffMolProperties, field, neighborMatrix,
         nonBondedThresh, ignoreInterfragInteractions);
}

void addEle(const ROMol &mol, int confId, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field,
            boost::shared_array<std::uint8_t> neighborMatrix,
            double nonBondedThresh, bool ignoreInterfragInteractions) {
  addEle(MolHandle(mol), confId, mmffMolProperties, field, neighborMatrix,
         nonBondedThresh, ignoreInterfragInteractions);
}
void addEle(const RDMol &mol, int confId, MMFFMolProperties *mmffMolProperties,
            ForceFields::ForceField *field,
            boost::shared_array<std::uint8_t> neighborMatrix,
            double nonBondedThresh, bool ignoreInterfragInteractions) {
  addEle(MolHandle(mol), confId, mmffMolProperties, field, neighborMatrix,
         nonBondedThresh, ignoreInterfragInteractions);
}

}  // end of namespace Tools

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
ForceFields::ForceField *constructForceField(ROMol &mol, double nonBondedThresh,
                                             int confId,
                                             bool ignoreInterfragInteractions) {
  MMFFMolProperties mmffMolProperties(mol);
  PRECONDITION(mmffMolProperties.isValid(),
               "missing atom types - invalid force-field");
  ForceFields::ForceField *res =
      constructForceField(mol, &mmffMolProperties, nonBondedThresh, confId,
                          ignoreInterfragInteractions);

  return res;
}

// ------------------------------------------------------------------------
//
//
//
// ------------------------------------------------------------------------
namespace {
//! \param positions  the atoms' positions, for the force field to change
template <class Mol>
std::unique_ptr<ForceFields::ForceField> constructForceField(
    MolHandle<Mol> mol, MMFFMolProperties *mmffMolProperties,
    RDGeom::PointPtrVect &&positions, double nonBondedThresh, int confId,
    bool ignoreInterfragInteractions) {
  auto res = std::make_unique<ForceFields::ForceField>();
  res->positions() = std::move(positions);

  res->initialize();
  if (mmffMolProperties->getMMFFBondTerm()) {
    Tools::addBonds(mol, mmffMolProperties, res.get());
  }
  if (mmffMolProperties->getMMFFAngleTerm()) {
    Tools::addAngles(mol, mmffMolProperties, res.get());
  }
  if (mmffMolProperties->getMMFFStretchBendTerm()) {
    Tools::addStretchBend(mol, mmffMolProperties, res.get());
  }
  if (mmffMolProperties->getMMFFOopTerm()) {
    Tools::addOop(mol, mmffMolProperties, res.get());
  }
  if (mmffMolProperties->getMMFFTorsionTerm()) {
    Tools::addTorsions(mol, mmffMolProperties, res.get());
  }
  if (mmffMolProperties->getMMFFVdWTerm() ||
      mmffMolProperties->getMMFFEleTerm()) {
    boost::shared_array<std::uint8_t> neighborMat =
        Tools::buildNeighborMatrix(mol);
    Tools::addNonbonded(mol, confId, mmffMolProperties, res.get(), neighborMat,
                        nonBondedThresh, ignoreInterfragInteractions);
  }

  return res;
}
}  // namespace

ForceFields::ForceField *constructForceField(
    ROMol &mol, MMFFMolProperties *mmffMolProperties, double nonBondedThresh,
    int confId, bool ignoreInterfragInteractions) {
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");
  RDGeom::PointPtrVect points;
  Conformer &conf = mol.getConformer(confId);
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    points.push_back(&(conf.getAtomPos(i)));
  }
  return constructForceField(MolHandle(std::as_const(mol)), mmffMolProperties,
                             std::move(points), nonBondedThresh, confId,
                             ignoreInterfragInteractions)
      .release();
}
std::unique_ptr<ForceFields::ForceField> constructForceField(
    const RDMol &mol, RDGeom::POINT3D_VECT &positions,
    MMFFMolProperties *mmffMolProperties, double nonBondedThresh, int confId,
    bool ignoreInterfragInteractions) {
  PRECONDITION(mmffMolProperties, "bad MMFFMolProperties");
  PRECONDITION(mmffMolProperties->isValid(),
               "missing atom types - invalid force-field");
  positions = RDMolConformer(mol, confId).copyPositions();
  RDGeom::PointPtrVect points;
  for (auto &position : positions) {
    points.push_back(&position);
  }
  return constructForceField(MolHandle(mol), mmffMolProperties,
                             std::move(points), nonBondedThresh, confId,
                             ignoreInterfragInteractions);
}
std::unique_ptr<ForceFields::ForceField> constructForceField(
    RDMol &mol, RDGeom::POINT3D_VECT &positions, double nonBondedThresh,
    int confId, bool ignoreInterfragInteractions) {
  MMFFMolProperties mmffMolProperties(mol);
  return constructForceField(mol, positions, &mmffMolProperties,
                             nonBondedThresh, confId,
                             ignoreInterfragInteractions);
}
}  // namespace MMFF
}  // namespace RDKit
