//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Matrices.h
//! The bodies of getDistanceMat and get3DDistanceMat, templates over the
//! molecule type, and the Floyd-Warshall search getDistanceMat runs.
//! Matrices.cpp builds them for ROMol and V2/Matrices.cpp for v2's molecule,
//! each after including its handle specializations.
#ifndef RD_SHARED_MATRICES_H
#define RD_SHARED_MATRICES_H

#include <GraphMol/Shared/MolHandles.h>

#include <cstring>

namespace RDKit::Shared::Matrices {

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {

//! The distance between atoms that no path joins.
const int LOCAL_INF = (int)1e8;

/* ----------------------------------------------

This implements the Floyd-Warshall all-pairs-shortest-paths
algorithm as described on pg 564 of the White Book (Cormen, Leiserson, Rivest)

Arguments:
adjMat: the adjacency matrix.  This is overwritten with the shortest
paths, should be dim x dim
dim: the size of adjMat
pathMat: the path matrix, should be dim x dim

-----------------------------------------------*/
template <class T>
void FloydWarshall(int dim, T *adjMat, int *pathMat) {
  int k, i, j;
  T *currD, *lastD, *tTemp;
  int *currP, *lastP, *iTemp;

  currD = new T[dim * dim];
  currP = new int[dim * dim];
  lastD = new T[dim * dim];
  lastP = new int[dim * dim];

  memcpy(static_cast<void *>(lastD), static_cast<void *>(adjMat),
         dim * dim * sizeof(T));

  // initialize the paths
  for (i = 0; i < dim; i++) {
    int itab = i * dim;
    for (j = 0; j < dim; j++) {
      if (i == j || adjMat[itab + j] == LOCAL_INF) {
        pathMat[itab + j] = -1;
      } else {
        pathMat[itab + j] = i;
      }
    }
  }
  memcpy(static_cast<void *>(lastP), static_cast<void *>(pathMat),
         dim * dim * sizeof(int));

  for (k = 0; k < dim; k++) {
    int ktab = k * dim;
    for (i = 0; i < dim; i++) {
      int itab = i * dim;
      for (j = 0; j < dim; j++) {
        T v1 = lastD[itab + j];
        T v2 = lastD[itab + k] + lastD[ktab + j];
        if (v1 <= v2) {
          currD[itab + j] = v1;
          currP[itab + j] = lastP[itab + j];
        } else {
          currD[itab + j] = v2;
          currP[itab + j] = lastP[ktab + j];
        }
      }
    }
    tTemp = currD;
    currD = lastD;
    lastD = tTemp;

    iTemp = currP;
    currP = lastP;
    lastP = iTemp;
  }
  memcpy(static_cast<void *>(adjMat), static_cast<void *>(lastD),
         dim * dim * sizeof(T));
  memcpy(static_cast<void *>(pathMat), static_cast<void *>(lastP),
         dim * dim * sizeof(int));

  delete[] currD;
  delete[] currP;
  delete[] lastD;
  delete[] lastP;
}

//! Fills \c dMat with the molecule's topological distance matrix and
//! \c pathMat with the Floyd-Warshall path matrix. Each holds one entry for
//! each pair of atoms, by row.
template <class Mol>
void getDistanceMat(const Mol &mol, bool useBO, bool useAtomWts, double *dMat,
                    int *pathMat) {
  const MolHandle molecule(mol);
  int nAts = molecule.getNumAtoms();
  if (!nAts) {
    // an empty matrix can be a null pointer, which memset must not be given
    return;
  }
  int i, j;
  // initialize off diagonals to LOCAL_INF and diagonals to 0
  for (i = 0; i < nAts * nAts; i++) {
    dMat[i] = LOCAL_INF;
  }
  for (i = 0; i < nAts; i++) {
    dMat[i * nAts + i] = 0.0;
  }

  for (const auto bond : molecule.bonds()) {
    i = bond.getBeginAtomIdx();
    j = bond.getEndAtomIdx();
    double contrib;
    if (useBO) {
      if (!bond.getIsAromatic()) {
        contrib = 1. / bond.getBondTypeAsDouble();
      } else {
        contrib = 2. / 3.;
      }
    } else {
      contrib = 1.0;
    }
    dMat[i * nAts + j] = contrib;
    dMat[j * nAts + i] = contrib;
  }

  memset(static_cast<void *>(pathMat), 0, nAts * nAts * sizeof(int));
  FloydWarshall(nAts, dMat, pathMat);

  if (useAtomWts) {
    for (i = 0; i < nAts; i++) {
      int anum = molecule.getAtomWithIdx(i).getAtomicNum();
      dMat[i * nAts + i] = 6.0 / anum;
    }
  }
}

//! Fills \c dMat with the distances between the atoms' positions, one entry
//! for each pair of atoms, by row. \c positionOf(i) returns atom \c i's
//! position as an RDGeom::Point3D.
template <class Mol, class PositionOf>
void get3DDistanceMat(const Mol &mol, PositionOf positionOf, bool useAtomWts,
                      double *dMat) {
  const MolHandle molecule(mol);
  unsigned int nAts = molecule.getNumAtoms();
  for (unsigned int i = 0; i < nAts; ++i) {
    if (useAtomWts) {
      dMat[i * nAts + i] = 6.0 / molecule.getAtomWithIdx(i).getAtomicNum();
    } else {
      dMat[i * nAts + i] = 0.0;
    }
    for (unsigned int j = i + 1; j < nAts; ++j) {
      double dist = (positionOf(i) - positionOf(j)).length();
      dMat[i * nAts + j] = dist;
      dMat[j * nAts + i] = dist;
    }
  }
}

}  // namespace
}  // namespace RDKit::Shared::Matrices

#endif
