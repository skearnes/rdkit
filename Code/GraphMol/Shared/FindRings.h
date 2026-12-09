//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/FindRings.h
//! The bodies of findSSSR, symmetrizeSSSR, fastFindRings, findRingFamilies,
//! and RingUtils::convertToBonds, templates over the molecule type.
//! FindRings.cpp builds them for ROMol and V2/FindRings.cpp for v2's
//! molecule, each after including its MolAccessor specialization and
//! specializing molFrags.
#ifndef RD_SHARED_FINDRINGS_H
#define RD_SHARED_FINDRINGS_H

#include <GraphMol/Bond.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Rings.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <iterator>
#include <map>
#include <queue>
#include <set>
#include <type_traits>
#include <vector>

namespace RDKit::Shared::FindRings {
using RINGINVAR = boost::dynamic_bitset<>;
using RINGINVAR_SET = std::set<RINGINVAR>;
using RINGINVAR_INT_VECT_MAP = std::map<RINGINVAR, std::vector<int>>;
using BondType = Bond::BondType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
constexpr size_t MAX_BFSQ_SIZE = 200000;  // arbitrary huge value

//! The connected components, ordered by their lowest atom index, each with
//! its atoms in ascending order.
//! FindRings.cpp and V2/FindRings.cpp specialize it.
template <class Mol>
VECT_INT_VECT molFrags(const Mol &mol);

template <class Mol, class AtomRef>
void _DFS(const Mol &mol, AtomRef atom, INT_VECT &atomColors,
          std::vector<AtomRef> &traversalOrder, VECT_INT_VECT &res,
          int fromAtomIdx = -1) {
  using A = MolAccessor<Mol>;
  const unsigned int atomIdx = A::atomIndex(mol, atom);
  PRECONDITION(atomColors[atomIdx] == 0, "bad color");
  atomColors[atomIdx] = 1;
  traversalOrder.push_back(atom);

  for (const auto nbr : A::atomNeighbors(mol, atom)) {
    unsigned int nbrIdx = A::atomIndex(mol, nbr);
    if (atomColors[nbrIdx] == 0) {
      if (A::degree(mol, nbr) < 2) {
        atomColors[nbrIdx] = 2;
      } else {
        _DFS(mol, AtomRef(nbr), atomColors, traversalOrder, res, atomIdx);
      }
    } else if (atomColors[nbrIdx] == 1) {
      if (fromAtomIdx >= 0 &&
          nbrIdx != static_cast<unsigned int>(fromAtomIdx)) {
        INT_VECT cycle;
        auto lastElem =
            std::find(traversalOrder.rbegin(), traversalOrder.rend(), atom);
        for (auto rIt = lastElem;  // traversalOrder.rbegin();
             rIt != traversalOrder.rend() && A::atomIndex(mol, *rIt) != nbrIdx;
             ++rIt) {
          cycle.push_back(A::atomIndex(mol, *rIt));
        }
        cycle.push_back(nbrIdx);
        res.push_back(cycle);
      }
    }
  }
  atomColors[atomIdx] = 2;
  traversalOrder.pop_back();
}

RINGINVAR computeRingInvariant(const INT_VECT &ring, unsigned int numAtoms) {
  boost::dynamic_bitset<> res(numAtoms);
  for (auto idx : ring) {
    res.set(idx);
  }
  return res;
}

template <class Mol>
void ringToBonds(const INT_VECT &ring, INT_VECT &bondRing, const Mol &mol) {
  using A = MolAccessor<Mol>;
  const auto rsiz = rdcast<unsigned int>(ring.size());
  bondRing.resize(rsiz);
  for (unsigned int i = 0; i < (rsiz - 1); i++) {
    const auto bnd = A::bondBetween(mol, ring[i], ring[i + 1]);
    if (!A::hasBond(bnd)) {
      throw ValueErrorException("expected bond not found");
    }
    bondRing[i] = A::bondIndex(mol, bnd);
  }
  // bond from last to first atom
  const auto bnd = A::bondBetween(mol, ring[rsiz - 1], ring[0]);
  if (!A::hasBond(bnd)) {
    throw ValueErrorException("expected bond not found");
  }

  bondRing[rsiz - 1] = A::bondIndex(mol, bnd);
}

template <class Mol>
void ringsToBonds(const VECT_INT_VECT &res, VECT_INT_VECT &brings,
                  const Mol &mol) {
  brings.reserve(res.size());
  for (const auto &ring : res) {
    INT_VECT bring;
    ringToBonds(ring, bring, mol);
    brings.push_back(bring);
  }
}

/******************************************************************************
 * SUMMARY:
 *  remove the bond in the molecule that connect to the specified atom
 *
 * ARGUMENTS:
 *  cand - the node(atom) of interest
 *  tMol - molecule of interest
 *  changed - list of the atoms that are effected the bond removal
 *             this may be accumulated over multiple calls to trimBonds
 *             it basically forms a list of atom that need to be searched for
 *             the next round of pruning
 *
 ******************************************************************************/
template <class Mol>
void trimBonds(unsigned int cand, const Mol &tMol, std::queue<int> &changed,
               INT_VECT &atomDegrees, boost::dynamic_bitset<> &activeBonds) {
  using A = MolAccessor<Mol>;
  for (auto bond : A::atomBonds(tMol, A::atomWithIndex(tMol, cand))) {
    if (!activeBonds[A::bondIndex(tMol, bond)]) {
      continue;
    }
    unsigned int oIdx = A::otherAtomIndex(tMol, bond, cand);
    if (atomDegrees[oIdx] <= 2) {
      changed.push(oIdx);
    }
    activeBonds[A::bondIndex(tMol, bond)] = 0;
    atomDegrees[oIdx] -= 1;
    atomDegrees[cand] -= 1;
  }
}

/*******************************************************************************
 * SUMMARY:
 *  this again is a modified version of the BFS algorithm in Figueras paper to
 *  find the smallest ring with a specified root atom.
 *    JCICS, Vol. 36, No. 5, 1996, 986-991
 *  The following are changes from the original algorithm
 *   - find all smallest rings around a node not just one
 *   - one can provide a list of node IDs that should not be include in the
 *     discovered rings
 *
 * ARGUMENTS:
 *  mol - molecule of interest
 *  root - Atom ID of the node of interest
 *  rings - list of rings into which the results are entered
 *  forbidden - list of atoms ID that should be avoided
 *
 * RETURNS:
 *  number of smallest rings found
 ******************************************************************************/
template <class Mol>
int smallestRingsBfs(const Mol &mol, int root, VECT_INT_VECT &rings,
                     boost::dynamic_bitset<> &activeBonds,
                     INT_VECT *forbidden = nullptr) {
  using A = MolAccessor<Mol>;
  // this function finds the smallest ring with the given root atom.
  // if multiple smallest rings are found all of them are returned
  // if any atoms are specified in the forbidden list, those atoms are avoided.

  // FIX: this should be number of atoms in the fragment (if it's required at
  // all, see below)
  constexpr const int WHITE = 0;
  constexpr const int GRAY = 1;
  constexpr const int BLACK = 2;

  std::vector<int> done(A::numAtoms(mol), WHITE);
  if (forbidden) {
    for (auto i : *forbidden) {
      done[i] = BLACK;
    }
  }

  std::vector<int> parents(A::numAtoms(mol), -1);
  std::vector<int> depths(A::numAtoms(mol), 0);

  std::deque<int> bfsq;
  bfsq.push_back(root);

  INT_VECT ring;

  unsigned int curSize = UINT_MAX;
  while (!bfsq.empty()) {
    if (bfsq.size() >= MAX_BFSQ_SIZE) {
      constexpr const char *msg =
          "Maximum BFS search size exceeded.\nThis is likely due to a highly "
          "symmetric fused ring system.";
      BOOST_LOG(rdErrorLog) << msg << std::endl;
      throw ValueErrorException(msg);
    }

    const int curr = bfsq.front();
    bfsq.pop_front();
    done[curr] = BLACK;

    const unsigned int depth = depths[curr] + 1;
    if (depth > curSize) {
      // depth is the shortest cycle I _could_ find this round.
      break;
    }

    for (auto bond : A::atomBonds(mol, A::atomWithIndex(mol, curr))) {
      if (!activeBonds[A::bondIndex(mol, bond)]) {
        continue;
      }
      int nbrIdx = A::otherAtomIndex(mol, bond, curr);
      if (done[nbrIdx] == BLACK || parents[curr] == nbrIdx) {
        continue;
      }
      if (done[nbrIdx] == WHITE) {
        // we have never been to this node before through via any path
        parents[nbrIdx] = curr;
        done[nbrIdx] = GRAY;
        depths[nbrIdx] = depth;
        bfsq.push_back(nbrIdx);
      } else {
        // we have been here via a different path
        // there is a potential for ring closure here
        // stitch together the two paths

        ring = {nbrIdx};
        // forwards path
        int parent = parents[nbrIdx];
        while (parent != -1 && parent != root) {
          ring.push_back(parent);
          parent = parents[parent];
        }

        // backwards path
        ring.insert(ring.begin(), curr);
        parent = parents[curr];
        while (parent != -1) {
          // Is the least common ancestor not the root?
          if (std::find(ring.begin(), ring.end(), parent) != ring.end()) {
            ring.clear();
            break;
          }
          ring.insert(ring.begin(), parent);
          parent = parents[parent];
        }

        // Found a new small ring including the root.
        if (ring.size() > 1) {
          if (ring.size() <= curSize) {
            curSize = rdcast<unsigned int>(ring.size());
            rings.push_back(ring);
          } else {
            // we are done with the smallest rings
            return rdcast<unsigned int>(rings.size());
          }
        }
      }
    }  // end of loop over neighbors of current atom
  }  // moving to the next node

  // if we are here we should have found everything around the node
  return rdcast<unsigned int>(rings.size());
}

//! Adds \c mol's \c rings, given as atom indices, to \c ringInfo.
template <class Mol>
void storeRingsInfo(const Mol &mol, const VECT_INT_VECT &rings,
                    RingInfo &ringInfo) {
  VECT_INT_VECT bondRings;
  ringsToBonds(rings, bondRings, mol);
  ringInfo.addRings(rings, bondRings);
}

template <class Mol>
void storeRingsInfo(Mol &mol, const VECT_INT_VECT &rings) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  storeRingsInfo(mol, rings, *A::ringInfo(mol));
}

template <class Mol>
void markUselessD2s(unsigned int root, const Mol &tMol,
                    boost::dynamic_bitset<> &forb, const INT_VECT &atomDegrees,
                    const boost::dynamic_bitset<> &activeBonds) {
  using A = MolAccessor<Mol>;
  // recursive function to mark any degree 2 nodes that are already represented
  // by root for the purpose of finding smallest rings.
  for (auto bond : A::atomBonds(tMol, A::atomWithIndex(tMol, root))) {
    if (!activeBonds[A::bondIndex(tMol, bond)]) {
      continue;
    }
    unsigned int oIdx = A::otherAtomIndex(tMol, bond, root);
    if (!forb[oIdx] && atomDegrees[oIdx] == 2) {
      forb[oIdx] = 1;
      markUselessD2s(oIdx, tMol, forb, atomDegrees, activeBonds);
    }
  }
}

template <class Mol>
void pickD2Nodes(const Mol &tMol, INT_VECT &d2nodes, const INT_VECT &currFrag,
                 const INT_VECT &atomDegrees,
                 const boost::dynamic_bitset<> &activeBonds) {
  using A = MolAccessor<Mol>;
  d2nodes.resize(0);

  // forb contains all d2 nodes, not just the ones we want to keep
  boost::dynamic_bitset<> forb(A::numAtoms(tMol));
  while (1) {
    int root = -1;
    for (int axci : currFrag) {
      if (atomDegrees[axci] == 2 && !forb[axci]) {
        root = axci;
        d2nodes.push_back(axci);
        forb[axci] = 1;
        break;
      }
    }
    if (root == -1) {
      break;
    } else {
      markUselessD2s(root, tMol, forb, atomDegrees, activeBonds);
    }
  }
}

template <class Mol>
void findSSSRforDupCands(const Mol &mol, VECT_INT_VECT &res,
                         RINGINVAR_SET &invars, const INT_INT_VECT_MAP &dupMap,
                         const RINGINVAR_INT_VECT_MAP &dupD2Cands,
                         INT_VECT &atomDegrees,
                         const boost::dynamic_bitset<> &activeBonds) {
  using A = MolAccessor<Mol>;
  for (const auto &dupD2Cand : dupD2Cands) {
    const INT_VECT &dupCands = dupD2Cand.second;
    if (dupCands.size() > 1) {
      // we have duplicate candidates.
      VECT_INT_VECT nrings;
      auto minSiz = static_cast<unsigned int>(MAX_INT);
      for (int dupCand : dupCands) {
        // now break bonds for all the d2 nodes for that give the same rings as
        // with (*dupi) and recompute smallest ring with (*dupi)
        INT_VECT atomDegreesCopy = atomDegrees;
        boost::dynamic_bitset<> activeBondsCopy = activeBonds;
        std::queue<int> changed;
        auto dmci = dupMap.find(dupCand);
        CHECK_INVARIANT(dmci != dupMap.end(), "duplicate could not be found");
        for (int dni : dmci->second) {
          trimBonds(dni, mol, changed, atomDegreesCopy, activeBondsCopy);
        }

        // now find the smallest ring/s around (*dupi)
        VECT_INT_VECT srings;
        smallestRingsBfs(mol, dupCand, srings, activeBondsCopy);
        nrings.reserve(srings.size());
        for (const auto &sri : srings) {
          if (sri.size() < minSiz) {
            minSiz = rdcast<unsigned int>(sri.size());
          }
          nrings.push_back(sri);
        }
      }
      for (const auto &nring : nrings) {
        if (nring.size() == minSiz) {
          auto invr = computeRingInvariant(nring, A::numAtoms(mol));
          if (invars.find(invr) == invars.end()) {
            res.push_back(nring);
            invars.insert(invr);
          }
        }
      }  // end of loop over new rings found
    }  // end if (dupCand.size() > 1)
  }  // end of loop over all set of duplicate candidates
}

template <class Mol>
void findRingsD2nodes(const Mol &tMol, VECT_INT_VECT &res,
                      RINGINVAR_SET &invars, const INT_VECT &d2nodes,
                      INT_VECT &atomDegrees,
                      boost::dynamic_bitset<> &activeBonds,
                      boost::dynamic_bitset<> &ringBonds,
                      boost::dynamic_bitset<> &ringAtoms) {
  using A = MolAccessor<Mol>;
  // place to record any duplicate rings discovered from the current d2 nodes
  RINGINVAR_INT_VECT_MAP dupD2Cands;
  INT_INT_VECT_MAP dupMap;
  // here is an example of molecule where the this scheme of finding other node
  // that result in duplicates is necessary : C12=CON=C1C(C4)CC3CC2CC4C3
  // It would help to draw this molecule, and number the atoms but here is what
  // happen
  //  - there are 6 d2 node - 1, 6, 7, 9, 11, 13
  //  - both 6 and 7 find the same ring (5,6,12,13,8,7) but we do not find the 7
  //  membered ring (5,7,8,9,10,0,4)
  //  - similarly 9 and 11 find a duplicate ring (9,10,11,12,13)
  //  - when we move to 13 both the above duplicate rings are found
  //  - so we will keep track for each d2 all the other node that resulted in
  //  duplicate rings
  //  - the bonds to these nodes will be broken and we attempt to find a new
  //  ring, for e.g. by breaking bonds to 7 and 13, we will find a 7 membered
  //  ring with 6 (this is done in findSSSRforDupCands)
  for (auto &cand : d2nodes) {
    VECT_INT_VECT srings;
    // we have to find all non duplicate possible smallest rings for each node
    smallestRingsBfs(tMol, cand, srings, activeBonds);
    for (const auto &nring : srings) {
      // check if this ring is duplicate with something else
      auto invr = computeRingInvariant(nring, A::numAtoms(tMol));
      auto &duplicateInvars = dupD2Cands[invr];
      if (invars.find(invr) == invars.end()) {
        // Not a duplicate. Store it.
        res.push_back(nring);
        invars.insert(invr);
        for (unsigned int i = 0; i < nring.size() - 1; ++i) {
          unsigned int bIdx =
              A::bondIndex(tMol, A::bondBetween(tMol, nring[i], nring[i + 1]));
          ringBonds.set(bIdx);
          ringAtoms.set(nring[i]);
        }
        ringBonds.set(A::bondIndex(
            tMol, A::bondBetween(tMol, nring[0], nring[nring.size() - 1])));
        ringAtoms.set(nring[nring.size() - 1]);
      } else {
        // This is a duplicate. Flag it for later.

        for (auto otherCand : duplicateInvars) {
          // ok we discovered this ring via another node before
          // add that node as duplicate to this node and vice versa
          dupMap[cand].push_back(otherCand);
          dupMap[otherCand].push_back(cand);
        }
      }

      // Add this to the map, so we can find duplicates later on.
      duplicateInvars.push_back(cand);
    }

    // We don't want to trim the bonds connecting cand here - this can disrupt
    // a second small ring. Here is an example SC(C3C1CC(C3)CC(C2S)(O)C1)2S
    // by trimming the bond connecting to atom #4, we lose the smallest ring
    // that contains atom #7. Issue 134

    // But if there were no rings found, trimming isn't dangerous, and can
    // save wasted time for long chains.
    if (srings.empty()) {
      std::queue<int> changed;
      changed.push(cand);
      while (!changed.empty()) {
        auto local_cand = changed.front();
        changed.pop();
        trimBonds(local_cand, tMol, changed, atomDegrees, activeBonds);
      }
    }
  }

  // now deal with any d2 nodes that resulted in duplicate rings before trimming
  // their bonds.
  // it is possible that one of these nodes is involved a different small ring,
  // that is not found  because the first nodes has not be trimmed. Here is an
  // example molecule:
  // CC1=CC=C(C=C1)S(=O)(=O)O[CH]2[CH]3CO[CH](O3)[CH]4OC(C)(C)O[CH]24
  findSSSRforDupCands(tMol, res, invars, dupMap, dupD2Cands, atomDegrees,
                      activeBonds);
}

template <class Mol>
void findRingsD3Node(const Mol &tMol, VECT_INT_VECT &res, RINGINVAR_SET &invars,
                     int cand, INT_VECT &,
                     boost::dynamic_bitset<> &activeBonds) {
  using A = MolAccessor<Mol>;
  // this is brutal - we have no degree 2 nodes - find the first possible degree
  // 3 node

  // We've got a degree three node. The goal of what follows is to find the
  // three rings in which it's involved, push those onto our results, and
  // then remove the node from consideration.  This will create a bunch of
  // degree 2 nodes, which we can then chew off the next time around the loop.

  // this part is a bit different from the Figueras algorithm
  // here we try to find all the rings the rings that have a potential for
  // contributing to SSSR - i.e. we try to find 3 rings for this node.
  // - each bond (that contributes to the degree 3 ) is allowed to participate
  // in exactly two of these rings.
  // - also any rings that are included in already found rings are ignored

  // ASSUME: every connection from a degree three node at this point is a
  //         ring bond
  // REVIEW: Is this valid?

  // first find all smallest possible rings
  VECT_INT_VECT srings;
  auto nsmall = smallestRingsBfs(tMol, cand, srings, activeBonds);

  for (const auto &nring : srings) {
    auto invr = computeRingInvariant(nring, A::numAtoms(tMol));
    if (invars.find(invr) == invars.end()) {
      res.push_back(nring);
      invars.insert(invr);
    }
  }

  // if already found >3 rings we are done with this degree 3 node
  // if we found less than 3 we have to find other potential ring/s
  if (nsmall < 3) {
    int n1 = -1, n2 = -1, n3 = -1;

    for (auto bond : A::atomBonds(tMol, A::atomWithIndex(tMol, cand))) {
      if (!activeBonds[A::bondIndex(tMol, bond)]) {
        continue;
      }
      if (n1 == -1) {
        n1 = A::otherAtomIndex(tMol, bond, cand);
      } else if (n2 == -1) {
        n2 = A::otherAtomIndex(tMol, bond, cand);
      } else if (n3 == -1) {
        n3 = A::otherAtomIndex(tMol, bond, cand);
        break;
      }
    }
    CHECK_INVARIANT(n3 != -1, "neighbor not found");

    if (nsmall == 2) {
      // we found two rings find the third one
      // first find the neighbor that is common to the two ring we found so far
      int f = -1;

      if ((std::find(srings[0].begin(), srings[0].end(), n1) !=
           srings[0].end()) &&
          (std::find(srings[1].begin(), srings[1].end(), n1) !=
           srings[1].end())) {
        f = n1;
      } else if ((std::find(srings[0].begin(), srings[0].end(), n2) !=
                  srings[0].end()) &&
                 (std::find(srings[1].begin(), srings[1].end(), n2) !=
                  srings[1].end())) {
        f = n2;
      } else if ((std::find(srings[0].begin(), srings[0].end(), n3) !=
                  srings[0].end()) &&
                 (std::find(srings[1].begin(), srings[1].end(), n3) !=
                  srings[1].end())) {
        f = n3;
      }
      CHECK_INVARIANT(f >= 0, "third ring not found");

      // now find the smallest possible ring that does not contain f
      VECT_INT_VECT trings;
      INT_VECT forb;
      forb.push_back(f);
      smallestRingsBfs(tMol, cand, trings, activeBonds, &forb);
      for (const auto &nring : trings) {
        auto invr = computeRingInvariant(nring, A::numAtoms(tMol));

        if (invars.find(invr) == invars.end()) {
          res.push_back(nring);
          invars.insert(invr);
        }
      }
    }  // doing degree 3 node  - end of 2 smallest rings found for cand
    if (nsmall == 1) {
      // we found 1 ring - we need to find two more that involve the 3rd
      // neighbor
      int f1 = -1, f2 = -1;
      // Which of our three neighbors are in the small ring?
      //   these are f1 and f2
      if (std::find(srings[0].begin(), srings[0].end(), n1) ==
          srings[0].end()) {
        f1 = n2, f2 = n3;
      } else if (std::find(srings[0].begin(), srings[0].end(), n2) ==
                 srings[0].end()) {
        f1 = n1;
        f2 = n3;
      } else if (std::find(srings[0].begin(), srings[0].end(), n3) ==
                 srings[0].end()) {
        f1 = n1;
        f2 = n2;
      }
      CHECK_INVARIANT(f1 >= 0, "rings not found");
      CHECK_INVARIANT(f2 >= 0, "rings not found");

      // now find two rings that include cand, one of these rings should include
      // f1 and the other should include f2

      // first ring with f1 and no f2
      VECT_INT_VECT trings;
      INT_VECT forb;
      forb.push_back(f2);
      smallestRingsBfs(tMol, cand, trings, activeBonds, &forb);
      for (const auto &nring : trings) {
        auto invr = computeRingInvariant(nring, A::numAtoms(tMol));
        if (invars.find(invr) == invars.end()) {
          res.push_back(nring);
          invars.insert(invr);
        }
      }

      // next the ring with f2 and no f1
      trings.clear();
      forb.clear();
      forb.push_back(f1);
      smallestRingsBfs(tMol, cand, trings, activeBonds, &forb);
      for (const auto &nring : trings) {
        auto invr = computeRingInvariant(nring, A::numAtoms(tMol));
        if (invars.find(invr) == invars.end()) {
          res.push_back(nring);
          invars.insert(invr);
        }
      }
    }  // doing node of degree 3 - end of found only 1 smallest ring
  }  // end of found less than 3 smallest ring for the degree 3 node
}

int greatestComFac(long curfac, long nfac) {
  long small;
  long large;
  long rem;

  // Determine which of the numbers is the larger, and which is the smaller
  large = (curfac > nfac) ? curfac : nfac;
  small = (curfac < nfac) ? curfac : nfac;

  // Keep looping until no remainder, as this means it is a factor of both
  while (small != 0) {
    // Set the larger var to the smaller, and set the smaller to the remainder
    // of (large / small)
    rem = (large % small);
    large = small;
    small = rem;
  }

  // By here nLarge will hold the largest common factor, so just return it
  return large;
}

template <class Mol>
bool _atomSearchBFS(const Mol &tMol, unsigned int startAtomIdx,
                    unsigned int endAtomIdx, boost::dynamic_bitset<> &ringAtoms,
                    INT_VECT &res, RINGINVAR_SET &invars) {
  using A = MolAccessor<Mol>;
  res.clear();
  std::deque<INT_VECT> bfsq;

  INT_VECT tv;
  tv.push_back(startAtomIdx);
  bfsq.push_back(tv);
  while (!bfsq.empty()) {
    if (bfsq.size() >= MAX_BFSQ_SIZE) {
      constexpr const char *msg =
          "Maximum BFS search size exceeded.\nThis is likely due to a highly "
          "symmetric fused ring system.";
      BOOST_LOG(rdErrorLog) << msg << std::endl;
      throw ValueErrorException(msg);
    }
    tv = bfsq.front();
    bfsq.pop_front();

    unsigned int currAtomIdx = tv.back();
    const auto currAtom = A::atomWithIndex(tMol, currAtomIdx);
    for (auto nbr : A::atomNeighbors(tMol, currAtom)) {
      auto nbrIdx = A::atomIndex(tMol, nbr);
      if (nbrIdx == endAtomIdx) {
        if (currAtomIdx != startAtomIdx) {
          INT_VECT nv(tv);

          nv.push_back(rdcast<unsigned int>(nbrIdx));
          // make sure the ring we just found isn't already in our set
          // of rings (this was an extension of sf.net issue 249)
          auto invr = computeRingInvariant(nv, A::numAtoms(tMol));
          if (invars.find(invr) == invars.end()) {
            // we're done!
            res.resize(nv.size());
            std::copy(nv.begin(), nv.end(), res.begin());
            return true;
          }
        }
      } else if (ringAtoms[nbrIdx] &&
                 std::find(tv.begin(), tv.end(), nbrIdx) == tv.end()) {
        INT_VECT nv(tv);
        nv.push_back(rdcast<unsigned int>(nbrIdx));

        bfsq.push_back(nv);
      }
    }
  }
  return false;
}

template <class Mol, class BondRef>
bool findRingConnectingAtoms(const Mol &tMol, BondRef bond, VECT_INT_VECT &res,
                             RINGINVAR_SET &invars,
                             boost::dynamic_bitset<> &ringBonds,
                             boost::dynamic_bitset<> &ringAtoms) {
  using A = MolAccessor<Mol>;
  PRECONDITION(A::hasBond(bond), "bad bond");
  PRECONDITION(!ringBonds[A::bondIndex(tMol, bond)], "not a ring bond");
  PRECONDITION(ringAtoms[A::beginAtomIndex(tMol, bond)], "not a ring atom");
  PRECONDITION(ringAtoms[A::endAtomIndex(tMol, bond)], "not a ring atom");

  INT_VECT nring;
  if (_atomSearchBFS(tMol, A::beginAtomIndex(tMol, bond),
                     A::endAtomIndex(tMol, bond), ringAtoms, nring, invars)) {
    auto invr = computeRingInvariant(nring, A::numAtoms(tMol));
    if (invars.find(invr) == invars.end()) {
      res.push_back(nring);
      invars.insert(invr);
      for (unsigned int i = 0; i < nring.size() - 1; ++i) {
        unsigned int bIdx =
            A::bondIndex(tMol, A::bondBetween(tMol, nring[i], nring[i + 1]));
        ringBonds.set(bIdx);
        ringAtoms.set(nring[i]);
      }
      ringBonds.set(A::bondIndex(
          tMol, A::bondBetween(tMol, nring[0], nring[nring.size() - 1])));
      ringAtoms.set(nring[nring.size() - 1]);
    }
  } else {
    return false;
  }
  return true;
}

template <class Mol>
void fastFindRingsHeuristic(const Mol &mol,
                            std::vector<std::vector<int>> &res) {
  using A = MolAccessor<Mol>;
  res.clear();
  unsigned int nats = A::numAtoms(mol);

  INT_VECT atomColors(nats, 0);

  for (unsigned int i = 0; i < nats; ++i) {
    if (atomColors[i]) {
      continue;
    }
    auto atom = A::atomWithIndex(mol, i);
    if (A::degree(mol, atom) < 2) {
      atomColors[i] = 2;
      continue;
    }
    std::vector<decltype(atom)> traversalOrder;
    _DFS(mol, atom, atomColors, traversalOrder, res);
  }
}

template <class Mol>
void findRingsFigueras(const Mol &mol, VECT_INT_VECT &res,
                       bool includeDativeBonds, bool includeHydrogenBonds) {
  using A = MolAccessor<Mol>;
  res.clear();

  // Zero-order bonds are not candidates for rings, and dative bonds and
  // hydrogen bonds may also be out
  const int nbnds = A::numBonds(mol);
  boost::dynamic_bitset<> activeBonds(nbnds);
  activeBonds.set();
  for (auto bond : A::bonds(mol)) {
    if (auto bt = A::bondType(mol, bond);
        bt == BondType::ZERO || (!includeDativeBonds && isDative(bt)) ||
        (!includeHydrogenBonds && bt == BondType::HYDROGEN)) {
      activeBonds[A::bondIndex(mol, bond)] = 0;
    }
  }

  const unsigned int nats = A::numAtoms(mol);
  INT_VECT atomDegrees(nats);
  INT_VECT atomDegreesWithZeroOrderBonds(nats);
  for (unsigned int i = 0; i < nats; ++i) {
    const auto atom = A::atomWithIndex(mol, i);
    int deg = A::degree(mol, atom);
    atomDegrees[i] = deg;
    atomDegreesWithZeroOrderBonds[i] = deg;
    for (const auto bond : A::atomBonds(mol, atom)) {
      auto bt = A::bondType(mol, bond);
      if (bt == BondType::ZERO ||
          (!includeHydrogenBonds && bt == BondType::HYDROGEN) ||
          (!includeDativeBonds && isDative(bt))) {
        atomDegrees[i]--;
      }
    }
  }

  // find the number of fragments in the molecule - we will loop over them
  RINGINVAR_SET invars;
  INT_VECT curFrag;
  boost::dynamic_bitset<> ringAtoms(nats);
  boost::dynamic_bitset<> ringBonds(nbnds);

  const VECT_INT_VECT frags = molFrags(mol);
  // loop over the fragments in a molecule
  for (const auto &curFrag : frags) {
    if (curFrag.size() < 3) {
      continue;
    }

    // the following is the list of atoms that are useful in the next round of
    // trimming basically atoms that become degree 0 or 1 because of bond
    // removals initialized with atoms of degrees 0 and 1
    std::queue<int> changed;
    int bndcnt_with_zero_order_bonds = 0;
    unsigned int nbnds = 0;
    for (auto atom_idx : curFrag) {
      bndcnt_with_zero_order_bonds += atomDegreesWithZeroOrderBonds[atom_idx];

      int deg = atomDegrees[atom_idx];

      nbnds += deg;
      if (deg < 2) {
        changed.push(atom_idx);
      }
    }

    // check to see if this fragment can even have a possible ring
    CHECK_INVARIANT(bndcnt_with_zero_order_bonds % 2 == 0,
                    "fragment graph has a dangling degree");
    bndcnt_with_zero_order_bonds = bndcnt_with_zero_order_bonds / 2;
    int num_possible_rings = bndcnt_with_zero_order_bonds - curFrag.size() + 1;
    if (num_possible_rings < 1) {
      continue;
    }

    CHECK_INVARIANT(nbnds % 2 == 0,
                    "fragment graph problem when including zero-order bonds");
    nbnds = nbnds / 2;

    boost::dynamic_bitset<> doneAts(nats);
    unsigned int nAtomsDone = 0;
    VECT_INT_VECT fragRes;
    while (nAtomsDone <= curFrag.size() - 3) {
      // We can skip the 2 last atoms: if they were in a ring,
      // we'd have already seen it.

      // trim all bonds that connect to degree 0 and 1 atoms
      while (!changed.empty()) {
        auto cand = changed.front();
        changed.pop();
        if (!doneAts[cand]) {
          doneAts.set(cand);
          ++nAtomsDone;
          trimBonds(cand, mol, changed, atomDegrees, activeBonds);
        }
      }

      // all atoms left in the fragment should at least have a degree >= 2
      // collect all the degree two nodes;
      INT_VECT d2nodes;
      pickD2Nodes(mol, d2nodes, curFrag, atomDegrees, activeBonds);
      if (d2nodes.size() > 0) {  // deal with the current degree two nodes
        // place to record any duplicate rings discovered from the current d2
        // nodes
        findRingsD2nodes(mol, fragRes, invars, d2nodes, atomDegrees,
                                    activeBonds, ringBonds, ringAtoms);

        // trim after we have dealt with all the current d2 nodes,
        for (auto d2i : d2nodes) {
          doneAts.set(d2i);
          ++nAtomsDone;
          trimBonds(d2i, mol, changed, atomDegrees, activeBonds);
        }
        // end of degree two nodes
      } else if (nAtomsDone <= curFrag.size() - 3) {
        // now deal with higher degree nodes

        // this is brutal - we have no degree 2 nodes - find the first
        // possible degree 3 node
        int cand = -1;
        for (auto aidi : curFrag) {
          unsigned int deg = atomDegrees[aidi];
          if (deg == 3) {
            cand = (aidi);
            break;
          }
        }

        // if we did not find a degree 3 node we are done
        // REVIEW:
        if (cand == -1) {
          break;
        }
        findRingsD3Node(mol, fragRes, invars, cand, atomDegrees,
                                   activeBonds);
        doneAts.set(cand);
        ++nAtomsDone;
        trimBonds(cand, mol, changed, atomDegrees, activeBonds);
      }  // done with degree 3 node
    }  // done finding rings in this fragment

    // calculate the cyclomatic number for the fragment:
    int nexpt = rdcast<int>((nbnds - curFrag.size() + 1));
    int ssiz = rdcast<int>(fragRes.size());

    // first check that we got at least the number of expected rings
    if (ssiz < nexpt) {
      // Issue 3514824: in certain highly fused ring systems, the algorithm
      // above would miss rings.
      // for this fix to apply we have to have at least one non-ring bond
      // that terminates in ring atoms. Find those bonds:
      std::vector<decltype(A::bondWithIndex(mol, 0))> possibleBonds;
      for (unsigned int i = 0; i < nbnds; ++i) {
        if (!ringBonds[i]) {
          const auto bnd = A::bondWithIndex(mol, i);
          if (ringAtoms[A::beginAtomIndex(mol, bnd)] &&
              ringAtoms[A::endAtomIndex(mol, bnd)]) {
            possibleBonds.push_back(bnd);
            break;
          }
        }
      }
      boost::dynamic_bitset<> deadBonds(A::numBonds(mol));
      while (possibleBonds.size()) {
        bool ringFound = findRingConnectingAtoms(
            mol, possibleBonds[0], fragRes, invars, ringBonds, ringAtoms);
        if (!ringFound) {
          deadBonds.set(A::bondIndex(mol, possibleBonds[0]), 1);
        }
        possibleBonds.clear();
        // check if we need to repeat the process:
        for (unsigned int i = 0; i < nbnds; ++i) {
          if (!ringBonds[i]) {
            const auto bnd = A::bondWithIndex(mol, i);
            if (!deadBonds[A::bondIndex(mol, bnd)] &&
                ringAtoms[A::beginAtomIndex(mol, bnd)] &&
                ringAtoms[A::endAtomIndex(mol, bnd)]) {
              possibleBonds.push_back(bnd);
              break;
            }
          }
        }
      }
      ssiz = rdcast<int>(fragRes.size());
      if (ssiz < nexpt) {
        BOOST_LOG(rdWarningLog)
            << "WARNING: could not find number of expected rings. Switching to "
               "an approximate ring finding algorithm."
            << std::endl;
        fastFindRingsHeuristic(mol, res);
        return;
      }
    }
    res.insert(res.end(), std::make_move_iterator(fragRes.begin()),
               std::make_move_iterator(fragRes.end()));
  }  // done with all fragments

  std::ranges::for_each(res, ::RingUtils::normalizeRing);
  std::ranges::sort(res, MolOps::details::ringComparer);
}

template <class Mol>
void findRingFamilies(const Mol &mol, RingInfo &ringInfo,
                      bool includeDativeBonds, bool includeHydrogenBonds);

template <class Mol>
int findSSSR(Mol &mol, VECT_INT_VECT &res, bool includeDativeBonds,
             bool includeHydrogenBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  res.clear();
  auto ringInfo = A::ringInfo(mol);
  if (ringInfo->isInitialized()) {
    ringInfo->reset();
  }
  ringInfo->initialize(FIND_RING_TYPE_SSSR);

  ringInfo->preallocate(A::numAtoms(mol), A::numBonds(mol));
  findRingFamilies(mol, *ringInfo, includeDativeBonds, includeHydrogenBonds);
  auto urfdata = ringInfo->dp_urfData.get();

  RDL_cycle **sssr = nullptr;
  auto sssrSize = RDL_getSSSR(urfdata, &sssr);
  if (sssrSize == RDL_INVALID_RESULT) {
    throw ValueErrorException("Failed finding a SSSR for the mol.");
  }

  res.reserve(sssrSize);
  for (unsigned int i = 0; i < sssrSize; ++i) {
    auto ring = ::RingUtils::rdlCycleToAtomRing(sssr[i]);
    res.push_back(std::move(ring));
  }
  RDL_deleteCycles(sssr, sssrSize);

  std::ranges::sort(res, MolOps::details::ringComparer);

  storeRingsInfo(mol, res);

  // update the ring memberships of atoms and bonds in the molecule:
  // store the SSSR rings on the molecule as a property
  // we will ignore any existing SSSRs on the molecule - simply overwrite
  return rdcast<int>(res.size());
}

template <class Mol>
void legacySymmetrizeSSSR(Mol &mol, VECT_INT_VECT &res, bool includeDativeBonds,
                          bool includeHydrogenBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  findSSSR(mol, res, includeDativeBonds, includeHydrogenBonds);
  // Mark this as symmetrized so later code does not discard the extra rings.
  A::ringInfo(mol)->initialize(FIND_RING_TYPE_SYMM_SSSR);

  // now check if there are any extra rings on the molecule.
  // We do this using the legacy way: using the modified Figueras
  // algorithm
  std::vector<std::vector<int>> figuerasRings;
  findRingsFigueras(mol, figuerasRings, includeDativeBonds,
                               includeHydrogenBonds);

  // Discard common elements. This is required to prevent duplicates in the
  // final result! Note that both figuerasRings and res need to be sorted!
  std::vector<std::vector<int>> extras;
  extras.reserve(figuerasRings.size());
  std::set_difference(std::make_move_iterator(figuerasRings.begin()),
                      std::make_move_iterator(figuerasRings.end()),
                      res.cbegin(), res.cend(), std::back_inserter(extras),
                      MolOps::details::ringComparer);

  if (extras.empty()) {
    // no extra rings, nothing to be done
    return;
  }

  // get the bond rings: we should have these from the SSSR calculation,
  // so no need to make the conversion, just make a copy.
  auto ringInfo = A::ringInfo(mol);
  const auto bondsssrs = ringInfo->bondRings();

  //
  // For each "extra" ring, figure out if it could replace a single
  // ring in the SSSR. A ring could be swapped out if:
  //
  // * They are the same size
  // * The replacement doesn't remove any bonds from the union of the bonds
  //   in the SSSR.
  //
  // The latter can be checked by determining if the SSSR ring is the unique
  // provider of any ring bond. If it is, the replacement ring must also
  // provide that bond.
  //
  // May miss extra rings that would need to swap two (or three...) rings
  // to be included.

  // counts of each bond
  std::vector<int> bondCounts(A::numBonds(mol), 0);
  for (const auto &r : bondsssrs) {
    for (const auto &b : r) {
      bondCounts[b] += 1;
    }
  }

  INT_VECT extraBondRing;
  VECT_INT_VECT acceptedAtomRings;
  VECT_INT_VECT acceptedBondRings;
  for (auto &extraAtomRing : extras) {
    ringToBonds(extraAtomRing, extraBondRing, mol);
    for (const auto ring : bondsssrs) {
      if (ring.size() != extraBondRing.size()) {
        continue;
      }

      // If `ring` is the only provider of some bond, extraBondRing must also
      // provide that bond.
      bool shareBond = false;
      bool replacesAllUniqueBonds = true;
      for (auto &bondID : ring) {
        const int bondCount = bondCounts[bondID];
        if (bondCount == 1 || !shareBond) {
          if (auto position = std::ranges::find(extraBondRing, bondID);
              position != extraBondRing.end()) {
            shareBond = true;
          } else if (bondCount == 1) {
            // 1 means `ring` is the only ring in the SSSR to provide this
            // bond, and extraBondRing did not provide it (so extraBondRing
            // is not an acceptable substitution in the SSSR for ring)
            replacesAllUniqueBonds = false;
            break;
          }
        }
      }

      if (shareBond && replacesAllUniqueBonds) {
        res.push_back(extraAtomRing);
        acceptedAtomRings.push_back(extraAtomRing);
        acceptedBondRings.push_back(extraBondRing);
        break;
      }
    }
  }
  ringInfo->addRings(acceptedAtomRings, acceptedBondRings);
}

//! Finds \c mol's symmetrized SSSR with RingDecomposerLib's relevant cycles,
//! into \c ringInfo and \c res. Reuses ring families \c ringInfo holds
//! unless \c recalcSSSR.
template <class Mol>
int symmetrizeSSSR(const Mol &mol, RingInfo &ringInfo, VECT_INT_VECT &res,
                   bool recalcSSSR, bool includeDativeBonds,
                   bool includeHydrogenBonds) {
  using A = MolAccessor<Mol>;
  if (ringInfo.isInitialized()) {
    ringInfo.reset(recalcSSSR);
  }
  ringInfo.initialize(FIND_RING_TYPE_SYMM_SSSR);
  if (!ringInfo.areRingFamiliesInitialized()) {
    ringInfo.preallocate(A::numAtoms(mol), A::numBonds(mol));
    findRingFamilies(mol, ringInfo, includeDativeBonds, includeHydrogenBonds);
  }
  res = ringInfo.atomRelevantCycles();
  storeRingsInfo(mol, res, ringInfo);
  return rdcast<int>(res.size());
}

template <class Mol>
int symmetrizeSSSR(Mol &mol, VECT_INT_VECT &res,
                   MolOps::SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  using MolOps::SymmetrizeSSSRAlgorithm;
  if constexpr (!A::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      throw ValueErrorException(
          "v2 has no legacy ring finding: use the RDL or DEFAULT algorithm");
    }
  }
  if constexpr (A::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::DEFAULT) {
      algorithm = MolOps::getUseLegacyRingFinding()
                      ? SymmetrizeSSSRAlgorithm::LEGACY
                      : SymmetrizeSSSRAlgorithm::RDL;
    }
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      auto ringInfo = A::ringInfo(mol);
      if (ringInfo->isInitialized()) {
        ringInfo->reset(recalcSSSR);
      }
      ringInfo->initialize(FIND_RING_TYPE_SYMM_SSSR);
      legacySymmetrizeSSSR(mol, res, includeDativeBonds, includeHydrogenBonds);
      return rdcast<int>(res.size());
    }
  }
  return symmetrizeSSSR(mol, *A::ringInfo(mol), res, recalcSSSR,
                        includeDativeBonds, includeHydrogenBonds);
}

//! Finds \c mol's rings as fastFindRings does, into \c ringInfo.
template <class Mol>
void fastFindRings(const Mol &mol, RingInfo &ringInfo) {
  if (ringInfo.isInitialized()) {
    ringInfo.reset();
  }

  ringInfo.initialize(FIND_RING_TYPE_FAST);

  VECT_INT_VECT res;
  fastFindRingsHeuristic(mol, res);
  storeRingsInfo(mol, res, ringInfo);
}

template <class Mol>
void fastFindRings(Mol &mol) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  fastFindRings(mol, *A::ringInfo(mol));
}

//! Finds \c mol's ring families into \c ringInfo, unless it holds them.
template <class Mol>
void findRingFamilies(const Mol &mol, RingInfo &ringInfo,
                      bool includeDativeBonds, bool includeHydrogenBonds) {
  using A = MolAccessor<Mol>;
  if (ringInfo.isInitialized()) {
    // return if we've done this before
    if (ringInfo.areRingFamiliesInitialized()) {
      return;
    }
  } else {
    ringInfo.initialize();
  }

  // RDL_calculate fails and returns null if the graph is empty,
  // just trick it into not freaking out by giving it a fake atom
  auto numAtoms = A::numAtoms(mol);
  if (numAtoms == 0) {
    numAtoms = 1;
  }

  RDL_graph *graph = RDL_initNewGraph(numAtoms);
  for (auto cbi : A::bonds(mol)) {
    if (auto bt = A::bondType(mol, cbi);
        bt == BondType::ZERO || (!includeDativeBonds && isDative(bt)) ||
        (!includeHydrogenBonds && bt == BondType::HYDROGEN)) {
      continue;
    }

    RDL_addUEdge(graph, A::beginAtomIndex(mol, cbi), A::endAtomIndex(mol, cbi));
  }
  RDL_data *urfdata = RDL_calculate(graph);
  if (urfdata == nullptr) {
    RDL_deleteGraph(graph);
    ringInfo.dp_urfData.reset();
    throw ValueErrorException("Cannot get URFs");
  }
  ringInfo.dp_urfData.reset(urfdata, &RDL_deleteData);
  for (unsigned int i = 0; i < RDL_getNofURF(urfdata); ++i) {
    RDL_node *nodes = nullptr;
    unsigned nNodes = RDL_getNodesForURF(urfdata, i, &nodes);
    if (nNodes == RDL_INVALID_RESULT) {
      free(nodes);
      throw ValueErrorException("Cannot get URF nodes");
    }
    RDL_edge *edges = nullptr;
    unsigned nEdges = RDL_getEdgesForURF(urfdata, i, &edges);
    if (nEdges == RDL_INVALID_RESULT) {
      free(nodes);
      free(edges);
      throw ValueErrorException("Cannot get URF edges");
    }
    INT_VECT nvect(nNodes), evect(nEdges);
    for (unsigned int ridx = 0; ridx < nNodes; ++ridx) {
      nvect[ridx] = nodes[ridx];
    }
    for (unsigned int ridx = 0; ridx < nEdges; ++ridx) {
      unsigned int bidx = edges[ridx][0];
      unsigned int eidx = edges[ridx][1];
      evect[ridx] = A::bondIndex(mol, A::bondBetween(mol, bidx, eidx));
    }
    ringInfo.addRingFamily(nvect, evect);
    free(nodes);
    free(edges);
  }
}

template <class Mol>
void findRingFamilies(Mol &mol, bool includeDativeBonds,
                      bool includeHydrogenBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  findRingFamilies(mol, *A::ringInfo(mol), includeDativeBonds,
                   includeHydrogenBonds);
}
}  // namespace
}  // namespace RDKit::Shared::FindRings

#endif
