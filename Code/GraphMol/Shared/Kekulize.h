//
//  Copyright (C) 2001-2021 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/Kekulize.h
//! The bodies of Kekulize, KekulizeIfPossible, and KekulizeFragment, as
//! templates over the molecule type. Kekulize.cpp builds them for RWMol and
//! V2/Kekulize.cpp for v2's molecule; each includes its handle
//! specializations first and specializes KekuleHydrogens.
#ifndef RD_SHARED_KEKULIZE_H
#define RD_SHARED_KEKULIZE_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Rings.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/Shared/MolHandles.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <boost/container/small_vector.hpp>
#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <map>
#include <numeric>
#include <sstream>
#include <utility>
#include <vector>

namespace RDKit::Shared::Kekulize {
using BondDir = Bond::BondDir;
using BondType = Bond::BondType;

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
template <class Mol>
void backTrack(Mol &mol, int lastOpt, INT_VECT &done, INT_DEQUE &aqueue,
               boost::dynamic_bitset<> &dBndCands,
               boost::dynamic_bitset<> &dBndAdds) {
  const MolHandle molecule(mol);
  // so we made a wrong turn at the lastOpt
  // remove on done list that comes after the lastOpt including itself

  auto ei = std::find(done.begin(), done.end(), lastOpt);
  INT_VECT tdone(done.begin(), ei);

  auto eri = std::find(done.rbegin(), done.rend(), lastOpt);
  ++eri;
  // and push them back onto the stack
  for (auto ri = done.rbegin(); ri != eri; ++ri) {
    aqueue.push_front(*ri);
  }

  // remove any double bonds that were add since we passed through lastOpt
  unsigned int nbnds = molecule.getNumBonds();
  for (unsigned int bi = 0; bi < nbnds; ++bi) {
    if (dBndAdds[bi]) {
      auto bnd = molecule.getBondWithIdx(bi);
      int aid1 = bnd.getBeginAtomIdx();
      int aid2 = bnd.getEndAtomIdx();
      // if one of these atoms has been dealt with before lastOpt
      // we don't have to change the double bond addition
      if ((std::find(tdone.begin(), tdone.end(), aid1) == tdone.end()) &&
          (std::find(tdone.begin(), tdone.end(), aid2) == tdone.end())) {
        // otherwise strip the double bond and set it back to single
        // and add the atoms to candidate for double bonds
        dBndAdds[bi] = 0;
        bnd.setBondType(BondType::SINGLE);
        dBndCands[aid1] = 1;
        dBndCands[aid2] = 1;
      }
    }
  }
  done = tdone;
}

//! What Kekulize does to the hydrogen count of a neutral N or P that loses
//! its aromatic flag with one hydrogen fixed on it (GitHub Issue 141), for
//! each molecule type. Kekulize.cpp and V2/Kekulize.cpp specialize it, with
//! a static member makeCountComputed(mol, atom).
template <class Mol>
struct KekuleHydrogens;

template <class Mol>
void markDbondCands(Mol &mol, const INT_VECT &allAtms,
                    boost::dynamic_bitset<> &dBndCands, INT_VECT &questions,
                    INT_VECT &done) {
  const MolHandle molecule(mol);
  // ok this function does more than mark atoms that are candidates for
  // double bonds during kekulization
  // - check that a non-aromatic atom does not have any aromatic bonds
  // - marks all aromatic bonds to single bonds
  // - marks atoms that can take a double bond

  bool hasAromaticOrDummyAtom =
      std::any_of(allAtms.begin(), allAtms.end(), [molecule](int allAtm) {
        const auto atom = molecule.getAtomWithIdx(allAtm);
        return (!atom.getAtomicNum() || atom.isAromaticAtom());
      });
  // if there's not at least one atom in the ring that's
  // marked as being aromatic or a dummy,
  // there's no point in continuing:
  if (!hasAromaticOrDummyAtom) {
    return;
  }
  const auto rings = molecule.getRingInfo();
  // mark rings which are not candidates for double bonds
  // i.e. that have at least one atom which is in a single ring
  // and is not aromatic
  boost::dynamic_bitset<> isRingNotCand(rings->numRings());
  unsigned int ri = 0;
  for (const auto &aring : rings->atomRings()) {
    isRingNotCand.set(ri);
    for (auto ai : aring) {
      if (molecule.getAtomWithIdx(ai).isAromaticAtom() &&
          rings->numAtomRings(ai) == 1) {
        isRingNotCand.reset(ri);
        break;
      }
    }
    ++ri;
  }
  std::vector<BondDescriptor<Mol>> makeSingle;

  boost::dynamic_bitset<> inAllAtms(molecule.getNumAtoms());
  for (int allAtm : allAtms) {
    inAllAtms.set(allAtm);
    auto at = molecule.getAtomWithIdx(allAtm);

    if (at.getAtomicNum() && !at.isAromaticAtom()) {
      done.push_back(allAtm);
      continue;
    }

    // count the number of neighbors connected with single,
    // double, or aromatic bonds. Along the way, mark
    // bonds that we will later mark as being single:
    int sbo = 0;
    unsigned nToIgnore = 0;
    unsigned int nonArNonDummyNbr = 0;
    for (const auto bond : at.bonds()) {
      auto otherAt = bond.getOtherAtom(at);
      if (otherAt.getAtomicNum() && !otherAt.getIsAromatic() &&
          inAllAtms.test(otherAt.getIdx())) {
        ++nonArNonDummyNbr;
      }
      const auto type = bond.getBondType();
      if (bond.getIsAromatic() &&
          (type == BondType::SINGLE || type == BondType::DOUBLE ||
           type == BondType::AROMATIC)) {
        ++sbo;
        // mark this bond to be marked single later
        // we don't want to do right now because it can screw-up the
        // valence calculation to determine the number of hydrogens below
        makeSingle.push_back(bond.descriptor());
      } else {
        int bondContrib = std::lround(bond.getValenceContrib(at));
        sbo += bondContrib;
        if (!bondContrib) {
          ++nToIgnore;
        }
      }
    }

    auto numAtomRings = rings->numAtomRings(allAtm);
    const auto &riVect = rings->atomMembers(allAtm);
    size_t numNonCandRings = std::count_if(
        riVect.begin(), riVect.end(),
        [&isRingNotCand](int ri) { return isRingNotCand.test(ri); });
    if (!at.getAtomicNum() && nonArNonDummyNbr < numAtomRings &&
        numNonCandRings < numAtomRings) {
      // dummies always start as candidates to have a double bond:
      dBndCands[allAtm] = 1;
      // but they don't have to have one, so mark them as questionable:
      questions.push_back(allAtm);
    } else {
      // for non dummies, it's a bit more work to figure out if they
      // can take a double bond:

      const int numHs = at.getTotalNumHs();
      sbo += numHs;
      auto dv = PeriodicTable::getTable()->getDefaultValence(at.getAtomicNum());
      auto chrg = at.getFormalCharge();
      if (isEarlyAtom(at.getAtomicNum())) {
        chrg = -chrg;  // fix for GitHub #65
      }
      // special case for carbon - see GitHub #539
      if (at.getAtomicNum() == 6 && chrg > 0) {
        chrg = -chrg;
      }
      dv += chrg;
      int tbo = at.getTotalValence();
      int nRadicals = at.getNumRadicalElectrons();
      int totalDegree = at.getDegree() +
                        at.getValence(Atom::ValenceType::IMPLICIT) - nToIgnore;

      const auto &valList =
          PeriodicTable::getTable()->getValenceList(at.getAtomicNum());
      unsigned int vi = 1;

      while (tbo > dv && vi < valList.size() && valList[vi] > 0) {
        dv = valList[vi] + chrg;
        ++vi;
      }

      // Kekulize aromatic N-oxides, such as O=n1ccccc1
      // These only reach here if SANITIZE_CLEANUP is disabled.
      if (tbo == 5 && sbo == 4 && dv == 3 && totalDegree == 3 &&
          nRadicals == 0 && chrg == 0 && numHs == 0) {
        switch (at.getAtomicNum()) {
          case 7:   // N
          case 15:  // P
          case 33:  // As
            dv = 5;
            break;
        }
      }
      if (totalDegree + nRadicals >= dv) {
        // if our degree + nRadicals exceeds the default valence,
        // there's no way we can take a double bond, just continue.
        continue;
      }

      // we're a candidate if our total current bond order + nRadicals + 1
      // matches the valence state
      // (including nRadicals here was SF.net issue 3349243)
      if (dv == (sbo + 1 + nRadicals)) {
        dBndCands[allAtm] = 1;
      } else if (!nRadicals && at.getNoImplicit() && dv == (sbo + 2)) {
        // special case: there is currently no radical on the atom, but if
        // if we allow one then this is a candidate:
        dBndCands[allAtm] = 1;
      }
    }
  }  // loop over all atoms in the fused system

  // now turn all the aromatic bond in this fused system to single
  for (auto bond : makeSingle) {
    BondHandle<Mol>(mol, bond).setBondType(BondType::SINGLE);
  }
}

template <class Mol>
bool kekulizeWorker(Mol &mol, const INT_VECT &allAtms,
                    boost::dynamic_bitset<> dBndCands,
                    boost::dynamic_bitset<> dBndAdds, INT_VECT done,
                    const UINT_VECT &atomRanks, unsigned int maxBackTracks) {
  const MolHandle molecule(mol);
  using boost::container::small_vector;
  INT_DEQUE astack;
  std::map<int, small_vector<int, 4>> options;
  int lastOpt = -1;
  boost::dynamic_bitset<> localBondsAdded(molecule.getNumBonds());
  boost::dynamic_bitset<> inAllAtms(molecule.getNumAtoms());
  for (int allAtm : allAtms) {
    inAllAtms.set(allAtm);
  }

  auto lessByRank = [&atomRanks](int a, int b) {
    const auto ra = atomRanks.at(static_cast<unsigned int>(a));
    const auto rb = atomRanks.at(static_cast<unsigned int>(b));
    return (ra < rb) || (ra == rb && a < b);
  };

  // Prefer starting traversal at atoms which are the *end* of wedged/dashed
  // bonds. Wedged bonds encode stereo and must remain single bonds; by starting
  // the kekulization walk at wedge-end atoms we assign their double bond to a
  // *different* neighbor first, giving the algorithm more freedom to keep the
  // wedged bond single.
  boost::dynamic_bitset<> wedgeEndAtoms(molecule.getNumAtoms());
  for (const auto bond : molecule.bonds()) {
    const auto dir = bond.getBondDir();
    if (dir == BondDir::BEGINWEDGE || dir == BondDir::BEGINDASH) {
      const auto endIdx = bond.getEndAtomIdx();
      if (inAllAtms.test(endIdx)) {
        wedgeEndAtoms.set(endIdx);
      }
    }
  }

  // Pre-sort allAtms: wedge-end atoms first, then by canonical rank.
  // This way the first not-yet-done atom is always the best starting point.
  INT_VECT sortedAtms(allAtms);
  std::sort(sortedAtms.begin(), sortedAtms.end(),
            [&wedgeEndAtoms, &lessByRank](int a, int b) {
              const bool wa = wedgeEndAtoms.test(a);
              const bool wb = wedgeEndAtoms.test(b);
              if (wa != wb) {
                return wa;  // wedge-end atoms come first
              }
              return lessByRank(a, b);
            });

  // ok the algorithm goes something like this
  // - start with an atom that has been marked aromatic before
  // - check if it can have a double bond
  // - add its neighbors to the stack
  // - check if one of its neighbors can also have a double bond
  // - if yes add a double bond.
  // - if multiple neighbors can have double bonds - add them to a
  //   options stack we may have to retrace out path if we chose the
  //   wrong neighbor to add the double bond
  // - if double bond added update the candidates for double bond
  // - move to the next atom on the stack and repeat the process
  // - if an atom that can have multiple a double bond has no
  //   neighbors that can take double bond - we made a mistake
  //   earlier by picking a wrong candidate for double bond
  // - in this case back track to where we made the mistake

  int curr = -1;
  INT_DEQUE btmoves;
  unsigned int numBT = 0;  // number of back tracks so far
  while ((done.size() < sortedAtms.size()) || !astack.empty()) {
    // pick a curr atom to work with
    if (astack.size() > 0) {
      curr = astack.front();
      astack.pop_front();
    } else {
      curr = -1;
      for (int allAtm : sortedAtms) {
        if (std::find(done.begin(), done.end(), allAtm) == done.end()) {
          curr = allAtm;
          break;
        }
      }
    }
    CHECK_INVARIANT(curr >= 0, "starting point not found");
    done.push_back(curr);

    // loop over the neighbors if we can add double bonds or
    // simply push them onto the stack
    small_vector<int, 4> opts;
    bool cCand = false;
    if (dBndCands[curr]) {
      cCand = true;
    }
    int ncnd;
    // if we are here because of backtracking
    if (options.find(curr) != options.end()) {
      opts = options[curr];
      CHECK_INVARIANT(opts.size() > 0, "");
    } else {
      small_vector<int, 4> lstack;
      small_vector<int, 4> optsV;
      small_vector<int, 4> wedgedOptsV;
      small_vector<int, 4> nbrs;
      for (auto nbrAtom : molecule.getAtomWithIdx(curr).neighbors()) {
        const auto nbrIdx = static_cast<int>(nbrAtom.getIdx());
        // ignore if the neighbor is not part of the fused system
        if (!inAllAtms.test(nbrIdx)) {
          continue;
        }
        // ignore if the neighbor has already been dealt with before
        if (std::find(done.begin(), done.end(), nbrIdx) != done.end()) {
          continue;
        }
        nbrs.push_back(nbrIdx);
      }

      std::sort(nbrs.begin(), nbrs.end(), lessByRank);

      for (int nbrIdx : nbrs) {
        auto nbrBond = molecule.getBondBetweenAtoms(curr, nbrIdx);

        // if the neighbor is not on the stack add it
        if (std::find(astack.begin(), astack.end(), nbrIdx) == astack.end()) {
          lstack.push_back(nbrIdx);
        }

        // check if the neighbor is also a candidate for a double bond
        // the refinement that we'll make to the candidate check we've already
        // done is to make sure that the bond is either flagged as aromatic
        // or involves a dummy atom. This was Issue 3525076.
        // This fix is not really 100% of the way there: a situation like
        // that for Issue 3525076 but involving a dummy atom in the cage
        // could lead to the same failure. The full fix would require
        // a fairly detailed analysis of all bonds in the molecule to determine
        // which of them is eligible to be converted.
        if (cCand && dBndCands[nbrIdx] &&
            (nbrBond.getIsAromatic() ||
             molecule.getAtomWithIdx(curr).getAtomicNum() == 0 ||
             molecule.getAtomWithIdx(nbrIdx).getAtomicNum() == 0)) {
          // in order to try and avoid making wedged bonds double, we will add
          // this neighbor at the back of the options after this loop if the
          // bond is wedged. otherwise we append it to the options directly
          const auto dir = nbrBond.getBondDir();
          if (dir == BondDir::BEGINWEDGE || dir == BondDir::BEGINDASH) {
            wedgedOptsV.push_back(nbrIdx);
          } else {
            optsV.push_back(nbrIdx);
          }
        }  // end of curr atoms can have a double bond
      }  // end of looping over neighbors

      // Non-wedged options first, then wedged — both already in rank order
      // because nbrs was pre-sorted by lessByRank above.
      for (int v : optsV) {
        opts.push_back(v);
      }
      for (int v : wedgedOptsV) {
        opts.push_back(v);
      }
      astack.insert(astack.end(), lstack.begin(), lstack.end());
    }
    // now add a double bond from current to one of the neighbors if we can
    if (cCand) {
      if (!opts.empty()) {
        ncnd = opts.front();
        opts.erase(opts.begin());
        auto bnd = molecule.getBondBetweenAtoms(curr, ncnd);
        bnd.setBondType(BondType::DOUBLE);
        if (bnd.getBondDir() != BondDir::NONE) {
          bnd.setBondDir(BondDir::NONE);
        }

        // remove current and the neighbor from the dBndCands list
        dBndCands[curr] = 0;
        dBndCands[ncnd] = 0;

        // add them to the list of bonds to which have been made double
        dBndAdds[bnd.getIdx()] = 1;
        localBondsAdded[bnd.getIdx()] = 1;

        // if this is an atom we previously visted and picked we
        // simply tried a different option now, overwrite the options
        // stored for this atoms
        if (options.find(curr) != options.end()) {
          if (opts.size() == 0) {
            options.erase(curr);
            btmoves.pop_back();
            if (btmoves.size() > 0) {
              lastOpt = btmoves.back();
            } else {
              lastOpt = -1;
            }
          } else {
            options[curr] = opts;
          }
        } else {
          // this is new atoms we are trying and have other
          // neighbors as options to add double bond store this to
          // the options stack, we may have made a mistake in
          // which one we chose and have to return here
          if (opts.size() > 0) {
            lastOpt = curr;
            btmoves.push_back(lastOpt);
            options[curr] = opts;
          }
        }

      }  // end of adding a double bond
      else if (molecule.getAtomWithIdx(curr).getAtomicNum()) {
        // we have a non-dummy atom that should be getting a double
        // bond but none of the neighbors can take one. Most likely
        // because of a wrong choice earlier so back track
        if ((lastOpt >= 0) && (numBT < maxBackTracks)) {
          backTrack(mol, lastOpt, done, astack, dBndCands, dBndAdds);
          ++numBT;
        } else {
          // undo any remaining changes we made while here
          // this was github #962
          for (unsigned int bidx = 0; bidx < molecule.getNumBonds(); ++bidx) {
            if (localBondsAdded[bidx]) {
              molecule.getBondWithIdx(bidx).setBondType(BondType::SINGLE);
            }
          }
          return false;
        }
      }  // end of else try to backtrack
    }  // end of curr atom atom being a cand for double bond
  }  // end of while we are not done with all atoms
  return true;
}

class QuestionEnumerator {
 public:
  QuestionEnumerator(INT_VECT questions)
      : d_questions(std::move(questions)), d_state(d_questions.size()) {
    if (!d_state.empty()) {
      // Start at one because the empty subset has already been attempted.
      d_state.set(0);
    }
  }
  INT_VECT next() {
    INT_VECT res;
    if (d_done) {
      return res;
    }
    for (size_t i = 0; i < d_questions.size(); ++i) {
      if (d_state.test(i)) {
        res.push_back(d_questions[i]);
      }
    }

    size_t pos = 0;
    while (pos < d_state.size() && d_state.test(pos)) {
      d_state.reset(pos++);
    }
    if (pos == d_state.size()) {
      d_done = true;
    } else {
      d_state.set(pos);
    }
    return res;
  }

 private:
  INT_VECT d_questions;
  boost::dynamic_bitset<> d_state;
  bool d_done = false;
};

template <class Mol>
bool permuteDummiesAndKekulize(Mol &mol, const INT_VECT &allAtms,
                               boost::dynamic_bitset<> dBndCands,
                               INT_VECT &questions, const UINT_VECT &atomRanks,
                               unsigned int maxBackTracks) {
  const MolHandle molecule(mol);
  boost::dynamic_bitset<> atomsInPlay(molecule.getNumAtoms());
  for (int allAtm : allAtms) {
    atomsInPlay[allAtm] = 1;
  }
  bool kekulized = false;
  QuestionEnumerator qEnum(questions);
  while (!kekulized && questions.size()) {
    boost::dynamic_bitset<> dBndAdds(molecule.getNumBonds());
    INT_VECT done;
    // reset the state: all aromatic bonds are remarked to single:
    for (const auto bond : molecule.bonds()) {
      if (bond.getIsAromatic() && bond.getBondType() != BondType::SINGLE &&
          atomsInPlay[bond.getBeginAtomIdx()] &&
          atomsInPlay[bond.getEndAtomIdx()]) {
        bond.setBondType(BondType::SINGLE);
      }
    }
    // pick a new permutation of the questionable atoms:
    const auto &switchOff = qEnum.next();
    if (!switchOff.size()) {
      break;
    }
    auto tCands = dBndCands;
    for (int it : switchOff) {
      tCands[it] = 0;
    }
    // try kekulizing again:
    kekulized = kekulizeWorker(mol, allAtms, tCands, dBndAdds, done, atomRanks,
                               maxBackTracks);
  }
  return kekulized;
}

template <class Mol>
void kekulizeFused(Mol &mol, const VECT_INT_VECT &arings,
                   const UINT_VECT &atomRanks, unsigned int maxBackTracks) {
  const MolHandle molecule(mol);
  // get all the atoms in the ring system
  INT_VECT allAtms;
  Union(arings, allAtms);
  // get all the atoms that are candidates to receive a double bond
  // also mark atoms in the fused system that are not aromatic to begin with
  // as done. Mark all the bonds that are part of the aromatic system
  // to be single bonds
  INT_VECT done;
  INT_VECT questions;
  auto nats = molecule.getNumAtoms();
  auto nbnds = molecule.getNumBonds();
  boost::dynamic_bitset<> dBndCands(nats);
  boost::dynamic_bitset<> dBndAdds(nbnds);
  markDbondCands(mol, allAtms, dBndCands, questions, done);

  auto kekulized = kekulizeWorker(mol, allAtms, dBndCands, dBndAdds, done,
                                  atomRanks, maxBackTracks);
  if (!kekulized && questions.size()) {
    // we failed, but there are some dummy atoms we can try permuting.
    kekulized = permuteDummiesAndKekulize(mol, allAtms, dBndCands, questions,
                                          atomRanks, maxBackTracks);
  }
  if (!kekulized) {
    // we exhausted all option (or crossed the allowed
    // number of backTracks) and we still need to backtrack
    // can't kekulize this thing
    std::vector<unsigned int> problemAtoms;
    std::ostringstream errout;
    errout << "Can't kekulize mol.";
    errout << "  Unkekulized atoms:";
    for (unsigned int i = 0; i < nats; ++i) {
      if (dBndCands[i]) {
        errout << " " << i;
        problemAtoms.push_back(i);
      }
    }
    std::string msg = errout.str();
    BOOST_LOG(rdErrorLog) << msg << std::endl;
    throw KekulizeException(msg, problemAtoms);
  }
}

template <class Mol>
void KekulizeFragment(Mol &mol, const boost::dynamic_bitset<> &atomsToUse,
                      boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds,
                      bool canonical, unsigned int maxBackTracks) {
  const MolHandle molecule(mol);
  PRECONDITION(atomsToUse.size() == molecule.getNumAtoms(),
               "atomsToUse is wrong size");
  PRECONDITION(bondsToUse.size() == molecule.getNumBonds(),
               "bondsToUse is wrong size");
  // if there are no atoms to use we can directly return
  if (atomsToUse.none()) {
    return;
  }

  // there's no point doing kekulization if there are no aromatic bonds
  // without queries:
  bool foundAromatic = false;
  for (const auto bond : molecule.bonds()) {
    if (bondsToUse[bond.getIdx()]) {
      if (bond.hasBondTypeQuery()) {
        // we don't kekulize bonds with bond type queries
        bondsToUse[bond.getIdx()] = 0;
      } else if (bond.getIsAromatic()) {
        foundAromatic = true;
      }
    }
  }

  // before everything do implicit valence calculation and store them
  // we will repeat after kekulization and compare for the sake of error
  // checking
  auto numAtoms = molecule.getNumAtoms();
  INT_VECT valences(numAtoms);
  boost::dynamic_bitset<> dummyAts(numAtoms);

  for (auto atom : molecule.atoms()) {
    const auto atomIdx = atom.getIdx();
    if (!atomsToUse[atomIdx]) {
      continue;
    }
    atom.calcImplicitValence();
    valences[atomIdx] = atom.getTotalValence();
    if (atom.isAromaticAtom()) {
      foundAromatic = true;
    }
    if (!atom.getAtomicNum()) {
      dummyAts[atomIdx] = 1;
    }
  }
  if (!foundAromatic) {
    return;
  }
  UINT_VECT atomRanks(molecule.getNumAtoms());
  if (canonical) {
    molecule.rankFragmentAtoms(atomRanks, atomsToUse, bondsToUse);
  } else {
    // When canonical=false (e.g. during sanitization), we skip the
    // expensive ranking step and use atom indices directly.  This is
    // appropriate because sanitization runs *before* stereo perception:
    // canonical ranking would be based on incomplete chemistry and the
    // "deterministic" result would be meaningless.  Callers who need a
    // canonical Kekulé form should call Kekulize() with canonical=true
    // after the molecule is fully sanitized and stereo has been assigned.
    std::iota(atomRanks.begin(), atomRanks.end(), 0u);
  }
  // if any bonds to kekulize then give it a try:
  if (bondsToUse.any()) {
    // A bit on the state of the molecule at this point
    // - aromatic and non aromatic atoms and bonds may be mixed up

    // - for all aromatic bonds it is assumed that that both the following
    //   are true:
    //       - getIsAromatic returns true
    //       - getBondType return aromatic
    // - all aromatic atoms return true for "getIsAromatic"

    // first find all the simple rings in the molecule that are not
    // completely composed of dummy atoms
    if (!molecule.getRingInfo()->isInitialized()) {
      molecule.findSSSR();
    }
    const auto allrings = molecule.getRingInfo()->atomRings();
    const auto allbrings = molecule.getRingInfo()->bondRings();
    auto containsNonDummy = [&atomsToUse,
                             &dummyAts](std::span<const int> ring) {
      bool ringOk = false;
      for (auto ai : ring) {
        if (!atomsToUse[ai]) {
          return false;
        }
        if (!dummyAts[ai]) {
          ringOk = true;
        }
      }
      return ringOk;
    };
    auto copyBondRingsWithinFragment = [&bondsToUse](const auto &ring) {
      return std::all_of(ring.begin(), ring.end(), [&bondsToUse](const int bi) {
        return bondsToUse[bi];
      });
    };
    VECT_INT_VECT arings;
    VECT_INT_VECT brings;
    for (unsigned i = 0; i < allbrings.size(); ++i) {
      if (containsNonDummy(allrings[i]) &&
          copyBondRingsWithinFragment(allbrings[i])) {
        brings.emplace_back(allbrings[i].begin(), allbrings[i].end());
        arings.emplace_back(allrings[i].begin(), allrings[i].end());
      }
    }

    // group the rings into fused systems, i.e. rings that share at least one
    // bond
    for (const auto &fused : RingUtils::findFusedRingSystems(brings)) {
      VECT_INT_VECT frings(fused.size());
      std::transform(fused.begin(), fused.end(), frings.begin(),
                     [&arings](const int ri) { return arings[ri]; });
      kekulizeFused(mol, frings, atomRanks, maxBackTracks);
    }
  }
  if (markAtomsBonds) {
    // if we want the atoms and bonds to be marked non-aromatic do
    // that here.
    if (!molecule.getRingInfo()->isInitialized()) {
      molecule.findSSSR();
    }
    for (auto bond : molecule.bonds()) {
      if (bondsToUse[bond.getIdx()]) {
        bond.setIsAromatic(false);
      }
    }
    for (auto atom : molecule.atoms()) {
      const auto atomIdx = atom.getIdx();
      if (atomsToUse[atomIdx] && atom.getIsAromatic()) {
        // if we're doing the full molecule and there are aromatic atoms not in
        // a ring, throw an exception
        if (atomsToUse.all() && bondsToUse.all() &&
            !molecule.getRingInfo()->numAtomRings(atomIdx)) {
          std::ostringstream errout;
          errout << "non-ring atom " << atomIdx << " marked aromatic";
          auto msg = errout.str();
          BOOST_LOG(rdErrorLog) << msg << std::endl;
          throw AtomKekulizeException(msg, atomIdx);
        }
        atom.setIsAromatic(false);
        // make sure "explicit" Hs on things like pyrroles don't hang around
        // this was Github Issue 141
        if ((atom.getAtomicNum() == 7 || atom.getAtomicNum() == 15) &&
            atom.getFormalCharge() == 0 && atom.getNumExplicitHs() == 1) {
          KekuleHydrogens<Mol>::makeCountComputed(mol, atom.descriptor());
          atom.updatePropertyCache();
        }
      }
    }
  }

  // ok some error checking here force a implicit valence
  // calculation that should do some error checking by itself. In
  // addition compare them to what they were before kekulizing
  for (auto atom : molecule.atoms()) {
    const auto atomIdx = atom.getIdx();
    if (!atomsToUse[atomIdx]) {
      continue;
    }
    int val = atom.getTotalValence();
    if (val != valences[atomIdx]) {
      std::ostringstream errout;
      errout << "Kekulization somehow screwed up valence on " << atomIdx << ": "
             << val << "!=" << valences[atomIdx] << std::endl;
      auto msg = errout.str();
      BOOST_LOG(rdErrorLog) << msg << std::endl;
      throw AtomKekulizeException(msg, atomIdx);
    }
  }
}

template <class Mol>
void Kekulize(Mol &mol, bool markAtomsBonds, bool canonical,
              unsigned int maxBackTracks) {
  const MolHandle molecule(mol);
  boost::dynamic_bitset<> atomsToUse(molecule.getNumAtoms());
  atomsToUse.set();
  boost::dynamic_bitset<> bondsToUse(molecule.getNumBonds());
  bondsToUse.set();
  KekulizeFragment(mol, atomsToUse, bondsToUse, markAtomsBonds, canonical,
                   maxBackTracks);
}

template <class Mol>
bool KekulizeIfPossible(Mol &mol, bool markAtomsBonds, bool canonical,
                        unsigned int maxBackTracks) {
  const MolHandle molecule(mol);
  boost::dynamic_bitset<> aromaticBonds(molecule.getNumBonds());
  for (const auto bond : molecule.bonds()) {
    if (bond.getIsAromatic()) {
      aromaticBonds.set(bond.getIdx());
    }
  }
  boost::dynamic_bitset<> aromaticAtoms(molecule.getNumAtoms());
  for (const auto atom : molecule.atoms()) {
    if (atom.isAromaticAtom()) {
      aromaticAtoms.set(atom.getIdx());
    }
  }
  bool res = true;
  try {
    Kekulize(mol, markAtomsBonds, canonical, maxBackTracks);
  } catch (const MolSanitizeException &) {
    res = false;
    for (unsigned int i = 0; i < molecule.getNumBonds(); ++i) {
      if (aromaticBonds[i]) {
        auto bond = molecule.getBondWithIdx(i);
        bond.setIsAromatic(true);
        bond.setBondType(BondType::AROMATIC);
      }
    }
    for (unsigned int i = 0; i < molecule.getNumAtoms(); ++i) {
      if (aromaticAtoms[i]) {
        molecule.getAtomWithIdx(i).setIsAromatic(true);
      }
    }
  }
  return res;
}
}  // namespace
}  // namespace RDKit::Shared::Kekulize

#endif
