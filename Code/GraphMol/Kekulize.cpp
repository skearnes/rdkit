//
//  Copyright (C) 2001-2021 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDKitBase.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/new_canon.h>
#include <GraphMol/Rings.h>
#include <GraphMol/V2/RDMolConversion.h>
#include <GraphMol/SanitException.h>
#include <RDGeneral/RDLog.h>
#include <boost/dynamic_bitset.hpp>
#include <numeric>
#include <utility>

#include <GraphMol/V2/MolAccessFunctions.h>

namespace RDKit {
// Local utility namespace
namespace {
using namespace MolAccess;
using v2::BondEnums::BondDir;
using v2::BondEnums::BondType;

template <class Mol>
void backTrack(Mol &mol, INT_INT_DEQ_MAP &, int lastOpt, INT_VECT &done,
               INT_DEQUE &aqueue, boost::dynamic_bitset<> &dBndCands,
               boost::dynamic_bitset<> &dBndAdds) {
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
  unsigned int nbnds = mol.getNumBonds();
  for (unsigned int bi = 0; bi < nbnds; ++bi) {
    if (dBndAdds[bi]) {
      auto bnd = bondWithIndex(mol, bi);
      int aid1 = beginAtomIndex(mol, bnd);
      int aid2 = endAtomIndex(mol, bnd);
      // if one of these atoms has been dealt with before lastOpt
      // we don't have to change the double bond addition
      if ((std::find(tdone.begin(), tdone.end(), aid1) == tdone.end()) &&
          (std::find(tdone.begin(), tdone.end(), aid2) == tdone.end())) {
        // otherwise strip the double bond and set it back to single
        // and add the atoms to candidate for double bonds
        dBndAdds[bi] = 0;
        setBondType(mol, bnd, BondType::SINGLE);
        dBndCands[aid1] = 1;
        dBndCands[aid2] = 1;
      }
    }
  }
  done = tdone;
}

// v1's implicit valence: the hydrogens the valence model adds, without v1's
// explicit hydrogens. For an RDMol, its computed count, or none when the count
// is fixed.
unsigned int implicitValence(const ROMol &, const Atom *atom) {
  return atom->getValence(Atom::ValenceType::IMPLICIT);
}
unsigned int implicitValence(const v2::RDMol &mol, atomindex_t atomIdx) {
  const auto &atom = mol.getAtom(atomIdx);
  return atom.getImplicitHsFixed() ? 0 : atom.getNumImplicitHs();
}

template <class Mol>
void markDbondCands(Mol &mol, const INT_VECT &allAtms,
                    boost::dynamic_bitset<> &dBndCands, INT_VECT &questions,
                    INT_VECT &done) {
  // ok this function does more than mark atoms that are candidates for
  // double bonds during kekulization
  // - check that a non-aromatic atom does not have any aromatic bonds
  // - marks all aromatic bonds to single bonds
  // - marks atoms that can take a double bond

  bool hasAromaticOrDummyAtom =
      std::any_of(allAtms.begin(), allAtms.end(), [&mol](int allAtm) {
        const auto atom = atomWithIndex(mol, allAtm);
        return (!atomicNum(mol, atom) || isAromaticAtom(mol, atom));
      });
  // if there's not at least one atom in the ring that's
  // marked as being aromatic or a dummy,
  // there's no point in continuing:
  if (!hasAromaticOrDummyAtom) {
    return;
  }
  const auto rings = ringInfo(mol);
  // mark rings which are not candidates for double bonds
  // i.e. that have at least one atom which is in a single ring
  // and is not aromatic
  boost::dynamic_bitset<> isRingNotCand(rings->numRings());
  unsigned int ri = 0;
  for (const auto &aring : rings->atomRings()) {
    isRingNotCand.set(ri);
    for (auto ai : aring) {
      if (isAromaticAtom(mol, atomWithIndex(mol, ai)) &&
          rings->numAtomRings(ai) == 1) {
        isRingNotCand.reset(ri);
        break;
      }
    }
    ++ri;
  }
  std::vector<decltype(noBond(mol))> makeSingle;

  boost::dynamic_bitset<> inAllAtms(mol.getNumAtoms());
  for (int allAtm : allAtms) {
    inAllAtms.set(allAtm);
    auto at = atomWithIndex(mol, allAtm);

    if (atomicNum(mol, at) && !isAromaticAtom(mol, at)) {
      done.push_back(allAtm);
      continue;
    }

    // count the number of neighbors connected with single,
    // double, or aromatic bonds. Along the way, mark
    // bonds that we will later mark as being single:
    int sbo = 0;
    unsigned nToIgnore = 0;
    unsigned int nonArNonDummyNbr = 0;
    for (const auto bond : atomBonds(mol, at)) {
      auto otherAt = otherAtom(mol, bond, at);
      if (atomicNum(mol, otherAt) && !atomIsAromatic(mol, otherAt) &&
          inAllAtms.test(atomIndex(mol, otherAt))) {
        ++nonArNonDummyNbr;
      }
      const auto type = bondType(mol, bond);
      if (bondIsAromatic(mol, bond) &&
          (type == BondType::SINGLE || type == BondType::DOUBLE ||
           type == BondType::AROMATIC)) {
        ++sbo;
        // mark this bond to be marked single later
        // we don't want to do right now because it can screw-up the
        // valence calculation to determine the number of hydrogens below
        makeSingle.push_back(bond);
      } else {
        int bondContrib = std::lround(valenceContrib(mol, bond, at));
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
    if (!atomicNum(mol, at) && nonArNonDummyNbr < numAtomRings &&
        numNonCandRings < numAtomRings) {
      // dummies always start as candidates to have a double bond:
      dBndCands[allAtm] = 1;
      // but they don't have to have one, so mark them as questionable:
      questions.push_back(allAtm);
    } else {
      // for non dummies, it's a bit more work to figure out if they
      // can take a double bond:

      const int numHs = totalNumHs(mol, at);
      sbo += numHs;
      auto dv =
          PeriodicTable::getTable()->getDefaultValence(atomicNum(mol, at));
      auto chrg = formalCharge(mol, at);
      if (isEarlyAtom(atomicNum(mol, at))) {
        chrg = -chrg;  // fix for GitHub #65
      }
      // special case for carbon - see GitHub #539
      if (atomicNum(mol, at) == 6 && chrg > 0) {
        chrg = -chrg;
      }
      dv += chrg;
      int tbo = totalValence(mol, at);
      int nRadicals = numRadicalElectrons(mol, at);
      int totalDegree = degree(mol, at) + implicitValence(mol, at) - nToIgnore;

      const auto &valList =
          PeriodicTable::getTable()->getValenceList(atomicNum(mol, at));
      unsigned int vi = 1;

      while (tbo > dv && vi < valList.size() && valList[vi] > 0) {
        dv = valList[vi] + chrg;
        ++vi;
      }

      // Kekulize aromatic N-oxides, such as O=n1ccccc1
      // These only reach here if SANITIZE_CLEANUP is disabled.
      if (tbo == 5 && sbo == 4 && dv == 3 && totalDegree == 3 &&
          nRadicals == 0 && chrg == 0 && numHs == 0) {
        switch (atomicNum(mol, at)) {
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
      } else if (!nRadicals && hydrogenCountFixed(mol, at) && dv == (sbo + 2)) {
        // special case: there is currently no radical on the atom, but if
        // if we allow one then this is a candidate:
        dBndCands[allAtm] = 1;
      }
    }
  }  // loop over all atoms in the fused system

  // now turn all the aromatic bond in this fused system to single
  for (auto bond : makeSingle) {
    setBondType(mol, bond, BondType::SINGLE);
  }
}

template <class Mol>
bool kekulizeWorker(Mol &mol, const INT_VECT &allAtms,
                    boost::dynamic_bitset<> dBndCands,
                    boost::dynamic_bitset<> dBndAdds, INT_VECT done,
                    const UINT_VECT &atomRanks, unsigned int maxBackTracks) {
  INT_DEQUE astack;
  INT_INT_DEQ_MAP options;
  int lastOpt = -1;
  boost::dynamic_bitset<> localBondsAdded(mol.getNumBonds());
  boost::dynamic_bitset<> inAllAtms(mol.getNumAtoms());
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
  boost::dynamic_bitset<> wedgeEndAtoms(mol.getNumAtoms());
  for (const auto bond : bonds(mol)) {
    const auto dir = bondDir(mol, bond);
    if (dir == BondDir::BEGINWEDGE || dir == BondDir::BEGINDASH) {
      const auto endIdx = endAtomIndex(mol, bond);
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
    INT_DEQUE opts;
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
      INT_DEQUE lstack;
      std::vector<int> optsV;
      std::vector<int> wedgedOptsV;
      std::vector<int> nbrs;
      for (auto nbrAtom : atomNeighbors(mol, atomWithIndex(mol, curr))) {
        const auto nbrIdx = static_cast<int>(atomIndex(mol, nbrAtom));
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
        auto nbrBond = bondBetween(mol, curr, nbrIdx);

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
            (bondIsAromatic(mol, nbrBond) ||
             atomicNum(mol, atomWithIndex(mol, curr)) == 0 ||
             atomicNum(mol, atomWithIndex(mol, nbrIdx)) == 0)) {
          // in order to try and avoid making wedged bonds double, we will add
          // this neighbor at the back of the options after this loop if the
          // bond is wedged. otherwise we append it to the options directly
          const auto dir = bondDir(mol, nbrBond);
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
        opts.pop_front();
        auto bnd = bondBetween(mol, curr, ncnd);
        setBondType(mol, bnd, BondType::DOUBLE);
        if (bondDir(mol, bnd) != BondDir::NONE) {
          setBondDir(mol, bnd, BondDir::NONE);
        }

        // remove current and the neighbor from the dBndCands list
        dBndCands[curr] = 0;
        dBndCands[ncnd] = 0;

        // add them to the list of bonds to which have been made double
        dBndAdds[bondIndex(mol, bnd)] = 1;
        localBondsAdded[bondIndex(mol, bnd)] = 1;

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
      else if (atomicNum(mol, atomWithIndex(mol, curr))) {
        // we have a non-dummy atom that should be getting a double
        // bond but none of the neighbors can take one. Most likely
        // because of a wrong choice earlier so back track
        if ((lastOpt >= 0) && (numBT < maxBackTracks)) {
          backTrack(mol, options, lastOpt, done, astack, dBndCands, dBndAdds);
          ++numBT;
        } else {
          // undo any remaining changes we made while here
          // this was github #962
          for (unsigned int bidx = 0; bidx < mol.getNumBonds(); ++bidx) {
            if (localBondsAdded[bidx]) {
              setBondType(mol, bondWithIndex(mol, bidx), BondType::SINGLE);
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
  boost::dynamic_bitset<> atomsInPlay(mol.getNumAtoms());
  for (int allAtm : allAtms) {
    atomsInPlay[allAtm] = 1;
  }
  bool kekulized = false;
  QuestionEnumerator qEnum(questions);
  while (!kekulized && questions.size()) {
    boost::dynamic_bitset<> dBndAdds(mol.getNumBonds());
    INT_VECT done;
    // reset the state: all aromatic bonds are remarked to single:
    for (const auto bond : bonds(mol)) {
      if (bondIsAromatic(mol, bond) &&
          bondType(mol, bond) != BondType::SINGLE &&
          atomsInPlay[beginAtomIndex(mol, bond)] &&
          atomsInPlay[endAtomIndex(mol, bond)]) {
        setBondType(mol, bond, BondType::SINGLE);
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
  // get all the atoms in the ring system
  INT_VECT allAtms;
  Union(arings, allAtms);
  // get all the atoms that are candidates to receive a double bond
  // also mark atoms in the fused system that are not aromatic to begin with
  // as done. Mark all the bonds that are part of the aromatic system
  // to be single bonds
  INT_VECT done;
  INT_VECT questions;
  auto nats = mol.getNumAtoms();
  auto nbnds = mol.getNumBonds();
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

//! Ranks the fragment's atoms canonically. Canonical ranking is not ported to
//! RDMol, so an RDMol's atoms are ranked on a v1 copy of it.
void rankFragment(const ROMol &mol, UINT_VECT &atomRanks,
                  const boost::dynamic_bitset<> &atomsToUse,
                  const boost::dynamic_bitset<> &bondsToUse) {
  Canon::rankFragmentAtoms(mol, atomRanks, atomsToUse, bondsToUse);
}
void rankFragment(const v2::RDMol &mol, UINT_VECT &atomRanks,
                  const boost::dynamic_bitset<> &atomsToUse,
                  const boost::dynamic_bitset<> &bondsToUse) {
  Canon::rankFragmentAtoms(toRWMol(mol), atomRanks, atomsToUse, bondsToUse);
}

// What Kekulize does to the hydrogen count of a neutral N or P that loses its
// aromatic flag with one hydrogen fixed on it (GitHub Issue 141). v1 drops the
// explicit hydrogen and computes the count; an RDMol makes its count computed
// again.
void makeHydrogenCountComputed(ROMol &, Atom *atom) {
  atom->setNoImplicit(false);
  atom->setNumExplicitHs(0);
}
void makeHydrogenCountComputed(v2::RDMol &mol, atomindex_t atomIdx) {
  mol.getAtom(atomIdx).setImplicitHsFixed(false);
}

template <class Mol>
void KekulizeFragment(Mol &mol, const boost::dynamic_bitset<> &atomsToUse,
                      boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds,
                      bool canonical, unsigned int maxBackTracks) {
  using MolOps::findSSSR;
  using v2::MolOps::findSSSR;
  PRECONDITION(atomsToUse.size() == mol.getNumAtoms(),
               "atomsToUse is wrong size");
  PRECONDITION(bondsToUse.size() == mol.getNumBonds(),
               "bondsToUse is wrong size");
  // if there are no atoms to use we can directly return
  if (atomsToUse.none()) {
    return;
  }

  // there's no point doing kekulization if there are no aromatic bonds
  // without queries:
  bool foundAromatic = false;
  for (const auto bond : bonds(mol)) {
    if (bondsToUse[bondIndex(mol, bond)]) {
      if (hasBondTypeQuery(mol, bond)) {
        // we don't kekulize bonds with bond type queries
        bondsToUse[bondIndex(mol, bond)] = 0;
      } else if (bondIsAromatic(mol, bond)) {
        foundAromatic = true;
      }
    }
  }

  // before everything do implicit valence calculation and store them
  // we will repeat after kekulization and compare for the sake of error
  // checking
  auto numAtoms = mol.getNumAtoms();
  INT_VECT valences(numAtoms);
  boost::dynamic_bitset<> dummyAts(numAtoms);

  for (auto atom : atoms(mol)) {
    const auto atomIdx = atomIndex(mol, atom);
    if (!atomsToUse[atomIdx]) {
      continue;
    }
    calcImplicitValence(mol, atom);
    valences[atomIdx] = totalValence(mol, atom);
    if (isAromaticAtom(mol, atom)) {
      foundAromatic = true;
    }
    if (!atomicNum(mol, atom)) {
      dummyAts[atomIdx] = 1;
    }
  }
  if (!foundAromatic) {
    return;
  }
  UINT_VECT atomRanks(mol.getNumAtoms());
  if (canonical) {
    rankFragment(mol, atomRanks, atomsToUse, bondsToUse);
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
    if (!ringInfo(mol)->isInitialized()) {
      findSSSR(mol);
    }
    const auto allrings = ringInfo(mol)->atomRings();
    const auto allbrings = ringInfo(mol)->bondRings();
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
    if (!ringInfo(mol)->isInitialized()) {
      findSSSR(mol);
    }
    for (auto bond : bonds(mol)) {
      if (bondsToUse[bondIndex(mol, bond)]) {
        setBondIsAromatic(mol, bond, false);
      }
    }
    for (auto atom : atoms(mol)) {
      const auto atomIdx = atomIndex(mol, atom);
      if (atomsToUse[atomIdx] && atomIsAromatic(mol, atom)) {
        // if we're doing the full molecule and there are aromatic atoms not in
        // a ring, throw an exception
        if (atomsToUse.all() && bondsToUse.all() &&
            !ringInfo(mol)->numAtomRings(atomIdx)) {
          std::ostringstream errout;
          errout << "non-ring atom " << atomIdx << " marked aromatic";
          auto msg = errout.str();
          BOOST_LOG(rdErrorLog) << msg << std::endl;
          throw AtomKekulizeException(msg, atomIdx);
        }
        setAtomIsAromatic(mol, atom, false);
        // make sure "explicit" Hs on things like pyrroles don't hang around
        // this was Github Issue 141
        if ((atomicNum(mol, atom) == 7 || atomicNum(mol, atom) == 15) &&
            formalCharge(mol, atom) == 0 && numExplicitHs(mol, atom) == 1) {
          makeHydrogenCountComputed(mol, atom);
          updatePropertyCache(mol, atom);
        }
      }
    }
  }

  // ok some error checking here force a implicit valence
  // calculation that should do some error checking by itself. In
  // addition compare them to what they were before kekulizing
  for (auto atom : atoms(mol)) {
    const auto atomIdx = atomIndex(mol, atom);
    if (!atomsToUse[atomIdx]) {
      continue;
    }
    int val = totalValence(mol, atom);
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
  boost::dynamic_bitset<> atomsToUse(mol.getNumAtoms());
  atomsToUse.set();
  boost::dynamic_bitset<> bondsToUse(mol.getNumBonds());
  bondsToUse.set();
  KekulizeFragment(mol, atomsToUse, bondsToUse, markAtomsBonds, canonical,
                   maxBackTracks);
}

template <class Mol>
bool KekulizeIfPossible(Mol &mol, bool markAtomsBonds, bool canonical,
                        unsigned int maxBackTracks) {
  boost::dynamic_bitset<> aromaticBonds(mol.getNumBonds());
  for (const auto bond : bonds(mol)) {
    if (bondIsAromatic(mol, bond)) {
      aromaticBonds.set(bondIndex(mol, bond));
    }
  }
  boost::dynamic_bitset<> aromaticAtoms(mol.getNumAtoms());
  for (const auto atom : atoms(mol)) {
    if (isAromaticAtom(mol, atom)) {
      aromaticAtoms.set(atomIndex(mol, atom));
    }
  }
  bool res = true;
  try {
    Kekulize(mol, markAtomsBonds, canonical, maxBackTracks);
  } catch (const MolSanitizeException &) {
    res = false;
    for (unsigned int i = 0; i < mol.getNumBonds(); ++i) {
      if (aromaticBonds[i]) {
        auto bond = bondWithIndex(mol, i);
        setBondIsAromatic(mol, bond, true);
        setBondType(mol, bond, BondType::AROMATIC);
      }
    }
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      if (aromaticAtoms[i]) {
        setAtomIsAromatic(mol, atomWithIndex(mol, i), true);
      }
    }
  }
  return res;
}
}  // namespace

namespace MolOps {
namespace details {
void KekulizeFragment(RWMol &mol, const boost::dynamic_bitset<> &atomsToUse,
                      boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds,
                      bool canonical, unsigned int maxBackTracks) {
  RDKit::KekulizeFragment(mol, atomsToUse, std::move(bondsToUse),
                          markAtomsBonds, canonical, maxBackTracks);
}
}  // namespace details
void Kekulize(RWMol &mol, bool markAtomsBonds, bool canonical,
              unsigned int maxBackTracks) {
  RDKit::Kekulize(mol, markAtomsBonds, canonical, maxBackTracks);
}
bool KekulizeIfPossible(RWMol &mol, bool markAtomsBonds, bool canonical,
                        unsigned int maxBackTracks) {
  return RDKit::KekulizeIfPossible(mol, markAtomsBonds, canonical,
                                   maxBackTracks);
}
}  // namespace MolOps

namespace v2 {
namespace MolOps {
namespace details {
void KekulizeFragment(RDMol &mol, const boost::dynamic_bitset<> &atomsToUse,
                      boost::dynamic_bitset<> bondsToUse, bool markAtomsBonds,
                      bool canonical, unsigned int maxBackTracks) {
  RDKit::KekulizeFragment(mol, atomsToUse, std::move(bondsToUse),
                          markAtomsBonds, canonical, maxBackTracks);
}
}  // namespace details
void Kekulize(RDMol &mol, bool markAtomsBonds, bool canonical,
              unsigned int maxBackTracks) {
  RDKit::Kekulize(mol, markAtomsBonds, canonical, maxBackTracks);
}
bool KekulizeIfPossible(RDMol &mol, bool markAtomsBonds, bool canonical,
                        unsigned int maxBackTracks) {
  return RDKit::KekulizeIfPossible(mol, markAtomsBonds, canonical,
                                   maxBackTracks);
}
}  // namespace MolOps
}  // namespace v2
}  // namespace RDKit
