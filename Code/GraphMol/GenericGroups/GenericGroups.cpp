//
//  Copyright (C) 2021 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "GenericGroups.h"
#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolQueries.h>
#include <RDGeneral/Exceptions.h>
#include <algorithm>
#include <type_traits>

namespace RDKit {
class ROMol;

namespace GenericGroups {

namespace Matchers {

// type_identity_t has Mol deduced from the molecule that is passed along with
// one of these
template <class Mol>
using AtomMatcherFunc =
    std::type_identity_t<std::function<bool(const Shared::AtomHandle<Mol> &)>>;
template <class Mol>
using BondMatcherFunc =
    std::type_identity_t<std::function<bool(const Shared::BondHandle<Mol> &)>>;

//! \name Ring finding for the molecules that a matcher gets without rings
//! @{
static void fastFindRings(const ROMol &mol) { MolOps::fastFindRings(mol); }
static void findSSSR(const ROMol &mol) { MolOps::findSSSR(mol); }
[[noreturn]] static void fastFindRings(const RDMol &) {
  throw ValueErrorException(
      "generic group matchers need the molecule's rings: call "
      "MolOps::fastFindRings first");
}
[[noreturn]] static void findSSSR(const RDMol &mol) { fastFindRings(mol); }
//! @}

template <class Mol>
static bool IsHydrogen(Shared::MolHandle<Mol>, Shared::AtomHandle<Mol> atom,
                       boost::dynamic_bitset<> ignore) {
  if (atom.getAtomicNum() == 1 && atom.getDegree() == 1) {
    ignore.set(atom.getIdx());  // just an H atom
    return true;
  }

  return false;
}

template <class Mol>
static bool AllAtomsMatch(Shared::MolHandle<Mol> mol,
                          Shared::AtomHandle<Mol> atom,
                          boost::dynamic_bitset<> ignore,
                          AtomMatcherFunc<Mol> matcher,
                          BondMatcherFunc<Mol> bondMatcher = nullptr,
                          AtomMatcherFunc<Mol> atLeastOneAtom = nullptr,
                          BondMatcherFunc<Mol> atLeastOneBond = nullptr) {
  PRECONDITION(&atom.mol() == &mol.mol(), "atom not owned by molecule");
  if (matcher && !matcher(atom)) {
    return false;
  }
  bool atomAtLeast = atLeastOneAtom == nullptr;
  bool bondAtLeast = atLeastOneBond == nullptr;

  std::deque<Shared::AtomHandle<Mol>> nbrs;
  nbrs.push_back(atom);
  while (!nbrs.empty()) {
    const auto atm = nbrs.front();
    if (!atomAtLeast && atLeastOneAtom(*atm)) {
      atomAtLeast = true;
    }
    nbrs.pop_front();
    ignore.set(atm->getIdx());
    for (const auto nbr : mol.atomNeighbors(atm)) {
      if (ignore[nbr->getIdx()]) {
        continue;
      }
      if (matcher && !matcher(*nbr)) {
        return false;
      }
      if (bondMatcher || !bondAtLeast) {
        const auto bnd = mol.getBondBetweenAtoms(atm->getIdx(), nbr->getIdx());
        if (bondMatcher && !(bondMatcher)(*bnd)) {
          return false;
        }
        if (!bondAtLeast && atLeastOneBond(*bnd)) {
          bondAtLeast = true;
        }
      }
      nbrs.push_back(nbr);
    }
  }
  return atomAtLeast && bondAtLeast;
}

template <class Mol>
static bool GroupAtomMatcher(Shared::MolHandle<Mol> mol,
                             Shared::AtomHandle<Mol> atom,
                             boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = nullptr;
  auto bondMatcher = nullptr;
  auto atLeastMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() != 1;
  };

  return AllAtomsMatch(mol, atom, ignore, atomMatcher, bondMatcher,
                       atLeastMatcher);
}

template <class Mol>
static bool GroupHAtomMatcher(Shared::MolHandle<Mol> mol,
                              Shared::AtomHandle<Mol> atom,
                              boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return GroupAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool GroupStarAtomMatcher(Shared::MolHandle<Mol> mol,
                                 Shared::AtomHandle<Mol> atom,
                                 boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = nullptr;
  auto bondMatcher = nullptr;
  auto atLeastMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() != 1;
  };
  auto atLeastBondMatcher = [](const auto &bnd) -> bool {
    return queryIsBondInRing(bnd);
  };
  return AllAtomsMatch(mol, atom, ignore, atomMatcher, bondMatcher,
                       atLeastMatcher, atLeastBondMatcher);
}

template <class Mol>
static bool GroupStarHAtomMatcher(Shared::MolHandle<Mol> mol,
                                  Shared::AtomHandle<Mol> atom,
                                  boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return GroupStarAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool AlkylAtomMatcher(Shared::MolHandle<Mol> mol,
                             Shared::AtomHandle<Mol> atom,
                             boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return !at.getIsAromatic() &&
           (at.getAtomicNum() == 6 || at.getAtomicNum() == 1);
  };
  auto atLeastMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() == 6;
  };
  auto bondMatcher = [](const auto &bnd) -> bool {
    return bnd.getBondType() == Bond::BondType::SINGLE &&
           !bnd.getIsAromatic() && !queryIsBondInRing(bnd);
  };
  return AllAtomsMatch(mol, atom, ignore, atomMatcher, bondMatcher,
                       atLeastMatcher);
}

template <class Mol>
static bool AlkylHAtomMatcher(Shared::MolHandle<Mol> mol,
                              Shared::AtomHandle<Mol> atom,
                              boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return !at.getIsAromatic() &&
           (at.getAtomicNum() == 6 || at.getAtomicNum() == 1);
  };

  auto bondMatcher = [](const auto &bnd) -> bool {
    return bnd.getBondType() == Bond::BondType::SINGLE &&
           !bnd.getIsAromatic() && !queryIsBondInRing(bnd);
  };
  return AllAtomsMatch(mol, atom, ignore, atomMatcher, bondMatcher);
}

template <class Mol>
static bool AcyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                               Shared::AtomHandle<Mol> atom,
                               boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getOwningMol().getRingInfo()->numAtomRings(at.getIdx()) == 0;
  };

  auto atLeastMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() != 1;
  };

  return AllAtomsMatch(mol, atom, ignore, atomMatcher, nullptr, atLeastMatcher);
}

template <class Mol>
static bool AcyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                                Shared::AtomHandle<Mol> atom,
                                boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getOwningMol().getRingInfo()->numAtomRings(at.getIdx()) == 0;
  };
  return AllAtomsMatch(mol, atom, ignore, atomMatcher);
}

template <class Mol>
static bool CarboacyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                                    Shared::AtomHandle<Mol> atom,
                                    boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return (at.getAtomicNum() == 6 || at.getAtomicNum() == 1) &&
           at.getOwningMol().getRingInfo()->numAtomRings(at.getIdx()) == 0;
  };
  auto atLeastMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() == 6;
  };
  return AllAtomsMatch(mol, atom, ignore, atomMatcher, nullptr, atLeastMatcher);
}

template <class Mol>
static bool CarboacyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                                     Shared::AtomHandle<Mol> atom,
                                     boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return (at.getAtomicNum() == 6 || at.getAtomicNum() == 1) &&
           at.getOwningMol().getRingInfo()->numAtomRings(at.getIdx()) == 0;
  };
  return AllAtomsMatch(mol, atom, ignore, atomMatcher);
}

template <class Mol>
static bool HeteroacyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                                     Shared::AtomHandle<Mol> atom,
                                     boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getOwningMol().getRingInfo()->numAtomRings(at.getIdx()) == 0;
  };
  auto atLeastOne = [](const auto &at) -> bool {
    return at.getAtomicNum() != 6 && at.getAtomicNum() != 1;
  };
  BondMatcherFunc<Mol> bondMatcher = nullptr;

  return AllAtomsMatch(mol, atom, ignore, atomMatcher, bondMatcher, atLeastOne);
}

template <class Mol>
static bool HeteroacyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                                      Shared::AtomHandle<Mol> atom,
                                      boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return HeteroacyclicAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool AlkoxyacyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                                     Shared::AtomHandle<Mol> atom,
                                     boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  if (atom.getDegree() != 2 || atom.getAtomicNum() != 8) {
    return false;
  }
  Shared::AtomHandle<Mol> nnbr = nullptr;
  for (const auto nbr : mol.atomNeighbors(atom)) {
    if (!ignore[nbr->getIdx()]) {
      nnbr = nbr;
      break;
    }
  }
  if (nnbr == nullptr) {
    return false;
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return !at.getIsAromatic() &&
           (at.getAtomicNum() == 6 || at.getAtomicNum() == 1);
  };
  auto atLeastMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() == 6;
  };
  auto bondMatcher = [](const auto &bnd) -> bool {
    return bnd.getBondType() == Bond::BondType::SINGLE &&
           !bnd.getIsAromatic() && !queryIsBondInRing(bnd);
  };
  return AllAtomsMatch(mol, *nnbr, ignore, atomMatcher, bondMatcher,
                       atLeastMatcher);
}

template <class Mol>
static bool AlkoxyacyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                                      Shared::AtomHandle<Mol> atom,
                                      boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return AlkoxyacyclicAtomMatcher(mol, atom, ignore);
}

namespace {
template <class Mol>
bool UnsatAlkXAtomMatcher(Shared::MolHandle<Mol> mol,
                          Shared::AtomHandle<Mol> atom,
                          boost::dynamic_bitset<> ignore,
                          Bond::BondType extraBondType) {
  // nominally requires at least two Cs, but since it can only
  // contain Cs and Hs and since a multiple bond is required, that condition is
  // redundant
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return !at.getIsAromatic() &&
           (at.getAtomicNum() == 6 || at.getAtomicNum() == 1);
  };
  auto bondMatcher = [extraBondType](const auto &bnd) -> bool {
    return (bnd.getBondType() == Bond::BondType::SINGLE ||
            bnd.getBondType() == extraBondType) &&
           !bnd.getIsAromatic() && !queryIsBondInRing(bnd);
  };
  auto atLeastMatcher = [extraBondType](const auto &bnd) -> bool {
    return bnd.getBondType() == extraBondType;
  };
  AtomMatcherFunc<Mol> atomAtLeast = nullptr;
  return AllAtomsMatch(mol, atom, ignore, atomMatcher, bondMatcher, atomAtLeast,
                       atLeastMatcher);
}
}  // namespace

template <class Mol>
static bool AlkenylAtomMatcher(Shared::MolHandle<Mol> mol,
                               Shared::AtomHandle<Mol> atom,
                               boost::dynamic_bitset<> ignore) {
  return UnsatAlkXAtomMatcher(mol, atom, ignore, Bond::BondType::DOUBLE);
}

template <class Mol>
static bool AlkenylHAtomMatcher(Shared::MolHandle<Mol> mol,
                                Shared::AtomHandle<Mol> atom,
                                boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return UnsatAlkXAtomMatcher(mol, atom, ignore, Bond::BondType::DOUBLE);
}

template <class Mol>
static bool AlkynylAtomMatcher(Shared::MolHandle<Mol> mol,
                               Shared::AtomHandle<Mol> atom,
                               boost::dynamic_bitset<> ignore) {
  return UnsatAlkXAtomMatcher(mol, atom, ignore, Bond::BondType::TRIPLE);
}

template <class Mol>
static bool AlkynylHAtomMatcher(Shared::MolHandle<Mol> mol,
                                Shared::AtomHandle<Mol> atom,
                                boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return UnsatAlkXAtomMatcher(mol, atom, ignore, Bond::BondType::TRIPLE);
}

namespace {
template <class Mol>
bool checkAtomRing(Shared::MolHandle<Mol> mol, Shared::AtomHandle<Mol> atom,
                   const boost::dynamic_bitset<> &ignore,
                   std::span<const int> ring, AtomMatcherFunc<Mol> matcher,
                   AtomMatcherFunc<Mol> atLeastOne) {
  bool atLeast = atLeastOne == nullptr;
  for (auto aidx : ring) {
    if (aidx != static_cast<int>(atom.getIdx()) &&
        (ignore[aidx] || (matcher && !matcher(*mol.getAtomWithIdx(aidx))))) {
      return false;
    }
    if (!atLeast && atLeastOne(*mol.getAtomWithIdx(aidx))) {
      atLeast = true;
    }
  }
  return atLeast;
}
template <class Mol>
bool checkBondRing(Shared::MolHandle<Mol> mol, std::span<const int> bring,
                   BondMatcherFunc<Mol> matcher,
                   BondMatcherFunc<Mol> atLeastOne) {
  bool atLeast = atLeastOne == nullptr;
  for (auto bidx : bring) {
    if (matcher && !matcher(*mol.getBondWithIdx(bidx))) {
      return false;
    }
    if (!atLeast && atLeastOne(*mol.getBondWithIdx(bidx))) {
      atLeast = true;
    }
  }
  return atLeast;
}

template <class Mol>
bool FusedRingMatch(Shared::MolHandle<Mol> mol, Shared::AtomHandle<Mol> atom,
                    boost::dynamic_bitset<> ignore,
                    AtomMatcherFunc<Mol> atomMatcher = nullptr,
                    BondMatcherFunc<Mol> bondMatcher = nullptr,
                    AtomMatcherFunc<Mol> atLeastOneAtomPerRing = nullptr,
                    BondMatcherFunc<Mol> atLeastOneBondPerRing = nullptr,
                    AtomMatcherFunc<Mol> atLeastOneAtom = nullptr) {
  PRECONDITION(&atom.mol() == &mol.mol(), "atom not owned by molecule");
  if (atomMatcher && !atomMatcher(atom)) {
    return false;
  }

  if (!mol.getRingInfo() || !mol.getRingInfo()->isInitialized()) {
    findSSSR(mol);
  }
  if (!mol.getRingInfo()->numAtomRings(atom.getIdx())) {
    return false;
  }

  // we're going to traverse over the entire fused ring system involving this
  // atom start by finding the first ring:
  std::set<int> ringAtoms;
  for (auto i = 0u; i < mol.getRingInfo()->numRings(); ++i) {
    const auto ring = mol.getRingInfo()->atomRings()[i];
    if (std::find(ring.begin(), ring.end(), atom.getIdx()) != ring.end()) {
      if (!checkAtomRing(mol, atom, ignore, ring, atomMatcher,
                         atLeastOneAtomPerRing)) {
        return false;
      }
      if (!checkBondRing(mol, mol.getRingInfo()->bondRings()[i], bondMatcher,
                         atLeastOneBondPerRing)) {
        return false;
      }

      ringAtoms.insert(ring.begin(), ring.end());
      break;
    }
  }
  // now loop over all rings and find the ones which share at least two atoms
  // with what we've seen so far
  for (auto i = 0u; i < mol.getRingInfo()->numRings(); ++i) {
    const auto ring = mol.getRingInfo()->atomRings()[i];
    // check overlap of this ring with what we've seen so far and make sure that
    // the new atoms we are adding all pass the test
    std::set<int> sring(ring.begin(), ring.end());
    std::vector<int> diff(sring.size());
    auto dit =
        std::set_difference(sring.begin(), sring.end(), ringAtoms.begin(),
                            ringAtoms.end(), diff.begin());
    auto numNewAtoms = dit - diff.begin();
    if (!numNewAtoms || sring.size() - numNewAtoms < 2) {
      // we don't overlap by at least two atoms
      continue;
    }
    if (!checkAtomRing(mol, atom, ignore, ring, atomMatcher,
                       atLeastOneAtomPerRing)) {
      return false;
    }

    if (!checkBondRing(mol, mol.getRingInfo()->bondRings()[i], bondMatcher,
                       atLeastOneBondPerRing)) {
      return false;
    }
    ringAtoms.insert(diff.begin(), dit);
  }

  if (atLeastOneAtom) {
    return std::find_if(ringAtoms.begin(), ringAtoms.end(),
                        [&mol, atLeastOneAtom](auto idx) -> bool {
                          return atLeastOneAtom(*mol.getAtomWithIdx(idx));
                        }) != ringAtoms.end();
  }

  return true;
}
}  // namespace

template <class Mol>
static bool CarbocycloalkylAtomMatcher(Shared::MolHandle<Mol> mol,
                                       Shared::AtomHandle<Mol> atom,
                                       boost::dynamic_bitset<> ignore) {
  auto atomMatcher = [](const auto &at) -> bool {
    return !at.getIsAromatic() && at.getAtomicNum() == 6;
  };
  auto bondMatcher = [](const auto &bnd) -> bool {
    return !bnd.getIsAromatic() && bnd.getBondType() == Bond::BondType::SINGLE;
  };
  return FusedRingMatch(mol, atom, ignore, atomMatcher, bondMatcher);
}

template <class Mol>
static bool CarbocycloalkylHAtomMatcher(Shared::MolHandle<Mol> mol,
                                        Shared::AtomHandle<Mol> atom,
                                        boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return CarbocycloalkylAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool CarbocycloalkenylAtomMatcher(Shared::MolHandle<Mol> mol,
                                         Shared::AtomHandle<Mol> atom,
                                         boost::dynamic_bitset<> ignore) {
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() == 6;
  };
  auto atLeastOneBond = [](const auto &bnd) -> bool {
    return bnd.getIsAromatic() || bnd.getBondType() == Bond::BondType::DOUBLE ||
           bnd.getBondType() == Bond::BondType::AROMATIC;
  };
  AtomMatcherFunc<Mol> atLeastOne = nullptr;
  BondMatcherFunc<Mol> bondMatcher = nullptr;
  return FusedRingMatch(mol, atom, ignore, atomMatcher, bondMatcher, atLeastOne,
                        atLeastOneBond);
}

template <class Mol>
static bool CarbocycloalkenylHAtomMatcher(Shared::MolHandle<Mol> mol,
                                          Shared::AtomHandle<Mol> atom,
                                          boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return CarbocycloalkenylAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool CarboarylAtomMatcher(Shared::MolHandle<Mol> mol,
                                 Shared::AtomHandle<Mol> atom,
                                 boost::dynamic_bitset<> ignore) {
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getIsAromatic() && at.getAtomicNum() == 6;
  };
  auto bondMatcher = [](const auto &bnd) -> bool {
    return bnd.getIsAromatic() || bnd.getBondType() == Bond::BondType::AROMATIC;
  };
  return FusedRingMatch(mol, atom, ignore, atomMatcher, bondMatcher);
}

template <class Mol>
static bool CarboarylHAtomMatcher(Shared::MolHandle<Mol> mol,
                                  Shared::AtomHandle<Mol> atom,
                                  boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return CarboarylAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool CarbocyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                                   Shared::AtomHandle<Mol> atom,
                                   boost::dynamic_bitset<> ignore) {
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() == 6;
  };
  return FusedRingMatch(mol, atom, ignore, atomMatcher);
}

template <class Mol>
static bool CarbocyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                                    Shared::AtomHandle<Mol> atom,
                                    boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return CarbocyclicAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool NoCarbonRingAtomMatcher(Shared::MolHandle<Mol> mol,
                                    Shared::AtomHandle<Mol> atom,
                                    boost::dynamic_bitset<> ignore) {
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getAtomicNum() != 6;
  };
  return FusedRingMatch(mol, atom, ignore, atomMatcher);
}

template <class Mol>
static bool NoCarbonRingHAtomMatcher(Shared::MolHandle<Mol> mol,
                                     Shared::AtomHandle<Mol> atom,
                                     boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return NoCarbonRingAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool HeterocyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                                    Shared::AtomHandle<Mol> atom,
                                    boost::dynamic_bitset<> ignore) {
  auto atLeastOne = [](const auto &at) -> bool {
    return at.getAtomicNum() != 6 && at.getAtomicNum() != 1;
  };
  AtomMatcherFunc<Mol> atomMatcher = nullptr;
  AtomMatcherFunc<Mol> oneAtomPerRing = nullptr;
  BondMatcherFunc<Mol> bondMatcher = nullptr;
  BondMatcherFunc<Mol> oneBondPerRing = nullptr;
  return FusedRingMatch(mol, atom, ignore, atomMatcher, bondMatcher,
                        oneAtomPerRing, oneBondPerRing, atLeastOne);
}

template <class Mol>
static bool HeterocyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                                     Shared::AtomHandle<Mol> atom,
                                     boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return HeterocyclicAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool HeteroarylAtomMatcher(Shared::MolHandle<Mol> mol,
                                  Shared::AtomHandle<Mol> atom,
                                  boost::dynamic_bitset<> ignore) {
  auto atomMatcher = [](const auto &at) -> bool { return at.getIsAromatic(); };
  auto bondMatcher = [](const auto &bnd) -> bool {
    return bnd.getIsAromatic() || bnd.getBondType() == Bond::BondType::AROMATIC;
  };
  auto atLeastOne = [](const auto &at) -> bool {
    return at.getAtomicNum() != 6 && at.getAtomicNum() != 1;
  };
  AtomMatcherFunc<Mol> oneAtomPerRing = nullptr;
  BondMatcherFunc<Mol> oneBondPerRing = nullptr;
  return FusedRingMatch(mol, atom, ignore, atomMatcher, bondMatcher,
                        oneAtomPerRing, oneBondPerRing, atLeastOne);
}

template <class Mol>
static bool HeteroarylHAtomMatcher(Shared::MolHandle<Mol> mol,
                                   Shared::AtomHandle<Mol> atom,
                                   boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return HeteroarylAtomMatcher(mol, atom, ignore);
}

template <class Mol>
static bool CyclicAtomMatcher(Shared::MolHandle<Mol> mol,
                              Shared::AtomHandle<Mol> atom,
                              boost::dynamic_bitset<> ignore) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isFindFastOrBetter()) {
    fastFindRings(mol);
  }
  auto atomMatcher = [](const auto &at) -> bool {
    return at.getOwningMol().getRingInfo()->numAtomRings(at.getIdx()) > 0;
  };
  return FusedRingMatch(mol, atom, ignore, atomMatcher);
}

template <class Mol>
static bool CyclicHAtomMatcher(Shared::MolHandle<Mol> mol,
                               Shared::AtomHandle<Mol> atom,
                               boost::dynamic_bitset<> ignore) {
  if (IsHydrogen(mol, atom, ignore)) {
    return true;
  }

  return CyclicAtomMatcher(mol, atom, ignore);
}

//! Calls \c USE with each matcher that the header declares.
#define GENERIC_GROUP_MATCHERS(USE)  \
  USE(GroupAtomMatcher)              \
  USE(GroupHAtomMatcher)             \
  USE(GroupStarAtomMatcher)          \
  USE(GroupStarHAtomMatcher)         \
  USE(AlkylAtomMatcher)              \
  USE(AlkylHAtomMatcher)             \
  USE(AcyclicAtomMatcher)            \
  USE(AcyclicHAtomMatcher)           \
  USE(CarboacyclicAtomMatcher)       \
  USE(CarboacyclicHAtomMatcher)      \
  USE(HeteroacyclicAtomMatcher)      \
  USE(HeteroacyclicHAtomMatcher)     \
  USE(AlkoxyacyclicAtomMatcher)      \
  USE(AlkoxyacyclicHAtomMatcher)     \
  USE(AlkenylAtomMatcher)            \
  USE(AlkenylHAtomMatcher)           \
  USE(AlkynylAtomMatcher)            \
  USE(AlkynylHAtomMatcher)           \
  USE(CarbocycloalkylAtomMatcher)    \
  USE(CarbocycloalkylHAtomMatcher)   \
  USE(CarbocycloalkenylAtomMatcher)  \
  USE(CarbocycloalkenylHAtomMatcher) \
  USE(CarboarylAtomMatcher)          \
  USE(CarboarylHAtomMatcher)         \
  USE(CarbocyclicAtomMatcher)        \
  USE(CarbocyclicHAtomMatcher)       \
  USE(NoCarbonRingAtomMatcher)       \
  USE(NoCarbonRingHAtomMatcher)      \
  USE(HeterocyclicAtomMatcher)       \
  USE(HeterocyclicHAtomMatcher)      \
  USE(HeteroarylAtomMatcher)         \
  USE(HeteroarylHAtomMatcher)        \
  USE(CyclicAtomMatcher)             \
  USE(CyclicHAtomMatcher)

#define DEFINE_FOR_ROMOL(Matcher)                               \
  bool Matcher(const ROMol &mol, const Atom &atom,              \
               boost::dynamic_bitset<> ignore) {                \
    return Matcher(Shared::MolHandle(mol),                      \
                   Shared::AtomHandle<const ROMol>(mol, &atom), \
                   std::move(ignore));                          \
  }
GENERIC_GROUP_MATCHERS(DEFINE_FOR_ROMOL)
#undef DEFINE_FOR_ROMOL

using ROMolMatcher = bool (*)(const ROMol &, const Atom &,
                              boost::dynamic_bitset<>);
using RDMolMatcher = bool (*)(Shared::MolHandle<const RDMol>,
                              RDMol::ConstAtomHandle, boost::dynamic_bitset<>);
#define ROMOL_AND_RDMOL(Matcher) \
  {static_cast<ROMolMatcher>(Matcher), static_cast<RDMolMatcher>(Matcher)},
//! The RDMol version of each matcher of an ROMol.
static const std::map<ROMolMatcher, RDMolMatcher> rdmolMatchers = {
    GENERIC_GROUP_MATCHERS(ROMOL_AND_RDMOL)};
#undef ROMOL_AND_RDMOL
#undef GENERIC_GROUP_MATCHERS

bool DAtomMatcher(const ROMol &, const Atom &atom,
                  boost::dynamic_bitset<> ignore) {
  if (atom.getAtomicNum() == 1 && atom.getIsotope() == 2) {
    ignore.set(atom.getIdx());
    return true;
  }
  return false;
}

bool TAtomMatcher(const ROMol &, const Atom &atom,
                  boost::dynamic_bitset<> ignore) {
  if (atom.getAtomicNum() == 1 && atom.getIsotope() == 3) {
    ignore.set(atom.getIdx());
    return true;
  }
  return false;
}

bool HplusAtomMatcher(const ROMol &, const Atom &atom,
                      boost::dynamic_bitset<> ignore) {
  if (atom.getAtomicNum() == 1 && atom.getFormalCharge() == 1) {
    ignore.set(atom.getIdx());
    return true;
  }
  return false;
}

bool PolAtomMatcher(const ROMol &, const Atom &atom,
                    boost::dynamic_bitset<> ignore) {
  std::string label;
  if (atom.getPropIfPresent(common_properties::atomLabel, label) &&
      label == "Pol") {
    ignore.set(atom.getIdx());
    return true;
  }
  return false;
}

bool RAtomMatcher(const ROMol &mol, const Atom &atom,
                  boost::dynamic_bitset<> ignore) {
  return GroupHAtomMatcher(mol, atom, ignore);
}

}  // namespace Matchers

//! \name Calls a matcher of genericMatchers, or its RDMol version
//! @{
using GenericMatcher = decltype(genericMatchers)::mapped_type;
static bool callMatcher(const GenericMatcher &matcher,
                        Shared::MolHandle<const ROMol> mol,
                        Shared::AtomHandle<const ROMol> atom,
                        const boost::dynamic_bitset<> &ignore) {
  return matcher(mol, *atom.descriptor(), ignore);
}
static bool callMatcher(const GenericMatcher &matcher,
                        Shared::MolHandle<const RDMol> mol,
                        RDMol::ConstAtomHandle atom,
                        const boost::dynamic_bitset<> &ignore) {
  const auto romolMatcher = matcher.target<Matchers::ROMolMatcher>();
  CHECK_INVARIANT(romolMatcher, "the matcher is not a function");
  return Matchers::rdmolMatchers.at(*romolMatcher)(mol, atom, ignore);
}
//! @}

template <class Mol>
static bool genericAtomMatcher(Shared::MolHandle<Mol> mol,
                               Shared::MolHandle<Mol> query,
                               const std::span<const unsigned int> &match) {
  boost::dynamic_bitset<> ignore(mol.getNumAtoms());
  for (const auto idx : match) {
    ignore.set(idx);
  }

  for (const auto atom : query.atoms()) {
    if (atom->getDegree() > 1) {
      continue;
    }
    std::string genericLabel;
    if (atom->getPropIfPresent(common_properties::_QueryAtomGenericLabel,
                               genericLabel)) {
      auto found = genericMatchers.find(genericLabel);
      if (found != genericMatchers.end() &&
          !callMatcher(found->second, mol,
                       mol.getAtomWithIdx(match[atom->getIdx()]), ignore)) {
        return false;
      }
    }
  }
  return true;
}

bool genericAtomMatcher(const ROMol &mol, const ROMol &query,
                        const std::span<const unsigned int> &match) {
  return genericAtomMatcher(Shared::MolHandle(mol), Shared::MolHandle(query),
                            match);
}
bool genericAtomMatcher(const RDMol &mol, const RDMol &query,
                        const std::span<const unsigned int> &match) {
  return genericAtomMatcher(Shared::MolHandle(mol), Shared::MolHandle(query),
                            match);
}

ROMol *adjustQueryPropertiesWithGenericGroups(
    const ROMol &mol, const MolOps::AdjustQueryParameters *inParams) {
  auto *res = new RWMol(mol);
  try {
    adjustQueryProperties(*res, inParams);
    GenericGroups::setGenericQueriesFromProperties(*res);
  } catch (MolSanitizeException &se) {
    delete res;
    throw se;
  }
  return static_cast<ROMol *>(res);
}

void adjustQueryPropertiesWithGenericGroups(
    RDMol &mol, const MolOps::AdjustQueryParameters *inParams) {
  adjustQueryProperties(mol, inParams);
  GenericGroups::setGenericQueriesFromProperties(mol);
}

template <class Mol>
void convertGenericQueriesToSubstanceGroups(Shared::MolHandle<Mol> mol) {
  for (const auto atom : mol.atoms()) {
    std::string label;
    if (atom->getPropIfPresent(common_properties::_QueryAtomGenericLabel,
                               label)) {
      auto sg = mol.newSubstanceGroup("SUP");
      sg.setProp("LABEL", label);
      sg.addAtomWithIdx(atom->getIdx());
      mol.addSubstanceGroup(std::move(sg));
      atom->clearProp(common_properties::_QueryAtomGenericLabel);
    }
  }
}

void convertGenericQueriesToSubstanceGroups(ROMol &mol) {
  convertGenericQueriesToSubstanceGroups(Shared::MolHandle(mol));
}
void convertGenericQueriesToSubstanceGroups(RDMol &mol) {
  convertGenericQueriesToSubstanceGroups(Shared::MolHandle(mol));
}

//! Gives a dummy atom from a mol block, which matches atomic number 0, a query
//! that matches any atom.
static void matchAnyAtom(Shared::AtomHandle<ROMol> handle) {
  const auto atom = handle.descriptor();
  if (atom->hasQuery() && !atom->getAtomicNum() &&
      atom->getQuery()->getDescription() == "AtomAtomicNum" &&
      !atom->getQuery()->getNegation()) {
    atom->setQuery(makeAtomNullQuery());
  }
}
//! \overload
static void matchAnyAtom(RDMol::AtomHandle atom) {
  const auto query = atom.mol().getAtomQuery(atom.getIdx());
  if (query && !atom.getAtomicNum() &&
      query->getDescription() == "AtomAtomicNum" && !query->getNegation()) {
    const std::unique_ptr<Atom::QUERYATOM_QUERY> anyAtom(makeAtomNullQuery());
    atom.mol().setAtomQuery(atom.getIdx(), detail::convertQuery(*anyAtom));
  }
}

template <class Mol>
static void setGenericQueriesFromProperties(Shared::MolHandle<Mol> mol,
                                            bool useAtomLabels,
                                            bool useSGroups) {
  if (useAtomLabels) {
    for (const auto atom : mol.atoms()) {
      std::string label = "";
      if (!atom->getPropIfPresent(common_properties::atomLabel, label)) {
        continue;
      }
      // special case for generic groups from mol blocks:
      matchAnyAtom(atom);
      // pseudoatom labels from CXSMILES end with "_p"... strip that if
      // present
      if (label.size() > 4 && label.compare(label.size() - 2, 2, "_p") == 0) {
        label = label.substr(0, label.size() - 2);
      }
      if (genericMatchers.find(label) != genericMatchers.end()) {
        atom->setProp(common_properties::_QueryAtomGenericLabel, label);
        atom->clearProp(common_properties::atomLabel);
      }
    }
  }
  if (useSGroups) {
    auto &sgs = getSubstanceGroups(mol);
    auto iter = sgs.begin();
    while (iter != sgs.end()) {
      const auto &sgroup = *iter;
      if (sgroup.template getProp<std::string>("TYPE") == "SUP") {
        std::string label;
        if (sgroup.getPropIfPresent("LABEL", label) &&
            genericMatchers.find(label) != genericMatchers.end()) {
          for (auto aidx : sgroup.getAtoms()) {
            mol.getAtomWithIdx(aidx)->setProp(
                common_properties::_QueryAtomGenericLabel, label);
          }
          iter = sgs.erase(iter);
        } else {
          ++iter;
        }
      } else {
        ++iter;
      }
    }
  }
}

void setGenericQueriesFromProperties(ROMol &mol, bool useAtomLabels,
                                     bool useSGroups) {
  setGenericQueriesFromProperties(Shared::MolHandle(mol), useAtomLabels,
                                  useSGroups);
}
void setGenericQueriesFromProperties(RDMol &mol, bool useAtomLabels,
                                     bool useSGroups) {
  setGenericQueriesFromProperties(Shared::MolHandle(mol), useAtomLabels,
                                  useSGroups);
}
}  // namespace GenericGroups
}  // namespace RDKit
