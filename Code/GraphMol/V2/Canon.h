//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file V2/Canon.h
//! v2's pieces of the canonical traversal in Shared/Canon.h: the stack
//! element, which holds indices where v1's Canon::MolStackElem holds
//! pointers, and the canonicalization of enhanced stereo groups.
#ifndef RD_V2_CANON_H
#define RD_V2_CANON_H

#include <GraphMol/Canon.h>
#include <GraphMol/details.h>
#include <RDGeneral/export.h>
#include <RDGeneral/types.h>

#include <boost/dynamic_bitset.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace RDKit {
namespace v2 {
class RDMol;

namespace detail {
//! An element of the canonical traversal's stack, as Canon::MolStackElem
//! with an index in place of each pointer. \c index is the atom's or the
//! bond's. \c number is the atom a bond is entered from, a ring closure's
//! ring index, or a branch's index, and -1 for an atom.
struct MolStackElem {
  RDKit::Canon::MolStackTypes type = RDKit::Canon::MOL_STACK_ATOM;
  std::uint32_t index = 0;
  int number = -1;
};
}  // namespace detail

namespace Canon {
//! Puts each of the molecule's AND and OR stereo groups in a canonical
//! form, as v1's Canon::canonicalizeEnhancedStereo does: a group is inverted
//! unless its lowest-ranked atom, or without atoms its lowest-ranked bond, is
//! counterclockwise. Ranks the atoms when \c atomRanks is null.
RDKIT_GRAPHMOLV2_EXPORT void canonicalizeEnhancedStereo(
    RDMol &mol, const std::vector<unsigned int> *atomRanks = nullptr);

//! Constructs the canonical traversal of the fragment that contains
//! \c atomIdx into \c molStack, as v1's Canon::canonicalizeFragment does.
//! Sets bond directions and chiral tags to fit the traversal order.
RDKIT_GRAPHMOLV2_EXPORT void canonicalizeFragment(
    RDMol &mol, int atomIdx, std::vector<RDKit::Canon::AtomColors> &colors,
    const std::vector<unsigned int> &ranks,
    std::vector<detail::MolStackElem> &molStack,
    const boost::dynamic_bitset<> *atomsInPlay,
    const boost::dynamic_bitset<> *bondsInPlay,
    const std::vector<std::string> *bondSymbols, bool doIsomericSmiles,
    bool doRandom, bool doChiralInversions);
}  // namespace Canon
}  // namespace v2

namespace Shared::CanonTraversal {
template <class Elem>
struct MolStackOps;

//! Builds and reads v2's stack elements.
template <>
struct MolStackOps<v2::detail::MolStackElem> {
  using Elem = v2::detail::MolStackElem;
  static Elem atom(atomindex_t atomIdx) {
    return {Canon::MOL_STACK_ATOM, atomIdx, -1};
  }
  //! A bond, entered from the atom with index \c atomIdx.
  static Elem bond(std::uint32_t bondIdx, int atomIdx) {
    return {Canon::MOL_STACK_BOND, bondIdx, atomIdx};
  }
  static Elem ringClosure(int ringIdx) {
    return {Canon::MOL_STACK_RING, 0, ringIdx};
  }
  //! A branch opening, for "(", or closing, for ")".
  static Elem branch(const char *chr, int branchIdx) {
    return {chr[0] == '(' ? Canon::MOL_STACK_BRANCH_OPEN
                          : Canon::MOL_STACK_BRANCH_CLOSE,
            0, branchIdx};
  }
  static atomindex_t atomOf(const Elem &elem) { return elem.index; }
  static std::uint32_t bondOf(const Elem &elem) { return elem.index; }
};
}  // namespace Shared::CanonTraversal
}  // namespace RDKit
#endif
