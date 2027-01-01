//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file RDMolRecursiveMatches.h
//! The matches of recursive queries in a substructure search of an RDMol, and
//! the atom and bond comparisons that read them. SubstructMatch.cpp and
//! SubstructUtils.cpp build these.
#ifndef RD_RDMOLRECURSIVEMATCHES_H
#define RD_RDMOLRECURSIVEMATCHES_H

#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolAccess.h>

#include <boost/dynamic_bitset.hpp>

#include <map>
#include <memory>
#include <vector>

namespace RDKit {
struct RDMolSubstructMatchParameters;

namespace detail {
//! The atoms of a molecule that an RDMol's recursive queries match.
/*!
  Belongs to one search. Calling it says whether a query atom matches an atom of
  the molecule, with the matches of any recursive query inside the atom's query.
*/
class RDMolRecursiveMatches {
 public:
  using Atoms = std::shared_ptr<const boost::dynamic_bitset<>>;
  //! The matches of the recursive queries with serial numbers, by number. The
  //! searches for the recursive queries inside a recursive query share it.
  using BySerialNumber = std::map<unsigned int, Atoms>;

  //! Searches \c mol for the recursive queries of \c query's atoms. With
  //! \c params.recursionPossible off, they match no atoms.
  RDMolRecursiveMatches(const RDMol &mol, const RDMol &query,
                        const RDMolSubstructMatchParameters &params,
                        BySerialNumber &bySerialNumber);

  bool operator()(RDMol::ConstAtomHandle queryAtom,
                  RDMol::ConstAtomHandle atom) const {
    if (!d_atomQueries.empty()) {
      if (const auto &query = d_atomQueries[queryAtom.getIdx()]) {
        return matches(*query, atom);
      }
    }
    return queryAtom.Match(atom);
  }

 private:
  //! A query, and the matches of the recursive queries inside it.
  struct QueryNode {
    enum class Kind {
      And,
      Or,
      Xor,
      Recursive,
      Other
    };
    const RDMol::QUERYATOM_QUERY *query = nullptr;
    Kind kind = Kind::Other;
    std::vector<QueryNode> children;  //!< of And, Or, and Xor
    Atoms atoms;                      //!< of Recursive
  };
  struct Search;

  //! Finds the matches of the recursive queries inside \c query.
  static QueryNode makeNode(const RDMol::QUERYATOM_QUERY &query,
                            Search &search);
  static bool matches(const QueryNode &node, RDMol::ConstAtomHandle atom);

  //! By query atom. Empty if no atom has a recursive query, and null for an
  //! atom without one.
  std::vector<std::unique_ptr<QueryNode>> d_atomQueries;
};

//! \name atomCompat and bondCompat for an RDMol
//! @{
bool atomCompat(RDMol::ConstAtomHandle a1, RDMol::ConstAtomHandle a2,
                const RDMolSubstructMatchParameters &ps,
                const RDMolRecursiveMatches &recursiveMatches);
bool bondCompat(RDMol::ConstBondHandle b1, RDMol::ConstBondHandle b2,
                const RDMolSubstructMatchParameters &ps,
                const RDMolRecursiveMatches &recursiveMatches);
//! @}
}  // namespace detail
}  // namespace RDKit

#endif
