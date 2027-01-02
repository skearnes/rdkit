//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file RDMolQueries.h
//! The query classes of RDMol's atoms and bonds whose ROMol versions in
//! QueryOps.h are not templates.
#ifndef RD_RDMOLQUERIES_H
#define RD_RDMOLQUERIES_H

#include <DataStructs/BitOps.h>
#include <DataStructs/ExplicitBitVect.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMol.h>
#include <Query/QueryObjects.h>
#include <RDGeneral/Dict.h>
#include <RDGeneral/export.h>

#include <any>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit {

//! Whether the atom's query is a list of elements, as in the SMARTS [C,N] and
//! [!C;!N]. False for an atom without a query.
RDKIT_GRAPHMOL_EXPORT bool isAtomListQuery(const RDMol &mol,
                                           unsigned int atomIdx);
//! Appends to \c vals the atomic numbers in \c q, the query of an atom that
//! isAtomListQuery accepts.
RDKIT_GRAPHMOL_EXPORT void getAtomListQueryVals(const RDMol::QUERYATOM_QUERY *q,
                                                std::vector<int> &vals);

namespace detail {
//! Gives \c copy the negation, description, and type label of \c query.
template <class Query, class Copy>
void copyLabels(const Query &query, Copy &copy) {
  copy.setNegation(query.getNegation());
  copy.setDescription(query.getDescription());
  copy.setTypeLabel(query.getTypeLabel());
}
}  // namespace detail

//! Matches atoms by a count of rings, or atoms with any rings for a negative
//! value.
class RDKIT_GRAPHMOL_EXPORT RDMolAtomRingQuery
    : public Queries::EqualityQuery<int, RDMol::ConstAtomHandle, true> {
 public:
  explicit RDMolAtomRingQuery(int value = -1);
  bool Match(const RDMol::ConstAtomHandle what) const override;
  RDMol::QUERYATOM_QUERY *copy() const override;
};

//! Matches the first atom of each match of another molecule, as recursive
//! SMARTS does.
/*!
  The query does not hold its matches in a molecule: a substructure search
  finds them and keeps them for itself, so searches on several threads can
  share a query. Copies share the query molecule, which is const.
*/
class RDKIT_GRAPHMOL_EXPORT RDMolRecursiveStructureQuery
    : public RDMol::QUERYATOM_QUERY {
 public:
  //! \param queryMol      the molecule to match, which must not be null
  //! \param serialNumber  queries with the same number, other than 0, have the
  //!                      same matches
  explicit RDMolRecursiveStructureQuery(std::shared_ptr<const RDMol> queryMol,
                                        unsigned int serialNumber = 0);

  const RDMol &getQueryMol() const { return *d_queryMol; }
  unsigned int getSerialNumber() const { return d_serialNumber; }

  //! \throws ValueErrorException always, since only a substructure search has
  //! the matches.
  bool Match(const RDMol::ConstAtomHandle what) const override;
  RDMol::QUERYATOM_QUERY *copy() const override;

 private:
  std::shared_ptr<const RDMol> d_queryMol;
  unsigned int d_serialNumber;
};

namespace detail {
//! Whether a query on a \c Target matches an ROMol's atoms or bonds rather than
//! an RDMol's.
template <class Target>
constexpr bool isROMolTarget = std::is_pointer_v<Target>;
//! Whether a query on a \c Target matches atoms rather than bonds.
template <class Target>
constexpr bool isAtomTarget = std::is_same_v<Target, const Atom *> ||
                              std::is_same_v<Target, RDMol::ConstAtomHandle>;

// The query classes that match a Target.
template <class Target>
using RingQueryFor = std::conditional_t<isROMolTarget<Target>, AtomRingQuery,
                                        RDMolAtomRingQuery>;
template <class Target>
using RecursiveQueryFor =
    std::conditional_t<isROMolTarget<Target>, RecursiveStructureQuery,
                       RDMolRecursiveStructureQuery>;

//! Converts a query between ROMol and RDMol, with its children.
/*!
  A query keeps its class, values, negation, description, and type label. The
  function that reads the value it tests becomes the other version's function of
  the same name. A recursive query's molecule converts as toRDMol or toRWMol
  does, and the matches ROMol may have stored in the query are dropped.

  \throws ValueErrorException if the query has a class or a function that is not
  one of RDKit's.
*/
RDKIT_GRAPHMOL_EXPORT std::unique_ptr<RDMol::QUERYATOM_QUERY> convertQuery(
    const Atom::QUERYATOM_QUERY &query);
//! \overload
RDKIT_GRAPHMOL_EXPORT std::unique_ptr<RDMol::QUERYBOND_QUERY> convertQuery(
    const Bond::QUERYBOND_QUERY &query);
//! \overload
RDKIT_GRAPHMOL_EXPORT std::unique_ptr<Atom::QUERYATOM_QUERY> convertQuery(
    const RDMol::QUERYATOM_QUERY &query);
//! \overload
RDKIT_GRAPHMOL_EXPORT std::unique_ptr<Bond::QUERYBOND_QUERY> convertQuery(
    const RDMol::QUERYBOND_QUERY &query);
}  // namespace detail

namespace QueryOps {
//! The query that QueryAtom's constructor makes of an atom without one, from
//! its element, isotope, charge, and radical electrons.
RDKIT_GRAPHMOL_EXPORT std::unique_ptr<RDMol::QUERYATOM_QUERY> makeQueryOfAtom(
    const RDMol &mol, unsigned int atomIdx);
//! Combines an atom's query with another, as QueryAtom::expandQuery does.
/*!
  \param mol            the molecule to change
  \param atomIdx        an atom with a query
  \param what           the query to add
  \param how            how to combine the queries
  \param maintainOrder  if false, \c what goes before the atom's query
*/
RDKIT_GRAPHMOL_EXPORT void expandAtomQuery(
    RDMol &mol, unsigned int atomIdx,
    std::unique_ptr<RDMol::QUERYATOM_QUERY> what,
    Queries::CompositeQueryType how = Queries::COMPOSITE_AND,
    bool maintainOrder = true);
//! Gives a query, whose class and values are set, the functions that its
//! description names.
/*!
  The handle is ignored, as ROMol's version ignores its atom or bond.

  \throws ValueErrorException if the description is not one of RDKit's.
*/
RDKIT_GRAPHMOL_EXPORT void finalizeQueryFromDescription(
    RDMol::QUERYATOM_QUERY *query, RDMol::ConstAtomHandle);
//! \overload
RDKIT_GRAPHMOL_EXPORT void finalizeQueryFromDescription(
    RDMol::QUERYBOND_QUERY *query, RDMol::ConstBondHandle);
}  // namespace QueryOps

}  // namespace RDKit

#endif
