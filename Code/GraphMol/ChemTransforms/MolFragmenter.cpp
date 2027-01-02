//
//  Copyright (C) 2013-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include "MolFragmenter.h"

#include <GraphMol/MolAccess.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/StreamOps.h>
#include <RDGeneral/utils.h>
#include "ChemTransforms.h"

#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string.hpp>
#include <boost/dynamic_bitset.hpp>
#include <boost/flyweight.hpp>
#include <boost/flyweight/no_tracking.hpp>
#include <boost/functional/hash.hpp>
#include <boost/range/adaptor/reversed.hpp>
#include <boost/tokenizer.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <algorithm>
#include <map>
#include <sstream>
#include <vector>

namespace RDKit {
using Shared::AtomHandle;
using Shared::BondHandle;
using Shared::MolHandle;

namespace MolFragmenter {
namespace {
//! \name What the bodies below use for a \c Mol: the type of a copy that can be
//! edited, the type of a smart pointer to it, and the type of a pattern for the
//! bonds to break
//! @{
template <class Mol>
struct FragmenterTypes;
template <>
struct FragmenterTypes<ROMol> {
  using EditableMol = RWMol;
  using MolPtr = ROMOL_SPTR;
  using BondType = FragmenterBondType;
  static ROMol *parseSmarts(const std::string &smarts) {
    return SmartsToMol(smarts);
  }
};
template <>
struct FragmenterTypes<RDMol> {
  using EditableMol = RDMol;
  using MolPtr = std::unique_ptr<RDMol>;
  //! FragmenterBondType with an RDMol for a query
  struct BondType {
    unsigned int atom1Label, atom2Label;
    unsigned int atom1Type, atom2Type;
    Bond::BondType bondType;
    std::unique_ptr<RDMol> query;
  };
  static RDMol *parseSmarts(const std::string &smarts) {
    return v2::SmilesParse::RDMolFromSmarts(smarts).release();
  }
};
template <class Mol>
using EditableMol = typename FragmenterTypes<Mol>::EditableMol;
template <class Mol>
using MolPtr = typename FragmenterTypes<Mol>::MolPtr;
template <class Mol>
using BondTypeOf = typename FragmenterTypes<Mol>::BondType;
//! @}
}  // namespace

std::size_t hash_value(const FragmenterBondType &fbt) {
  size_t res = boost::hash<int>()((int)fbt.bondType);
  boost::hash_combine(res, fbt.atom1Label);
  boost::hash_combine(res, fbt.atom2Label);
  return res;
}
bool operator==(const FragmenterBondType &v1, const FragmenterBondType &v2) {
  return (v1.atom1Label == v2.atom1Label) && (v1.atom2Label == v2.atom2Label) &&
         (v1.bondType == v2.bondType);
}
void constructFragmenterAtomTypes(
    std::istream *inStream, std::map<unsigned int, std::string> &defs,
    const std::string &comment, bool validate,
    std::map<unsigned int, ROMOL_SPTR> *environs) {
  PRECONDITION(inStream, "no stream");
  defs.clear();
  unsigned int line = 0;
  while (!inStream->eof() && !inStream->fail()) {
    ++line;
    std::string tempStr = getLine(inStream);
    if (tempStr == "" || tempStr.find(comment) == 0) {
      continue;
    }
    std::vector<std::string> tokens;
    boost::split(tokens, tempStr, boost::is_any_of(" \t"),
                 boost::token_compress_on);
    if (tokens.size() < 2) {
      BOOST_LOG(rdWarningLog)
          << "line " << line << " is too short" << std::endl;
      continue;
    }
    auto idx = boost::lexical_cast<unsigned int>(tokens[0]);
    if (defs.find(idx) != defs.end()) {
      BOOST_LOG(rdWarningLog)
          << "definition #" << idx
          << " encountered more than once. Using the first occurrence."
          << std::endl;
      continue;
    }
    if (validate || environs) {
      ROMol *p = SmartsToMol(tokens[1]);
      if (!p) {
        BOOST_LOG(rdWarningLog) << "cannot convert SMARTS " << tokens[1]
                                << " to molecule at line " << line << std::endl;
        continue;
      }
      if (!environs) {
        delete p;
      } else {
        (*environs)[idx] = ROMOL_SPTR(p);
      }
    }
    defs[idx] = tokens[1];
  }
}
void constructFragmenterAtomTypes(
    const std::string &str, std::map<unsigned int, std::string> &defs,
    const std::string &comment, bool validate,
    std::map<unsigned int, ROMOL_SPTR> *environs) {
  std::stringstream istr(str);
  constructFragmenterAtomTypes(&istr, defs, comment, validate, environs);
}
void constructBRICSAtomTypes(std::map<unsigned int, std::string> &defs,
                             std::map<unsigned int, ROMOL_SPTR> *environs) {
  /*
     After some discussion, the L2 definitions ("N.pl3" in the original
     paper) have been removed and incorporated into a (almost) general
     purpose amine definition in L5 ("N.sp3" in the paper).

     The problem is one of consistency.
        Based on the original definitions you should get the following
        fragmentations:
          C1CCCCC1NC(=O)C -> C1CCCCC1N[2*].[1*]C(=O)C
          c1ccccc1NC(=O)C -> c1ccccc1[16*].[2*]N[2*].[1*]C(=O)C
        This difference just didn't make sense to us. By switching to
        the unified definition we end up with:
          C1CCCCC1NC(=O)C -> C1CCCCC1[15*].[5*]N[5*].[1*]C(=O)C
          c1ccccc1NC(=O)C -> c1ccccc1[16*].[5*]N[5*].[1*]C(=O)C
  */
  const std::string BRICSdefs =
      "1 [C;D3]([#0,#6,#7,#8])(=O)\n\
3 [O;D2]-;!@[#0,#6,#1]\n\
5 [N;!D1;!$(N=*);!$(N-[!#6;!#16;!#0;!#1]);!$([N;R]@[C;R]=O)]\n\
9 [n;+0;$(n(:[c,n,o,s]):[c,n,o,s])]\n\
10 [N;R;$(N(@C(=O))@[C,N,O,S])]\n\
11 [S;D2](-;!@[#0,#6])\n\
12 [S;D4]([#6,#0])(=O)(=O)\n\
6 [C;D3;!R](=O)-;!@[#0,#6,#7,#8]\n\
13 [C;$(C(-;@[C,N,O,S])-;@[N,O,S])]\n\
14 [c;$(c(:[c,n,o,s]):[n,o,s])]\n\
15 [C;$(C(-;@C)-;@C)]\n\
4 [C;!D1;!$(C=*)]-;!@[#6]\n\
7 [C;D2,D3]-[#6]\n\
8 [C;!R;!D1;!$(C!-*)]\n\
16 [c;$(c(:c):c)]";
  constructFragmenterAtomTypes(BRICSdefs, defs, "//", true, environs);
}

namespace {
//! The body of constructFragmenterBondTypes.
template <class Mol>
void readBondTypes(std::istream *inStream,
                   const std::map<unsigned int, std::string> &atomTypes,
                   std::vector<BondTypeOf<Mol>> &defs,
                   const std::string &comment, bool validate,
                   bool labelByConnector) {
  PRECONDITION(inStream, "no stream");
  defs.clear();
  defs.resize(0);

  unsigned int line = 0;
  while (!inStream->eof() && !inStream->fail()) {
    ++line;
    std::string tempStr = getLine(inStream);
    if (tempStr == "" || tempStr.find(comment) == 0) {
      continue;
    }
    std::vector<std::string> tokens;
    boost::split(tokens, tempStr, boost::is_any_of(" \t"),
                 boost::token_compress_on);
    if (tokens.size() < 3) {
      BOOST_LOG(rdWarningLog)
          << "line " << line << " is too short" << std::endl;
      continue;
    }
    auto idx1 = boost::lexical_cast<unsigned int>(tokens[0]);
    if (atomTypes.find(idx1) == atomTypes.end()) {
      BOOST_LOG(rdWarningLog)
          << "atom type #" << idx1 << " not recognized." << std::endl;
      continue;
    }
    auto idx2 = boost::lexical_cast<unsigned int>(tokens[1]);
    if (atomTypes.find(idx2) == atomTypes.end()) {
      BOOST_LOG(rdWarningLog)
          << "atom type #" << idx2 << " not recognized." << std::endl;
      continue;
    }
    std::string sma1 = atomTypes.find(idx1)->second;
    std::string sma2 = atomTypes.find(idx2)->second;
    std::string smarts = "[$(" + sma1 + ")]" + tokens[2] + "[$(" + sma2 + ")]";
    MolPtr<Mol> p(FragmenterTypes<Mol>::parseSmarts(smarts));
    if (validate) {
      if (!p) {
        BOOST_LOG(rdWarningLog) << "cannot convert SMARTS " << smarts
                                << " to molecule at line " << line << std::endl;
        continue;
      }
    }
    BondTypeOf<Mol> fbt;
    fbt.atom1Type = idx1;
    fbt.atom2Type = idx2;
    if (labelByConnector) {
      fbt.atom1Label = idx1;
      fbt.atom2Label = idx2;
    } else {
      fbt.atom1Label = idx2;
      fbt.atom2Label = idx1;
    }
    if (p) {
      // for the purposes of replacing the bond, we'll use just the first
      // character to set the bond type (if we recognize it):
      switch (tokens[2][0]) {
        case '-':
          fbt.bondType = Bond::SINGLE;
          break;
        case '=':
          fbt.bondType = Bond::DOUBLE;
          break;
        case '#':
          fbt.bondType = Bond::TRIPLE;
          break;
        case ':':
          fbt.bondType = Bond::AROMATIC;
          break;
        default:
          fbt.bondType = MolHandle(*p).getBondWithIdx(0)->getBondType();
      }
    } else {
      fbt.bondType = Bond::UNSPECIFIED;
    }
    fbt.query = std::move(p);
    defs.push_back(std::move(fbt));
  }
}
}  // namespace

void constructFragmenterBondTypes(
    std::istream *inStream,
    const std::map<unsigned int, std::string> &atomTypes,
    std::vector<FragmenterBondType> &defs, const std::string &comment,
    bool validate, bool labelByConnector) {
  readBondTypes<ROMol>(inStream, atomTypes, defs, comment, validate,
                       labelByConnector);
}

void constructFragmenterBondTypes(
    const std::string &str,
    const std::map<unsigned int, std::string> &atomTypes,
    std::vector<FragmenterBondType> &defs, const std::string &comment,
    bool validate, bool labelByConnector) {
  std::stringstream istr(str);
  constructFragmenterBondTypes(&istr, atomTypes, defs, comment, validate,
                               labelByConnector);
}
namespace {
//! The body of constructBRICSBondTypes.
template <class Mol>
void readBRICSBondTypes(std::vector<BondTypeOf<Mol>> &defs) {
  const std::string BRICSdefs =
      "// L1\n\
1 3 -;!@\n\
1 5 -;!@\n\
1 10 -;!@\n\
// L3 \n\
3 4 -;!@\n\
3 13 -;!@\n\
3 14 -;!@\n\
3 15 -;!@\n\
3 16 -;!@\n\
// L4\n\
4 5 -;!@\n\
4 11 -;!@\n\
// L5\n\
5 12 -;!@\n\
5 14 -;!@\n\
5 16 -;!@\n\
5 13 -;!@\n\
5 15 -;!@\n\
// L6\n\
6 13 -;!@\n\
6 14 -;!@\n\
6 15 -;!@\n\
6 16 -;!@\n\
// L7\n\
7 7 =;!@\n\
// L8\n\
8 9 -;!@\n\
8 10 -;!@\n\
8 13 -;!@\n\
8 14 -;!@\n\
8 15 -;!@\n\
8 16 -;!@\n\
// L9\n\
9 13 -;!@ // not in original paper\n\
9 14 -;!@ // not in original paper\n\
9 15 -;!@\n\
9 16 -;!@\n\
// L10\n\
10 13 -;!@\n\
10 14 -;!@\n\
10 15 -;!@\n\
10 16 -;!@\n\
// L11\n\
11 13 -;!@\n\
11 14 -;!@\n\
11 15 -;!@\n\
11 16 -;!@\n\
// L12\n\
// none left\n\
// L13\n\
13 14 -;!@\n\
13 15 -;!@\n\
13 16 -;!@\n\
// L14\n\
14 14 -;!@ // not in original paper\n\
14 15 -;!@\n\
14 16 -;!@\n\
// L15\n\
15 16 -;!@\n\
// L16\n\
16 16 -;!@ // not in original paper";
  std::map<unsigned int, std::string> atTypes;
  constructBRICSAtomTypes(atTypes);
  std::stringstream istr(BRICSdefs);
  readBondTypes<Mol>(&istr, atTypes, defs, "//", true, false);
}
}  // namespace

void constructBRICSBondTypes(std::vector<FragmenterBondType> &defs) {
  readBRICSBondTypes<ROMol>(defs);
}

namespace {
std::uint64_t nextBitCombo(std::uint64_t v) {
  // code from:
  // http://graphics.stanford.edu/~seander/bithacks.html#NextBitPermutation
  std::uint64_t t = (v | (v - 1)) + 1;
  return t | ((((t & -t) / (v & -v)) >> 1) - 1);
}

//! \c newBondOrders has the order of the bonds of each atom that this function
//! has been called for.
template <class Mol>
void checkChiralityPostMove(MolHandle<const Mol> mol, AtomHandle<const Mol> oAt,
                            AtomHandle<EditableMol<Mol>> nAt,
                            BondHandle<const Mol> bond,
                            std::map<unsigned int, INT_LIST> &newBondOrders) {
  INT_LIST newOrder;

  const int check_bond_index = static_cast<int>(bond->getIdx());
  // since we may call this function more than once, we need to keep track of
  // whether or not we've already been called and what the new atom order is.
  // this was github #1734
  if (const auto incomingOrder = newBondOrders.find(nAt->getIdx());
      incomingOrder != newBondOrders.end()) {
    for (int bidx : incomingOrder->second) {
      if (bidx != check_bond_index) {
        newOrder.push_back(bidx);
      }
    }
  } else {
    for (auto obond : mol.atomBonds(oAt)) {
      if (obond != bond) {
        newOrder.push_back(obond->getIdx());
      }
    }
  }
  newOrder.push_back(bond->getIdx());
  newBondOrders[nAt->getIdx()] = newOrder;
  unsigned int nSwaps = oAt->getPerturbationOrder(newOrder);
  // std::copy(newOrder.begin(), newOrder.end(),
  //           std::ostream_iterator<int>(std::cerr, ", "));
  // std::cerr << std::endl;
  // std::cerr<<"ccpm: "<<oAt->getIdx()<<"->"<<nAt->getIdx()<<" bond:
  // "<<bond->getIdx()<<" swaps: "<<nSwaps<<std::endl;
  nAt->setChiralTag(oAt->getChiralTag());
  if (nSwaps % 2) {
    nAt->invertChirality();
  }
}

//! Returns the bonds next to \c bnd, other than it, that have stereo atoms.
template <class Mol>
std::vector<BondHandle<Mol>> getNbrStereoBonds(MolHandle<Mol> mol,
                                               BondHandle<Mol> bnd) {
  PRECONDITION(bnd, "null bond");
  std::vector<BondHandle<Mol>> res;
  for (const auto atom : {bnd->getBeginAtom(), bnd->getEndAtom()}) {
    for (const auto obnd : mol.atomBonds(atom)) {
      if (obnd->getIdx() != bnd->getIdx() && !obnd->getStereoAtoms().empty()) {
        res.push_back(obnd);
      }
    }
  }
  return res;
}

//! Makes \c newAtomIdx a stereo atom of the bond wherever \c atomIdx is one.
template <class Mol>
void replaceStereoAtom(BondHandle<Mol> bond, unsigned int atomIdx,
                       unsigned int newAtomIdx) {
  for (int slot = bond->stereoAtomSlot(atomIdx); slot >= 0;
       slot = bond->stereoAtomSlot(atomIdx)) {
    bond->setStereoAtom(slot, newAtomIdx);
  }
}

//! \name A copy of a bond's query, null if it has none, and a bond that gets it
//! @{
std::unique_ptr<Bond::QUERYBOND_QUERY> copyBondQuery(BondHandle<RWMol> bond) {
  return std::unique_ptr<Bond::QUERYBOND_QUERY>(
      bond->hasQuery() ? bond.descriptor()->getQuery()->copy() : nullptr);
}
void setBondQuery(RWMol &mol, unsigned int bondIdx,
                  const Bond::QUERYBOND_QUERY &query) {
  auto qb = std::make_unique<QueryBond>(*mol.getBondWithIdx(bondIdx));
  qb->setQuery(query.copy());
  mol.replaceBond(bondIdx, qb.get());
}
std::unique_ptr<RDMol::QUERYBOND_QUERY> copyBondQuery(BondHandle<RDMol> bond) {
  return std::unique_ptr<RDMol::QUERYBOND_QUERY>(
      bond->hasQuery() ? bond.mol().getBondQuery(bond->getIdx())->copy()
                       : nullptr);
}
void setBondQuery(RDMol &mol, unsigned int bondIdx,
                  const RDMol::QUERYBOND_QUERY &query) {
  mol.setBondQuery(bondIdx,
                   std::unique_ptr<RDMol::QUERYBOND_QUERY>(query.copy()));
}
//! @}

//! The body of fragmentOnBonds with bond indices.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> breakBonds(
    const Mol &constMol, const std::vector<unsigned int> &bondIndices,
    bool addDummies,
    const std::vector<std::pair<unsigned int, unsigned int>> *dummyLabels,
    const std::vector<Bond::BondType> *bondTypes,
    std::vector<unsigned int> *nCutsPerAtom) {
  const MolHandle mol(constMol);
  PRECONDITION((!dummyLabels || dummyLabels->size() >= bondIndices.size()),
               "bad dummyLabel vector");
  PRECONDITION((!bondTypes || bondTypes->size() == bondIndices.size()),
               "bad bondType vector");
  PRECONDITION((!nCutsPerAtom || nCutsPerAtom->size() == mol.getNumAtoms()),
               "bad nCutsPerAtom vector");
  if (std::unordered_set<unsigned int>(bondIndices.begin(), bondIndices.end())
          .size() < bondIndices.size()) {
    throw ValueErrorException("bondIndices contains duplicates");
  }
  if (nCutsPerAtom) {
    for (auto &nCuts : *nCutsPerAtom) {
      nCuts = 0;
    }
  }
  auto newMol = std::make_unique<EditableMol<Mol>>(constMol);
  const MolHandle res(*newMol);
  if (!mol.getNumAtoms() || bondIndices.empty()) {
    return newMol;
  }

  std::vector<BondHandle<EditableMol<Mol>>> bondsToRemove;
  bondsToRemove.reserve(bondIndices.size());
  for (auto bondIdx : bondIndices) {
    bondsToRemove.push_back(res->getBondWithIdx(bondIdx));
  }
  std::unordered_map<unsigned int, unsigned int> atomsToUpdate;
  std::map<unsigned int, INT_LIST> newBondOrders;
  res->beginBatchEdit();
  for (unsigned int i = 0; i < bondsToRemove.size(); ++i) {
    const auto bond = bondsToRemove[i];
    unsigned int bidx = bond->getBeginAtomIdx();
    unsigned int eidx = bond->getEndAtomIdx();
    Bond::BondType bT = bond->getBondType();
    Bond::BondDir bD = bond->getBondDir();
    unsigned int bondidx;
    const auto nbr_stereo_bonds = getNbrStereoBonds(res, bond);
    // Grab a copy of any query on the outgoing bond if it will be needed later.
    decltype(copyBondQuery(bond)) outQuery;
    if (!bondTypes) {
      outQuery = copyBondQuery(bond);
    }
    res->removeBond(bidx, eidx);
    if (nCutsPerAtom) {
      (*nCutsPerAtom)[bidx] += 1;
      (*nCutsPerAtom)[eidx] += 1;
    }
    if (addDummies) {
      unsigned int idx1 = res->addAtom(0);
      res->getAtomWithIdx(idx1)->setIsotope(
          dummyLabels ? (*dummyLabels)[i].first : bidx);
      ++atomsToUpdate[idx1];
      if (bondTypes) {
        bT = (*bondTypes)[i];
      }
      res->addBond(idx1, eidx, bT);
      bondidx = res->getNumBonds() - 1;
      // the dummy replaces the original start atom, so the
      // direction will be ok as long as it's one of the
      // states associated with double bond stereo
      if (bD == Bond::ENDDOWNRIGHT || bD == Bond::ENDUPRIGHT) {
        res->getBondWithIdx(bondidx)->setBondDir(bD);
      }
      // transfer any query from the outgoing bond to the new one
      if (outQuery) {
        setBondQuery(*newMol, bondidx, *outQuery);
      }

      unsigned int idx2 = res->addAtom(0);
      res->getAtomWithIdx(idx2)->setIsotope(
          dummyLabels ? (*dummyLabels)[i].second : eidx);
      ++atomsToUpdate[idx2];
      res->addBond(bidx, idx2, bT);
      bondidx = res->getNumBonds() - 1;
      // this bond starts at the same atom, so its direction should always be
      // correct:
      res->getBondWithIdx(bondidx)->setBondDir(bD);
      if (outQuery) {
        setBondQuery(*newMol, bondidx, *outQuery);
      }

      // the dummies replace the stereo atoms that the cut takes away
      for (const auto &nbr_bond : nbr_stereo_bonds) {
        replaceStereoAtom(nbr_bond, bidx, idx1);
        replaceStereoAtom(nbr_bond, eidx, idx2);
      }

      // figure out if we need to change the stereo tags on the atoms:
      if (mol.getAtomWithIdx(bidx)->getChiralTag() ==
              Atom::CHI_TETRAHEDRAL_CCW ||
          mol.getAtomWithIdx(bidx)->getChiralTag() ==
              Atom::CHI_TETRAHEDRAL_CW) {
        checkChiralityPostMove<Mol>(
            mol, mol.getAtomWithIdx(bidx), res->getAtomWithIdx(bidx),
            mol.getBondBetweenAtoms(bidx, eidx), newBondOrders);
      }
      if (mol.getAtomWithIdx(eidx)->getChiralTag() ==
              Atom::CHI_TETRAHEDRAL_CCW ||
          mol.getAtomWithIdx(eidx)->getChiralTag() ==
              Atom::CHI_TETRAHEDRAL_CW) {
        checkChiralityPostMove<Mol>(
            mol, mol.getAtomWithIdx(eidx), res->getAtomWithIdx(eidx),
            mol.getBondBetweenAtoms(bidx, eidx), newBondOrders);
      }

      for (auto confIt = res->beginConformers(); confIt != res->endConformers();
           ++confIt) {
        const auto &conf = *confIt;
        conf->setAtomPos(idx1, conf->getAtomPos(bidx));
        conf->setAtomPos(idx2, conf->getAtomPos(eidx));
      }
    }
    // keep track of the atoms so that we can adjust H counts later
    ++atomsToUpdate[bidx];
    ++atomsToUpdate[eidx];
  }
  res->commitBatchEdit();
  res->clearComputedProps();

  // Adjust H counts on dummies and atoms where bonds were broken.
  // was github issues 429, 6034
  for (auto [idx, count] : atomsToUpdate) {
    const auto atom = res->getAtomWithIdx(idx);
    if (!addDummies && (atom->getNoImplicit() ||
                        (atom->getIsAromatic() && atom->getAtomicNum() != 6))) {
      atom->setNumExplicitHs(atom->getNumExplicitHs() + count);
    }
    atom->updatePropertyCache(false);
  }

  return newMol;
}

//! The body of fragmentOnSomeBonds.
template <class Mol>
void breakSomeBonds(
    const Mol &mol, const std::vector<unsigned int> &bondIndices,
    std::vector<MolPtr<Mol>> &resMols, unsigned int maxToCut, bool addDummies,
    const std::vector<std::pair<unsigned int, unsigned int>> *dummyLabels,
    const std::vector<Bond::BondType> *bondTypes,
    std::vector<std::vector<unsigned int>> *nCutsPerAtom) {
  PRECONDITION((!dummyLabels || dummyLabels->size() >= bondIndices.size()),
               "bad dummyLabel vector");
  PRECONDITION((!bondTypes || bondTypes->size() == bondIndices.size()),
               "bad bondType vector");
  if (std::unordered_set<unsigned int>(bondIndices.begin(), bondIndices.end())
          .size() < bondIndices.size()) {
    throw ValueErrorException("bondIndices contains duplicates");
  }
  if (bondIndices.size() > 63) {
    throw ValueErrorException("currently can only fragment on up to 63 bonds");
  }
  if (!maxToCut || maxToCut > bondIndices.size() || !mol.getNumAtoms() ||
      bondIndices.empty()) {
    return;
  }

  std::uint64_t state = (std::uint64_t{1} << maxToCut) - 1;
  std::uint64_t stop = std::uint64_t{1} << bondIndices.size();
  std::vector<unsigned int> fragmentHere(maxToCut);
  std::unique_ptr<std::vector<std::pair<unsigned int, unsigned int>>>
      dummyLabelsHere;
  if (dummyLabels) {
    dummyLabelsHere.reset(
        new std::vector<std::pair<unsigned int, unsigned int>>(maxToCut));
  }
  std::unique_ptr<std::vector<Bond::BondType>> bondTypesHere;
  if (bondTypes) {
    bondTypesHere.reset(new std::vector<Bond::BondType>(maxToCut));
  }
  while (state < stop) {
    unsigned int nSeen = 0;
    for (unsigned int i = 0; i < bondIndices.size() && nSeen < maxToCut; ++i) {
      if (state & (std::uint64_t{1} << i)) {
        fragmentHere[nSeen] = bondIndices[i];
        if (dummyLabelsHere) {
          (*dummyLabelsHere)[nSeen] = (*dummyLabels)[i];
        }
        if (bondTypesHere) {
          (*bondTypesHere)[nSeen] = (*bondTypes)[i];
        }
        ++nSeen;
      }
    }
    std::vector<unsigned int> *lCutsPerAtom = nullptr;
    if (nCutsPerAtom) {
      nCutsPerAtom->push_back(std::vector<unsigned int>(mol.getNumAtoms()));
      lCutsPerAtom = &(nCutsPerAtom->back());
    }
    resMols.emplace_back(breakBonds(mol, fragmentHere, addDummies,
                                    dummyLabelsHere.get(), bondTypesHere.get(),
                                    lCutsPerAtom));

    state = nextBitCombo(state);
  }
}

//! The body of fragmentOnBonds with bond patterns.
template <class Mol>
std::unique_ptr<EditableMol<Mol>> breakMatchingBonds(
    const Mol &mol, const std::vector<BondTypeOf<Mol>> &bondPatterns,
    const std::map<unsigned int, MolPtr<Mol>> *atomEnvirons,
    std::vector<unsigned int> *nCutsPerAtom) {
  PRECONDITION((!nCutsPerAtom || nCutsPerAtom->size() == mol.getNumAtoms()),
               "bad nCutsPerAtom vector");
  std::vector<unsigned int> bondIndices;
  std::vector<std::pair<unsigned int, unsigned int>> dummyLabels;
  std::vector<Bond::BondType> bondTypes;

  std::map<unsigned int, bool> environsMatch;
  if (atomEnvirons) {
    for (const auto &atomEnviron : *atomEnvirons) {
      SubstructMatchParameters params;
      params.maxMatches = 1;
      environsMatch[atomEnviron.first] =
          !SubstructMatch(mol, *(atomEnviron.second), params).empty();
    }
  }

  boost::dynamic_bitset<> bondsUsed(mol.getNumBonds(), 0);
  // the bond definitions are organized (more or less) general -> specific, so
  // loop over them backwards
  for (const auto &fbt : boost::adaptors::reverse(bondPatterns)) {
    if (fbt.query->getNumAtoms() != 2 || fbt.query->getNumBonds() != 1) {
      BOOST_LOG(rdErrorLog)
          << "fragmentation queries must have 2 atoms and 1 bond" << std::endl;
      continue;
    }
    if (atomEnvirons &&
        (!environsMatch[fbt.atom1Type] || !environsMatch[fbt.atom2Type])) {
      continue;
    }
    // std::cerr<<"  >>> "<<fbt.atom1Label<<" "<<fbt.atom2Label<<std::endl;
    const auto bondMatches =
        SubstructMatch(mol, *fbt.query.get(), SubstructMatchParameters());
    for (const auto &mv : bondMatches) {
      const auto bond =
          MolHandle(mol).getBondBetweenAtoms(mv[0].second, mv[1].second);
      // std::cerr<<"          "<<bond->getIdx()<<std::endl;
      TEST_ASSERT(bond);
      if (bondsUsed[bond->getIdx()]) {
        // BOOST_LOG(rdWarningLog)<<"bond #"<<bond->getIdx()<<" matched multiple
        // times in decomposition. Later matches ignored."<<std::endl;
        continue;
      }
      bondsUsed.set(bond->getIdx());
      bondIndices.push_back(bond->getIdx());
      if (bond->getBeginAtomIdx() == static_cast<unsigned int>(mv[0].second)) {
        dummyLabels.emplace_back(fbt.atom1Label, fbt.atom2Label);
      } else {
        dummyLabels.emplace_back(fbt.atom2Label, fbt.atom1Label);
      }
      bondTypes.push_back(fbt.bondType);
    }
  }
  return breakBonds(mol, bondIndices, true, &dummyLabels, &bondTypes,
                    nCutsPerAtom);
}
}  // namespace

ROMol *fragmentOnBonds(
    const ROMol &mol, const std::vector<unsigned int> &bondIndices,
    bool addDummies,
    const std::vector<std::pair<unsigned int, unsigned int>> *dummyLabels,
    const std::vector<Bond::BondType> *bondTypes,
    std::vector<unsigned int> *nCutsPerAtom) {
  return breakBonds(mol, bondIndices, addDummies, dummyLabels, bondTypes,
                    nCutsPerAtom)
      .release();
}
std::unique_ptr<RDMol> fragmentOnBonds(
    const RDMol &mol, const std::vector<unsigned int> &bondIndices,
    bool addDummies,
    const std::vector<std::pair<unsigned int, unsigned int>> *dummyLabels,
    const std::vector<Bond::BondType> *bondTypes,
    std::vector<unsigned int> *nCutsPerAtom) {
  return breakBonds(mol, bondIndices, addDummies, dummyLabels, bondTypes,
                    nCutsPerAtom);
}

ROMol *fragmentOnBonds(const ROMol &mol,
                       const std::vector<FragmenterBondType> &bondPatterns,
                       const std::map<unsigned int, ROMOL_SPTR> *atomEnvirons,
                       std::vector<unsigned int> *nCutsPerAtom) {
  return breakMatchingBonds(mol, bondPatterns, atomEnvirons, nCutsPerAtom)
      .release();
}

void fragmentOnSomeBonds(
    const ROMol &mol, const std::vector<unsigned int> &bondIndices,
    std::vector<ROMOL_SPTR> &resMols, unsigned int maxToCut, bool addDummies,
    const std::vector<std::pair<unsigned int, unsigned int>> *dummyLabels,
    const std::vector<Bond::BondType> *bondTypes,
    std::vector<std::vector<unsigned int>> *nCutsPerAtom) {
  breakSomeBonds(mol, bondIndices, resMols, maxToCut, addDummies, dummyLabels,
                 bondTypes, nCutsPerAtom);
}
void fragmentOnSomeBonds(
    const RDMol &mol, const std::vector<unsigned int> &bondIndices,
    std::vector<std::unique_ptr<RDMol>> &resMols, unsigned int maxToCut,
    bool addDummies,
    const std::vector<std::pair<unsigned int, unsigned int>> *dummyLabels,
    const std::vector<Bond::BondType> *bondTypes,
    std::vector<std::vector<unsigned int>> *nCutsPerAtom) {
  breakSomeBonds(mol, bondIndices, resMols, maxToCut, addDummies, dummyLabels,
                 bondTypes, nCutsPerAtom);
}

boost::flyweight<std::vector<FragmenterBondType>,
                 boost::flyweights::no_tracking>
    bondPatterns;
boost::flyweight<std::map<unsigned int, ROMOL_SPTR>,
                 boost::flyweights::no_tracking>
    atomEnvs;
ROMol *fragmentOnBRICSBonds(const ROMol &mol) {
  if (bondPatterns.get().size() == 0) {
    std::map<unsigned int, std::string> adefs;
    std::map<unsigned int, ROMOL_SPTR> aenvs;
    constructBRICSAtomTypes(adefs, &aenvs);
    atomEnvs = aenvs;
    std::vector<FragmenterBondType> tbondPatterns;
    constructBRICSBondTypes(tbondPatterns);
    bondPatterns = tbondPatterns;
  }
  return fragmentOnBonds(mol, bondPatterns, &(atomEnvs.get()));
}

std::unique_ptr<RDMol> fragmentOnBRICSBonds(const RDMol &mol) {
  struct BRICSPatterns {
    std::vector<BondTypeOf<RDMol>> bondPatterns;
    std::map<unsigned int, std::unique_ptr<RDMol>> atomEnvirons;
  };
  static const BRICSPatterns patterns = [] {
    BRICSPatterns res;
    readBRICSBondTypes<RDMol>(res.bondPatterns);
    std::map<unsigned int, std::string> atomTypes;
    constructBRICSAtomTypes(atomTypes);
    for (const auto &[idx, smarts] : atomTypes) {
      res.atomEnvirons[idx] = v2::SmilesParse::RDMolFromSmarts(smarts);
    }
    return res;
  }();
  return breakMatchingBonds(mol, patterns.bondPatterns, &patterns.atomEnvirons,
                            nullptr);
}
}  // namespace MolFragmenter
}  // namespace RDKit