//
//  Copyright (C) 2003-2023 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//  23/12/2013:
//     V3000 mol block writer contributed by Jan Holst Jensen
//
//! \file FileParsers/Shared/MolFileWrite.h
//! The mol block writer's V2000 and V3000 atom, bond, property, and CTAB
//! writers, and the substance groups it adds to its copy, as templates over
//! the molecule type and a query policy. MolFileWriter.cpp builds them for
//! v1's molecules; it includes its handle specializations first.
//!
//! The query policy is a type with static members that read the query of an
//! atom or bond handle of the const molecule, so that this header needs no
//! SMARTS writer:
//!   - isAtomListQuery(atom), hasComplexQuery(atom);
//!   - atomListValues(atom), the atomic numbers of an atom list, and
//!     atomListIsNegated(atom);
//!   - atomSmarts(atom), for the V lines;
//!   - genericSymbol(atom), the symbol (A, Q, X, M, AH, QH, XH, or MH) of a
//!     dummy atom that matches a class of elements, or an empty string;
//!   - bondSymbol(bond) and bondTopology(bond), the bond type and ring
//!     topology codes of a bond query, or 0 for none;
//!   - addQuerySubstanceGroups(mol), which adds the SMARTSQ data groups.
//!
//! The writers find rings and pick the bonds to wedge on the molecule they
//! write, so they take a molecule they may edit.
#ifndef RD_SHARED_MOLFILEWRITE_H
#define RD_SHARED_MOLFILEWRITE_H

#include <Geometry/point.h>
#include <GraphMol/Bond.h>
#include <GraphMol/FileParsers/Shared/MolSGroupWrite.h>
#include <GraphMol/GenericGroups/Shared/GenericGroups.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/MolHandles.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/StereoGroup.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Ranking.h>
#include <RDGeneral/types.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string.hpp>
#include <boost/dynamic_bitset.hpp>
#include <boost/format.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace RDKit::Shared::MolFileWriting {
using WedgeInfoMap = std::map<int, std::unique_ptr<Chirality::WedgeInfoBase>>;

enum class MolFileFormat {
  V2000,
  V3000,
  unspecified
};

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
// V2000 atom coordinate limits
constexpr double MAX_V2000_COORD = 100000.;
constexpr double MIN_V2000_COORD = -10000.;

template <class Mol, class AtomRef>
bool isAtomRGroup(const Mol &mol, AtomRef atomDescriptor) {
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  return atom.getAtomicNum() == 0 &&
         atom.hasProp(common_properties::_MolFileRLabel);
}

//! The conformer that \c confId names, or none if \c confId is negative and
//! the molecule has no conformers.
template <class Mol>
auto conformerToWrite(const Mol &mol, int confId) {
  const MolHandle molecule(mol);
  using ConfRef = decltype(molecule.getConformer(confId));
  if (confId < 0 && molecule.getNumConformers() == 0) {
    return ConfRef{};
  }
  return molecule.getConformer(confId);
}

template <class Mol>
std::string GetMolFileChargeInfo(const Mol &mol) {
  const MolHandle molecule(mol);
  std::stringstream res;
  std::stringstream chgss;
  std::stringstream radss;
  std::stringstream massdiffss;
  unsigned int nChgs = 0;
  unsigned int nRads = 0;
  unsigned int nMassDiffs = 0;
  for (const auto atom : molecule.atoms()) {
    const auto atomIdx = atom.getIdx();
    const int formalCharge = atom.getFormalCharge();
    if (formalCharge != 0) {
      ++nChgs;
      chgss << boost::format(" %3d %3d") % (atomIdx + 1) % formalCharge;
      if (nChgs == 8) {
        res << boost::format("M  CHG%3d") % nChgs << chgss.str() << "\n";
        chgss.str("");
        nChgs = 0;
      }
    }
    unsigned int nRadEs = atom.getNumRadicalElectrons();
    if (nRadEs != 0 && atom.getTotalDegree() != 0) {
      ++nRads;
      if (nRadEs % 2) {
        nRadEs = 2;
      } else {
        nRadEs = 3;  // we use triplets, not singlets:
      }
      radss << boost::format(" %3d %3d") % (atomIdx + 1) % nRadEs;
      if (nRads == 8) {
        res << boost::format("M  RAD%3d") % nRads << radss.str() << "\n";
        radss.str("");
        nRads = 0;
      }
    }
    if (!isAtomRGroup(mol, atom.descriptor())) {
      int isotope = atom.getIsotope();
      if (isotope != 0) {
        ++nMassDiffs;
        massdiffss << boost::format(" %3d %3d") % (atomIdx + 1) % isotope;
        if (nMassDiffs == 8) {
          res << boost::format("M  ISO%3d") % nMassDiffs << massdiffss.str()
              << "\n";
          massdiffss.str("");
          nMassDiffs = 0;
        }
      }
    }
  }
  if (nChgs) {
    res << boost::format("M  CHG%3d") % nChgs << chgss.str() << "\n";
  }
  if (nRads) {
    res << boost::format("M  RAD%3d") % nRads << radss.str() << "\n";
  }
  if (nMassDiffs) {
    res << boost::format("M  ISO%3d") % nMassDiffs << massdiffss.str() << "\n";
  }
  return res.str();
}

template <class Queries, class Mol>
std::string GetMolFileQueryInfo(const Mol &mol,
                                const boost::dynamic_bitset<> &queryListAtoms) {
  const MolHandle molecule(mol);
  std::stringstream ss;
  boost::dynamic_bitset<> listQs(molecule.getNumAtoms());
  for (const auto atom : molecule.atoms()) {
    const auto atomIdx = atom.getIdx();
    if (Queries::isAtomListQuery(atom) && !queryListAtoms[atomIdx]) {
      listQs.set(atomIdx);
    }
  }
  for (const auto atom : molecule.atoms()) {
    const auto atomIdx = atom.getIdx();
    bool wrote_query = false;
    if (!listQs[atomIdx] && !queryListAtoms[atomIdx] &&
        Queries::hasComplexQuery(atom)) {
      std::string sma = Queries::atomSmarts(atom);
      ss << "V  " << std::setw(3) << atomIdx + 1 << " " << sma << "\n";
      wrote_query = true;
    }
    std::string molFileValue;
    if (!wrote_query &&
        atom.getPropIfPresent(common_properties::molFileValue, molFileValue)) {
      ss << "V  " << std::setw(3) << atomIdx + 1 << " " << molFileValue << "\n";
    }
  }
  for (const auto atom : molecule.atoms()) {
    const auto atomIdx = atom.getIdx();
    if (listQs[atomIdx]) {
      const INT_VECT vals = Queries::atomListValues(atom);
      ss << "M  ALS " << std::setw(3) << atomIdx + 1 << " ";
      ss << std::setw(2) << vals.size();
      if (Queries::atomListIsNegated(atom)) {
        ss << " T ";
      } else {
        ss << " F ";
      }
      for (auto val : vals) {
        ss << std::setw(4) << std::left
           << (PeriodicTable::getTable()->getElementSymbol(val));
      }
      ss << "\n";
    }
  }
  return ss.str();
}

template <class Mol>
std::string GetMolFileRGroupInfo(const Mol &mol) {
  const MolHandle molecule(mol);
  std::stringstream ss;
  unsigned int nEntries = 0;
  for (const auto atom : molecule.atoms()) {
    unsigned int lbl;
    if (atom.getPropIfPresent(common_properties::_MolFileRLabel, lbl)) {
      ss << " " << std::setw(3) << atom.getIdx() + 1 << " " << std::setw(3)
         << lbl;
      ++nEntries;
    }
  }
  std::stringstream ss2;
  if (nEntries) {
    ss2 << "M  RGP" << std::setw(3) << nEntries << ss.str() << "\n";
  }
  return ss2.str();
}

template <class Mol>
std::string GetMolFileAliasInfo(const Mol &mol) {
  const MolHandle molecule(mol);
  std::stringstream ss;
  for (const auto atom : molecule.atoms()) {
    std::string lbl;
    if (atom.getPropIfPresent(common_properties::molFileAlias, lbl)) {
      if (!lbl.empty()) {
        ss << "A  " << std::setw(3) << atom.getIdx() + 1 << "\n" << lbl << "\n";
      }
    }
  }
  return ss.str();
}

template <class Mol>
std::string GetMolFilePXAInfo(const Mol &mol) {
  const MolHandle molecule(mol);
  std::string res;
  for (const auto atom : molecule.atoms()) {
    std::string pxa;
    if (atom.getPropIfPresent("_MolFile_PXA", pxa)) {
      res += boost::str(boost::format("M  PXA % 3d%s\n") % (atom.getIdx() + 1) %
                        pxa);
    }
  }
  return res;
}

template <class Mol>
std::string GetMolFileZBOInfo(const Mol &mol) {
  const MolHandle molecule(mol);
  std::stringstream res;
  std::stringstream ss;
  unsigned int nEntries = 0;
  boost::dynamic_bitset<> atomsAffected(molecule.getNumAtoms(), 0);
  for (const auto bond : molecule.bonds()) {
    if (bond.getBondType() == Bond::ZERO) {
      ++nEntries;
      ss << " " << std::setw(3) << bond.getIdx() + 1 << " " << std::setw(3)
         << 0;
      if (nEntries == 8) {
        res << "M  ZBO" << std::setw(3) << nEntries << ss.str() << "\n";
        nEntries = 0;
        ss.str("");
      }
      atomsAffected[bond.getBeginAtomIdx()] = 1;
      atomsAffected[bond.getEndAtomIdx()] = 1;
    }
  }
  if (nEntries) {
    res << "M  ZBO" << std::setw(3) << nEntries << ss.str() << "\n";
  }
  if (atomsAffected.count()) {
    std::stringstream hydss;
    unsigned int nhyd = 0;
    std::stringstream zchss;
    unsigned int nzch = 0;
    for (unsigned int i = 0; i < molecule.getNumAtoms(); ++i) {
      if (!atomsAffected[i]) {
        continue;
      }
      const auto atom = molecule.getAtomWithIdx(i);
      nhyd++;
      hydss << boost::format(" %3d %3d") % (i + 1) % atom.getTotalNumHs();
      if (nhyd == 8) {
        res << boost::format("M  HYD%3d") % nhyd << hydss.str() << "\n";
        hydss.str("");
        nhyd = 0;
      }
      if (const int formalCharge = atom.getFormalCharge()) {
        nzch++;
        zchss << boost::format(" %3d %3d") % (i + 1) % formalCharge;
        if (nzch == 8) {
          res << boost::format("M  ZCH%3d") % nzch << zchss.str() << "\n";
          zchss.str("");
          nzch = 0;
        }
      }
    }
    if (nhyd) {
      res << boost::format("M  HYD%3d") % nhyd << hydss.str() << "\n";
    }
    if (nzch) {
      res << boost::format("M  ZCH%3d") % nzch << zchss.str() << "\n";
    }
  }
  return res.str();
}

//! The atom's symbol in an atom line, padded to three characters if
//! \c padWithSpaces. Sets the atom's bit in \c queryListAtoms if its symbol
//! names a class of elements.
template <class Queries, class Mol, class AtomRef>
std::string AtomGetMolFileSymbol(const Mol &mol, AtomRef atomDescriptor,
                                 bool padWithSpaces,
                                 boost::dynamic_bitset<> &queryListAtoms) {
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  std::string res;
  const int atomicNum = atom.getAtomicNum();
  if (atom.hasProp(common_properties::_MolFileRLabel)) {
    res = "R#";
  } else if (atomicNum) {
    res = PeriodicTable::getTable()->getElementSymbol(atomicNum);
  } else {
    if (!atom.hasProp(common_properties::dummyLabel)) {
      res = Queries::genericSymbol(atom);
      if (!res.empty()) {
        queryListAtoms.set(atom.getIdx());
      } else if (Queries::hasComplexQuery(atom)) {
        if (Queries::isAtomListQuery(atom)) {
          res = "L";
        } else {
          res = "*";
        }
      } else {
        res = "R";
      }
    } else {
      std::string symb;
      atom.getPropIfPresent(common_properties::dummyLabel, symb);
      if (symb == "*") {
        res = "R";
      } else if (symb == "X") {
        res = "R";
      } else if (symb == "Xa") {
        res = "R1";
      } else if (symb == "Xb") {
        res = "R2";
      } else if (symb == "Xc") {
        res = "R3";
      } else if (symb == "Xd") {
        res = "R4";
      } else if (symb == "Xf") {
        res = "R5";
      } else if (symb == "Xg") {
        res = "R6";
      } else if (symb == "Xh") {
        res = "R7";
      } else if (symb == "Xi") {
        res = "R8";
      } else if (symb == "Xj") {
        res = "R9";
      } else {
        res = symb;
      }
    }
  }
  // pad the end with spaces
  if (padWithSpaces) {
    while (res.size() < 3) {
      res += " ";
    }
  }
  return res;
}

template <class Mol, class AtomRef, class ConfRef>
unsigned int getAtomParityFlag(const Mol &mol, AtomRef atomDescriptor,
                               ConfRef conf) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  if (!molecule.conformerIs3D(conf) ||
      !(atom.getDegree() >= 3 && atom.getTotalDegree() == 4)) {
    return 0;
  }

  const unsigned int numAtoms = molecule.getNumAtoms();
  const RDGeom::Point3D pos = molecule.conformerAtomPos(conf, atom.getIdx());
  std::vector<std::pair<unsigned int, RDGeom::Point3D>> vs;
  for (const auto at : atom.neighbors()) {
    unsigned int idx = at.getIdx();
    RDGeom::Point3D v = molecule.conformerAtomPos(conf, idx);
    v -= pos;
    if (at.getAtomicNum() == 1) {
      idx += numAtoms;
    }
    vs.emplace_back(idx, v);
  }
  std::sort(vs.begin(), vs.end(), Rankers::pairLess);
  double vol;
  if (vs.size() == 4) {
    vol = vs[0].second.crossProduct(vs[1].second).dotProduct(vs[3].second);
  } else {
    vol = -vs[0].second.crossProduct(vs[1].second).dotProduct(vs[2].second);
  }
  if (vol < 0) {
    return 2;
  } else if (vol > 0) {
    return 1;
  }
  return 0;
}

template <class Mol, class AtomRef>
bool hasNonDefaultValence(const Mol &mol, AtomRef atomDescriptor) {
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  if (atom.getNumRadicalElectrons() != 0) {
    return true;
  }
  // for queries and atoms which don't have computed properties, the answer is
  // always no:
  if (atom.hasQuery() || atom.needsUpdatePropertyCache()) {
    return false;
  }

  const int atomicNum = atom.getAtomicNum();
  if (atomicNum == 1 || SmilesWrite::inOrganicSubset(atomicNum)) {
    // for the ones we "know", we may have to specify the valence if it's
    // not the default value
    auto effAtomicNum = atomicNum - atom.getFormalCharge();
    return atom.getNoImplicit() &&
           (static_cast<int>(atom.getValence(Atom::ValenceType::EXPLICIT)) !=
            PeriodicTable::getTable()->getDefaultValence(effAtomicNum));
  }
  return true;
}

template <class Mol, class AtomRef, class ConfRef>
void GetMolFileAtomProperties(const Mol &mol, AtomRef atomDescriptor,
                              ConfRef conf, int &totValence, int &atomMapNumber,
                              unsigned int &parityFlag, double &x, double &y,
                              double &z) {
  const MolHandle molecule(mol);
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  totValence = 0;
  atomMapNumber = 0;
  parityFlag = 0;
  x = y = z = 0.0;

  if (!atom.getPropIfPresent(common_properties::molAtomMapNumber,
                             atomMapNumber)) {
    // XXX FIX ME->should we fail here? previously we would not assign
    // the atomMapNumber if it didn't exist which could result in garbage
    //  values.
    atomMapNumber = 0;
  }

  if (molecule.hasConformer(conf)) {
    const RDGeom::Point3D pos = molecule.conformerAtomPos(conf, atom.getIdx());
    x = pos.x;
    y = pos.y;
    z = pos.z;
    const auto chiralTag = atom.getChiralTag();
    if (molecule.conformerIs3D(conf) && chiralTag != Atom::CHI_UNSPECIFIED &&
        chiralTag != Atom::CHI_OTHER && atom.getDegree() >= 3 &&
        atom.getTotalDegree() == 4) {
      parityFlag = getAtomParityFlag(mol, atom.descriptor(), conf);
    }
  }

  if (hasNonDefaultValence(mol, atom.descriptor())) {
    if (atom.getTotalDegree() == 0) {
      // Specify zero valence for elements/metals without neighbors
      // or hydrogens (degree 0) instead of writing them as radicals.
      totValence = 15;
    } else {
      // write the total valence for other atoms
      totValence = atom.getTotalValence() % 15;
    }
  }
}

template <class Queries, class Mol, class AtomRef, class ConfRef>
std::string GetMolFileAtomLine(const Mol &mol, AtomRef atomDescriptor,
                               ConfRef conf,
                               boost::dynamic_bitset<> &queryListAtoms) {
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  std::string res;
  int totValence, atomMapNumber;
  unsigned int parityFlag;
  double x, y, z;
  GetMolFileAtomProperties(mol, atom.descriptor(), conf, totValence,
                           atomMapNumber, parityFlag, x, y, z);

  if ((x >= MAX_V2000_COORD || x <= MIN_V2000_COORD) ||
      (y >= MAX_V2000_COORD || y <= MIN_V2000_COORD) ||
      (z >= MAX_V2000_COORD || z <= MIN_V2000_COORD)) {
    throw ValueErrorException(
        "MolFile coordinates must be in (-100000, 1000000)");
  }

  int massDiff, chg, stereoCare, hCount, rxnComponentType, rxnComponentNumber,
      inversionFlag, exactChangeFlag;
  massDiff = 0;
  chg = 0;
  stereoCare = 0;
  hCount = 0;
  rxnComponentType = 0;
  rxnComponentNumber = 0;
  inversionFlag = 0;
  exactChangeFlag = 0;

  atom.getPropIfPresent(common_properties::molRxnRole, rxnComponentType);
  atom.getPropIfPresent(common_properties::molRxnComponent, rxnComponentNumber);

  std::string symbol = AtomGetMolFileSymbol<Queries>(mol, atom.descriptor(),
                                                     true, queryListAtoms);
  // it feels ugly to use snprintf instead of boost::format, but at least of the
  // time of this writing (with boost 1.55), the snprintf version runs in 20% of
  // the time.
  char dest[128];
#ifndef _MSC_VER
  snprintf(dest, 128,
           "%10.4f%10.4f%10.4f %3s%2d%3d%3u%3d%3d%3d  0%3d%3d%3d%3d%3d", x, y,
           z, symbol.c_str(), massDiff, chg, parityFlag, hCount, stereoCare,
           totValence, rxnComponentType, rxnComponentNumber, atomMapNumber,
           inversionFlag, exactChangeFlag);
#else
  // ok, technically we should be being more careful about this, but given that
  // the format string makes it impossible for this to overflow, I think we're
  // safe. I just used the snprintf above to prevent linters from complaining
  // about use of sprintf
  sprintf_s(dest, 128,
            "%10.4f%10.4f%10.4f %3s%2d%3d%3u%3d%3d%3d  0%3d%3d%3d%3d%3d", x, y,
            z, symbol.c_str(), massDiff, chg, parityFlag, hCount, stereoCare,
            totValence, rxnComponentType, rxnComponentNumber, atomMapNumber,
            inversionFlag, exactChangeFlag);

#endif
  res += dest;
  return res;
}

template <class Queries, class Mol, class BondRef>
int BondGetMolFileSymbol(const Mol &mol, BondRef bondDescriptor) {
  const BondHandle<const Mol> bond(mol, bondDescriptor);
  // FIX: should eventually recognize queries
  int res = Queries::bondSymbol(bond);
  if (!res) {
    switch (bond.getBondType()) {
      case Bond::SINGLE:
        if (bond.getIsAromatic()) {
          res = 4;
        } else {
          res = 1;
        }
        break;
      case Bond::DOUBLE:
        if (bond.getIsAromatic()) {
          res = 4;
        } else {
          res = 2;
        }
        break;
      case Bond::TRIPLE:
        res = 3;
        break;
      case Bond::AROMATIC:
        res = 4;
        break;
      case Bond::ZERO:
        res = 1;
        break;
      case Bond::DATIVE:
        // extension
        res = 9;
        break;
      default:
        break;
    }
  }
  return res;
}

template <class Queries, class Mol, class BondRef, class ConfRef>
std::string GetMolFileBondLine(const Mol &mol, const RingInfo &rings,
                               BondRef bondDescriptor,
                               const WedgeInfoMap &wedgeBonds, ConfRef conf,
                               bool wasAromatic) {
  const BondHandle<const Mol> bond(mol, bondDescriptor);
  int dirCode = 0;
  bool reverse = false;
  Chirality::GetMolFileBondStereoInfo(bond, wedgeBonds, conf, dirCode, reverse);
  // do not cross bonds which were aromatic before kekulization
  if (wasAromatic && dirCode == 3) {
    dirCode = 0;
  }
  int symbol = BondGetMolFileSymbol<Queries>(mol, bond.descriptor());

  std::stringstream ss;
  if (reverse) {
    // switch the begin and end atoms on the bond line
    ss << std::setw(3) << bond.getEndAtomIdx() + 1;
    ss << std::setw(3) << bond.getBeginAtomIdx() + 1;
  } else {
    ss << std::setw(3) << bond.getBeginAtomIdx() + 1;
    ss << std::setw(3) << bond.getEndAtomIdx() + 1;
  }
  ss << std::setw(3) << symbol;
  ss << " " << std::setw(2) << dirCode;

  if (int topol = Queries::bondTopology(bond)) {
    ss << " " << std::setw(2) << 0 << " " << std::setw(2) << topol;
  }

  return ss.str();
}

template <class Queries, class Mol, class AtomRef, class ConfRef>
std::string GetV3000MolFileAtomLine(const Mol &mol, AtomRef atomDescriptor,
                                    ConfRef conf,
                                    boost::dynamic_bitset<> &queryListAtoms,
                                    unsigned int precision) {
  const AtomHandle<const Mol> atom(mol, atomDescriptor);
  int totValence, atomMapNumber;
  unsigned int parityFlag;
  double x, y, z;
  GetMolFileAtomProperties(mol, atom.descriptor(), conf, totValence,
                           atomMapNumber, parityFlag, x, y, z);

  const auto atomIdx = atom.getIdx();
  std::stringstream ss;
  ss << "M  V30 " << atomIdx + 1;

  std::string symbol = AtomGetMolFileSymbol<Queries>(mol, atom.descriptor(),
                                                     false, queryListAtoms);
  if (!Queries::isAtomListQuery(atom) || queryListAtoms[atomIdx]) {
    ss << " " << symbol;
  } else {
    const INT_VECT vals = Queries::atomListValues(atom);
    const bool negated = Queries::atomListIsNegated(atom);
    if (negated) {
      ss << " "
         << "\"NOT";
    }
    ss << " [";
    for (unsigned int i = 0; i < vals.size(); ++i) {
      if (i != 0) {
        ss << ",";
      }
      ss << PeriodicTable::getTable()->getElementSymbol(vals[i]);
    }
    ss << "]";
    if (negated) {
      ss << "\"";
    }
  }

  std::streamsize currentPrecision = ss.precision();
  ss << std::fixed;
  ss << std::setprecision(precision);
  ss << " " << x << " " << y << " " << z;
  ss << std::setprecision(currentPrecision);
  ss << std::defaultfloat;
  ss << " " << atomMapNumber;

  // Extra atom properties.
  int chg = atom.getFormalCharge();
  int isotope = atom.getIsotope();
  if (parityFlag != 0) {
    ss << " CFG=" << parityFlag;
  }
  if (chg != 0) {
    ss << " CHG=" << chg;
  }
  if (isotope != 0 && !isAtomRGroup(mol, atom.descriptor())) {
    // the documentation for V3000 CTABs says that this should contain the
    // "absolute atomic weight" (whatever that means).
    // Online examples seem to have integer (isotope) values and Marvin won't
    // even read something that has a float.
    // We'll go with the int.
    int mass = static_cast<int>(std::round(atom.getMass()));
    // dummies may have an isotope set but they always have a mass of zero:
    if (!mass) {
      mass = isotope;
    }
    ss << " MASS=" << mass;
  }

  unsigned int nRadEs = atom.getNumRadicalElectrons();
  if (nRadEs != 0 && atom.getTotalDegree() != 0) {
    if (nRadEs % 2) {
      nRadEs = 2;
    } else {
      nRadEs = 3;  // we use triplets, not singlets:
    }
    ss << " RAD=" << nRadEs;
  }

  if (totValence != 0) {
    if (totValence == 15) {
      ss << " VAL=-1";
    } else {
      ss << " VAL=" << totValence;
    }
  }
  if (symbol == "R#") {
    unsigned int rLabel = 1;
    atom.getPropIfPresent(common_properties::_MolFileRLabel, rLabel);
    ss << " RGROUPS=(1 " << rLabel << ")";
  }

  {
    int iprop;
    if (atom.getPropIfPresent(common_properties::molAttachOrder, iprop) &&
        iprop) {
      ss << " ATTCHORD=" << iprop;
    }
    if (atom.getPropIfPresent(common_properties::molAttachPoint, iprop) &&
        iprop) {
      ss << " ATTCHPT=" << iprop;
    }
    if (atom.getPropIfPresent(common_properties::molAtomSeqId, iprop) &&
        iprop) {
      ss << " SEQID=" << iprop;
    }
    {
      std::string sprop;
      if (atom.getPropIfPresent(common_properties::molAtomSeqName, sprop)) {
        ss << " SEQNAME=" << sprop;
      }
    }
    if (atom.getPropIfPresent(common_properties::molRxnExactChange, iprop) &&
        iprop) {
      ss << " EXACHG=" << iprop;
    }
    if (atom.getPropIfPresent(common_properties::molInversionFlag, iprop) &&
        iprop) {
      if (iprop == 1 || iprop == 2) {
        ss << " INVRET=" << iprop;
      }
    }
    if (atom.getPropIfPresent(common_properties::molStereoCare, iprop) &&
        iprop) {
      ss << " STBOX=" << iprop;
    }
    if (atom.getPropIfPresent(common_properties::molSubstCount, iprop) &&
        iprop) {
      ss << " SUBST=" << iprop;
    }
    if (atom.getPropIfPresent(common_properties::molRingBondCount, iprop) &&
        iprop) {
      ss << " RBCNT=" << iprop;
    }
  }
  {
    std::string sprop;
    if (atom.getPropIfPresent(common_properties::molAtomClass, sprop)) {
      ss << " CLASS=" << sprop;
    }
  }
  // HCOUNT - *query* hydrogen count. Not written by this writer.

  return ss.str();
}

template <class Queries, class Mol, class BondRef>
int GetV3000BondCode(const Mol &mol, BondRef bondDescriptor) {
  // JHJ: As far as I can tell, the V3000 bond codes are the same as for V2000.
  //      Except: The dative bond type is only supported in V3000.
  const BondHandle<const Mol> bond(mol, bondDescriptor);
  // FIX: should eventually recognize queries
  int res = Queries::bondSymbol(bond);
  if (!res) {
    switch (bond.getBondType()) {
      case Bond::SINGLE:
        if (bond.getIsAromatic()) {
          res = 4;
        } else {
          res = 1;
        }
        break;
      case Bond::DOUBLE:
        if (bond.getIsAromatic()) {
          res = 4;
        } else {
          res = 2;
        }
        break;
      case Bond::TRIPLE:
        res = 3;
        break;
      case Bond::AROMATIC:
        res = 4;
        break;
      case Bond::DATIVE:
        res = 9;
        break;
      case Bond::HYDROGEN:
        res = 10;
        break;
      case Bond::ZERO:
        res = 1;
        break;
      default:
        res = 0;
        break;
    }
  }
  return res;
}

inline int BondStereoCodeV2000ToV3000(int dirCode) {
  // The Any bond configuration (code 4 in v2000 ctabs) seems to be missing
  switch (dirCode) {
    case 0:
      return 0;
    case 1:
      return 1;  // V2000 Up       => Up.
    case 3:
      return 2;  // V2000 Unknown  => Either.
    case 4:
      return 2;  // V2000 Any      => Either.
    case 6:
      return 3;  // V2000 Down     => Down.
    default:
      return 0;
  }
}

//! Adds the ZBO data group for the zero-order bonds, and the HYD and ZCH data
//! groups for the hydrogen counts and charges of their atoms.
template <class Mol>
void createZBOSubstanceGroups(Mol &mol) {
  const MolHandle molecule(mol);
  auto bsg = molecule.newSubstanceGroup("DAT");
  bsg.setProp("FIELDNAME", "ZBO");
  boost::dynamic_bitset<> atomsAffected(molecule.getNumAtoms(), 0);
  for (const auto bond : molecule.bonds()) {
    if (bond.getBondType() == Bond::ZERO) {
      bsg.addBondWithIdx(bond.getIdx());
      atomsAffected[bond.getBeginAtomIdx()] = 1;
      atomsAffected[bond.getEndAtomIdx()] = 1;
    }
  }
  if (atomsAffected.any()) {
    for (auto i = 0u; i < atomsAffected.size(); ++i) {
      if (atomsAffected[i]) {
        bsg.addAtomWithIdx(i);
      }
    }
    auto asg = molecule.newSubstanceGroup("DAT");
    asg.setProp("FIELDNAME", "HYD");
    auto zsg = molecule.newSubstanceGroup("DAT");
    zsg.setProp("FIELDNAME", "ZCH");
    std::string asgText;
    std::string zsgText;
    for (auto i = 0u; i < atomsAffected.size(); ++i) {
      if (atomsAffected[i]) {
        const auto atom = molecule.getAtomWithIdx(i);
        asg.addAtomWithIdx(i);
        if (!asgText.empty()) {
          asgText += ";";
        }
        asgText += std::to_string(atom.getTotalNumHs());
        zsg.addAtomWithIdx(i);
        if (!zsgText.empty()) {
          zsgText += ";";
        }
        zsgText += std::to_string(atom.getFormalCharge());
      }
    }
    molecule.addSubstanceGroup(std::move(bsg));

    std::vector<std::string> aDataFields{asgText};

    asg.setProp("DATAFIELDS", aDataFields);
    molecule.addSubstanceGroup(std::move(asg));
    std::vector<std::string> zDataFields{zsgText};
    zsg.setProp("DATAFIELDS", zDataFields);
    molecule.addSubstanceGroup(std::move(zsg));
  }
}

//! The body of FileParserUtils::moveAdditionalPropertiesToSGroups.
template <class Queries, class Mol>
void moveAdditionalPropertiesToSGroups(Mol &mol) {
  GenericGroups::convertGenericQueriesToSubstanceGroups(mol);
  Queries::addQuerySubstanceGroups(mol);
  createZBOSubstanceGroups(mol);
}

template <class Queries, class Mol, class BondRef, class ConfRef>
std::string GetV3000MolFileBondLine(const Mol &mol, const RingInfo &rings,
                                    BondRef bondDescriptor,
                                    const WedgeInfoMap &wedgeBonds,
                                    ConfRef conf, bool wasAromatic) {
  const BondHandle<const Mol> bond(mol, bondDescriptor);
  int dirCode = 0;
  bool reverse = false;
  Chirality::GetMolFileBondStereoInfo(bond, wedgeBonds, conf, dirCode, reverse);
  // do not cross bonds which were aromatic before kekulization
  if (wasAromatic && dirCode == 3) {
    dirCode = 0;
  }

  std::stringstream ss;
  ss << "M  V30 " << bond.getIdx() + 1;
  ss << " " << GetV3000BondCode<Queries>(mol, bond.descriptor());
  if (reverse) {
    // switch the begin and end atoms on the bond line
    ss << " " << bond.getEndAtomIdx() + 1;
    ss << " " << bond.getBeginAtomIdx() + 1;
  } else {
    ss << " " << bond.getBeginAtomIdx() + 1;
    ss << " " << bond.getEndAtomIdx() + 1;
  }
  if (dirCode != 0) {
    ss << " CFG=" << BondStereoCodeV2000ToV3000(dirCode);
  }
  if (int topol = Queries::bondTopology(bond)) {
    ss << " TOPO=" << topol;
  }

  {
    int iprop;
    if (bond.getPropIfPresent(common_properties::molReactStatus, iprop) &&
        iprop) {
      ss << " RXCTR=" << iprop;
    }
  }

  {
    std::string sprop;
    if (bond.getPropIfPresent(common_properties::molStereoCare, sprop) &&
        sprop != "0") {
      ss << " STBOX=" << sprop;
    }
    if (bond.getPropIfPresent(common_properties::_MolFileBondEndPts, sprop) &&
        sprop != "0") {
      ss << " ENDPTS=" << sprop;
    }
    if (bond.getPropIfPresent(common_properties::_MolFileBondAttach, sprop) &&
        sprop != "0") {
      ss << " ATTACH=" << sprop;
    }
  }

  return ss.str();
}

template <class Mol>
void appendEnhancedStereoGroups(std::string &res, const Mol &mol,
                                const WedgeInfoMap &wedgeBonds) {
  const MolHandle molecule(mol);
  const unsigned int numGroups = molecule.numStereoGroups();
  if (numGroups) {
    std::vector<StereoGroupType> types;
    std::vector<unsigned int> writeIds;
    types.reserve(numGroups);
    writeIds.reserve(numGroups);
    for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
      types.push_back(molecule.stereoGroupType(groupIdx));
      writeIds.push_back(molecule.stereoGroupWriteId(groupIdx));
    }
    molecule.assignStereoGroupWriteIds(types, writeIds);
    res += "M  V30 BEGIN COLLECTION\n";
    std::string tmp;
    tmp.reserve(80);
    for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
      tmp += "M  V30 MDLV30/";
      switch (types[groupIdx]) {
        case RDKit::StereoGroupType::STEREO_ABSOLUTE:
          tmp += "STEABS";
          break;
        case RDKit::StereoGroupType::STEREO_OR:
          tmp += "STEREL";
          tmp += std::to_string(writeIds[groupIdx]);
          break;
        case RDKit::StereoGroupType::STEREO_AND:
          tmp += "STERAC";
          tmp += std::to_string(writeIds[groupIdx]);
          break;
      }
      tmp += " ATOMS=(";

      std::vector<unsigned int> atomIds;
      const MolHandle<const Mol> constMolecule(mol);
      Atropisomers::getAllAtomIdsForStereoGroup(
          constMolecule, StereoGroupHandle<const Mol>(constMolecule, groupIdx),
          atomIds, wedgeBonds);

      tmp += std::to_string(atomIds.size());
      for (auto &&atom : atomIds) {
        tmp += ' ';
        // atoms are 1 indexed in molfiles
        auto idxStr = std::to_string(atom + 1);
        if (tmp.size() + idxStr.size() >= 78) {
          res += tmp + "-\n";
          tmp = "M  V30 ";
        }
        tmp += idxStr;
      }
      res += tmp + ")\n";
      tmp.clear();
    }
    res += tmp + "M  V30 END COLLECTION\n";
  }
}

//! The body of FileParserUtils::getV3000CTAB.
template <class Queries, class Mol>
std::string getV3000CTAB(Mol &mol, const boost::dynamic_bitset<> &wasAromatic,
                         int confId, unsigned int precision) {
  const MolHandle molecule(mol);
  auto nAtoms = molecule.getNumAtoms();
  auto nBonds = molecule.getNumBonds();
  const auto &sgroups = molecule.getSubstanceGroups();
  auto nSGroups = sgroups.size();

  unsigned chiralFlag = 0;
  molecule.getPropIfPresent(common_properties::_MolFileChiralFlag, chiralFlag);

  const auto conf = conformerToWrite(mol, confId);

  std::string res = "M  V30 BEGIN CTAB\n";
  std::stringstream ss;
  int num3DConstraints = 0;  //< not implemented
  ss << "M  V30 COUNTS " << nAtoms << " " << nBonds << " " << nSGroups << " "
     << num3DConstraints << " " << chiralFlag << "\n";

  res += ss.str();

  boost::dynamic_bitset<> queryListAtoms(nAtoms);
  res += "M  V30 BEGIN ATOM\n";
  for (const auto atom : molecule.atoms()) {
    res += GetV3000MolFileAtomLine<Queries>(mol, atom.descriptor(), conf,
                                            queryListAtoms, precision);
    res += "\n";
  }
  res += "M  V30 END ATOM\n";

  auto wedgeBonds = Chirality::pickBondsToWedge(mol, nullptr, conf);
  if (nBonds) {
    const RingInfo &rings = *molecule.getRingInfo();
    res += "M  V30 BEGIN BOND\n";

    for (const auto bond : molecule.bonds()) {
      res += GetV3000MolFileBondLine<Queries>(mol, rings, bond.descriptor(),
                                              wedgeBonds, conf,
                                              wasAromatic[bond.getIdx()]);
      res += "\n";
    }
    res += "M  V30 END BOND\n";
  }

  if (nSGroups > 0) {
    res += "M  V30 BEGIN SGROUP\n";
    unsigned int idx = 0;
    for (const auto &sgroup : sgroups) {
      res += SGroupWriting::GetV3000MolFileSGroupLines(++idx, sgroup);
    }
    res += "M  V30 END SGROUP\n";
  }

  std::string pval;
  if (molecule.getPropIfPresent(common_properties::molFileLinkNodes, pval)) {
    std::vector<std::string> linknodes;
    boost::split(linknodes, pval, boost::is_any_of("|"));
    for (const auto &linknode : linknodes) {
      res += "M  V30 LINKNODE " + linknode + "\n";
    }
  }
  appendEnhancedStereoGroups(res, mol, wedgeBonds);

  res += "M  V30 END CTAB\n";
  return res;
}

//! The mol block of a molecule that prepareMol has prepared.
template <class Queries, class Mol>
std::string outputMolToMolBlock(Mol &mol, int confId, MolFileFormat whichFormat,
                                unsigned int precision,
                                const boost::dynamic_bitset<> &aromaticBonds) {
  const MolHandle molecule(mol);
  std::string res;
  unsigned int nAtoms, nBonds, nLists, chiralFlag, nsText, nRxnComponents;
  unsigned int nReactants, nProducts, nIntermediates;
  nAtoms = molecule.getNumAtoms();
  nBonds = molecule.getNumBonds();
  nLists = 0;

  unsigned int nSGroups = molecule.getSubstanceGroups().size();

  if (whichFormat == MolFileFormat::V2000 &&
      (nAtoms > 999 || nBonds > 999 || nSGroups > 999)) {
    throw ValueErrorException(
        "V2000 format does not support more than 999 atoms, bonds or SGroups.");
  }

  // the V2000 fields for atom map numbers and isotopes have three characters
  bool atomValueTooLargeForV2K = false;
  for (const auto atom : molecule.atoms()) {
    if (atom.getAtomMapNum() > 999 || atom.getIsotope() > 999) {
      atomValueTooLargeForV2K = true;
      break;
    }
  }
  if (whichFormat == MolFileFormat::V2000 && atomValueTooLargeForV2K) {
    throw ValueErrorException(
        "V2000 format does not support atom map numbers or isotopes above "
        "999.");
  }

  chiralFlag = 0;
  nsText = 0;
  nRxnComponents = 0;
  nReactants = 0;
  nProducts = 0;
  nIntermediates = 0;

  molecule.getPropIfPresent(common_properties::_MolFileChiralFlag, chiralFlag);

  const auto conf = conformerToWrite(mol, confId);

  bool coordMagnitudeTooLargeForV2K = false;
  if (molecule.hasConformer(conf)) {
    for (unsigned int atomIdx = 0; atomIdx < nAtoms; ++atomIdx) {
      const RDGeom::Point3D pos = molecule.conformerAtomPos(conf, atomIdx);
      if ((pos.x >= MAX_V2000_COORD || pos.x <= MIN_V2000_COORD) ||
          (pos.y >= MAX_V2000_COORD || pos.y <= MIN_V2000_COORD) ||
          (pos.z >= MAX_V2000_COORD || pos.z <= MIN_V2000_COORD)) {
        coordMagnitudeTooLargeForV2K = true;
      }
    }
  }

  if (whichFormat == MolFileFormat::V2000 && coordMagnitudeTooLargeForV2K) {
    throw ValueErrorException(
        "V2000 format does not support atom positions <= " +
        std::to_string((int)MIN_V2000_COORD) +
        " or >= " + std::to_string((int)MAX_V2000_COORD));
  }

  std::string text;
  if (molecule.getPropIfPresent(common_properties::_Name, text)) {
    res += text;
  }
  res += "\n";

  // info
  if (molecule.getPropIfPresent(common_properties::MolFileInfo, text)) {
    res += text;
  } else {
    std::stringstream ss;
    ss << "  " << std::setw(8) << "RDKit";
    ss << std::setw(10) << "";
    if (molecule.hasConformer(conf)) {
      if (molecule.conformerIs3D(conf)) {
        ss << "3D";
      } else {
        ss << common_properties::TWOD;
      }
    }
    res += ss.str();
  }
  res += "\n";
  // comments
  if (molecule.getPropIfPresent(common_properties::MolFileComments, text)) {
    res += text;
  }
  res += "\n";

  bool hasDative = false;
  for (const auto bond : molecule.bonds()) {
    if (bond.getBondType() == Bond::DATIVE) {
      hasDative = true;
      break;
    }
  }

  bool isV3000 = false;
  if (whichFormat == MolFileFormat::V3000) {
    isV3000 = true;
  } else if (whichFormat == MolFileFormat::unspecified &&
             (coordMagnitudeTooLargeForV2K || atomValueTooLargeForV2K ||
              hasDative || nAtoms > 999 || nBonds > 999 || nSGroups > 999 ||
              molecule.numStereoGroups())) {
    isV3000 = true;
  }

  // the counts line:
  std::stringstream ss;
  if (isV3000) {
    // All counts in the V3000 info line should be 0
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << std::setw(3) << 0;
    ss << "999 V3000\n";
  } else {
    ss << std::setw(3) << nAtoms;
    ss << std::setw(3) << nBonds;
    ss << std::setw(3) << nLists;
    ss << std::setw(3) << nSGroups;
    ss << std::setw(3) << chiralFlag;
    ss << std::setw(3) << nsText;
    ss << std::setw(3) << nRxnComponents;
    ss << std::setw(3) << nReactants;
    ss << std::setw(3) << nProducts;
    ss << std::setw(3) << nIntermediates;
    ss << "999 V2000\n";
  }
  res += ss.str();

  if (!isV3000) {
    // V2000 output.
    boost::dynamic_bitset<> queryListAtoms(nAtoms);
    for (const auto atom : molecule.atoms()) {
      res += GetMolFileAtomLine<Queries>(mol, atom.descriptor(), conf,
                                         queryListAtoms);
      res += "\n";
    }

    auto wedgeBonds = Chirality::pickBondsToWedge(mol, nullptr, conf);

    const RingInfo &rings = *molecule.getRingInfo();
    for (const auto bond : molecule.bonds()) {
      res +=
          GetMolFileBondLine<Queries>(mol, rings, bond.descriptor(), wedgeBonds,
                                      conf, aromaticBonds[bond.getIdx()]);
      res += "\n";
    }

    res += GetMolFileChargeInfo(mol);
    res += GetMolFileRGroupInfo(mol);
    res += GetMolFileQueryInfo<Queries>(mol, queryListAtoms);
    res += GetMolFileAliasInfo(mol);
    res += GetMolFileZBOInfo(mol);

    res += GetMolFilePXAInfo(mol);
    res += SGroupWriting::GetMolFileSGroupInfo(mol);

    // FIX: R-group logic, SGroups and 3D features etc.
  } else {
    // V3000 output.
    res += getV3000CTAB<Queries>(mol, aromaticBonds, confId, precision);
  }
  res += "M  END\n";
  return res;
}

//! The first steps of prepareMol: updates the property caches and, for
//! \c kekulize, kekulizes, setting the bits of \c aromaticBonds for the bonds
//! that were aromatic.
template <class Mol>
void kekulizeForMolFile(Mol &mol, bool kekulize,
                        boost::dynamic_bitset<> &aromaticBonds) {
  const MolHandle molecule(mol);
  // NOTE: kekulize the molecule before writing it out
  // because of the way mol files handle aromaticity
  if (molecule.needsUpdatePropertyCache()) {
    molecule.updatePropertyCache(false);
  }
  if (kekulize && molecule.getNumBonds()) {
    for (const auto bond : molecule.bonds()) {
      if (bond.getIsAromatic()) {
        aromaticBonds.set(bond.getIdx());
      }
    }
    molecule.kekulizeForWriting();
  }
}
}  // namespace
}  // namespace RDKit::Shared::MolFileWriting

#endif
