//
//  Copyright (C) 2016-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file SmilesParse/Shared/CXSmilesWrite.h
//! The body of SmilesWrite::getCXExtensions for one molecule, with the blocks
//! it writes, as templates over the molecule type. CXSmilesOps.cpp builds it
//! for v1's molecules; it includes its MolAccessor specialization first.
//!
//! The body picks the bonds to wedge, which sets bond directions, swaps the
//! atoms of the bonds it wedges, and finds rings, so it takes a molecule it
//! may edit. v1's getCXExtensions takes a const molecule and casts it
//! (TODO(skearnes/rdkit#104)).
#ifndef RD_SHARED_CXSMILESWRITE_H
#define RD_SHARED_CXSMILESWRITE_H

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/JointRing.h>
#include <GraphMol/MolEnumerator/LinkNode.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RingInfo.h>
#include <GraphMol/Shared/Atropisomers.h>
#include <GraphMol/Shared/MolAccessor.h>
#include <GraphMol/Shared/WedgeBonds.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/StereoGroup.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string.hpp>
#include <boost/format.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace RDKit::Shared::CXSmilesWriting {
//! The pseudoatom labels that CXSMILES writes with a "_p" suffix.
inline constexpr std::array<std::string_view, 2> pseudoatoms{"Pol", "Mod"};

//! The polymer substance group types, by their CXSMILES names. The CXSMILES
//! parser reads it too.
inline const std::map<std::string, std::string> sgroupTypemap = {
    {"n", "SRU"},   {"mon", "MON"}, {"mer", "MER"}, {"co", "COP"},
    {"xl", "CRO"},  {"mod", "MOD"}, {"mix", "MIX"}, {"f", "FOR"},
    {"any", "ANY"}, {"gen", "GEN"}, {"c", "COM"},   {"grf", "GRA"},
    {"alt", "COP"}, {"ran", "COP"}, {"blk", "COP"}};

// Internal linkage, as for a function local to the file that includes this
// header, lets the compiler inline each body into its caller.
namespace {
using Wedging::WedgeInfoMap;
using CXFields = SmilesWrite::CXSmilesFields;

inline std::vector<unsigned> getSortedMappedIndexes(
    const std::vector<unsigned int> &atomIds,
    const std::vector<unsigned> &revOrder) {
  std::vector<unsigned> res;
  res.reserve(atomIds.size());
  for (auto atomId : atomIds) {
    res.push_back(revOrder[atomId]);
  }
  std::sort(res.begin(), res.end());
  return res;
}

inline bool isAlphanumeric(char c) {
  return (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') ||
         (c >= 'a' && c <= 'z');
}

// from:
// https://docs.chemaxon.com/latest/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.html#escaping
constexpr std::string_view sgroupAllowedSpecialChars =
    "><\"!@#$%()[]./\\?-+*^_~= ";
constexpr std::string_view atomPropAllowedSpecialChars =
    "><\"!@#$%()[]./\\?-+*^_~= ";
constexpr std::string_view labelAllowedSpecialChars =
    "><\"!@#%()[]./\\?-+*^_~=,: ";

inline std::string quoteString(const std::string &txt,
                               std::string_view allowedSpecialChars) {
  std::string res;
  for (auto c : txt) {
    if (!allowedSpecialChars.empty() && !isAlphanumeric(c) &&
        allowedSpecialChars.find(c) == std::string_view::npos) {
      res += "&#" + std::to_string(static_cast<unsigned int>(c)) + ";";
    } else {
      res += c;
    }
  }
  return res;
}

template <class Mol>
std::string getJointRingAtoms(const Mol &mol,
                              const std::vector<unsigned int> &atomOrder) {
  using A = MolAccessor<Mol>;
  std::vector<JointRingConstraint> jointRings = A::collectJRConstraints(mol);

  std::vector<unsigned int> revOrder(A::numAtoms(mol), atomOrder.size());
  for (unsigned int i = 0; i < atomOrder.size(); ++i) {
    revOrder[atomOrder[i]] = i;
  }

  std::string res;
  for (const auto &[joint, excluded] : jointRings) {
    std::vector<std::string> atoms;
    const auto addAtomStrings = [&](const auto &indices,
                                    bool excluded = false) {
      for (auto atomIdx : indices) {
        if (atomIdx < revOrder.size() && revOrder[atomIdx] < atomOrder.size()) {
          atoms.push_back((excluded ? "-" : "") +
                          std::to_string(revOrder[atomIdx]));
        }
      }
    };
    addAtomStrings(joint);
    addAtomStrings(excluded, true);
    if (atoms.size()) {
      res += "jr:";
      for (const auto &str : atoms) {
        res += str + ",";
      }
    }
  }
  if (!res.empty()) {
    res.pop_back();
  }
  return res;
}

//! A stereo group as the enhanced stereo block writes it.
struct StereoGroupOutput {
  StereoGroupType type;
  unsigned int writeId;
  //! The output positions of the group's atoms, sorted.
  std::vector<unsigned> atoms;
};

template <class Mol>
std::string getEnhancedStereoBlock(const Mol &mol,
                                   const std::vector<unsigned int> &atomOrder,
                                   const WedgeInfoMap &wedgeBonds) {
  using A = MolAccessor<Mol>;
  const unsigned int numGroups = A::numStereoGroups(mol);
  if (!numGroups) {
    return "";
  }
  std::stringstream res;
  // we need a map from original atom idx to output idx:
  // TODO(skearnes/rdkit#101): an atom outside the output maps to 0.
  std::vector<unsigned int> revOrder(A::numAtoms(mol));
  for (unsigned i = 0; i < atomOrder.size(); ++i) {
    revOrder[atomOrder[i]] = i;
  }

  std::vector<StereoGroupOutput> groups;
  groups.reserve(numGroups);
  for (unsigned int groupIdx = 0; groupIdx < numGroups; ++groupIdx) {
    std::vector<unsigned int> atomIds;
    AtropisomerWedging::getAllAtomIdsForStereoGroup(
        mol, A::stereoGroupAtoms(mol, groupIdx),
        A::stereoGroupBonds(mol, groupIdx), atomIds, wedgeBonds);
    auto newAtomIndexes = getSortedMappedIndexes(atomIds, revOrder);
    if (!newAtomIndexes.empty()) {
      groups.push_back({A::stereoGroupType(mol, groupIdx),
                        A::stereoGroupWriteId(mol, groupIdx),
                        std::move(newAtomIndexes)});
    }
  }

  // sort by 1) StereoGroup type; 2) StereoGroup id; 3) atom indexes
  std::sort(groups.begin(), groups.end(),
            [](const StereoGroupOutput &a, const StereoGroupOutput &b) {
              if (a.type == b.type) {
                if (a.writeId == b.writeId) {
                  return a.atoms < b.atoms;
                }
                return a.writeId < b.writeId;
              }
              return a.type < b.type;
            });

  std::vector<StereoGroupType> types;
  std::vector<unsigned int> writeIds;
  types.reserve(groups.size());
  writeIds.reserve(groups.size());
  for (const auto &group : groups) {
    types.push_back(group.type);
    writeIds.push_back(group.writeId);
  }
  A::assignStereoGroupWriteIds(mol, types, writeIds);

  for (unsigned int i = 0; i < groups.size(); ++i) {
    switch (groups[i].type) {
      case StereoGroupType::STEREO_ABSOLUTE:
        res << "a:";
        break;
      case StereoGroupType::STEREO_OR:
        res << "o" << writeIds[i] << ":";
        break;
      case StereoGroupType::STEREO_AND:
        res << "&" << writeIds[i] << ":";
        break;
    }

    for (const auto &aid : groups[i].atoms) {
      res << aid << ",";
    }
  }

  std::string resStr = res.str();
  if (!resStr.empty() && resStr.back() == ',') {
    resStr.pop_back();
  }
  return resStr;
}

//! The output index of each substance group that the data and polymer blocks
//! write, by the group's position in the molecule, for the hierarchy block.
struct SubstanceGroupNumbering {
  unsigned int next = 0;
  std::vector<std::optional<unsigned int>> outputIndex;
};

//! The index the hierarchy block knows a substance group by: its "index"
//! property, or else its index in the molecule.
template <class SubstanceGroupT>
unsigned int substanceGroupId(const SubstanceGroupT &sg) {
  unsigned int sgidx = sg.getIndexInMol();
  sg.getPropIfPresent("index", sgidx);
  return sgidx;
}

template <class Mol>
std::string getSgroupHierarchyBlock(const Mol &mol,
                                    const SubstanceGroupNumbering &numbering) {
  using A = MolAccessor<Mol>;
  const auto &sgs = A::substanceGroups(mol);
  if (sgs.empty()) {
    return "";
  }
  std::stringstream res;
  // we need a map from sgroup index to output index;
  std::map<unsigned int, unsigned int> sgroupOrder;
  bool parentPresent = false;
  for (unsigned int i = 0; i < sgs.size(); ++i) {
    const auto &sg = sgs[i];
    if (i < numbering.outputIndex.size() && numbering.outputIndex[i]) {
      sgroupOrder[substanceGroupId(sg)] = *numbering.outputIndex[i];
    }
    if (sg.hasProp("PARENT")) {
      parentPresent = true;
    }
  }

  if (parentPresent) {
    // now loop over them and add the information
    std::map<unsigned int, std::vector<unsigned int>> accum;
    for (const auto &sg : sgs) {
      unsigned pidx;
      if (sg.getPropIfPresent("PARENT", pidx) &&
          sgroupOrder.find(pidx) != sgroupOrder.end()) {
        const auto sgidx = substanceGroupId(sg);
        if (sgroupOrder.find(sgidx) != sgroupOrder.end()) {
          accum[sgroupOrder[pidx]].push_back(sgroupOrder[sgidx]);
        }
      }
    }
    if (!accum.empty()) {
      res << "SgH:";
      for (const auto &pr : accum) {
        res << pr.first << ":";
        for (auto v : pr.second) {
          res << v << ".";
        }
        // remove the extra ".":
        res.seekp(-1, res.cur);
        res << ",";
      }
    }
    std::string resStr = res.str();
    while (!resStr.empty() && resStr.back() == ',') {
      resStr.pop_back();
    }
    return resStr;
  } else {
    return "";
  }
}

template <class Mol>
std::string getSgroupPolymerBlock(const Mol &mol,
                                  const std::vector<unsigned int> &atomOrder,
                                  const std::vector<unsigned int> &bondOrder,
                                  SubstanceGroupNumbering &numbering) {
  using A = MolAccessor<Mol>;
  const auto &sgs = A::substanceGroups(mol);
  if (sgs.empty()) {
    return "";
  }
  numbering.outputIndex.resize(sgs.size());
  std::stringstream res;
  // we need a map from original atom idx to output idx:
  // TODO(skearnes/rdkit#101): an atom outside the output maps to 0.
  std::vector<unsigned int> revAtomOrder(A::numAtoms(mol));
  for (unsigned i = 0; i < atomOrder.size(); ++i) {
    revAtomOrder[atomOrder[i]] = i;
  }

  std::map<std::string, std::string> reverseTypemap;
  for (const auto &pr : sgroupTypemap) {
    if (reverseTypemap.find(pr.second) == reverseTypemap.end()) {
      reverseTypemap[pr.second] = pr.first;
    }
  }

  for (unsigned int sgIdx = 0; sgIdx < sgs.size(); ++sgIdx) {
    const auto &sg = sgs[sgIdx];
    std::string typ;
    if (sg.getPropIfPresent("TYPE", typ) &&
        reverseTypemap.find(typ) != reverseTypemap.end()) {
      numbering.outputIndex[sgIdx] = numbering.next++;

      res << "Sg:";
      std::string subtype;
      if (typ == "COP" && sg.getPropIfPresent("SUBTYPE", subtype)) {
        if (subtype == "ALT") {
          res << "alt";
        } else if (subtype == "RAN") {
          res << "ran";
        } else if (subtype == "BLO") {
          res << "blk";
        } else {
          res << reverseTypemap["COP"];
        }
      } else {
        res << reverseTypemap[typ];
      }
      res << ":";
      for (const auto oaid : sg.getAtoms()) {
        res << revAtomOrder[oaid] << ",";
      }
      // remove the extra ",":
      res.seekp(-1, res.cur);
      res << ":";
      std::string label;
      if (sg.getPropIfPresent("LABEL", label)) {
        res << quoteString(label, sgroupAllowedSpecialChars);
      }
      res << ":";
      std::string connect;
      if (sg.getPropIfPresent("CONNECT", connect)) {
        boost::algorithm::to_lower(connect);
        res << connect;
      }
      res << ":";
      // TODO(skearnes/rdkit#107): the crossing bonds are written through
      // bondOrder, which maps an output position to a bond, not the reverse.
      std::vector<unsigned int> headCrossings;
      if (sg.getPropIfPresent("XBHEAD", headCrossings) &&
          headCrossings.size() > 1) {
        for (auto v : headCrossings) {
          res << bondOrder[v] << ",";
        }
        // remove the extra ",":
        res.seekp(-1, res.cur);
      }
      res << ":";
      std::vector<unsigned int> tailCrossings;
      if (sg.getPropIfPresent("XBCORR", tailCrossings) &&
          tailCrossings.size() > 2) {
        for (unsigned int i = 1; i < tailCrossings.size(); i += 2) {
          res << bondOrder[tailCrossings[i]] << ",";
        }
        // remove the extra ",":
        res.seekp(-1, res.cur);
      }
      res << ":";
      res << ",";  // only add a comma if we wrote something
    }
  }

  std::string resStr = res.str();
  while (!resStr.empty() && resStr.back() == ',') {
    resStr.pop_back();
  }
  return resStr;
}

template <class Mol>
std::string getSgroupDataBlock(const Mol &mol,
                               const std::vector<unsigned int> &atomOrder,
                               SubstanceGroupNumbering &numbering) {
  using A = MolAccessor<Mol>;
  const auto &sgs = A::substanceGroups(mol);
  if (sgs.empty()) {
    return "";
  }
  numbering.outputIndex.resize(sgs.size());

  std::stringstream res;
  // we need a map from original atom idx to output idx:
  // TODO(skearnes/rdkit#101): an atom outside the output maps to 0.
  std::vector<unsigned int> revOrder(A::numAtoms(mol));
  for (unsigned i = 0; i < atomOrder.size(); ++i) {
    revOrder[atomOrder[i]] = i;
  }

  for (unsigned int sgIdx = 0; sgIdx < sgs.size(); ++sgIdx) {
    const auto &sg = sgs[sgIdx];
    if (sg.hasProp("TYPE") &&
        sg.template getProp<std::string>("TYPE") == "DAT") {
      numbering.outputIndex[sgIdx] = numbering.next++;

      res << "SgD:";
      // we don't attempt to canonicalize the atom order because the user
      // may ascribe some significance to the ordering of the atoms
      for (const auto oaid : sg.getAtoms()) {
        res << revOrder[oaid] << ",";
      }
      // remove the extra ",":
      res.seekp(-1, res.cur);
      res << ":";
      std::string prop;
      if (sg.getPropIfPresent("FIELDNAME", prop) && !prop.empty()) {
        res << quoteString(prop, sgroupAllowedSpecialChars);
      }
      res << ":";
      std::vector<std::string> vprop;
      if (sg.getPropIfPresent("DATAFIELDS", vprop) && !vprop.empty()) {
        for (const auto &pv : vprop) {
          res << quoteString(pv, sgroupAllowedSpecialChars) << ",";
        }
        // remove the extra ",":
        res.seekp(-1, res.cur);
      }
      res << ":";
      if (sg.getPropIfPresent("QUERYOP", prop) && !prop.empty()) {
        res << prop;
      }
      res << ":";
      if (sg.getPropIfPresent("FIELDINFO", prop) && !prop.empty()) {
        res << quoteString(prop, sgroupAllowedSpecialChars);
      }
      res << ":";
      if (sg.getPropIfPresent("FIELDTAG", prop) && !prop.empty()) {
        res << quoteString(prop, sgroupAllowedSpecialChars);
      }
      res << ":";
      // FIX: do something about the coordinates
      res << ",";  // only add a comma if we wrote something
    }
  }

  std::string resStr = res.str();
  if (!resStr.empty() && resStr.back() == ',') {
    resStr.pop_back();
  }
  return resStr;
}

template <class Mol>
std::string getAtomLabelBlock(const Mol &mol,
                              const std::vector<unsigned int> &atomOrder) {
  using A = MolAccessor<Mol>;
  std::string res = "";
  for (auto idx : atomOrder) {
    if (idx != atomOrder.front()) {
      res += ";";
    }
    std::string lbl;
    int val;
    const auto atom = A::atomWithIndex(mol, idx);
    if (A::atomPropIfPresent(mol, atom,
                             common_properties::_QueryAtomGenericLabel, lbl)) {
      res += quoteString(lbl + "_p", labelAllowedSpecialChars);
    } else if (!A::atomicNum(mol, atom) &&
               A::atomPropIfPresent(mol, atom, common_properties::dummyLabel,
                                    lbl) &&
               std::find(pseudoatoms.begin(), pseudoatoms.end(), lbl) !=
                   pseudoatoms.end()) {
      res += quoteString(lbl + "_p", labelAllowedSpecialChars);
    } else if (!A::atomicNum(mol, atom) &&
               A::atomPropIfPresent(mol, atom,
                                    common_properties::_fromAttachPoint, val) &&
               (val == 1 || val == 2)) {
      res += quoteString(
          std::string(MolOps::attachmentPointLabelPrefix) + std::to_string(val),
          labelAllowedSpecialChars);
    } else if (A::atomPropIfPresent(mol, atom, common_properties::atomLabel,
                                    lbl)) {
      res += quoteString(lbl, labelAllowedSpecialChars);
    }
  }
  // if we didn't find anything return an empty string
  if (std::find_if_not(res.begin(), res.end(),
                       [](const auto c) { return c == ';'; }) == res.end()) {
    res.clear();
  }
  return res;
}

template <class Mol>
std::string getValueBlock(const Mol &mol,
                          const std::vector<unsigned int> &atomOrder,
                          std::string_view prop) {
  using A = MolAccessor<Mol>;
  std::string res = "";
  bool first = true;
  for (auto idx : atomOrder) {
    if (!first) {
      res += ";";
    } else {
      first = false;
    }
    std::string lbl;
    if (A::atomPropIfPresent(mol, A::atomWithIndex(mol, idx), prop, lbl)) {
      res += quoteString(lbl, atomPropAllowedSpecialChars);
    }
  }
  return res;
}

template <class Mol>
std::string getRadicalBlock(const Mol &mol,
                            const std::vector<unsigned int> &atomOrder) {
  using A = MolAccessor<Mol>;
  std::string res = "";
  std::map<unsigned int, std::vector<unsigned int>> rads;
  for (unsigned int i = 0; i < atomOrder.size(); ++i) {
    auto idx = atomOrder[i];
    auto nrad = A::numRadicalElectrons(mol, A::atomWithIndex(mol, idx));
    if (nrad) {
      rads[nrad].push_back(i);
    }
  }
  if (rads.size()) {
    for (const auto &pr : rads) {
      switch (pr.first) {
        case 1:
          res += "^1:";
          break;
        case 2:
          res += "^2:";
          break;
        case 3:
          res += "^5:";
          break;
        default:
          BOOST_LOG(rdWarningLog) << "unsupported number of radical electrons "
                                  << pr.first << std::endl;
      }
      for (auto aidx : pr.second) {
        res += boost::str(boost::format("%d,") % aidx);
      }
    }
  }
  return res;
}

inline double zeroSmallVals(double val) {
  if (fabs(val) < 1e-4) {
    return 0.0;
  }
  return val;
}

template <class Mol, class ConfRef>
std::string getCoordsBlock(const Mol &mol,
                           const std::vector<unsigned int> &atomOrder,
                           ConfRef conf) {
  using A = MolAccessor<Mol>;
  std::string res = "";
  const bool is3D = A::conformerIs3D(mol, conf);
  bool first = true;
  for (auto idx : atomOrder) {
    const auto pt = A::conformerAtomPos(mol, conf, idx);
    if (!first) {
      res += ";";
    } else {
      first = false;
    }
    res += boost::str(boost::format("%g,%g,") % zeroSmallVals(pt.x) %
                      zeroSmallVals(pt.y));
    if (is3D) {
      auto zc = boost::str(boost::format("%g") % zeroSmallVals(pt.z));
      if (zc != "0") {
        res += zc;
      }
    }
  }
  return res;
}

template <class Mol>
std::string getAtomPropsBlock(const Mol &mol,
                              const std::vector<unsigned int> &atomOrder) {
  using A = MolAccessor<Mol>;
  constexpr std::array<std::string_view, 7> skip = {
      common_properties::atomLabel,       common_properties::molFileValue,
      common_properties::molParity,       common_properties::molAtomMapNumber,
      common_properties::molStereoCare,   common_properties::molRxnExactChange,
      common_properties::molInversionFlag};
  std::string res = "";
  unsigned int which = 0;
  for (auto idx : atomOrder) {
    const auto atom = A::atomWithIndex(mol, idx);
    bool isAttachmentPoint =
        !A::atomicNum(mol, atom) &&
        A::hasAtomProp(mol, atom, common_properties::_fromAttachPoint);
    for (const auto &pn : A::atomPropNames(mol, atom)) {
      if (std::find(skip.begin(), skip.end(), pn) == skip.end()) {
        std::string pv = A::atomPropString(mol, atom, pn);
        if (pn == "dummyLabel" &&
            (isAttachmentPoint || pv == "*" ||
             std::find(pseudoatoms.begin(), pseudoatoms.end(), pv) !=
                 pseudoatoms.end())) {
          // it's a pseudoatom or attachment point, skip it
          continue;
        }
        if (res.empty()) {
          res += "atomProp";
        }
        res += boost::str(boost::format(":%d.%s.%s") % which %
                          quoteString(pn, atomPropAllowedSpecialChars) %
                          quoteString(pv, atomPropAllowedSpecialChars));
      }
    }
    ++which;
  }
  return res;
}

inline unsigned int outputPosition(const std::vector<unsigned int> &atomOrder,
                                   unsigned int atomIdx) {
  return std::find(atomOrder.begin(), atomOrder.end(), atomIdx) -
         atomOrder.begin();
}

template <class Mol, class ConfRef>
std::string getBondConfigBlock(Mol &mol,
                               const std::vector<unsigned int> &atomOrder,
                               const std::vector<unsigned int> &bondOrder,
                               bool coordsIncluded, ConfRef conf,
                               const WedgeInfoMap &wedgeBonds,
                               bool atropisomerOnly = false) {
  using A = MolAccessor<Mol>;
  std::map<std::string, std::vector<std::string>> wParts;
  for (unsigned int i = 0; i < bondOrder.size(); ++i) {
    auto idx = bondOrder[i];
    const auto bond = A::bondWithIndex(mol, idx);
    unsigned int wedgeStartAtomIdx = A::beginAtomIndex(mol, bond);

    if (!Wedging::canHaveDirection(mol, bond)) {
      continue;
    }
    // when figuring out what to output for the bond, favor the wedge state:
    Bond::BondDir bd = A::bondDir(mol, bond);
    switch (bd) {
      case Bond::BondDir::BEGINDASH:
      case Bond::BondDir::BEGINWEDGE:
      case Bond::BondDir::UNKNOWN:
        break;
      default:
        bd = Bond::BondDir::NONE;
    }

    if (atropisomerOnly && bd == Bond::BondDir::NONE) {
      continue;
    }

    // see if this one is an atropisomer

    bool isAnAtropisomer = false;

    const auto firstAtom = A::beginAtom(mol, bond);
    if (bd == Bond::BondDir::BEGINDASH || bd == Bond::BondDir::BEGINWEDGE) {
      for (const auto bondNbr : A::atomBonds(mol, firstAtom)) {
        if (A::bondIndex(mol, bondNbr) == idx) {
          continue;  // a bond is not its own neighbor
        }
        const auto nbrStereo = A::bondStereo(mol, bondNbr);
        if (nbrStereo == Bond::BondStereo::STEREOATROPCW ||
            nbrStereo == Bond::BondStereo::STEREOATROPCCW) {
          isAnAtropisomer = true;

          // if it is for an atropisomer and there are no coords, check to see
          // if the wedge needs to be flipped based on the smiles reordering
          if (!coordsIncluded && isAnAtropisomer) {
            AtropisomerWedging::AtomAndBonds<Mol> atomAndBondVecs[2];
            if (!AtropisomerBonds::getAtropisomerAtomsAndBonds(
                    mol, bondNbr, atomAndBondVecs)) {
              throw ValueErrorException("Internal error - should not occur");
              // should not happen
            } else {
              unsigned int swaps = 0;

              unsigned int firstReorderedIdx =
                  outputPosition(atomOrder, A::beginAtomIndex(mol, bondNbr));
              unsigned int secondReorderedIdx =
                  outputPosition(atomOrder, A::endAtomIndex(mol, bondNbr));
              if (firstReorderedIdx > secondReorderedIdx) {
                ++swaps;
              }

              for (unsigned int bondAtomIndex = 0; bondAtomIndex < 2;
                   ++bondAtomIndex) {
                const auto &[endAtom, endBonds] =
                    atomAndBondVecs[bondAtomIndex];
                if (endAtom == firstAtom) {
                  continue;  // swapped atoms on the side where the wedge bond
                             // is does NOT change the wedge bond
                }
                if (endBonds.size() == 2) {
                  const auto endAtomIdx = A::atomIndex(mol, endAtom);
                  unsigned int firstOtherAtomIdx =
                      A::otherAtomIndex(mol, endBonds[0], endAtomIdx);
                  unsigned int secondOtherAtomIdx =
                      A::otherAtomIndex(mol, endBonds[1], endAtomIdx);

                  unsigned int firstReorderedAtomIdx =
                      outputPosition(atomOrder, firstOtherAtomIdx);
                  unsigned int secondReorderedAtomIdx =
                      outputPosition(atomOrder, secondOtherAtomIdx);

                  if (firstReorderedAtomIdx > secondReorderedAtomIdx) {
                    ++swaps;
                  }
                }
              }
              if (swaps % 2) {
                bd = (bd == Bond::BondDir::BEGINWEDGE)
                         ? Bond::BondDir::BEGINDASH
                         : Bond::BondDir::BEGINWEDGE;
              }
            }
          }

          break;
        }
      }
    }

    if (atropisomerOnly) {
      // one of the bonds on the beginning atom of this bond must be an
      // atropisomer

      if (!isAnAtropisomer) {
        continue;
      }
    } else {  //  atropisomeronly is FALSE - check for a wedging caused by
              //  chiral atom
      unsigned int cfg = 0;
      if (bd == Bond::BondDir::NONE &&
          A::bondPropIfPresent(mol, bond, common_properties::_MolFileBondCfg,
                               cfg)) {
        switch (cfg) {
          case 1:
            bd = Bond::BondDir::BEGINWEDGE;
            break;
          case 2:
            bd = Bond::BondDir::UNKNOWN;
            break;
          case 3:
            bd = Bond::BondDir::BEGINDASH;
            break;

          default:
            bd = Bond::BondDir::NONE;
        }
      }

      if (bd == Bond::BondDir::NONE && coordsIncluded) {
        Bond::BondDir dir;
        bool reverse;
        Wedging::getWedgeBondStereoInfo(mol, bond, wedgeBonds, conf, dir,
                                        reverse);
        // only a picked wedge or dash is written
        if (dir == Bond::BondDir::BEGINWEDGE ||
            dir == Bond::BondDir::BEGINDASH) {
          bd = dir;
        }
        if (reverse) {
          wedgeStartAtomIdx = A::endAtomIndex(mol, bond);
        }
      }
    }

    auto begAtomOrder = outputPosition(atomOrder, wedgeStartAtomIdx);

    std::string wType = "";
    if (bd == Bond::BondDir::UNKNOWN) {
      wType = "w";
    } else if (coordsIncluded || isAnAtropisomer) {
      // we only do wedgeUp and wedgeDown if coordinates are being output
      // or its an atropisomer
      if (bd == Bond::BondDir::BEGINWEDGE) {
        wType = "wU";
      } else if (bd == Bond::BondDir::BEGINDASH) {
        wType = "wD";
      }
    }

    if (wType != "") {
      wParts[wType].push_back(
          boost::str(boost::format("%d.%d") % begAtomOrder % i));
    }
  }
  std::string res = "";

  for (const auto &wPart : wParts) {
    if (res != "") {
      res += ",";
    }
    res += wPart.first + ":" + boost::algorithm::join(wPart.second, ",");
  }

  return res;
}

template <class Mol>
std::string getCoordOrHydrogenBondsBlock(
    const Mol &mol, Bond::BondType bondType, const std::string &symbol,
    const std::vector<unsigned int> &atomOrder,
    const std::vector<unsigned int> &bondOrder) {
  using A = MolAccessor<Mol>;
  std::string res = "";
  for (unsigned int i = 0; i < bondOrder.size(); ++i) {
    const auto bond = A::bondWithIndex(mol, bondOrder[i]);
    if (A::bondType(mol, bond) != bondType) {
      continue;
    }
    auto begAtomOrder = outputPosition(atomOrder, A::beginAtomIndex(mol, bond));
    if (!res.empty()) {
      res += ",";
    } else {
      res = symbol + ":";
    }
    res += boost::str(boost::format("%d.%d") % begAtomOrder % i);
  }
  return res;
}

template <class Mol>
std::string getZeroBondsBlock(const Mol &mol,
                              const std::vector<unsigned int> &bondOrder) {
  using A = MolAccessor<Mol>;
  std::string res = "";
  for (unsigned int i = 0; i < bondOrder.size(); ++i) {
    const auto bond = A::bondWithIndex(mol, bondOrder[i]);
    if (A::bondType(mol, bond) != Bond::BondType::ZERO) {
      continue;
    }
    if (!res.empty()) {
      res += ",";
    } else {
      res = "Z:";
    }
    res += boost::str(boost::format("%d") % i);
  }
  return res;
}

template <class Mol>
std::string getRingBondCisTransBlock(
    const Mol &mol, const std::vector<unsigned int> &atomOrder,
    const std::vector<unsigned int> &bondOrder) {
  using A = MolAccessor<Mol>;
  const auto rinfo = A::ringInfo(mol);
  if (!rinfo->isInitialized()) {
    return "";
  }

  std::string c = "", t = "", ctu = "";
  for (unsigned int i = 0; i < bondOrder.size(); ++i) {
    auto idx = bondOrder[i];
    if (!rinfo->numBondRings(idx) ||
        rinfo->minBondRingSize(idx) <
            Chirality::minRingSizeForDoubleBondStereo) {
      // we only do ring bonds of a minimum size
      continue;
    }
    const auto bond = A::bondWithIndex(mol, idx);
    const auto bondType = A::bondType(mol, bond);
    if (bondType != Bond::BondType::DOUBLE &&
        bondType != Bond::BondType::AROMATIC) {
      continue;
    }
    Bond::BondStereo bstereo = A::bondStereo(mol, bond);
    if (bstereo != Bond::BondStereo::STEREOANY &&
        bstereo != Bond::BondStereo::STEREOCIS &&
        bstereo != Bond::BondStereo::STEREOTRANS) {
      continue;
    }

    auto label = std::to_string(i);

    if (bstereo == Bond::BondStereo::STEREOANY) {
      // this one's easy because we don't care about the atom order.
      if (ctu.empty()) {
        ctu += "ctu:";
      } else {
        ctu += ",";
      }
      ctu += label;
    } else {
      const auto begAtom = A::beginAtom(mol, bond);
      const auto endAtom = A::endAtom(mol, bond);
      const auto &stereoAtoms = A::stereoAtoms(mol, bond);
      bool needSwap = false;
      // TODO(skearnes/rdkit#106): atomOrder maps an output position to an
      // atom, and the swap test indexes it with a bool.
      if (A::degree(mol, begAtom) > 2) {
        unsigned int o1 = atomOrder[stereoAtoms[0]];
        for (const auto nbr : A::atomNeighbors(mol, begAtom)) {
          if (nbr == endAtom ||
              A::atomIndex(mol, nbr) == static_cast<unsigned>(stereoAtoms[0])) {
            continue;
          }
          if (atomOrder[A::atomIndex(mol, nbr) < o1]) {
            // this neighbor came first, we need to swap:
            needSwap = !needSwap;
          }
        }
      }
      if (A::degree(mol, endAtom) > 2) {
        unsigned int o1 = atomOrder[stereoAtoms[1]];
        for (const auto nbr : A::atomNeighbors(mol, endAtom)) {
          if (nbr == begAtom ||
              A::atomIndex(mol, nbr) == static_cast<unsigned>(stereoAtoms[1])) {
            continue;
          }
          if (atomOrder[A::atomIndex(mol, nbr) < o1]) {
            // this neighbor came first, we need to swap:
            needSwap = !needSwap;
          }
        }
      }
      if (bstereo == Bond::BondStereo::STEREOCIS || needSwap) {
        if (c.empty()) {
          c += "c:";
        } else {
          c += ",";
        }
        c += label;
      } else {
        if (t.empty()) {
          t += "t:";
        } else {
          t += ",";
        }
        t += label;
      }
    }
  }
  return c + t + ctu;
}

template <class Mol>
std::string getLinkNodesBlock(const Mol &mol,
                              const std::vector<unsigned int> &atomOrder) {
  using A = MolAccessor<Mol>;
  std::string pval;
  if (!A::molPropIfPresent(mol, common_properties::molFileLinkNodes, pval)) {
    return "";
  }
  bool strict = false;
  auto linkNodes = MolEnumerator::utils::parseLinkNodes(
      pval, strict,
      [](unsigned int number) -> std::optional<unsigned int> {
        return number - 1;
      },
      [&mol](unsigned int atom1, unsigned int atom2) {
        return A::hasBond(A::bondBetween(mol, atom1, atom2));
      });
  if (linkNodes.empty()) {
    return "";
  }
  // we need a map from original atom idx to output idx:
  // TODO(skearnes/rdkit#101): an atom outside the output maps to 0.
  std::vector<unsigned int> revOrder(A::numAtoms(mol));
  for (unsigned i = 0; i < atomOrder.size(); ++i) {
    revOrder[atomOrder[i]] = i;
  }

  std::stringstream res;
  res << "LN:";
  for (const auto &ln : linkNodes) {
    unsigned int atomIdx = revOrder[ln.bondAtoms[0].first];
    res << atomIdx << ":" << ln.minRep << "." << ln.maxRep;
    if (A::degree(mol, A::atomWithIndex(mol, ln.bondAtoms[0].first)) > 2) {
      // include the outer atom indices
      res << "." << revOrder[ln.bondAtoms[0].second] << "."
          << revOrder[ln.bondAtoms[1].second];
    }
    res << ",";
  }

  std::string resStr = res.str();
  if (!resStr.empty() && resStr.back() == ',') {
    resStr.pop_back();
  }
  return resStr;
}

inline void appendToCXExtension(const std::string &addition,
                                std::string &base) {
  if (!addition.empty()) {
    if (base.size() > 1) {
      base += ",";
    }
    base += addition;
  }
}

//! The body of SmilesWrite::getCXExtensions for one molecule: the CXSMILES
//! extension, with its bars, for the atoms and bonds written in the orders
//! given, or an empty string if there is nothing to write. \c firstConf is
//! the molecule's first conformer, or none.
template <class Mol, class ConfRef>
std::string getCXExtensions(Mol &mol,
                            const std::vector<unsigned int> &atomOrder,
                            const std::vector<unsigned int> &bondOrder,
                            ConfRef firstConf, std::uint32_t flags) {
  using A = MolAccessor<Mol>;
  std::string res = "|";

  bool needLabels = false;
  bool needValues = false;
  for (auto idx : atomOrder) {
    const auto at = A::atomWithIndex(mol, idx);
    if (A::hasAtomProp(mol, at, common_properties::atomLabel) ||
        A::hasAtomProp(mol, at, common_properties::_QueryAtomGenericLabel) ||
        A::hasAtomProp(mol, at, common_properties::dummyLabel) ||
        A::hasAtomProp(mol, at, common_properties::_fromAttachPoint)) {
      needLabels = true;
    }
    if (A::hasAtomProp(mol, at, common_properties::molFileValue)) {
      needValues = true;
    }
  }
  const bool includeCoords =
      (flags & CXFields::CX_COORDS) && A::hasConformer(mol, firstConf);
  if (includeCoords) {
    res += "(" + getCoordsBlock(mol, atomOrder, firstConf) + ")";
  }
  if ((flags & CXFields::CX_ATOM_LABELS) && needLabels) {
    auto lbls = getAtomLabelBlock(mol, atomOrder);
    if (!lbls.empty()) {
      if (res.size() > 1) {
        res += ",";
      }
      res += "$" + lbls + "$";
    }
  }
  if ((flags & CXFields::CX_MOLFILE_VALUES) && needValues) {
    if (res.size() > 1) {
      res += ",";
    }
    res += "$_AV:" +
           getValueBlock(mol, atomOrder, common_properties::molFileValue) + "$";
  }
  auto radblock = getRadicalBlock(mol, atomOrder);
  if ((flags & CXFields::CX_RADICALS) && radblock.size()) {
    if (res.size() > 1) {
      res += ",";
    }
    res += radblock;
    if (res.back() == ',') {
      res.erase(res.size() - 1);
    }
  }

  if (flags & CXFields::CX_ATOM_PROPS) {
    const auto atomblock = getAtomPropsBlock(mol, atomOrder);
    appendToCXExtension(atomblock, res);
  }

  if (flags & CXFields::CX_JOINT_RING_ATOMS) {
    appendToCXExtension(getJointRingAtoms(mol, atomOrder), res);
  }

  const ConfRef conf = includeCoords ? firstConf : ConfRef{};

  WedgeInfoMap wedgeBonds;
  if (flags & CXFields::CX_BOND_CFG) {
    wedgeBonds = A::pickBondsToWedge(mol, conf);

    const auto cfgblock = getBondConfigBlock(mol, atomOrder, bondOrder,
                                             includeCoords, conf, wedgeBonds);
    appendToCXExtension(cfgblock, res);
    const auto cistransblock =
        getRingBondCisTransBlock(mol, atomOrder, bondOrder);
    appendToCXExtension(cistransblock, res);
  }

  // do the CX_BOND_ATROPISOMER only if CX_BOND_CFG s not done.  CX_BOND_CFG
  // includes the atropisomer wedging
  else if (flags & CXFields::CX_BOND_ATROPISOMER) {
    A::wedgeBondsFromAtropisomers(mol, conf, wedgeBonds);
    const auto cfgblock = getBondConfigBlock(
        mol, atomOrder, bondOrder, includeCoords, conf, wedgeBonds, true);
    appendToCXExtension(cfgblock, res);
  }

  if (flags & CXFields::CX_COORDINATE_BONDS) {
    const auto block = getCoordOrHydrogenBondsBlock(mol, Bond::BondType::DATIVE,
                                                    "C", atomOrder, bondOrder);
    appendToCXExtension(block, res);
  }

  if (flags & CXFields::CX_HYDROGEN_BONDS) {
    const auto block = getCoordOrHydrogenBondsBlock(
        mol, Bond::BondType::HYDROGEN, "H", atomOrder, bondOrder);
    appendToCXExtension(block, res);
  }

  if (flags & CXFields::CX_ZERO_BONDS) {
    const auto block = getZeroBondsBlock(mol, bondOrder);
    appendToCXExtension(block, res);
  }

  if (flags & CXFields::CX_LINKNODES) {
    const auto linknodeblock = getLinkNodesBlock(mol, atomOrder);
    appendToCXExtension(linknodeblock, res);
  }
  if (flags & CXFields::CX_ENHANCEDSTEREO) {
    const auto stereoblock = getEnhancedStereoBlock(mol, atomOrder, wedgeBonds);
    appendToCXExtension(stereoblock, res);
  }
  SubstanceGroupNumbering numbering;
  if (flags & CXFields::CX_SGROUPS) {
    const auto sgroupdatablock = getSgroupDataBlock(mol, atomOrder, numbering);
    appendToCXExtension(sgroupdatablock, res);
  }
  if (flags & CXFields::CX_POLYMER) {
    const auto sgrouppolyblock =
        getSgroupPolymerBlock(mol, atomOrder, bondOrder, numbering);
    appendToCXExtension(sgrouppolyblock, res);
  }
  if (flags & (CXFields::CX_SGROUPS | CXFields::CX_POLYMER)) {
    const auto sgrouphierarchyblock = getSgroupHierarchyBlock(mol, numbering);
    appendToCXExtension(sgrouphierarchyblock, res);
  }
  if (res.size() > 1) {
    res += "|";
  } else {
    res = "";
  }
  return res;
}
}  // namespace
}  // namespace RDKit::Shared::CXSmilesWriting

#endif
