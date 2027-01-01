//
//  Copyright (C) 2002-2021 Greg Landrum and T5 Informatics GmbH
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#pragma once

#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string/trim.hpp>
#include <boost/format.hpp>
#include <RDGeneral/BoostEndInclude.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/SubstanceGroup.h>

namespace RDKit {
namespace SGroupWriting {
using Shared::MolHandle;
typedef std::unordered_map<int, SubstanceGroup> IDX_TO_SGROUP_MAP;

/* ------------------ Inlined Formatters ------------------ */

inline std::string FormatV2000IntField(int value) {
  auto fmt = boost::format(" %3d") % value;
  return fmt.str();
}

inline std::string FormatV2000NumEntriesField(int value) {
  auto fmt = boost::format(" %2d") % value;
  return fmt.str();
}

inline std::string FormatV2000DoubleField(double value) {
  auto fmt = boost::format("%10.4f") % value;
  return fmt.str();
}

inline std::string FormatV2000StringField(const std::string &value,
                                          unsigned int fieldSize, bool pad,
                                          bool addSeparator) {
  std::ostringstream os;
  if (addSeparator) {
    os << ' ';
  }
  if (value.size() >= fieldSize) {
    os << value.substr(0, fieldSize);
  } else if (pad) {
    os << std::setw(fieldSize) << std::left << value;
  } else {
    os << value;
  }
  return os.str();
}

inline std::string FormatV3000DoubleField(double value) {
  return boost::trim_copy(FormatV2000DoubleField(value));
}

/* ------------------ V2000 Utils  ------------------ */

template <class Mol>
std::string BuildV2000STYLines(MolHandle<Mol> mol);

template <class Mol>
std::string BuildV2000StringPropLines(const unsigned int entriesPerLine,
                                      MolHandle<Mol> mol,
                                      const std::string &propName,
                                      const std::string &propCode,
                                      const unsigned int fieldWitdh);

template <class Mol>
std::string BuildV2000SLBLines(MolHandle<Mol> mol);

template <class Mol>
std::string BuildV2000SDSLines(MolHandle<Mol> mol);

template <class Mol>
std::string BuildV2000SPLLines(MolHandle<Mol> mol);

template <class Mol>
std::string BuildV2000SNCLines(MolHandle<Mol> mol);

template <class Mol>
std::string BuildV2000SBTLines(MolHandle<Mol> mol);

template <class T>
std::string BuildV2000IdxVectorDataLines(const unsigned int entriesPerLine,
                                         const unsigned int sGroupId,
                                         const std::string &code,
                                         const T &dataVector);

template <class Group>
std::string BuildV2000SMTLine(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SDILine(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SBVLine(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SDTLine(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SDDLine(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SCDSEDLines(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SAPLines(const int idx, const Group *sgroup);

template <class Group>
std::string BuildV2000SCLLine(const int idx, const Group *sgroup);
template <class Mol>
const std::string GetMolFileSGroupInfo(MolHandle<Mol> mol);

/* ------------------ V3000 Utils  ------------------ */

template <class T>
std::string BuildV3000IdxVectorDataBlock(const std::string &key,
                                         const std::vector<T *> &dataVector);

template <class Iterator>
std::string BuildV3000IdxVectorDataBlock(const std::string &key,
                                         const Iterator &dataVectorBegin,
                                         const Iterator &dataVectorEnd);

/* Classify bonds between XBONDS and CBOfindP work on a copy of
 * bonds vector to prevent reordering of original vector */
template <class Group>
std::string BuildV3000BondsBlock(const Group &sgroup);

template <class Group>
std::string FormatV3000StringPropertyBlock(const std::string &prop,
                                           const Group &sgroup);

template <class Group>
std::string FormatV3000ParentBlock(const Group &sgroup);

template <class Group>
std::string FormatV3000CompNoBlock(const Group &sgroup);

template <class Bracket>
std::string FormatV3000BracketBlock(const std::vector<Bracket> brackets);

template <class CState>
std::string FormatV3000CStateBlock(const std::vector<CState> &cstates);

template <class Group>
const std::string GetV3000MolFileSGroupLines(const unsigned int idx,
                                             const Group &sgroup);
}  // namespace SGroupWriting
}  // namespace RDKit
