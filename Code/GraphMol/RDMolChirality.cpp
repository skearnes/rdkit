//
//  Copyright (C) 2004-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/RDMolOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/Chirality.h>

#include <algorithm>
#include <cstdint>
#include <memory>
#include <vector>

namespace RDKit {
namespace v2 {
using AtomEnums::HybridizationType;

namespace Chirality {
void cleanupStereoGroups(RDMol &mol) {
  StereoGroups *stereoGroups = mol.getStereoGroups();
  if (stereoGroups == nullptr) {
    return;
  }
  size_t destAtomIdx = 0;
  size_t destBondIdx = 0;
  size_t destGroupIdx = 0;
  for (size_t groupIdx = 0, numGroups = stereoGroups->getNumGroups();
       groupIdx < numGroups; ++groupIdx) {
    size_t sourceAtomIdx = stereoGroups->atomBegins[groupIdx];
    size_t sourceAtomEnd = stereoGroups->atomBegins[groupIdx + 1];
    size_t sourceBondIdx = stereoGroups->bondBegins[groupIdx];
    size_t sourceBondEnd = stereoGroups->bondBegins[groupIdx + 1];
    stereoGroups->atomBegins[destGroupIdx] = destAtomIdx;
    stereoGroups->bondBegins[destGroupIdx] = destBondIdx;

    size_t numAtomsKept = 0;
    bool keep = true;
    for (; sourceAtomIdx < sourceAtomEnd; ++sourceAtomIdx) {
      atomindex_t atomIdx = stereoGroups->atoms[sourceAtomIdx];
      if (mol.getAtom(atomIdx).getChiralTag() ==
          AtomEnums::ChiralType::CHI_UNSPECIFIED) {
        keep = false;
      } else {
        stereoGroups->atoms[destAtomIdx] = atomIdx;
        ++destAtomIdx;
        ++numAtomsKept;
      }
    }

    uint32_t tempDestBondIdx = destBondIdx;
    for (; sourceBondIdx < sourceBondEnd; ++sourceBondIdx) {
      uint32_t bondIdx = stereoGroups->bonds[sourceBondIdx];
      BondEnums::BondStereo stereo = mol.getBond(bondIdx).getStereo();
      if (stereo != BondEnums::BondStereo::STEREOATROPCCW &&
          stereo != BondEnums::BondStereo::STEREOATROPCW) {
        keep = false;
      } else {
        stereoGroups->bonds[tempDestBondIdx] = bondIdx;
        ++tempDestBondIdx;
      }
    }

    if (keep || numAtomsKept != 0) {
      destBondIdx = tempDestBondIdx;
      stereoGroups->stereoTypes[destGroupIdx] =
          stereoGroups->stereoTypes[groupIdx];
      stereoGroups->readIds[destGroupIdx] = stereoGroups->readIds[groupIdx];
      stereoGroups->writeIds[destGroupIdx] =
          keep ? stereoGroups->writeIds[groupIdx]
               : StereoGroups::undefinedGroupId;
      ++destGroupIdx;
    }
  }
  stereoGroups->stereoTypes.resize(destGroupIdx);
  stereoGroups->readIds.resize(destGroupIdx);
  stereoGroups->writeIds.resize(destGroupIdx);
  stereoGroups->atomBegins[destGroupIdx] = destAtomIdx;
  stereoGroups->bondBegins[destGroupIdx] = destBondIdx;
  stereoGroups->atomBegins.resize(destGroupIdx + 1);
  stereoGroups->bondBegins.resize(destGroupIdx + 1);
  stereoGroups->atoms.resize(destAtomIdx);
  stereoGroups->bonds.resize(destBondIdx);
}
}  // namespace Chirality

namespace MolOps {
// removes chirality markers from sp and sp2 hybridized centers:
void cleanupChirality(RDMol &mol) {
  bool needCleanupStereoGroups = false;
  auto &atomVec = mol.getAtomDataVector();
  const auto &permToken = common_properties::_chiralPermutationToken;
  for (uint32_t aid = 0, numAtoms = uint32_t(atomVec.size()); aid < numAtoms;
       ++aid) {
    AtomData &atom = atomVec[aid];
    switch (atom.getChiralTag()) {
      case AtomEnums::ChiralType::CHI_TETRAHEDRAL_CW:
      case AtomEnums::ChiralType::CHI_TETRAHEDRAL_CCW:
        if (atom.getHybridization() != AtomEnums::HybridizationType::SP3) {
          atom.setChiralTag(AtomEnums::ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        }
        break;

      case AtomEnums::ChiralType::CHI_TETRAHEDRAL:
        if (atom.getHybridization() != AtomEnums::HybridizationType::SP3) {
          atom.setChiralTag(AtomEnums::ChiralType::CHI_UNSPECIFIED);
          needCleanupStereoGroups = true;
        } else {
          unsigned int perm = 0;
          mol.getAtomPropIfPresent(permToken, aid, perm);
          if (perm > 2) {
            mol.setSingleAtomProp(permToken, aid, 0u);
          }
        }
        break;

      case AtomEnums::ChiralType::CHI_SQUAREPLANAR: {
        unsigned int degree = mol.getAtomDegree(aid);
        if (degree < 2 || degree > 4) {
          atom.setChiralTag(AtomEnums::ChiralType::CHI_UNSPECIFIED);
        } else {
          unsigned int perm = 0;
          mol.getAtomPropIfPresent(permToken, aid, perm);
          if (perm > 3) {
            mol.setSingleAtomProp(permToken, aid, 0u);
          }
        }
        break;
      }

      case AtomEnums::ChiralType::CHI_TRIGONALBIPYRAMIDAL: {
        unsigned int degree = mol.getAtomDegree(aid);
        if (degree < 2 || degree > 5) {
          atom.setChiralTag(AtomEnums::ChiralType::CHI_UNSPECIFIED);
        } else {
          unsigned int perm = 0;
          mol.getAtomPropIfPresent(permToken, aid, perm);
          if (perm > 20) {
            mol.setSingleAtomProp(permToken, aid, 0u);
          }
        }
        break;
      }

      case AtomEnums::ChiralType::CHI_OCTAHEDRAL: {
        unsigned int degree = mol.getAtomDegree(aid);
        if (degree < 2 || degree > 6) {
          atom.setChiralTag(AtomEnums::ChiralType::CHI_UNSPECIFIED);
        } else {
          unsigned int perm = 0;
          mol.getAtomPropIfPresent(permToken, aid, perm);
          if (perm > 30) {
            mol.setSingleAtomProp(permToken, aid, 0u);
          }
        }
        break;
      }

      default:
        /* ??? Handle other types in future.  */
        break;
    }
  }
  if (needCleanupStereoGroups) {
    Chirality::cleanupStereoGroups(mol);
  }
}

namespace {
//! Returns each atom's hybridization, as v1's MolOps::Hybridizations does:
//! the molecule's own when its first atom has one, and otherwise those that
//! sanitizeMol with SANITIZE_SETCONJUGATION | SANITIZE_SETHYBRIDIZATION
//! gives a copy.
std::vector<HybridizationType> hybridizations(const RDMol &mol) {
  std::vector<HybridizationType> res;
  if (mol.getNumAtoms() == 0) {
    return res;
  }

  const auto &atomVec = mol.getAtomDataVector();
  // If the mol already has hybridizations computed, just snapshot them.
  if (atomVec.front().getHybridization() != HybridizationType::UNSPECIFIED) {
    res.reserve(atomVec.size());
    for (const auto &atom : atomVec) {
      res.push_back(atom.getHybridization());
    }
    return res;
  }

  // Otherwise compute them on a copy so the input isn't disturbed, with the
  // steps that sanitizeMol runs for these flags. Neither step reads the rings
  // or computed properties that sanitizeMol clears first.
  RDMol molCopy(mol);
  molCopy.updatePropertyCache(false);
  setConjugation(molCopy);
  setHybridization(molCopy);
  const auto &copyVec = molCopy.getAtomDataVector();
  res.reserve(copyVec.size());
  for (const auto &atom : copyVec) {
    res.push_back(atom.getHybridization());
  }
  return res;
}

bool checkBond(RDMol &mol, uint32_t bondIdx,
               const std::vector<HybridizationType> &hybs) {
  if (!mol.getRingInfo().isSssrOrBetter()) {
    findSSSR(mol);
  }
  const RingInfo &ri = mol.getRingInfo();
  BondData &bond = mol.getBondDataVector()[bondIdx];
  if (hybs[bond.getBeginAtomIdx()] != HybridizationType::SP2 ||
      hybs[bond.getEndAtomIdx()] != HybridizationType::SP2 ||
      // do not clear bonds that are part of a macrocycle: those bonds may
      // be linking actual atropisomeric portions of the molecule.
      (ri.numBondRings(bondIdx) > 0 &&
       ri.minBondRingSize(bondIdx) <
           RDKit::Chirality::minRingSizeForDoubleBondStereo)) {
    bond.setStereo(BondEnums::BondStereo::STEREONONE);
    return true;
  }
  return false;
}
}  // namespace

void cleanupAtropisomers(RDMol &mol) {
  const auto hybs = hybridizations(mol);
  bool needCleanupAtropisomerStereoGroups = false;
  auto &bondVec = mol.getBondDataVector();
  for (uint32_t bondIdx = 0, numBonds = uint32_t(bondVec.size());
       bondIdx < numBonds; ++bondIdx) {
    switch (bondVec[bondIdx].getStereo()) {
      case BondEnums::BondStereo::STEREOATROPCW:
      case BondEnums::BondStereo::STEREOATROPCCW:
        if (checkBond(mol, bondIdx, hybs)) {
          needCleanupAtropisomerStereoGroups = true;
        }
        break;
      default:
        break;
    }
  }
  if (needCleanupAtropisomerStereoGroups) {
    Atropisomers::cleanupAtropisomerStereoGroups(mol);
  }
}
}  // namespace MolOps

namespace Atropisomers {
void cleanupAtropisomerStereoGroups(RDMol &mol) {
  const StereoGroups *sgs = mol.getStereoGroups();
  if (sgs == nullptr || sgs->getNumGroups() == 0) {
    return;
  }
  auto newsgs = std::make_unique<StereoGroups>();
  for (uint32_t groupIdx = 0, numGroups = sgs->getNumGroups();
       groupIdx < numGroups; ++groupIdx) {
    std::vector<uint32_t> okatoms;
    std::vector<uint32_t> okbonds;

    auto [atomBegin, atomEnd] = sgs->getAtoms(groupIdx);
    for (auto it = atomBegin; it != atomEnd; ++it) {
      const uint32_t atomIdx = *it;
      bool foundAtrop = false;
      auto [bondBegin, bondEnd] = mol.getAtomBonds(atomIdx);
      for (auto bondIt = bondBegin; bondIt != bondEnd; ++bondIt) {
        const uint32_t bondIdx = *bondIt;
        const BondData &bond = mol.getBond(bondIdx);
        if (bond.getStereo() == BondEnums::BondStereo::STEREOATROPCCW ||
            bond.getStereo() == BondEnums::BondStereo::STEREOATROPCW) {
          foundAtrop = true;
          if (std::find(okbonds.begin(), okbonds.end(), bondIdx) ==
              okbonds.end()) {
            okbonds.push_back(bondIdx);
          }
        }
      }

      if (!foundAtrop) {
        okatoms.push_back(atomIdx);
      }
    }

    if (okbonds.empty()) {
      // A group with no atom on an atropisomer bond stays as it is, IDs
      // included.
      auto [origAtomBegin, origAtomEnd] = sgs->getAtoms(groupIdx);
      auto [origBondBegin, origBondEnd] = sgs->getBonds(groupIdx);
      std::vector<uint32_t> origAtoms(origAtomBegin, origAtomEnd);
      std::vector<uint32_t> origBonds(origBondBegin, origBondEnd);
      newsgs->addGroup(sgs->getGroupType(groupIdx), origAtoms, origBonds,
                       sgs->getReadID(groupIdx));
      newsgs->setWriteID(newsgs->getNumGroups() - 1,
                         sgs->getWriteID(groupIdx));
    } else {
      // A rewritten group gets no read or write ID, as in v1.
      newsgs->addGroup(sgs->getGroupType(groupIdx), okatoms, okbonds);
    }
  }
  mol.setStereoGroups(std::move(newsgs));
}
}  // namespace Atropisomers
}  // namespace v2
}  // namespace RDKit
