//
//  Copyright (C) 2013 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolOps.h>
#include <RDGeneral/Exceptions.h>
#include <GraphMol/AtomIterators.h>
#include <GraphMol/BondIterators.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>

#include <memory>
#include <utility>
#include <vector>

namespace RDKit {
using Shared::AtomHandle;
using Shared::MolHandle;

namespace MolOps {

namespace {
//! Returns the position in \c newOrder of each of the \c nAts atoms. Throws
//! ValueErrorException unless \c newOrder holds each index once.
std::vector<unsigned int> reverseOrder(
    const std::vector<unsigned int> &newOrder, unsigned int nAts) {
  PRECONDITION(newOrder.size() == nAts, "bad newOrder size");

  std::vector<unsigned int> revOrder(nAts, nAts);
  for (unsigned int nIdx = 0; nIdx < nAts; ++nIdx) {
    unsigned int oIdx = newOrder[nIdx];
    if (oIdx >= nAts) {
      throw ValueErrorException("idx value exceeds numAtoms");
    }
    if (revOrder[oIdx] != nAts) {
      throw ValueErrorException("newOrder contains duplicate indices");
    }
    revOrder[oIdx] = nIdx;
  }
  return revOrder;
}

//! Updates the properties of \c nAtom that refer to other atoms by index.
template <class Mol>
void renumberAtomReferences(AtomHandle<Mol> nAtom,
                            const std::vector<unsigned int> &revOrder) {
  INT_VECT nAtoms;
  if (nAtom->getPropIfPresent(common_properties::_ringStereoAtoms, nAtoms)) {
    // FIX: ought to be able to avoid this copy.
    for (auto &val : nAtoms) {
      if (val < 0) {
        val = -1 * (revOrder[(-val - 1)] + 1);
      } else {
        val = revOrder[val - 1] + 1;
      }
    }
    nAtom->setProp(common_properties::_ringStereoAtoms, nAtoms, true);
  }

  unsigned int otherAtom;
  if (nAtom->getPropIfPresent(common_properties::_ringStereoOtherAtom,
                              otherAtom)) {
    otherAtom = revOrder[otherAtom];
    nAtom->setProp(common_properties::_ringStereoOtherAtom, otherAtom, true);
  }
}

//! Gives \c res the rings in \c oRings, which has the atoms' indices before
//! they were renumbered.
template <class Mol>
void renumberRings(MolHandle<Mol> res, const RingInfo &oRings,
                   const std::vector<unsigned int> &revOrder) {
  RingInfo *nRings = res.getRingInfo();
  nRings->reset();
  nRings->initialize(oRings.getRingType());
  VECT_INT_VECT newAtomRings;
  VECT_INT_VECT newBondRings;
  newAtomRings.reserve(oRings.numRings());
  newBondRings.reserve(oRings.numRings());
  for (unsigned int i = 0; i < oRings.numRings(); ++i) {
    const auto oRing = oRings.atomRings()[i];
    newAtomRings.emplace_back(oRing.size());
    for (unsigned int j = 0; j < oRing.size(); ++j) {
      newAtomRings.back()[j] = revOrder[oRing[j]];
    }
    const auto oldBondRing = oRings.bondRings()[i];
    newBondRings.emplace_back(oldBondRing.begin(), oldBondRing.end());
  }
  nRings->addRings(newAtomRings, newBondRings);
  // the ring families were computed from the original indexing, so
  // recompute them on the renumbered graph rather than copying;
  // stereo perception needs them for fused/bridged systems
  // (github #9629)
  if (oRings.areRingFamiliesInitialized()) {
    // recover the bond selection the original families were computed
    // with: a dative or hydrogen bond inside a family can only be there
    // if that bond type was included; if none is present, excluding it
    // gives identical families
    bool includeDativeBonds = false;
    bool includeHydrogenBonds = false;
    for (const auto &fam : oRings.bondRingFamilies()) {
      for (auto bidx : fam) {
        const auto bt = res.getBondWithIdx(bidx)->getBondType();
        includeDativeBonds = includeDativeBonds || isDative(bt);
        includeHydrogenBonds = includeHydrogenBonds || bt == Bond::HYDROGEN;
      }
    }
    Mol &mol = res;
    findRingFamilies(mol, includeDativeBonds, includeHydrogenBonds);
  }
}
}  // namespace

ROMol *renumberAtoms(const ROMol &mol,
                     const std::vector<unsigned int> &newOrder) {
  const unsigned int nAts = mol.getNumAtoms();
  const auto revOrder = reverseOrder(newOrder, nAts);

  // ------
  // newOrder[i] : which atom should be in position i of the new mol
  // revOrder[i] : where atom i of the original mol landed in the new mol
  auto *res = new RWMol();

  // copy over the atoms:
  for (unsigned int nIdx = 0; nIdx < nAts; ++nIdx) {
    unsigned int oIdx = newOrder[nIdx];
    const Atom *oAtom = mol.getAtomWithIdx(oIdx);
    Atom *nAtom = oAtom->copy();
    res->addAtom(nAtom, false, true);

    // take care of atom-numbering-dependent properties:
    renumberAtomReferences(MolHandle<ROMol>(*res).getAtomWithIdx(nIdx),
                           revOrder);
  }

  // now the bonds:
  for (const auto oBond : mol.bonds()) {
    Bond *nBond = oBond->copy();
    nBond->setBeginAtomIdx(revOrder[oBond->getBeginAtomIdx()]);
    nBond->setEndAtomIdx(revOrder[oBond->getEndAtomIdx()]);
    res->addBond(nBond, true);
    // take care of atom-numbering-dependent properties:
    for (auto &idx : nBond->getStereoAtoms()) {
      idx = revOrder[idx];
    }
  }

  // Conformers:
  for (auto oConf = mol.beginConformers(); oConf != mol.endConformers();
       ++oConf) {
    auto *nConf = new Conformer(nAts);
    for (unsigned int i = 0; i < nAts; ++i) {
      nConf->setAtomPos(i, (*oConf)->getAtomPos(newOrder[i]));
    }
    nConf->setId((*oConf)->getId());
    nConf->set3D((*oConf)->is3D());
    res->addConformer(nConf);
  }

  // update the ring info:
  const RingInfo *oRings = mol.getRingInfo();
  if (oRings && oRings->isInitialized()) {
    renumberRings(MolHandle(*res), *oRings, revOrder);
  }

  if (mol.getStereoGroups().size()) {
    std::vector<StereoGroup> nsgs;
    nsgs.reserve(mol.getStereoGroups().size());
    for (const auto &osg : mol.getStereoGroups()) {
      std::vector<Atom *> ats;
      std::vector<Bond *> bds;
      ats.reserve(osg.getAtoms().size());
      bds.reserve(osg.getBonds().size());
      for (const auto aptr : osg.getAtoms()) {
        ats.push_back(res->getAtomWithIdx(revOrder[aptr->getIdx()]));
      }
      for (const auto bptr : osg.getBonds()) {
        bds.push_back(
            res->getBondWithIdx(bptr->getIdx()));  // bonds do not change order
      }

      nsgs.emplace_back(osg.getGroupType(), ats, bds, osg.getReadId());
    }
    res->setStereoGroups(std::move(nsgs));
  }

  return dynamic_cast<ROMol *>(res);
}  // namespace

std::unique_ptr<RDMol> renumberAtoms(
    const RDMol &mol, const std::vector<unsigned int> &newOrder) {
  auto res = std::make_unique<RDMol>(mol);
  res->renumberAtoms(newOrder);
  return res;
}

};  // end of namespace MolOps

void RDMol::renumberAtoms(const std::vector<unsigned int> &newOrder) {
  PRECONDITION(!dp_delAtoms && !dp_delBonds,
               "cannot renumber atoms during a batch edit");
  const auto revOrder = MolOps::reverseOrder(newOrder, getNumAtoms());
  moveAtoms(newOrder, revOrder);
  std::erase_if(properties, [](const RDProperties::Property &property) {
    return property.scope() == RDProperties::Scope::MOL &&
           property.isComputed();
  });
  for (const auto atom : MolHandle(*this).atoms()) {
    MolOps::renumberAtomReferences(atom, revOrder);
  }
  const RingInfo oRings = std::exchange(ringInfo, RingInfo());
  if (oRings.isInitialized()) {
    MolOps::renumberRings(MolHandle(*this), oRings, revOrder);
  }
}
};  // end of namespace RDKit
