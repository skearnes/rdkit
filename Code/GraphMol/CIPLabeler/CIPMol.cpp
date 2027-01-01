//
//
//  Copyright (C) 2020 Schrödinger, LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <GraphMol/MolAccess.h>
#include <GraphMol/V2/MolAccess.h>

#include <GraphMol/MolOps.h>

#include "CIPMol.h"

namespace RDKit {
namespace CIPLabeler {

template <class Mol>
CIPMol<Mol>::CIPMol(Mol &mol) : d_mol{mol} {
  d_bonds.reserve(mol.getNumBonds());
  std::ranges::copy(MolHandle(mol).bonds(), std::back_inserter(d_bonds));
}

template <class Mol>
const FractionalAtomicNum &CIPMol<Mol>::getFractionalAtomicNum(
    AtomHandle<Mol> atom) {
  PRECONDITION(atom, "bad atom")
  if (d_atomnums.empty()) {
    d_atomnums = calcFracAtomNums(*this);
  }
  return d_atomnums[atom->getIdx()];
}

template <class Mol>
unsigned CIPMol<Mol>::getNumAtoms() const {
  return d_mol.getNumAtoms();
}

template <class Mol>
unsigned CIPMol<Mol>::getNumBonds() const {
  return d_mol.getNumBonds();
};

template <class Mol>
AtomHandle<Mol> CIPMol<Mol>::getAtom(int idx) const {
  return MolHandle(d_mol).getAtomWithIdx(idx);
};

template <class Mol>
BondHandle<Mol> CIPMol<Mol>::getBond(int idx) const {
  return d_bonds[idx];
};

template <class Mol>
bool CIPMol<Mol>::isInRing(BondHandle<Mol> bond) const {
  PRECONDITION(bond, "bad bond")
  const auto rings = MolHandle(d_mol).getRingInfo();

  if (!rings->isFindFastOrBetter()) {
    MolHandle(d_mol).fastFindRings();
  }

  return rings->numBondRings(bond->getIdx()) != 0u;
};

template <class Mol>
int CIPMol<Mol>::getBondOrder(BondHandle<Mol> bond) {
  PRECONDITION(bond, "bad bond")
  if (d_kekulized_bonds.empty()) {
    auto tmp = MolHandle(d_mol).editableCopy();
    try {
      MolHandle(tmp).Kekulize(true, true);
    } catch (const MolSanitizeException &) {
    }
    d_kekulized_bonds.reserve(d_mol.getNumBonds());
    for (const auto &b : MolHandle(tmp).bonds()) {
      d_kekulized_bonds.push_back(b->getBondType());
    }
  }

  const auto bond_type = d_kekulized_bonds.at(bond->getIdx());

  // Dative bonds might need to be considered with a different bond order
  // for the end atom at the end of the bond.
  switch (bond_type) {
    case Bond::ZERO:
    case Bond::HYDROGEN:
    case Bond::DATIVE:
    case Bond::DATIVEL:
    case Bond::DATIVER:
      return 0;
    case Bond::SINGLE:
      return 1;
    case Bond::AROMATIC:
      BOOST_LOG(rdWarningLog)
          << "non kekulizable aromatic bond being treated as bond order 1"
          << std::endl;
      return 1;
    case Bond::DOUBLE:
      return 2;
    case Bond::TRIPLE:
      return 3;
    case Bond::QUADRUPLE:
      return 4;
    case Bond::QUINTUPLE:
      return 5;
    case Bond::HEXTUPLE:
      return 6;
    default:
      throw std::runtime_error("Non integer-order bonds are not allowed.");
  }
};

template class CIPMol<ROMol>;
template class CIPMol<v2::RDMol>;

}  // namespace CIPLabeler
}  // namespace RDKit
