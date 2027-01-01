//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_V2_HYDROGENCOUNTS_H
#define RD_V2_HYDROGENCOUNTS_H

#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>

#include <boost/dynamic_bitset.hpp>

#include <cstddef>
#include <vector>

namespace RDKit::v2::detail {
//! What removeHs reads and writes on the hydrogen counts of an RDMol's heavy
//! atoms. An atom has one count, computed or fixed, so this records for each
//! atom what an ROMol atom keeps in its noImplicit flag, explicit-hydrogen
//! count, and cached valence.
class HydrogenCounts {
  using AtomHandle = Shared::AtomHandle<RDMol>;

 public:
  explicit HydrogenCounts(RDMol &mol) : mol(mol), records(mol.getNumAtoms()) {
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      records[atomIdx].fixedBefore = mol.getAtom(atomIdx).getImplicitHsFixed();
    }
  }

  void cacheValence(AtomHandle atom) {
    records[atom.getIdx()].valence = atom.getTotalValence();
  }
  bool fixedBefore(AtomHandle atom) const {
    return records[atom.getIdx()].fixedBefore;
  }
  unsigned int cachedValence(AtomHandle atom) const {
    return records[atom.getIdx()].valence;
  }
  void keepHydrogen(AtomHandle atom) {
    atom.addExplicitHs(1);
    ++records[atom.getIdx()].addedHs;
  }
  //! Drops the records of the atoms in \c removed, which are gone from the
  //! molecule. Fixing a count clears the atom's explicit valence. v1's cached
  //! explicit valence counts the hydrogens an atom keeps and stays valid;
  //! RDMol's counts bonds only, so it is computed again.
  void finishRemoval(const boost::dynamic_bitset<> &removed) {
    std::size_t kept = 0;
    for (std::size_t atomIdx = 0; atomIdx < records.size(); ++atomIdx) {
      if (!removed[atomIdx]) {
        records[kept++] = records[atomIdx];
      }
    }
    records.resize(kept);
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      if (records[atomIdx].addedHs > 0) {
        mol.calcAtomExplicitValence(atomIdx, false);
      }
    }
  }

  //! Makes the count computed again on a chiral atom whose count was computed
  //! and that kept more than one removed hydrogen, as v1 clears its explicit
  //! count.
  void correctChiralHydrogens() {
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      auto &atom = mol.getAtom(atomIdx);
      auto &record = records[atomIdx];
      if (!record.fixedBefore &&
          atom.getChiralTag() != AtomEnums::ChiralType::CHI_UNSPECIFIED &&
          record.addedHs > 1) {
        atom.setImplicitHsFixed(false);
        record.addedHs = 0;
        mol.updateAtomPropertyCache(atomIdx, false);
      }
    }
  }

 private:
  struct Record {
    //! Whether the atom's count was fixed when removeHs began: v1's
    //! noImplicit.
    bool fixedBefore = false;
    //! The hydrogens removeHs has added to the atom's count: v1's
    //! explicit-hydrogen count for an atom whose count was computed.
    unsigned int addedHs = 0;
    //! The atom's valence when the hydrogens to remove were chosen, which v1
    //! reads from its valence cache.
    unsigned int valence = 0;
  };
  RDMol &mol;
  //! One per atom, kept in step with the atoms' indices.
  std::vector<Record> records;
};
}  // namespace RDKit::v2::detail

#endif
