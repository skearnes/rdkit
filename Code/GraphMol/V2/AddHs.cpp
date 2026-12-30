//
//  Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/MolOps.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/AddHs.h>

#include <boost/dynamic_bitset.hpp>

#include <cstddef>
#include <vector>

namespace RDKit {
namespace Shared::AddHs {
namespace {
template <>
class HydrogenCounts<v2::RDMol> {
 public:
  explicit HydrogenCounts(const v2::RDMol &mol) : records(mol.getNumAtoms()) {
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      records[atomIdx].fixedBefore = mol.getAtom(atomIdx).getImplicitHsFixed();
    }
  }

  void cacheValence(const v2::RDMol &mol, atomindex_t atomIdx) {
    records[atomIdx].valence =
        mol.getAtomValence(atomIdx, v2::AtomEnums::NeighborType::ALL);
  }
  bool fixedBefore(const v2::RDMol &, atomindex_t atomIdx) const {
    return records[atomIdx].fixedBefore;
  }
  unsigned int cachedValence(const v2::RDMol &, atomindex_t atomIdx) const {
    return records[atomIdx].valence;
  }
  void keepHydrogen(v2::RDMol &mol, atomindex_t atomIdx) {
    auto &atom = mol.getAtom(atomIdx);
    atom.setNumImplicitHs(atom.getNumImplicitHs() + 1);
    ++records[atomIdx].addedHs;
  }
  //! Drops the records of the atoms in \c removed, which are gone from the
  //! molecule. Fixing a count clears the atom's explicit valence. v1's cached
  //! explicit valence counts the hydrogens an atom keeps and stays valid;
  //! RDMol's counts bonds only, so it is computed again.
  void finishRemoval(v2::RDMol &mol, const boost::dynamic_bitset<> &removed) {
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
  void resetStereocenters(v2::RDMol &mol) {
    for (atomindex_t atomIdx = 0; atomIdx < mol.getNumAtoms(); ++atomIdx) {
      auto &atom = mol.getAtom(atomIdx);
      auto &record = records[atomIdx];
      if (!record.fixedBefore &&
          atom.getChiralTag() != v2::AtomEnums::ChiralType::CHI_UNSPECIFIED &&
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
  //! One per atom, kept in step with the atoms' indices.
  std::vector<Record> records;
};
}  // namespace
}  // namespace Shared::AddHs

namespace v2::MolOps {
void removeHs(RDMol &mol, const RemoveHsParameters &ps, bool sanitize) {
  RDKit::Shared::AddHs::HydrogenCounts<RDMol> counts(mol);
  RDKit::Shared::AddHs::removeHydrogens(mol, ps, sanitize, counts);
}

void removeAllHs(RDMol &mol, bool sanitize) {
  removeHs(mol, RDKit::Shared::AddHs::removeAllHsParameters(), sanitize);
}
}  // namespace v2::MolOps
}  // namespace RDKit
