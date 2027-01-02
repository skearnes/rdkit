//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file RDMolConformer.h
//! The argument of the functions on a conformer of an RDMol, where those on a
//! conformer of an ROMol take a Conformer.
#ifndef RD_RDMOLCONFORMER_H
#define RD_RDMOLCONFORMER_H

#include <Geometry/point.h>
#include <GraphMol/RDMol.h>
#include <RDGeneral/Invariant.h>

#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace RDKit {

//! A conformer of an RDMol, to change unless \c Mol is const. It reads like a
//! Conformer, or like a pointer to one.
/*!
  It refers to the molecule, so it is valid until the molecule gains or loses
  an atom or a conformer.
*/
template <class Mol>
class RDMolConformer {
  static_assert(std::is_same_v<std::remove_const_t<Mol>, RDMol>);

 public:
  //! The positions, which read like those of Conformer::getPositions().
  class Positions {
   public:
    explicit Positions(const RDMolConformer &conf)
        : d_positions(conf.d_positions), d_size(conf.getNumAtoms()) {}

    std::size_t size() const { return d_size; }
    RDGeom::Point3D operator[](std::size_t atomIdx) const {
      const double *pos = d_positions + 3 * atomIdx;
      return {pos[0], pos[1], pos[2]};
    }

   private:
    const double *d_positions;
    std::size_t d_size;
  };

  //! The first conformer with the ID, or the first of all for a negative ID.
  //! \throws ConformerException if there is no such conformer.
  explicit RDMolConformer(Mol &mol, int confId = -1)
      : RDMolConformer(byIndex(mol, mol.findConformerIndex(confId))) {}
  //! The conformer with the index, which, unlike an ID, is unique.
  static RDMolConformer byIndex(Mol &mol, std::uint32_t index) {
    return RDMolConformer(mol, index, mol.getConformerPositionsByIndex(index));
  }
  //! A conformer to change is one to read as well.
  template <class Other>
    requires(std::is_const_v<Mol> && !std::is_const_v<Other>)
  RDMolConformer(const RDMolConformer<Other> &conf)
      : RDMolConformer(byIndex(conf.getOwningMol(), conf.getIndex())) {}

  const RDMolConformer *operator->() const { return this; }
  const RDMolConformer &operator*() const { return *this; }

  Mol &getOwningMol() const { return *d_mol; }
  std::uint32_t getIndex() const { return d_index; }
  unsigned int getId() const { return d_mol->getConformerId(d_index); }
  bool is3D() const { return d_mol->is3DConformerByIndex(d_index); }
  unsigned int getNumAtoms() const { return d_mol->getNumAtoms(); }

  Positions getPositions() const { return Positions(*this); }
  //! A copy of the positions, for code that takes those of a Conformer.
  RDGeom::POINT3D_VECT copyPositions() const {
    RDGeom::POINT3D_VECT res;
    res.reserve(getNumAtoms());
    for (unsigned int i = 0; i < getNumAtoms(); ++i) {
      res.push_back(getPositions()[i]);
    }
    return res;
  }
  RDGeom::Point3D getAtomPos(unsigned int atomIdx) const {
    URANGE_CHECK(atomIdx, getNumAtoms());
    return getPositions()[atomIdx];
  }
  void setAtomPos(unsigned int atomIdx, const RDGeom::Point3D &position) const
    requires(!std::is_const_v<Mol>)
  {
    URANGE_CHECK(atomIdx, getNumAtoms());
    double *pos = d_positions + std::size_t(3) * atomIdx;
    pos[0] = position.x;
    pos[1] = position.y;
    pos[2] = position.z;
  }
  //! Sets the position of each atom.
  void setPositions(const RDGeom::POINT3D_VECT &positions) const
    requires(!std::is_const_v<Mol>)
  {
    PRECONDITION(positions.size() == getNumAtoms(),
                 "wrong number of positions");
    for (unsigned int i = 0; i < getNumAtoms(); ++i) {
      setAtomPos(i, positions[i]);
    }
  }

 private:
  using Coordinate =
      std::conditional_t<std::is_const_v<Mol>, const double, double>;

  RDMolConformer(Mol &mol, std::uint32_t index, Coordinate *positions)
      : d_mol(&mol), d_index(index), d_positions(positions) {}

  Mol *d_mol;
  std::uint32_t d_index;
  Coordinate *d_positions;
};

}  // namespace RDKit
#endif
