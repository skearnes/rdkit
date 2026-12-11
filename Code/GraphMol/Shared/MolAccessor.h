//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Shared/MolAccessor.h
//! MolAccessor<Mol>: how an algorithm body in Shared/ reads and edits a
//! molecule of type Mol as a whole, so one body builds for v1's and v2's
//! molecules. The body reads and edits atoms and bonds through the handles
//! in Shared/MolHandles.h.
//!
//! Each specialization holds static members that take the molecule first.
//! Atoms and bonds are descriptors: Atom* and Bond* for ROMol, indices for
//! v2's molecule. The ranges that atoms() and bonds() return yield
//! descriptors, which atomsOf() and bondsOf() wrap in handles. ROMol finds a
//! bond by index in linear time, so a body walks descriptors rather than
//! indices.
//!
//! Enumerations are v1's: Atom::ChiralType, Atom::HybridizationType,
//! Bond::BondType, Bond::BondDir, and Bond::BondStereo.
//!
//! Members named for an entry point, such as findSSSR, Kekulize, and
//! sanitizeMol, call that entry point for the molecule type, so a body can
//! run another algorithm on the molecule.
//!
//! hasLegacyModes says whether the type follows v1's legacy switches, such
//! as MolOps::getUseLegacyRingFinding(). A body tests it with if constexpr,
//! so v2's molecule, which has no legacy modes, builds no legacy code.
//!
//! GraphMol/MolAccess.h specializes it and the handles for ROMol and RWMol,
//! and GraphMol/V2/MolAccess.h for v2's molecule. A file that builds a body
//! includes the specialization for the type it builds it for. Nothing in
//! Shared/ names v2's types, since v1's files include it.
#ifndef RD_SHARED_MOLACCESSOR_H
#define RD_SHARED_MOLACCESSOR_H

namespace RDKit {
template <class Mol>
struct MolAccessor;
}  // namespace RDKit

#endif
