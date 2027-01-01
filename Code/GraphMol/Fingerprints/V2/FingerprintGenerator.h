//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/V2/FingerprintGenerator.h
//! v2's names for v1's fingerprint generators, which take an RDMol as well as
//! an ROMol.
#include <RDGeneral/export.h>
#ifndef RD_FINGERPRINTS_V2_FINGERPRINTGENERATOR_H
#define RD_FINGERPRINTS_V2_FINGERPRINTGENERATOR_H

#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/V2/RDMol.h>

namespace RDKit::v2 {
using RDKit::AtomEnvironmentGenerator;
using RDKit::AtomInvariantsGenerator;
using RDKit::BondInvariantsGenerator;
using RDKit::FingerprintGenerator;
using RDKit::FPType;
using RDKit::generatorFromJSON;
using RDKit::generatorToJSON;
using RDKit::getCountFP;
using RDKit::getCountFPBulk;
using RDKit::getFP;
using RDKit::getFPBulk;
using RDKit::getSparseCountFP;
using RDKit::getSparseCountFPBulk;
using RDKit::getSparseFP;
using RDKit::getSparseFPBulk;
}  // namespace RDKit::v2

#endif
