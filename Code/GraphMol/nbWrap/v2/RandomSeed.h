//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file RandomSeed.h

  \brief Seeds for random work that is done without the GIL.
*/
#ifndef RD_V2_PYTHON_RANDOMSEED_H
#define RD_V2_PYTHON_RANDOMSEED_H

#include <RDGeneral/utils.h>

#include <algorithm>
#include <random>

namespace RDKit::python {

//! Returns \c seed if it is positive, and otherwise one drawn from the
//! generator that all of RDKit shares. Needs the GIL, which guards that
//! generator.
inline int toSeed(int seed) {
  if (seed > 0) {
    return seed;
  }
  // The shared generator's outputs are also its states, so sequences seeded
  // with them would overlap.
  std::mt19937 scrambler(getRandomGenerator()());
  return std::max(1, static_cast<int>(scrambler() >> 1));
}

}  // namespace RDKit::python

#endif
