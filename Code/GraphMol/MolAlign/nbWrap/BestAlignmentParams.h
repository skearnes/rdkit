//
//  Copyright (C) 2004-2026 Greg Landrum, Paolo Tosco and other RDKit
//  contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file BestAlignmentParams.h

  \brief The arguments that the alignment functions take from Python.
*/
#include <RDGeneral/export.h>
#ifndef RD_NB_BESTALIGNMENTPARAMS_H
#define RD_NB_BESTALIGNMENTPARAMS_H

#include <nanobind/nanobind.h>

#include <GraphMol/MolAlign/AlignMolecules.h>
#include <Numerics/Vector.h>

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace RDKit {

inline MatchVectType nbTranslateAtomMap(nanobind::object obj) {
  MatchVectType result;
  if (obj.is_none()) return result;
  nanobind::sequence seq = nanobind::cast<nanobind::sequence>(obj);
  size_t n = nanobind::len(seq);
  for (size_t i = 0; i < n; ++i) {
    nanobind::sequence pair = nanobind::cast<nanobind::sequence>(seq[i]);
    if (nanobind::len(pair) != 2) {
      throw nanobind::value_error("Incorrect format for an atomMap");
    }
    result.push_back(
        {nanobind::cast<int>(pair[0]), nanobind::cast<int>(pair[1])});
  }
  return result;
}

inline std::vector<MatchVectType> nbTranslateAtomMapSeq(nanobind::object obj) {
  std::vector<MatchVectType> result;
  if (obj.is_none()) return result;
  nanobind::sequence seq = nanobind::cast<nanobind::sequence>(obj);
  size_t n = nanobind::len(seq);
  for (size_t i = 0; i < n; ++i) {
    result.push_back(
        nbTranslateAtomMap(nanobind::cast<nanobind::object>(seq[i])));
  }
  return result;
}

inline std::vector<double> nbTranslateDoubleVec(nanobind::object obj) {
  std::vector<double> result;
  if (obj.is_none()) return result;
  nanobind::sequence seq = nanobind::cast<nanobind::sequence>(obj);
  size_t n = nanobind::len(seq);
  for (size_t i = 0; i < n; ++i) {
    result.push_back(nanobind::cast<double>(seq[i]));
  }
  return result;
}

inline std::vector<unsigned int> nbTranslateUIntVec(nanobind::object obj) {
  std::vector<unsigned int> result;
  if (obj.is_none()) return result;
  nanobind::sequence seq = nanobind::cast<nanobind::sequence>(obj);
  size_t n = nanobind::len(seq);
  for (size_t i = 0; i < n; ++i) {
    result.push_back(nanobind::cast<unsigned int>(seq[i]));
  }
  return result;
}

inline std::unique_ptr<RDNumeric::DoubleVector> makeDoubleVector(
    nanobind::object obj) {
  if (obj.is_none()) return nullptr;
  nanobind::sequence seq = nanobind::cast<nanobind::sequence>(obj);
  size_t n = nanobind::len(seq);
  if (n == 0) return nullptr;
  auto dv = std::make_unique<RDNumeric::DoubleVector>(n);
  for (size_t i = 0; i < n; ++i) {
    dv->setVal(i, nanobind::cast<double>(seq[i]));
  }
  return dv;
}

//! Python's BestAlignmentParams, which holds its weights itself.
struct NbBestAlignmentParams {
  int maxMatches = 1000000;
  bool symmetrizeConjugatedTerminalGroups = true;
  bool ignoreHs = true;
  int numThreads = 1;
  std::vector<MatchVectType> map;
  std::vector<double> weights;

  std::pair<MolAlign::BestAlignmentParams,
            std::unique_ptr<RDNumeric::DoubleVector>>
  toNative() const {
    MolAlign::BestAlignmentParams params;
    params.maxMatches = maxMatches;
    params.symmetrizeConjugatedTerminalGroups =
        symmetrizeConjugatedTerminalGroups;
    params.ignoreHs = ignoreHs;
    params.numThreads = numThreads;
    params.map = map;
    std::unique_ptr<RDNumeric::DoubleVector> weightsVec;
    if (!weights.empty()) {
      weightsVec = std::make_unique<RDNumeric::DoubleVector>(weights.size());
      for (unsigned int i = 0; i < weights.size(); ++i) {
        weightsVec->setVal(i, weights[i]);
      }
      params.weights = weightsVec.get();
    }
    return {params, std::move(weightsVec)};
  }
};

}  // namespace RDKit
#endif
