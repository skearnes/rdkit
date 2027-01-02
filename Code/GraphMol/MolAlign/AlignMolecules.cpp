//
//  Copyright (C) 2001-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "AlignMolecules.h"
#include <Geometry/Transform3D.h>
#include <Numerics/Vector.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/RDMolConformer.h>
#include <GraphMol/RDMolQueries.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <Numerics/Alignment/AlignPoints.h>
#include <GraphMol/MolTransforms/MolTransforms.h>
#include <RDGeneral/RDThreads.h>
#include <algorithm>
#include <boost/format.hpp>
#include <memory>
#include <type_traits>

namespace RDKit {
namespace MolAlign {
using Shared::BondHandle;
using Shared::MolHandle;

namespace {
//! Gives a bond a query for single and double bonds.
void setSingleOrDoubleQuery(BondHandle<RWMol> bond) {
  QueryBond qb;
  qb.setQuery(makeSingleOrDoubleBondQuery());
  bond.mol().replaceBond(bond->getIdx(), &qb);
}
void setSingleOrDoubleQuery(BondHandle<RDMol> bond) {
  const std::unique_ptr<Bond::QUERYBOND_QUERY> query(
      makeSingleOrDoubleBondQuery());
  bond.mol().setBondQuery(bond->getIdx(), detail::convertQuery(*query));
}

template <class Mol>
void symmetrizeTerminalAtomsImpl(Mol &molecule) {
  static const auto qry = [] {
    // clang-format off
    const std::string qsmarts =
        "[{atomPattern};$([{atomPattern}]-[*]=[{atomPattern}]),$([{atomPattern}]=[*]-[{atomPattern}])]~[*]";
    // clang-format on
    v2::SmilesParse::SmartsParserParams ps;
    ps.replacements = {{"{atomPattern}", "O,N;D1"}};
    if constexpr (std::is_same_v<Mol, RDMol>) {
      return v2::SmilesParse::RDMolFromSmarts(qsmarts, ps);
    } else {
      return v2::SmilesParse::MolFromSmarts(qsmarts, ps);
    }
  }();
  CHECK_INVARIANT(qry, "bad query pattern");

  auto matches = SubstructMatch(molecule, *qry);
  if (matches.empty()) {
    return;
  }

  const MolHandle mol(molecule);
  for (const auto &match : matches) {
    mol.getAtomWithIdx(match[0].second)->setFormalCharge(0);
    auto obond = mol.getBondBetweenAtoms(match[0].second, match[1].second);
    CHECK_INVARIANT(obond, "could not find expected bond");
    setSingleOrDoubleQuery(obond);
  }
}
}  // namespace

namespace details {
void symmetrizeTerminalAtoms(RWMol &mol) { symmetrizeTerminalAtomsImpl(mol); }
}  // namespace details

namespace {
//! \name The positions of a conformer. An RDMol's are copied.
//! @{
const RDGeom::POINT3D_VECT &positionsOf(const Conformer &conf) {
  return conf.getPositions();
}
RDGeom::POINT3D_VECT positionsOf(const RDMolConformer<const RDMol> &conf) {
  return conf.copyPositions();
}
const RDGeom::POINT3D_VECT &positionsOf(const ROMol &mol, int confId) {
  return positionsOf(mol.getConformer(confId));
}
RDGeom::POINT3D_VECT positionsOf(const RDMol &mol, int confId) {
  return positionsOf(RDMolConformer(mol, confId));
}
//! @}

//! The positions of each conformer. Conformers can share an ID, so the order
//! tells them apart.
template <class Mol>
std::vector<RDGeom::POINT3D_VECT> allPositionsOf(const Mol &molecule) {
  const MolHandle mol(molecule);
  std::vector<RDGeom::POINT3D_VECT> res;
  res.reserve(mol.getNumConformers());
  for (auto conf = mol.beginConformers(); conf != mol.endConformers(); ++conf) {
    res.push_back(positionsOf(**conf));
  }
  return res;
}

const RDGeom::Point3D *atomPos(const RDGeom::POINT3D_VECT &positions,
                               unsigned int atomIdx) {
  URANGE_CHECK(atomIdx, positions.size());
  return &positions[atomIdx];
}

double alignConfsOnAtomMap(const RDGeom::POINT3D_VECT &prbPos,
                           const RDGeom::POINT3D_VECT &refPos,
                           const MatchVectType &atomMap,
                           RDGeom::Transform3D &trans,
                           const RDNumeric::DoubleVector *weights, bool reflect,
                           unsigned int maxIterations) {
  RDGeom::Point3DConstPtrVect refPoints, prbPoints;
  for (const auto &mi : atomMap) {
    prbPoints.push_back(atomPos(prbPos, mi.first));
    refPoints.push_back(atomPos(refPos, mi.second));
  }
  double ssr = RDNumeric::Alignments::AlignPoints(
      refPoints, prbPoints, trans, weights, reflect, maxIterations);
  return ssr / static_cast<double>(prbPoints.size());
}

template <class Mol>
void getAllMatchesPrbRef(const Mol &prbMol, const Mol &refMol,
                         std::vector<MatchVectType> &matches, int maxMatches,
                         bool symmetrizeConjugatedTerminalGroups,
                         bool ignoreHs = false) {
  bool uniquify = false;
  bool recursionPossible = true;
  bool useChirality = false;
  bool useQueryQueryMatches = false;

  using EditableMol = decltype(MolHandle(prbMol).editableCopy());
  std::unique_ptr<EditableMol> prbMolSymm;
  if (symmetrizeConjugatedTerminalGroups) {
    prbMolSymm.reset(new EditableMol(prbMol));
    symmetrizeTerminalAtomsImpl(*prbMolSymm);
  }
  const Mol &prbMolForMatch = prbMolSymm ? *prbMolSymm : prbMol;
  SubstructMatch(refMol, prbMolForMatch, matches, uniquify, recursionPossible,
                 useChirality, useQueryQueryMatches, maxMatches);

  if (matches.empty()) {
    throw MolAlignException(
        "No sub-structure match found between the reference and probe mol");
  }
  if (matches.size() > 1e6) {
    std::string name;
    MolHandle(prbMol).getPropIfPresent(common_properties::_Name, name);
    BOOST_LOG(rdWarningLog)
        << "Warning in " << __FUNCTION__ << ": " << matches.size()
        << " matches detected for molecule " << name << ", this may "
        << "lead to a performance slowdown." << std::endl;
  }
  if (ignoreHs) {
    // filter Hs out of the matches
    for (auto &match : matches) {
      std::erase_if(match, [&prbMolForMatch](const auto &mi) {
        return MolHandle(prbMolForMatch)
                   .getAtomWithIdx(mi.first)
                   ->getAtomicNum() == 1;
      });
    }
  }
}

double calcMSDInternal(const RDGeom::POINT3D_VECT &prbPos,
                       const RDGeom::POINT3D_VECT &refPos,
                       const MatchVectType &atomMap,
                       const RDNumeric::DoubleVector *weights) {
  unsigned int npt = atomMap.size();
  std::unique_ptr<RDNumeric::DoubleVector> unitWeights;
  if (!weights) {
    unitWeights.reset(new RDNumeric::DoubleVector(npt, 1.0));
    weights = unitWeights.get();
  } else {
    PRECONDITION(npt == weights->size(), "Mismatch in number of weights");
  }
  RDGeom::Point3DConstPtrVect refPoints, prbPoints;
  for (const auto &mi : atomMap) {
    prbPoints.push_back(atomPos(prbPos, mi.first));
    refPoints.push_back(atomPos(refPos, mi.second));
  }
  double ssr = 0.;
  const RDGeom::Point3D *rpt;
  const RDGeom::Point3D *ppt;
  for (unsigned int i = 0; i < npt; ++i) {
    rpt = refPoints[i];
    ppt = prbPoints[i];
    ssr += (*weights)[i] * (*ppt - *rpt).lengthSq();
  }
  return ssr / static_cast<double>(npt);
}

double getBestRMSInternal(const RDGeom::POINT3D_VECT &prbPos,
                          const RDGeom::POINT3D_VECT &refPos,
                          const std::vector<MatchVectType> &matches,
                          RDGeom::Transform3D *trans, MatchVectType *bestMatch,
                          const RDNumeric::DoubleVector *weights, bool reflect,
                          unsigned int maxIters, unsigned int numThreads) {
  PRECONDITION(!matches.empty(), "matches must not be empty");
#ifndef RDK_BUILD_THREADSAFE_SSS
  numThreads = 1;
#endif
  double msdBest = std::numeric_limits<double>::max();
  const MatchVectType *bestMatchPtr = &matches[0];

  if (numThreads == 1) {
    for (const auto &matche : matches) {
      RDGeom::Transform3D tmpTrans;
      double msd = trans ? alignConfsOnAtomMap(prbPos, refPos, matche, tmpTrans,
                                               weights, reflect, maxIters)
                         : calcMSDInternal(prbPos, refPos, matche, weights);
      if (msd < msdBest) {
        msdBest = msd;
        bestMatchPtr = &matche;
        if (trans) {
          trans->assign(tmpTrans);
        }
      }
    }
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  else {
    std::vector<std::thread> tg;
    std::vector<
        std::vector<std::tuple<double, unsigned int, RDGeom::Transform3D>>>
        rmsds(numThreads);
    for (auto ti = 0u; ti < numThreads; ++ti) {
      auto func = [&](unsigned int tidx) {
        for (auto midx = tidx; midx < matches.size(); midx += numThreads) {
          auto matche = matches[midx];
          RDGeom::Transform3D tmpTrans;
          auto msd = trans
                         ? alignConfsOnAtomMap(prbPos, refPos, matche, tmpTrans,
                                               weights, reflect, maxIters)
                         : calcMSDInternal(prbPos, refPos, matche, weights);
          rmsds[tidx].emplace_back(msd, midx, tmpTrans);
        }
      };
      tg.emplace_back(std::thread(func, ti));
    }
    for (auto &thread : tg) {
      if (thread.joinable()) {
        thread.join();
      }
    }
    for (const auto &rv : rmsds) {
      for (const auto &res : rv) {
        const auto &[msd, midx, tf] = res;
        if (msd < msdBest) {
          msdBest = msd;
          bestMatchPtr = &matches[midx];
          if (trans) {
            trans->assign(tf);
          }
        }
      }
    }
  }
#endif
  if (bestMatch) {
    *bestMatch = *bestMatchPtr;
  }

  return sqrt(msdBest);
}

template <class Mol>
double getAlignmentTransformImpl(const Mol &prbMol, const Mol &refMol,
                                 RDGeom::Transform3D &trans, int prbCid,
                                 int refCid, const MatchVectType *atomMap,
                                 const RDNumeric::DoubleVector *weights,
                                 bool reflect, unsigned int maxIterations) {
  const RDGeom::POINT3D_VECT &prbPos = positionsOf(prbMol, prbCid);
  const RDGeom::POINT3D_VECT &refPos = positionsOf(refMol, refCid);
  MatchVectType match;
  if (!atomMap) {
    // we have to figure out the mapping between the two molecule
    const bool recursionPossible = true;
    const bool useChirality = false;
    const bool useQueryQueryMatches = true;
    if (SubstructMatch(refMol, prbMol, match, recursionPossible, useChirality,
                       useQueryQueryMatches)) {
      atomMap = &match;
    } else {
      throw MolAlignException(
          "No sub-structure match found between the probe and query mol");
    }
  }
  double msd = alignConfsOnAtomMap(prbPos, refPos, *atomMap, trans, weights,
                                   reflect, maxIterations);
  return sqrt(msd);
}

template <class Mol>
double alignMolImpl(Mol &prbMol, const Mol &refMol, int prbCid, int refCid,
                    const MatchVectType *atomMap,
                    const RDNumeric::DoubleVector *weights, bool reflect,
                    unsigned int maxIterations) {
  RDGeom::Transform3D trans;
  double res = getAlignmentTransformImpl(std::as_const(prbMol), refMol, trans,
                                         prbCid, refCid, atomMap, weights,
                                         reflect, maxIterations);
  // now transform the relevant conformation on prbMol
  const auto conf = MolHandle(prbMol).editableConformer(prbCid);
  MolTransforms::transformConformer(*conf, trans);
  return res;
}

template <class Mol>
double getBestAlignmentTransformImpl(const Mol &prbMol, const Mol &refMol,
                                     RDGeom::Transform3D &bestTrans,
                                     MatchVectType &bestMatch,
                                     const BestAlignmentParams &params,
                                     int prbCid, int refCid, bool reflect,
                                     unsigned int maxIters) {
  std::vector<MatchVectType> allMatches;
  if (params.map.empty()) {
    getAllMatchesPrbRef(prbMol, refMol, allMatches, params.maxMatches,
                        params.symmetrizeConjugatedTerminalGroups,
                        params.ignoreHs);
  }
  const auto &matches = params.map.empty() ? allMatches : params.map;
  auto bestRMS = getBestRMSInternal(
      positionsOf(prbMol, prbCid), positionsOf(refMol, refCid), matches,
      &bestTrans, &bestMatch, params.weights, reflect, maxIters,
      getNumThreadsToUse(params.numThreads));
  return bestRMS;
}

template <class Mol>
double getBestRMSImpl(Mol &prbMol, const Mol &refMol,
                      const BestAlignmentParams &params, int prbCid,
                      int refCid) {
  std::vector<MatchVectType> allMatches;
  if (params.map.empty()) {
    getAllMatchesPrbRef(
        std::as_const(prbMol), refMol, allMatches, params.maxMatches,
        params.symmetrizeConjugatedTerminalGroups, params.ignoreHs);
  }
  const auto &matches = params.map.empty() ? allMatches : params.map;

  // TODO: check mismatch between weights size and match size.
  if (!params.map.empty() && params.weights) {
    auto nAtms = params.map[0].size();
    if (params.weights->size() != nAtms) {
      throw ValueErrorException(
          (boost::format(
               "Mismatch between number of weights (%d) and number of atoms in the alignment map (%d).") %
           params.weights->size() % nAtms)
              .str());
    }
  }

  RDGeom::Transform3D trans;
  bool reflect = false;
  unsigned int maxIters = 50;
  auto bestRMS = getBestRMSInternal(
      positionsOf(std::as_const(prbMol), prbCid), positionsOf(refMol, refCid),
      matches, &trans, nullptr, params.weights, reflect, maxIters,
      getNumThreadsToUse(params.numThreads));

  // Perform a final alignment to the best alignment...
  MolTransforms::transformConformer(
      *MolHandle(prbMol).editableConformer(prbCid), trans);
  return bestRMS;
}

template <class Mol>
std::vector<double> getAllConformerBestRMSImpl(
    const Mol &mol, const BestAlignmentParams &params) {
  auto numThreads = getNumThreadsToUse(params.numThreads);
  std::vector<MatchVectType> allMatches;
  if (params.map.empty()) {
    getAllMatchesPrbRef(mol, mol, allMatches, params.maxMatches,
                        params.symmetrizeConjugatedTerminalGroups,
                        params.ignoreHs);
  }
  const auto &matches = params.map.empty() ? allMatches : params.map;

  std::vector<double> res;
  RDGeom::Transform3D trans;
  bool reflect = false;
  unsigned int maxIters = 50;
  const auto positions = allPositionsOf(mol);
  if (numThreads == 1) {
    for (auto ci = 0u; ci < mol.getNumConformers(); ++ci) {
      for (auto cj = 0u; cj < ci; ++cj) {
        res.push_back(getBestRMSInternal(positions[ci], positions[cj], matches,
                                         &trans, nullptr, params.weights,
                                         reflect, maxIters, 1));
      }
    }
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  else {
    std::vector<std::pair<unsigned int, unsigned int>> pairs;
    for (auto ci = 0u; ci < mol.getNumConformers(); ++ci) {
      for (auto cj = 0u; cj < ci; ++cj) {
        pairs.emplace_back(ci, cj);
      }
    }
    std::vector<std::vector<std::pair<unsigned int, double>>> rmsds(numThreads);
    auto func = [&](unsigned int tidx) {
      RDGeom::Transform3D trans;
      bool reflect = false;
      unsigned int maxIters = 50;
      for (auto i = tidx; i < pairs.size(); i += numThreads) {
        auto rms = getBestRMSInternal(
            positions[pairs[i].first], positions[pairs[i].second], matches,
            &trans, nullptr, params.weights, reflect, maxIters, 1);
        rmsds[tidx].emplace_back(i, rms);
      }
    };
    std::vector<std::thread> tg;
    for (auto ti = 0u; ti < numThreads; ++ti) {
      tg.emplace_back(std::thread(func, ti));
    }
    for (auto &thread : tg) {
      if (thread.joinable()) {
        thread.join();
      }
    }
    res.resize(pairs.size());
    for (const auto &tres : rmsds) {
      for (const auto &v : tres) {
        res[v.first] = v.second;
      }
    }
  }
#endif
  return res;
}

template <class Mol>
double CalcRMSImpl(const Mol &prbMol, const Mol &refMol, int prbCid, int refCid,
                   const std::vector<MatchVectType> &map, int maxMatches,
                   bool symmetrizeConjugatedTerminalGroups,
                   const RDNumeric::DoubleVector *weights) {
  std::vector<MatchVectType> allMatches;
  if (map.empty()) {
    getAllMatchesPrbRef(prbMol, refMol, allMatches, maxMatches,
                        symmetrizeConjugatedTerminalGroups);
  }
  const auto &matches = map.empty() ? allMatches : map;
  bool reflect = false;
  unsigned int maxIters = 50;
  unsigned int numThreads = 1;
  return getBestRMSInternal(positionsOf(prbMol, prbCid),
                            positionsOf(refMol, refCid), matches, nullptr,
                            nullptr, weights, reflect, maxIters, numThreads);
}

void _fillAtomPositions(RDGeom::Point3DConstPtrVect &pts,
                        const RDGeom::POINT3D_VECT &positions,
                        const std::vector<unsigned int> *atomIds = nullptr) {
  unsigned int na = positions.size();
  pts.clear();
  if (atomIds == nullptr) {
    unsigned int ai;
    pts.reserve(na);
    for (ai = 0; ai < na; ++ai) {
      pts.push_back(atomPos(positions, ai));
    }
  } else {
    pts.reserve(atomIds->size());
    std::vector<unsigned int>::const_iterator cai;
    for (cai = atomIds->begin(); cai != atomIds->end(); cai++) {
      pts.push_back(atomPos(positions, *cai));
    }
  }
}

template <class Mol>
void alignMolConformersImpl(MolHandle<Mol> mol,
                            const std::vector<unsigned int> *atomIds,
                            const std::vector<unsigned int> *confIds,
                            const RDNumeric::DoubleVector *weights,
                            bool reflect, unsigned int maxIters,
                            std::vector<double> *RMSlist) {
  if (mol.getNumConformers() == 0) {
    // nothing to be done ;
    return;
  }

  RDGeom::Point3DConstPtrVect refPoints, prbPoints;
  int cid = -1;
  if ((confIds != nullptr) && (confIds->size() > 0)) {
    cid = confIds->front();
  }
  const RDGeom::POINT3D_VECT &refPos =
      positionsOf(std::as_const(mol.mol()), cid);
  _fillAtomPositions(refPoints, refPos, atomIds);

  // now loop through the remaining conformations and transform them
  RDGeom::Transform3D trans;
  double ssd;
  if (confIds == nullptr) {
    unsigned int i = 0;
    for (auto cnfi = mol.beginConformers(); cnfi != mol.endConformers();
         ++cnfi) {
      i += 1;
      if (i == 1) {
        continue;
      }
      const RDGeom::POINT3D_VECT &prbPos = positionsOf(*(*cnfi));
      _fillAtomPositions(prbPoints, prbPos, atomIds);
      ssd = RDNumeric::Alignments::AlignPoints(refPoints, prbPoints, trans,
                                               weights, reflect, maxIters);
      if (RMSlist) {
        ssd /= (prbPoints.size());
        RMSlist->push_back(sqrt(ssd));
      }
      MolTransforms::transformConformer(*(*cnfi), trans);
    }
  } else {
    std::vector<unsigned int>::const_iterator cai;
    unsigned int i = 0;
    for (cai = confIds->begin(); cai != confIds->end(); cai++) {
      i += 1;
      if (i == 1) {
        continue;
      }
      const auto conf = mol.editableConformer(*cai);
      const RDGeom::POINT3D_VECT &prbPos = positionsOf(*conf);
      _fillAtomPositions(prbPoints, prbPos, atomIds);
      ssd = RDNumeric::Alignments::AlignPoints(refPoints, prbPoints, trans,
                                               weights, reflect, maxIters);
      if (RMSlist) {
        ssd /= (prbPoints.size());
        RMSlist->push_back(sqrt(ssd));
      }
      MolTransforms::transformConformer(*conf, trans);
    }
  }
}

template <class Mol>
std::vector<double> getAllConformerBestRMSToRefImpl(
    const Mol &prbMol, const Mol &refMol, const BestAlignmentParams &params) {
  auto numThreads = getNumThreadsToUse(params.numThreads);
  std::vector<MatchVectType> allMatches;
  if (params.map.empty()) {
    getAllMatchesPrbRef(prbMol, refMol, allMatches, params.maxMatches,
                        params.symmetrizeConjugatedTerminalGroups,
                        params.ignoreHs);
  }
  const auto &matches = params.map.empty() ? allMatches : params.map;

  const auto refPositions = allPositionsOf(refMol);
  const auto prbPositions = allPositionsOf(prbMol);

  std::vector<double> res;
  if (numThreads == 1) {
    for (std::size_t ci = 0; ci < refMol.getNumConformers(); ++ci) {
      for (std::size_t cj = 0; cj < prbMol.getNumConformers(); ++cj) {
        RDGeom::Transform3D trans;
        bool reflect = false;
        unsigned int maxIters = 50;
        MatchVectType *bestMatch = nullptr;
        res.push_back(getBestRMSInternal(
            prbPositions[cj], refPositions[ci], matches, &trans, bestMatch,
            params.weights, reflect, maxIters, numThreads));
      }
    }
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  else {
    std::vector<std::pair<unsigned int, unsigned int>> pairs;
    for (std::size_t ci = 0; ci < refMol.getNumConformers(); ++ci) {
      for (std::size_t cj = 0; cj < prbMol.getNumConformers(); ++cj) {
        pairs.emplace_back(ci, cj);
      }
    }
    std::vector<std::vector<std::pair<unsigned int, double>>> rmsds(numThreads);
    auto func = [&](unsigned int tidx) {
      for (auto i = tidx; i < pairs.size(); i += numThreads) {
        RDGeom::Transform3D trans;
        bool reflect = false;
        unsigned int maxIters = 50;
        int nLocalThreads = 1;  // we don't want to spawn threads inside threads
        MatchVectType *bestMatch = nullptr;
        auto rms = getBestRMSInternal(prbPositions[pairs[i].second],
                                      refPositions[pairs[i].first], matches,
                                      &trans, bestMatch, params.weights,
                                      reflect, maxIters, nLocalThreads);
        rmsds[tidx].emplace_back(i, rms);
      }
    };
    std::vector<std::thread> tg;
    for (auto ti = 0u; ti < numThreads; ++ti) {
      tg.emplace_back(std::thread(func, ti));
    }
    for (auto &thread : tg) {
      if (thread.joinable()) {
        thread.join();
      }
    }
    res.resize(pairs.size());
    for (const auto &tres : rmsds) {
      for (const auto &[key, value] : tres) {
        res[key] = value;
      }
    }
  }
#endif
  return res;
}
}  // namespace

double getAlignmentTransform(const ROMol &prbMol, const ROMol &refMol,
                             RDGeom::Transform3D &trans, int prbCid, int refCid,
                             const MatchVectType *atomMap,
                             const RDNumeric::DoubleVector *weights,
                             bool reflect, unsigned int maxIterations) {
  return getAlignmentTransformImpl(prbMol, refMol, trans, prbCid, refCid,
                                   atomMap, weights, reflect, maxIterations);
}
double getAlignmentTransform(const RDMol &prbMol, const RDMol &refMol,
                             RDGeom::Transform3D &trans, int prbCid, int refCid,
                             const MatchVectType *atomMap,
                             const RDNumeric::DoubleVector *weights,
                             bool reflect, unsigned int maxIterations) {
  return getAlignmentTransformImpl(prbMol, refMol, trans, prbCid, refCid,
                                   atomMap, weights, reflect, maxIterations);
}

double alignMol(ROMol &prbMol, const ROMol &refMol, int prbCid, int refCid,
                const MatchVectType *atomMap,
                const RDNumeric::DoubleVector *weights, bool reflect,
                unsigned int maxIterations) {
  return alignMolImpl(prbMol, refMol, prbCid, refCid, atomMap, weights, reflect,
                      maxIterations);
}
double alignMol(RDMol &prbMol, const RDMol &refMol, int prbCid, int refCid,
                const MatchVectType *atomMap,
                const RDNumeric::DoubleVector *weights, bool reflect,
                unsigned int maxIterations) {
  return alignMolImpl(prbMol, refMol, prbCid, refCid, atomMap, weights, reflect,
                      maxIterations);
}

double getBestAlignmentTransform(const ROMol &prbMol, const ROMol &refMol,
                                 RDGeom::Transform3D &bestTrans,
                                 MatchVectType &bestMatch,
                                 const BestAlignmentParams &params, int prbCid,
                                 int refCid, bool reflect,
                                 unsigned int maxIters) {
  return getBestAlignmentTransformImpl(prbMol, refMol, bestTrans, bestMatch,
                                       params, prbCid, refCid, reflect,
                                       maxIters);
}
double getBestAlignmentTransform(const RDMol &prbMol, const RDMol &refMol,
                                 RDGeom::Transform3D &bestTrans,
                                 MatchVectType &bestMatch,
                                 const BestAlignmentParams &params, int prbCid,
                                 int refCid, bool reflect,
                                 unsigned int maxIters) {
  return getBestAlignmentTransformImpl(prbMol, refMol, bestTrans, bestMatch,
                                       params, prbCid, refCid, reflect,
                                       maxIters);
}

double getBestRMS(ROMol &prbMol, const ROMol &refMol,
                  const BestAlignmentParams &params, int prbCid, int refCid) {
  return getBestRMSImpl(prbMol, refMol, params, prbCid, refCid);
}
double getBestRMS(RDMol &prbMol, const RDMol &refMol,
                  const BestAlignmentParams &params, int prbCid, int refCid) {
  return getBestRMSImpl(prbMol, refMol, params, prbCid, refCid);
}

std::vector<double> getAllConformerBestRMS(const ROMol &mol,
                                           const BestAlignmentParams &params) {
  return getAllConformerBestRMSImpl(mol, params);
}
std::vector<double> getAllConformerBestRMS(const RDMol &mol,
                                           const BestAlignmentParams &params) {
  return getAllConformerBestRMSImpl(mol, params);
}

std::vector<double> getAllConformerBestRMSToRef(
    const ROMol &prbMol, const ROMol &refMol,
    const BestAlignmentParams &params) {
  return getAllConformerBestRMSToRefImpl(prbMol, refMol, params);
}
std::vector<double> getAllConformerBestRMSToRef(
    const RDMol &prbMol, const RDMol &refMol,
    const BestAlignmentParams &params) {
  return getAllConformerBestRMSToRefImpl(prbMol, refMol, params);
}

double CalcRMS(ROMol &prbMol, const ROMol &refMol, int prbCid, int refCid,
               const std::vector<MatchVectType> &map, int maxMatches,
               bool symmetrizeConjugatedTerminalGroups,
               const RDNumeric::DoubleVector *weights) {
  return CalcRMSImpl<ROMol>(prbMol, refMol, prbCid, refCid, map, maxMatches,
                            symmetrizeConjugatedTerminalGroups, weights);
}
double CalcRMS(const RDMol &prbMol, const RDMol &refMol, int prbCid, int refCid,
               const std::vector<MatchVectType> &map, int maxMatches,
               bool symmetrizeConjugatedTerminalGroups,
               const RDNumeric::DoubleVector *weights) {
  return CalcRMSImpl(prbMol, refMol, prbCid, refCid, map, maxMatches,
                     symmetrizeConjugatedTerminalGroups, weights);
}

double CalcRMS(ROMol &prbMol, const ROMol &refMol, int prbCid, int refCid,
               const std::vector<MatchVectType> &map, int maxMatches,
               const RDNumeric::DoubleVector *weights) {
  return CalcRMS(prbMol, refMol, prbCid, refCid, map, maxMatches, false,
                 weights);
}
double CalcRMS(const RDMol &prbMol, const RDMol &refMol, int prbCid, int refCid,
               const std::vector<MatchVectType> &map, int maxMatches,
               const RDNumeric::DoubleVector *weights) {
  return CalcRMS(prbMol, refMol, prbCid, refCid, map, maxMatches, false,
                 weights);
}

void alignMolConformers(ROMol &mol, const std::vector<unsigned int> *atomIds,
                        const std::vector<unsigned int> *confIds,
                        const RDNumeric::DoubleVector *weights, bool reflect,
                        unsigned int maxIters, std::vector<double> *RMSlist) {
  alignMolConformersImpl(MolHandle(mol), atomIds, confIds, weights, reflect,
                         maxIters, RMSlist);
}
void alignMolConformers(RDMol &mol, const std::vector<unsigned int> *atomIds,
                        const std::vector<unsigned int> *confIds,
                        const RDNumeric::DoubleVector *weights, bool reflect,
                        unsigned int maxIters, std::vector<double> *RMSlist) {
  alignMolConformersImpl(MolHandle(mol), atomIds, confIds, weights, reflect,
                         maxIters, RMSlist);
}
}  // namespace MolAlign
}  // namespace RDKit
