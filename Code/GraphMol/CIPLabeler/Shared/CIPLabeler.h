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
//! \file CIPLabeler/Shared/CIPLabeler.h
//! The body of CIPLabeler::assignCIPLabels, as a template over the molecule
//! type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_CIPLABELER_H
#define RD_SHARED_CIPLABELER_CIPLABELER_H

#include <algorithm>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/CIPLabeler/Descriptor.h>
#include <RDGeneral/ControlCHandler.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/types.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <boost/unordered_map.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include "CIPMol.h"
#include "configs/AtropisomerBond.h"
#include "configs/Sp2Bond.h"
#include "configs/Tetrahedral.h"
#include "rules/Rule1a.h"
#include "rules/Rule1b.h"
#include "rules/Rule2.h"
#include "rules/Rule3.h"
#include "rules/Rule4a.h"
#include "rules/Rule4b.h"
#include "rules/Rule4c.h"
#include "rules/Rule5New.h"
#include "rules/Rule6.h"
#include "rules/Rules.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
template <class Mol>
struct ConfigEntry {
  std::unique_ptr<Configuration<Mol>> config;
  bool selected = false;
};

template <class Mol>
using ConfigList = std::vector<ConfigEntry<Mol>>;

// constitutional rules
template <class Mol>
const Rules<Mol> &constitutionalRules() {
  static const Rules<Mol> rules(
      {new Rule1a<Mol>, new Rule1b<Mol>, new Rule2<Mol>});
  return rules;
}

// all rules (require aux calc)
template <class Mol>
const Rules<Mol> &allRules() {
  static const Rules<Mol> rules(
      {new Rule1a<Mol>, new Rule1b<Mol>, new Rule2<Mol>, new Rule3<Mol>,
       new Rule4a<Mol>, new Rule4b<Mol>, new Rule4c<Mol>, new Rule5New<Mol>,
       new Rule6<Mol>});
  return rules;
}

inline bool isSelected(const boost::dynamic_bitset<> &selection,
                       unsigned int index) {
  return !selection.empty() && selection.test(index);
}

template <class Mol>
ConfigList<Mol> findConfigs(CIPMol<Mol> &mol,
                            const boost::dynamic_bitset<> &atoms,
                            const boost::dynamic_bitset<> &bonds) {
  ConfigList<Mol> configs;

  // All configurations are required here, including unselected ones: they may
  // provide auxiliary descriptors needed to label a selected configuration.
  for (unsigned int index = 0; index < mol.getNumAtoms(); ++index) {
    auto atom = mol.getAtom(index);
    auto chiraltag = mol.atom(atom).getChiralTag();
    if (chiraltag == Atom::CHI_TETRAHEDRAL_CW ||
        chiraltag == Atom::CHI_TETRAHEDRAL_CCW) {
      auto cfg = std::make_unique<Tetrahedral<Mol>>(mol, atom);
      if (cfg->getCarriers().size() == 4) {
        configs.push_back({std::move(cfg), isSelected(atoms, index)});
      }
    }
  }

  for (unsigned int index = 0; index < mol.getNumBonds(); ++index) {
    auto bond = mol.getBond(index);
    auto bond_cfg = mol.bond(bond).getStereo();
    switch (bond_cfg) {
      case Bond::STEREOE:
        bond_cfg = Bond::STEREOTRANS;
        break;
      case Bond::STEREOZ:
        bond_cfg = Bond::STEREOCIS;
        break;
      default:
        break;
    }
    switch (bond_cfg) {
      case Bond::STEREOTRANS:
      case Bond::STEREOCIS: {
        if (mol.bond(bond).getBondType() != Bond::DOUBLE) {
          break;
        }
        auto cfg = std::make_unique<Sp2Bond<Mol>>(
            mol, bond, mol.bond(bond).getBeginAtom().descriptor(),
            mol.bond(bond).getEndAtom().descriptor(), bond_cfg);
        if (cfg->getCarriers().size() == 2) {
          configs.push_back({std::move(cfg), isSelected(bonds, index)});
        }
      } break;
      case Bond::STEREOATROPCCW:
      case Bond::STEREOATROPCW: {
        if (mol.bond(bond).getBondType() != Bond::SINGLE) {
          break;
        }
        auto cfg = std::make_unique<AtropisomerBond<Mol>>(
            mol, bond, mol.bond(bond).getBeginAtom().descriptor(),
            mol.bond(bond).getEndAtom().descriptor(), bond_cfg);
        if (cfg->getCarriers().size() == 2) {
          configs.push_back({std::move(cfg), isSelected(bonds, index)});
        }
      } break;
      default:
        break;
    }
  }

  return configs;
}

template <class Mol>
bool labelAux(ConfigList<Mol> &configs, const Rules<Mol> &rules,
              ConfigEntry<Mol> &center) {
  using Node_Cfg_Pair = std::pair<Node<Mol> *, Configuration<Mol> *>;
  std::vector<Node_Cfg_Pair> aux;

  auto &digraph = center.config->getDigraph();
  for (const auto &entry : configs) {
    if (entry.config.get() == center.config.get()) {
      continue;
    }
    const auto &config = entry.config;
    // FIXME: specific to each descriptor
    const auto &foci = config->getFoci();

    // Skip if none of the foci atoms were reached during expansion
    if (std::ranges::none_of(foci,
                             [&](auto f) { return digraph.seenAtom(f); })) {
      continue;
    }
    for (const auto &node : digraph.getNodes(foci[0])) {
      if (node->isDuplicate()) {
        continue;
      }
      auto low = node;
      if (foci.size() == 2) {
        for (const auto &edge : node->getEdges(foci[1])) {
          const auto &other_node = edge->getOther(node);
          if (other_node->getDistance() < node->getDistance()) {
            low = other_node;
          }
        }
      }
      if (!low->isDuplicate()) {
        aux.emplace_back(low, config.get());
      }
    }
  }

  auto farthest = [](const Node_Cfg_Pair &a, const Node_Cfg_Pair &b) {
    return a.first->getDistance() > b.first->getDistance();
  };

  // this sorting is stable in the original code, so use
  // stable sorting here too, despite it doesn't seem to be relevant
  std::stable_sort(aux.begin(), aux.end(), farthest);

  // Using a boost::unordered_map because it is more performant
  // than the STL version.
  boost::unordered_map<Node<Mol> *, Descriptor> queue;
  int prev = std::numeric_limits<int>::max();
  for (const auto &e : aux) {
    const auto &node = e.first;

    if (node->getDistance() < prev) {
      for (const auto &e2 : queue) {
        e2.first->setAux(e2.second);
      }
      queue.clear();
      prev = node->getDistance();
    }
    const auto &config = e.second;
    auto label = config->label(node, digraph, rules);
    // Also match the original code: a later configuration at this distance
    // "wins" if multiple configurations map to the same digraph node.
    queue[node] = label;
  }

  for (const auto &e : queue) {
    e.first->setAux(e.second);
  }

  return true;
}

class ScopedIterationBudget {
 public:
  explicit ScopedIterationBudget(unsigned int maxRecursiveIterations)
      : d_previous{iterationBudget} {
    iterationBudget.reset(maxRecursiveIterations);
  }

  ~ScopedIterationBudget() { iterationBudget = d_previous; }

 private:
  IterationBudget d_previous;
};

class ScopedPreliminaryBudget {
 public:
  ScopedPreliminaryBudget() { iterationBudget.beginPreliminaryPass(); }
  ~ScopedPreliminaryBudget() { iterationBudget.endPreliminaryPass(); }
};

template <class Mol>
void label(ConfigList<Mol> &configs, unsigned int maxRecursiveIterations) {
  const ScopedIterationBudget callBudget(maxRecursiveIterations);

  // First, if the specified number of iterations allows it, run all centers
  // through a fast pass with the constitutional rules allow easy stuff to be
  // resolved.
  for (auto &entry : configs) {
    if (!entry.selected) {
      continue;
    }
    auto &conf = entry.config;

    try {
      const ScopedPreliminaryBudget preliminaryBudget;
      auto desc = conf->label(constitutionalRules<Mol>());
      if (desc != Descriptor::UNKNOWN) {
        conf->setPrimaryLabel(desc);
      }
    } catch (const MaxIterationsExceeded &) {
    }
  }

  // try again on everything that hasn't been resolved yet
  for (auto &entry : configs) {
    if (!entry.selected) {
      continue;
    }
    auto &conf = entry.config;
    if (conf->hasPrimaryLabel()) {
      // already resolved!
      continue;
    }

    auto desc = conf->label(constitutionalRules<Mol>());
    if (desc != Descriptor::UNKNOWN) {
      conf->setPrimaryLabel(desc);
    } else {
      if (labelAux(configs, allRules<Mol>(), entry)) {
        desc = conf->label(allRules<Mol>());

        if (desc != Descriptor::UNKNOWN) {
          conf->setPrimaryLabel(desc);
        }
      }
    }
  }
}

template <class Mol>
void clearAtomCIPProperties(CIPMol<Mol> &mol, AtomRef<Mol> atom) {
  mol.atom(atom).clearProp(common_properties::_CIPCode);
  mol.atom(atom).clearProp(common_properties::_CIPNeighborOrder);
}

template <class Mol>
void clearBondCIPProperties(CIPMol<Mol> &mol, BondRef<Mol> bond) {
  mol.bond(bond).clearProp(common_properties::_CIPCode);
  mol.bond(bond).clearProp(common_properties::_CIPNeighborOrder);
}

template <class Mol>
void clearSelectedCIPProperties(CIPMol<Mol> &mol,
                                const boost::dynamic_bitset<> &atoms,
                                const boost::dynamic_bitset<> &bonds,
                                bool fullSelection) {
  mol.clearMolProp(common_properties::_CIPComputed);
  if (fullSelection) {
    for (auto atom : mol.atoms()) {
      clearAtomCIPProperties(mol, atom);
    }
    for (unsigned int index = 0; index < mol.getNumBonds(); ++index) {
      clearBondCIPProperties(mol, mol.getBond(index));
    }
    return;
  }

  for (auto index = atoms.find_first(); index != boost::dynamic_bitset<>::npos;
       index = atoms.find_next(index)) {
    clearAtomCIPProperties(mol, mol.getAtom(index));
  }
  for (auto index = bonds.find_first(); index != boost::dynamic_bitset<>::npos;
       index = bonds.find_next(index)) {
    clearBondCIPProperties(mol, mol.getBond(index));
  }
}

//! The body of CIPLabeler::assignCIPLabels for the selected atoms and bonds.
template <class Mol>
void assignCIPLabels(Mol &mol, const boost::dynamic_bitset<> &atoms,
                     const boost::dynamic_bitset<> &bonds,
                     unsigned int maxRecursiveIterations) {
  CIPMol<Mol> cipmol{mol};
  PRECONDITION(atoms.size() == cipmol.getNumAtoms(),
               "Atoms bitset size does not match number of atoms")
  PRECONDITION(bonds.size() == cipmol.getNumBonds(),
               "Bonds bitset size does not match number of bonds")

  ControlCHandler hdlr;
  const bool fullSelection = atoms.all() && bonds.all();
  clearSelectedCIPProperties(cipmol, atoms, bonds, fullSelection);

  auto configs = findConfigs(cipmol, atoms, bonds);

  try {
    label(configs, maxRecursiveIterations);
  } catch (const ControlCCaught &) {
  }
  if (hdlr.getGotSignal()) {
    BOOST_LOG(rdWarningLog)
        << "Interrupted, cancelling CIP label calculation" << std::endl;
    return;
  }

  if (fullSelection) {
    constexpr bool computed = true;
    cipmol.setMolProp(common_properties::_CIPComputed, true, computed);
  }
}

//! The body of CIPLabeler::assignCIPLabels for every atom and bond.
template <class Mol>
void assignCIPLabels(Mol &mol, unsigned int maxRecursiveIterations) {
  const MolHandle molecule(mol);
  boost::dynamic_bitset<> atoms(molecule.getNumAtoms());
  boost::dynamic_bitset<> bonds(molecule.getNumBonds());
  atoms.set();
  bonds.set();
  assignCIPLabels(mol, atoms, bonds, maxRecursiveIterations);
}
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
