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
//! \file CIPLabeler/Shared/configs/Configuration.h
//! The base of CIPLabeler's stereo configurations, as a template over the
//! molecule type; see CIPMol.h.
#ifndef RD_SHARED_CIPLABELER_CONFIGURATION_H
#define RD_SHARED_CIPLABELER_CONFIGURATION_H

#include <stdexcept>
#include <utility>
#include <vector>

#include <GraphMol/CIPLabeler/Descriptor.h>

#include "../CIPMol.h"
#include "../Digraph.h"
#include "../rules/Rules.h"

namespace RDKit::Shared::CIPLabeling {
namespace {
template <class Mol>
class Configuration {
 public:
  template <typename T>
  static int parity4(const std::vector<T> &trg, const std::vector<T> &ref) {
    if (ref.size() != 4 || trg.size() != ref.size()) {
      throw std::runtime_error("Parity vectors must have size 4.");
    }

    if (ref[0] == trg[0]) {
      if (ref[1] == trg[1]) {
        // a,b,c,d -> a,b,c,d
        if (ref[2] == trg[2] && ref[3] == trg[3]) {
          return 2;
        }
        // a,b,c,d -> a,b,d,c
        if (ref[2] == trg[3] && ref[3] == trg[2]) {
          return 1;
        }
      } else if (ref[1] == trg[2]) {
        // a,b,c,d -> a,c,b,d
        if (ref[2] == trg[1] && ref[3] == trg[3]) {
          return 1;
        }
        // a,b,c,d -> a,c,d,b
        if (ref[2] == trg[3] && ref[3] == trg[1]) {
          return 2;
        }
      } else if (ref[1] == trg[3]) {
        // a,b,c,d -> a,d,c,b
        if (ref[2] == trg[2] && ref[3] == trg[1]) {
          return 1;
        }
        // a,b,c,d -> a,d,b,c
        if (ref[2] == trg[1] && ref[3] == trg[2]) {
          return 2;
        }
      }
    } else if (ref[0] == trg[1]) {
      if (ref[1] == trg[0]) {
        // a,b,c,d -> b,a,c,d
        if (ref[2] == trg[2] && ref[3] == trg[3]) {
          return 1;
        }
        // a,b,c,d -> b,a,d,c
        if (ref[2] == trg[3] && ref[3] == trg[2]) {
          return 2;
        }
      } else if (ref[1] == trg[2]) {
        // a,b,c,d -> b,c,a,d
        if (ref[2] == trg[0] && ref[3] == trg[3]) {
          return 2;
        }
        // a,b,c,d -> b,c,d,a
        if (ref[2] == trg[3] && ref[3] == trg[0]) {
          return 1;
        }
      } else if (ref[1] == trg[3]) {
        // a,b,c,d -> b,d,c,a
        if (ref[2] == trg[2] && ref[3] == trg[0]) {
          return 2;
        }
        // a,b,c,d -> b,d,a,c
        if (ref[2] == trg[0] && ref[3] == trg[2]) {
          return 1;
        }
      }
    } else if (ref[0] == trg[2]) {
      if (ref[1] == trg[1]) {
        // a,b,c,d -> c,b,a,d
        if (ref[2] == trg[0] && ref[3] == trg[3]) {
          return 1;
        }
        // a,b,c,d -> c,b,d,a
        if (ref[2] == trg[3] && ref[3] == trg[0]) {
          return 2;
        }
      } else if (ref[1] == trg[0]) {
        // a,b,c,d -> c,a,b,d
        if (ref[2] == trg[1] && ref[3] == trg[3]) {
          return 2;
        }
        // a,b,c,d -> c,a,d,b
        if (ref[2] == trg[3] && ref[3] == trg[1]) {
          return 1;
        }
      } else if (ref[1] == trg[3]) {
        // a,b,c,d -> c,d,a,b
        if (ref[2] == trg[0] && ref[3] == trg[1]) {
          return 2;
        }
        // a,b,c,d -> c,d,b,a
        if (ref[2] == trg[1] && ref[3] == trg[0]) {
          return 1;
        }
      }
    } else if (ref[0] == trg[3]) {
      if (ref[1] == trg[1]) {
        // a,b,c,d -> d,b,c,a
        if (ref[2] == trg[2] && ref[3] == trg[0]) {
          return 1;
        }
        // a,b,c,d -> d,b,a,c
        if (ref[2] == trg[0] && ref[3] == trg[2]) {
          return 2;
        }
      } else if (ref[1] == trg[2]) {
        // a,b,c,d -> d,c,b,a
        if (ref[2] == trg[1] && ref[3] == trg[0]) {
          return 2;
        }
        // a,b,c,d -> d,c,a,b
        if (ref[2] == trg[0] && ref[3] == trg[1]) {
          return 1;
        }
      } else if (ref[1] == trg[0]) {
        // a,b,c,d -> d,a,c,b
        if (ref[2] == trg[2] && ref[3] == trg[1]) {
          return 2;
        }
        // a,b,c,d -> d,a,b,c
        if (ref[2] == trg[1] && ref[3] == trg[2]) {
          return 1;
        }
      }
    }

    // We should never hit this, but the compiler still complains
    // about a missing return statement.
    return 0;
  }

  Configuration() = delete;

  Configuration(CIPMol<Mol> &mol, AtomRef<Mol> focus)
      : d_foci{focus}, d_digraph{mol, focus} {}

  Configuration(CIPMol<Mol> &mol, std::vector<AtomRef<Mol>> &&foci,
                bool atropisomerMode = false)
      : d_foci{std::move(foci)}, d_digraph{mol, d_foci[0], atropisomerMode} {}

  virtual ~Configuration() = default;

  AtomRef<Mol> getFocus() const { return d_foci[0]; }

  const std::vector<AtomRef<Mol>> &getFoci() const { return d_foci; }

  const std::vector<AtomRef<Mol>> &getCarriers() const { return d_carriers; }

  Digraph<Mol> &getDigraph() { return d_digraph; }

  virtual Descriptor label(Node<Mol> *, Digraph<Mol> &, const Rules<Mol> &) {
    return Descriptor::UNKNOWN;
  }

  virtual Descriptor label(const Rules<Mol> &comp) = 0;

  virtual void setPrimaryLabel(Descriptor desc) = 0;

  virtual bool hasPrimaryLabel() const = 0;

 protected:
  CIPMol<Mol> &getMol() const { return d_digraph.getMol(); }

  Edge<Mol> *findInternalEdge(const std::vector<Edge<Mol> *> &edges,
                              AtomRef<Mol> f1, AtomRef<Mol> f2) {
    for (const auto &edge : edges) {
      if (edge->getBeg()->isDuplicate() || edge->getEnd()->isDuplicate()) {
        continue;
      }
      if (isInternalEdge(edge, f1, f2)) {
        return edge;
      }
    }
    return nullptr;
  }

  bool isInternalEdge(const Edge<Mol> *edge, AtomRef<Mol> f1, AtomRef<Mol> f2) {
    const auto &beg = edge->getBeg();
    const auto &end = edge->getEnd();
    if (f1 == beg->getAtom() && f2 == end->getAtom()) {
      return true;
    } else if (f1 == end->getAtom() && f2 == beg->getAtom()) {
      return true;
    }
    return false;
  }

  void removeInternalEdges(std::vector<Edge<Mol> *> &edges, AtomRef<Mol> f1,
                           AtomRef<Mol> f2) {
    std::vector<Edge<Mol> *> new_edges;
    for (auto &&e : edges) {
      if (!isInternalEdge(e, f1, f2)) {
        new_edges.push_back(std::move(e));
      }
    }
    std::swap(edges, new_edges);
  }

  bool isDuplicateOrHydrogenEdge(const Edge<Mol> *edge) {
    return edge->getBeg()->isDuplicateOrH() || edge->getEnd()->isDuplicateOrH();
  }

  void removeDuplicatesAndHs(std::vector<Edge<Mol> *> &edges) {
    std::vector<Edge<Mol> *> new_edges;
    for (auto &&e : edges) {
      if (!isDuplicateOrHydrogenEdge(e)) {
        new_edges.push_back(std::move(e));
      }
    }
    edges = std::move(new_edges);
  }

  void setCarriers(std::vector<AtomRef<Mol>> &&carriers) {
    d_carriers = std::move(carriers);
  }

 private:
  /**
   * Foci are the atoms on which the configuration is based,
   * and which will carry the label. E.g., the chiral atom in
   * a tetrahedral chirality, or the bond ends in a double bond.
   */
  std::vector<AtomRef<Mol>> d_foci;

  /**
   * Carriers are the atoms neighboring the foci that define the
   * configuration. E.g., for a chiral atom, its four neighbors
   * define a parity; for a double bond, one neighbor on each
   * side of the bond defines it as Cis or Trans.
   */
  std::vector<AtomRef<Mol>> d_carriers;

  Digraph<Mol> d_digraph;
};
}  // namespace
}  // namespace RDKit::Shared::CIPLabeling

#endif
