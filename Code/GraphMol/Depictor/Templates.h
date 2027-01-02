//
//  Copyright (C) 2023 Schrödinger, LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#ifndef RD_DEPICTOR_TEMPLATES_H
#define RD_DEPICTOR_TEMPLATES_H

#include <GraphMol/RDMol.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/MolOps.h>

#include "TemplateSmarts.h"

#include <fstream>
#include <memory>
#include <mutex>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace RDDepict {
class RDKIT_DEPICTOR_EXPORT CoordinateTemplates {
 public:
  //! Ring systems with the same number of atoms, each as an ROMol and an RDMol.
  class TemplateMols {
   public:
    void push_back(const std::shared_ptr<const RDKit::ROMol> &mol);
    void insertFront(const TemplateMols &others);
    template <class Mol>
    const std::vector<std::shared_ptr<const Mol>> &get() const {
      if constexpr (std::is_same_v<Mol, RDKit::ROMol>) {
        return m_romols;
      } else {
        return m_rdmols;
      }
    }

   private:
    std::vector<std::shared_ptr<const RDKit::ROMol>> m_romols;
    std::vector<std::shared_ptr<const RDKit::RDMol>> m_rdmols;
  };
  //! Templates by their number of atoms
  typedef std::unordered_map<unsigned int, TemplateMols> TemplateMap;

  //! returns a reference to the singleton CoordinateTemplates
  /*
      \return a reference to the singleton CoordinateTemplates

      <b>Notes:</b>
        - if the singleton CoordinateTemplates has already been instantiated
          the singleton will be returned, otherwise the singleton will
          be constructed.

   */
  static CoordinateTemplates &getRingSystemTemplates() {
    static CoordinateTemplates template_mols;
    return template_mols;
  }

  //! The current templates, which do not change: setting or adding templates
  //! starts a new map, so other threads can go on reading this one.
  std::shared_ptr<const TemplateMap> getTemplates() {
    std::lock_guard lock(m_mutex);
    return m_templates;
  }

  void setRingSystemTemplates(const std::string &templatePath);
  void addRingSystemTemplates(const std::string &templatePath);

  //! check if a template is considered valid
  /*
      \param template mol
      \param smiles for logging
      \return whether the template is valid

      <b>A template is considered valid if it:</b>
        - has 2D coordinates
        - is a ring system (spiro'd ring systems are OK)
        - consists of only 1 fragment

   */
  static void assertValidTemplate(RDKit::ROMol &mol, const std::string &smiles);

  void loadDefaultTemplates() {
    auto templates = std::make_shared<TemplateMap>();
    // load default templates into the map by atom count
    for (const auto &smarts : TEMPLATE_SMARTS) {
      std::shared_ptr<RDKit::ROMol> mol(RDKit::SmartsToMol(smarts));
      if (!mol) {
        continue;
      }
      // Initialize ring info using symmetrizeSSSR to match depictor ring counting
      RDKit::VECT_INT_VECT arings;
      RDKit::MolOps::symmetrizeSSSR(*mol, arings);
      (*templates)[mol->getNumAtoms()].push_back(mol);
    }
    std::lock_guard lock(m_mutex);
    m_templates = std::move(templates);
  }

 private:
  CoordinateTemplates() { loadDefaultTemplates(); }
  CoordinateTemplates(const CoordinateTemplates &) = delete;
  CoordinateTemplates &operator=(const CoordinateTemplates &) = delete;

  ~CoordinateTemplates() = default;

  void loadTemplatesFromPath(const std::string &templatePath,
                             TemplateMap &templates);

  std::mutex m_mutex;  // guards m_templates, but not the map it points to
  std::shared_ptr<const TemplateMap> m_templates;
};
}  // namespace RDDepict
#endif  // RD_DEPICTOR_TEMPLATES_H
