//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! Molecules shared by the RDMol tests.
#ifndef RD_RDMOL_TEST_MOLECULES_H
#define RD_RDMOL_TEST_MOLECULES_H

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace RDKit::v2::test {

//! SMILES and CXSMILES covering the features the conversions carry over.
inline const std::vector<std::string> &corpus() {
  static const std::vector<std::string> smiles = {
      "CC(=O)O", "c1ccccc1O", "C1=CC=CC=C1", "c1ccc2ccccc2c1",
      "C1CCC2(CC1)CCC2", "C[C@H](N)C(=O)O", "F/C=C/F", "F/C=C\\Cl",
      "[13CH3][NH3+].[O-]C(=O)C", "[CH2]C", "[CH3:1][OH:2]", "N->[Fe]",
      "[Na+].[Cl-]", "C[C@H](F)Cl |&1:1|",
      "C[C@@H](O)[C@H](C)F |a:1,o1:3|", "CO |(0,0,0;1.4,0,0)|",
      "CCO |(0,0,0;1.5,0,0;2,1.2,0.5)|", "CCN |$C_a;;N_b$|",
      "C[C@](F)(Cl)Br", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
      "c1cc[nH]c1", "[H]n1cccc1", "[H][C@](C)(F)Cl", "CS(C)(=O)=O",
      "C[SH3]", "[H]C([H])([H])[H]"};
  return smiles;
}

//! A SMILES from a file in Code/Bench/data, with "file:name" as its label.
struct LabeledSmiles {
  std::string smiles;
  std::string label;
};

//! The curated sets in $RDBASE/Code/Bench/data, from NVIDIA's RDMol branch.
/*!
  Each line of a file is a SMILES or CXSMILES, a tab, and a name. Throws if
  RDBASE is unset or a file cannot be read.
*/
inline const std::vector<LabeledSmiles> &benchSmiles() {
  static const std::vector<LabeledSmiles> result = [] {
    const char *rdbase = std::getenv("RDBASE");
    if (!rdbase) {
      throw std::runtime_error("RDBASE is required to find Code/Bench/data");
    }
    const std::vector<std::string> files = {
        "atropisomers",     "hypervalent_halogens",
        "hypervalent_p",    "kekulize_hard",
        "organometallics",  "pre_canonical_no2_azide",
        "radicals",         "rings_2",
        "rings_3",          "rings_4",
        "rings_5",          "rings_6",
        "size_00_20",       "size_20_40",
        "size_40_60",       "size_60_80"};
    std::vector<LabeledSmiles> molecules;
    for (const auto &file : files) {
      const std::string path =
          std::string(rdbase) + "/Code/Bench/data/" + file + ".smi";
      std::ifstream in(path);
      if (!in) {
        throw std::runtime_error("cannot read " + path);
      }
      std::string line;
      while (std::getline(in, line)) {
        const auto tab = line.find('\t');
        if (tab == std::string::npos) {
          throw std::runtime_error("no tab in a line of " + path);
        }
        molecules.push_back(
            {line.substr(0, tab), file + ":" + line.substr(tab + 1)});
      }
    }
    return molecules;
  }();
  return result;
}

}  // namespace RDKit::v2::test

#endif
