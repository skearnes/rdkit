//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolConversion.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/rdmol_test_molecules.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace RDKit;

namespace {

//! SMARTS that together hold every query the SMARTS parser makes, and the
//! chirality, direction, and ring closures that the writers reorder.
const std::vector<std::string> &featureSmarts() {
  static const std::vector<std::string> smarts = {
      // one property of an atom
      "*",
      "[a]",
      "[A]",
      "C",
      "c",
      "[#6]",
      "[Fe]",
      "[H]",
      "[2H]",
      "[13C]",
      "[13]",
      "[D2]",
      "[D]",
      "[d2]",
      "[X3]",
      "[v4]",
      "[H2]",
      "[h1]",
      "[h]",
      "[r5]",
      "[r]",
      "[R]",
      "[R2]",
      "[R0]",
      "[x2]",
      "[x]",
      "[k5]",
      "[+]",
      "[+2]",
      "[-]",
      "[-2]",
      "[^2]",
      "[z2]",
      "[z]",
      "[Z1]",
      "[Z]",
      "[C:1]",
      "[*:12]",
      "[!C]",
      "[!#6]",
      "[!D2]",
      // ranges
      "[D{2-3}]",
      "[D{-3}]",
      "[D{2-}]",
      "[!r{5-6}]",
      "[h{1-2}]",
      "[v{3-4}]",
      "[-{1-2}]",
      "[+{0-1}]",
      "[R{1-}]",
      "[x{2-3}]",
      "[z{1-}]",
      // logic
      "[C,N]",
      "[C,N;D2]",
      "[C&D2,N&D3]",
      "[!C;!N]",
      "[c,n&H1]",
      "[#6,#7;R;!D3]",
      "[C;H1,H2;D2,D3:4]",
      "[#6&!$(C=O),O]",
      "[N&X3;H2,H1]",
      // recursion
      "[$(CO)]",
      "[!$(CO)]",
      "[$(CO),$(CN)]",
      "[$(C[$(O[$(C=O)])])]C",
      "[$([C@@H](F)(Cl)Br)]",
      "[C;$(C/C=C/F)]",
      "[$(C=O):3]",
      // bonds
      "C-C",
      "C=C",
      "C#C",
      "C$C",
      "c:c",
      "C~C",
      "C@C",
      "C!@C",
      "C-,=C",
      "C-;@C",
      "C!-C",
      "C!=;@C",
      "C-,=;!@C",
      "C=,#,:C",
      "C->[Cu]",
      "[Cu]<-N",
      "C!->[Fe]",
      "F/C=C/F",
      "F/C=C\\F",
      "C/;@C=C/F",
      "C!/C=C",
      "CC",
      // stereo
      "[C@H](F)(Cl)Br",
      "[C@@H](F)(Cl)Br",
      "F[C@](Cl)(Br)I",
      "F[C@&H1](Cl)Br",
      "F[C@;H1,D3](Cl)Br",
      "C[C@H]1CC[C@@H](C)CC1",
      "[C@]1(F)(Cl)CCO1",
      "F[C@@]12CCC1(Cl)CC2",
      "[#6][C@]([#8])(F)Cl",
      "C[C@D3](N)O",
      "[N@@H](C)(F)Cl",
      "C[C@$(C)](F)Cl",
      // a hydrogen that only the query has
      "C[P@;H1]1CCCO1",
      "[P@;H1](F)(Cl)C",
      // the graph
      "C1CCCCC1",
      "C1CC2CC1CC2",
      "C(C)(C)(C)C",
      "CC.O.[#7]",
      "C.O.N",
      "C1CC1.C1CC1",
      "C12C3C4C5C6C7C8C9C%10C1C2C3C4C5C6C7C8C9C%10",
      // CXSMARTS
      "CC[C@H](F)O |&1:2|",
      "*C* |$_AP1;;Q_e$|",
      "C-,=C |(0,0,;1.5,0,)|",
      "[#6]CO |$a;b;$,atomProp:1.p.v|",
      "COC |LN:1:1.3|",
  };
  return smarts;
}

std::string dataPath(const std::string &relative) {
  const char *rdbase = std::getenv("RDBASE");
  if (!rdbase) {
    throw std::runtime_error("RDBASE is required to find the test data");
  }
  return std::string(rdbase) + "/" + relative;
}

//! The queries of the SMARTS files in Data/SmartsLib.
std::vector<std::string> librarySmarts() {
  std::vector<std::string> res;
  for (const std::string name : {"RLewis_smarts.txt", "patty_rules.txt"}) {
    const auto path = dataPath("Data/SmartsLib/" + name);
    std::ifstream in(path);
    if (!in) {
      throw std::runtime_error("cannot read " + path);
    }
    std::string line;
    while (std::getline(in, line)) {
      if (!line.empty() && line[0] != '#' && line[0] != ' ') {
        res.push_back(line.substr(0, line.find_first_of(" \t")));
      }
    }
  }
  return res;
}

bool hasQueries(const ROMol &mol) {
  return std::ranges::any_of(
             mol.atoms(), [](const Atom *atom) { return atom->hasQuery(); }) ||
         std::ranges::any_of(mol.bonds(),
                             [](const Bond *bond) { return bond->hasQuery(); });
}

std::string join(const std::vector<unsigned int> &values) {
  std::ostringstream out;
  for (const auto value : values) {
    out << value << ",";
  }
  return out.str();
}

std::string asText(const SmilesOutputOrder &order) {
  return "|" + join(order.atoms) + "|" + join(order.bonds);
}

//! A writer's text, then the output order that it stored on an ROMol. Taking
//! the text as an argument has the writer finish before the order is read.
std::string withOrder(const std::string &text, const ROMol &mol) {
  SmilesOutputOrder order;
  mol.getPropIfPresent(common_properties::_smilesAtomOutputOrder, order.atoms);
  mol.getPropIfPresent(common_properties::_smilesBondOutputOrder, order.bonds);
  return text + asText(order);
}

//! The function's result, or the text of the exception it throws. A failed
//! check gives only its kind, since its text can name the variable checked.
template <class F>
std::string resultOrError(F &&f) {
  try {
    return f();
  } catch (const Invar::Invariant &) {
    return "invariant violation";
  } catch (const std::exception &e) {
    return std::string("exception: ") + e.what();
  }
}

//! What a writer makes of a molecule, with the output order.
template <class Mol>
using Writer = std::function<std::string(const Mol &)>;

//! Checks that RDMol's writer makes the text that ROMol's does.
void checkWriters(const RWMol &input, const RDMol &rdmol,
                  const Writer<ROMol> &v1, const Writer<RDMol> &v2) {
  const RWMol mol(input);
  const auto expected = resultOrError([&] { return v1(mol); });
  CHECK(resultOrError([&] { return v2(rdmol); }) == expected);
}

//! Checks every SMARTS and SMILES writer against ROMol's, and that they leave
//! the RDMol as it was.
void checkMolecule(const RWMol &input) {
  const RDMol rdmol = toRDMol(input);
  std::string before;
  MolPickler::pickleMol(rdmol, before);
  const auto numAtoms = input.getNumAtoms();
  const auto numBonds = input.getNumBonds();

  std::vector<int> roots{-1};
  if (numAtoms) {
    roots.push_back(0);
    roots.push_back(static_cast<int>(numAtoms) - 1);
  }
  std::vector<int> evenAtoms;
  for (unsigned int idx = 0; idx < numAtoms; idx += 2) {
    evenAtoms.push_back(idx);
  }
  std::vector<int> allAtoms;
  for (unsigned int idx = 0; idx < numAtoms; ++idx) {
    allAtoms.push_back(idx);
  }
  std::vector<int> evenBonds;
  for (unsigned int idx = 0; idx < numBonds; idx += 2) {
    evenBonds.push_back(idx);
  }
  std::vector<const std::vector<int> *> bondSets{nullptr};
  if (numBonds) {
    bondSets.push_back(&evenBonds);
  }

  for (unsigned int mask = 0; mask < 16; ++mask) {
    SmilesWriteParams params;
    params.doIsomericSmiles = !(mask & 1);
    params.includeDativeBonds = !(mask & 2);
    params.canonical = !(mask & 4);
    params.allHsExplicit = mask & 8;
    params.allBondsExplicit = mask & 8;
    for (const auto root : roots) {
      params.rootedAtAtom = root;
      CAPTURE(mask, root);
      checkWriters(
          input, rdmol,
          [&](const ROMol &mol) {
            return withOrder(MolToSmarts(mol, params), mol);
          },
          [&](const RDMol &mol) {
            SmilesOutputOrder order;
            auto res = MolToSmarts(mol, params, &order);
            return res + asText(order);
          });
      checkWriters(
          input, rdmol,
          [&](const ROMol &mol) {
            return withOrder(MolToCXSmarts(mol, params), mol);
          },
          [&](const RDMol &mol) {
            SmilesOutputOrder order;
            auto res = MolToCXSmarts(mol, params, &order);
            return res + asText(order);
          });
      checkWriters(
          input, rdmol,
          [&](const ROMol &mol) {
            return withOrder(MolToSmiles(mol, params), mol);
          },
          [&](const RDMol &mol) {
            SmilesOutputOrder order;
            auto res = MolToSmiles(mol, params, &order);
            return res + asText(order);
          });
      checkWriters(
          input, rdmol,
          [&](const ROMol &mol) { return MolToCXSmiles(mol, params); },
          [&](const RDMol &mol) { return MolToCXSmiles(mol, params); });
    }
    params.rootedAtAtom = -1;
    for (const auto *atoms : {&allAtoms, &evenAtoms}) {
      for (const auto *bonds : bondSets) {
        CAPTURE(mask, atoms == &evenAtoms, bonds != nullptr);
        checkWriters(
            input, rdmol,
            [&](const ROMol &mol) {
              return withOrder(MolFragmentToSmarts(mol, params, *atoms, bonds),
                               mol);
            },
            [&](const RDMol &mol) {
              SmilesOutputOrder order;
              auto res =
                  MolFragmentToSmarts(mol, params, *atoms, bonds, &order);
              return res + asText(order);
            });
        checkWriters(
            input, rdmol,
            [&](const ROMol &mol) {
              return withOrder(
                  MolFragmentToCXSmarts(mol, params, *atoms, bonds), mol);
            },
            [&](const RDMol &mol) {
              SmilesOutputOrder order;
              auto res =
                  MolFragmentToCXSmarts(mol, params, *atoms, bonds, &order);
              return res + asText(order);
            });
        checkWriters(
            input, rdmol,
            [&](const ROMol &mol) {
              return withOrder(MolFragmentToSmiles(mol, params, *atoms, bonds),
                               mol);
            },
            [&](const RDMol &mol) {
              SmilesOutputOrder order;
              auto res = MolFragmentToSmiles(mol, params, *atoms, bonds,
                                             nullptr, nullptr, &order);
              return res + asText(order);
            });
      }
    }
    for (const auto atomIdx : allAtoms) {
      CAPTURE(mask, atomIdx);
      checkWriters(
          input, rdmol,
          [&](const ROMol &mol) {
            const auto *atom = mol.getAtomWithIdx(atomIdx);
            return SmartsWrite::GetAtomSmarts(atom, params) + " " +
                   SmilesWrite::GetAtomSmiles(atom, params);
          },
          [&](const RDMol &mol) {
            return SmartsWrite::GetAtomSmarts(mol, atomIdx, params) + " " +
                   SmilesWrite::GetAtomSmiles(mol, atomIdx, params);
          });
    }
    for (const auto *bond : input.bonds()) {
      const auto bondIdx = bond->getIdx();
      for (const int left : {-1, static_cast<int>(bond->getBeginAtomIdx()),
                             static_cast<int>(bond->getEndAtomIdx())}) {
        CAPTURE(mask, bondIdx, left);
        checkWriters(
            input, rdmol,
            [&](const ROMol &mol) {
              const auto *v1Bond = mol.getBondWithIdx(bondIdx);
              return SmartsWrite::GetBondSmarts(v1Bond, params, left) + " " +
                     SmilesWrite::GetBondSmiles(v1Bond, params, left);
            },
            [&](const RDMol &mol) {
              return SmartsWrite::GetBondSmarts(mol, bondIdx, params, left) +
                     " " +
                     SmilesWrite::GetBondSmiles(mol, bondIdx, params, left);
            });
      }
    }
  }

  std::string after;
  MolPickler::pickleMol(rdmol, after);
  CHECK(after == before);
}

}  // namespace

TEST_CASE("Queries are written as ROMol's are") {
  UseLegacyStereoPerceptionFixture stereo(false);
  for (const auto &smarts : featureSmarts()) {
    CAPTURE(smarts);
    const auto mol = v2::SmilesParse::MolFromSmarts(smarts);
    REQUIRE(mol);
    checkMolecule(*mol);
  }
}

TEST_CASE("The SMARTS libraries' queries are written as ROMol's are") {
  UseLegacyStereoPerceptionFixture stereo(false);
  const auto library = librarySmarts();
  REQUIRE(!library.empty());
  for (const auto &smarts : library) {
    CAPTURE(smarts);
    const auto mol = v2::SmilesParse::MolFromSmarts(smarts);
    REQUIRE(mol);
    checkMolecule(*mol);
  }
}

TEST_CASE("Mol files' queries are written as ROMol's are") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::vector<std::string> paths;
  for (const auto &entry : std::filesystem::directory_iterator(
           dataPath("Code/GraphMol/FileParsers/test_data"))) {
    if (entry.path().extension() == ".mol") {
      paths.push_back(entry.path().string());
    }
  }
  std::ranges::sort(paths);
  v2::FileParsers::MolFileParserParams params;
  params.sanitize = false;
  params.removeHs = false;
  unsigned int numWithQueries = 0;
  for (const auto &path : paths) {
    std::unique_ptr<RWMol> mol;
    try {
      mol = v2::FileParsers::MolFromMolFile(path, params);
    } catch (const std::exception &) {
      continue;
    }
    if (mol && hasQueries(*mol)) {
      CAPTURE(path);
      checkMolecule(*mol);
      ++numWithQueries;
    }
  }
  CHECK(numWithQueries > 0);
}

TEST_CASE("Molecules without queries are written as ROMol's are") {
  UseLegacyStereoPerceptionFixture stereo(false);
  std::vector<std::string> smiles = test::corpus();
  const auto bench = test::benchSmiles();
  for (size_t idx = 0; idx < bench.size(); idx += 20) {
    smiles.push_back(bench[idx].smiles);
  }
  for (const auto &text : smiles) {
    std::unique_ptr<RWMol> mol;
    try {
      mol = v2::SmilesParse::MolFromSmiles(text);
    } catch (const MolSanitizeException &) {
      continue;
    }
    if (mol) {
      CAPTURE(text);
      checkMolecule(*mol);
    }
  }
}

TEST_CASE("The SMARTS writers take ROMol's free arguments") {
  const auto input = v2::SmilesParse::MolFromSmarts("C[C@H](F)O-,=[#6] |&1:1|");
  REQUIRE(input);
  const RDMol rdmol = toRDMol(*input);
  CHECK(MolToSmarts(rdmol) == MolToSmarts(*input));
  CHECK(MolToSmarts(rdmol, false) == MolToSmarts(*input, false));
  CHECK(MolToSmarts(rdmol, true, 3) == MolToSmarts(*input, true, 3));
  CHECK(MolToCXSmarts(rdmol) == MolToCXSmarts(*input));
  CHECK(MolToCXSmarts(rdmol, false) == MolToCXSmarts(*input, false));
  const std::vector<int> atoms{1, 2, 3, 4};
  const std::vector<int> bonds{1, 3};
  for (const bool isomeric : {true, false}) {
    CHECK(MolFragmentToSmarts(rdmol, atoms, &bonds, isomeric) ==
          MolFragmentToSmarts(*input, atoms, &bonds, isomeric));
    CHECK(MolFragmentToCXSmarts(rdmol, atoms, &bonds, isomeric) ==
          MolFragmentToCXSmarts(*input, atoms, &bonds, isomeric));
  }
}

TEST_CASE("The SMARTS writers reject what they cannot write") {
  using Catch::Matchers::ContainsSubstring;
  using Catch::Matchers::Message;
  SECTION("atoms and bonds that are not there") {
    const auto rdmol = v2::SmilesParse::RDMolFromSmarts("CCO");
    REQUIRE(rdmol);
    const SmilesWriteParams params;
    const auto violation = [](const std::string &text) {
      return Catch::Matchers::Predicate<Invar::Invariant>(
          [text](const Invar::Invariant &e) {
            return e.toString().find(text) != std::string::npos;
          },
          "says " + text);
    };
    const std::vector<int> noBonds;
    const std::vector<int> missingBond{2};
    SmilesWriteParams rooted;
    rooted.rootedAtAtom = 3;
    CHECK_THROWS_MATCHES(MolToSmarts(*rdmol, rooted), Invar::Invariant,
                         violation("bad atom index"));
    CHECK_THROWS_MATCHES(MolFragmentToSmarts(*rdmol, params, {}),
                         Invar::Invariant, violation("no atoms provided"));
    CHECK_THROWS_MATCHES(MolFragmentToSmarts(*rdmol, params, {0}, &noBonds),
                         Invar::Invariant, violation("no bonds provided"));
    CHECK_THROWS_MATCHES(MolFragmentToSmarts(*rdmol, params, {0, 3}),
                         Invar::Invariant,
                         violation("atom index out of range"));
    CHECK_THROWS_MATCHES(MolFragmentToSmarts(*rdmol, params, {-1}),
                         Invar::Invariant,
                         violation("atom index out of range"));
    CHECK_THROWS_MATCHES(
        MolFragmentToCXSmarts(*rdmol, params, {0}, &missingBond),
        Invar::Invariant, violation("bond index out of range"));
  }
  SECTION("logic that SMARTS does not have") {
    // ORs both above and below an AND
    const auto input = v2::SmilesParse::MolFromSmarts("[C,N;D1,D2]");
    REQUIRE(input);
    input->getAtomWithIdx(0)->expandQuery(makeAtomNumQuery(8),
                                          Queries::COMPOSITE_OR);
    const auto message = ContainsSubstring("non-smartable query");
    CHECK_THROWS_WITH(MolToSmarts(*input), message);
    CHECK_THROWS_WITH(MolToSmarts(toRDMol(*input)), message);
  }
}

TEST_CASE("Writing one const RDMol's queries on several threads", "[threads]") {
  const auto mol = v2::SmilesParse::RDMolFromSmarts(
      "[C@H](F)([$(CO),$(C[$(O[$(C=O)])])])-,=[#6&R]/C=C/[N;H1:2] "
      "|&1:0,$a;;;;;;$|");
  REQUIRE(mol);
  const RDMol &constMol = *mol;
  const auto write = [&constMol] {
    return MolToCXSmarts(constMol) + "/" +
           MolFragmentToCXSmarts(constMol, {0, 1, 2, 3}) + "/" +
           SmartsWrite::GetAtomSmarts(constMol, 2) + "/" +
           MolToCXSmiles(constMol);
  };
  const auto expected = write();
  std::vector<std::string> results(4);
  std::vector<std::thread> threads;
  for (auto &result : results) {
    threads.emplace_back([&write, &result] {
      for (unsigned int rep = 0; rep < 10; ++rep) {
        result = write();
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  for (const auto &result : results) {
    CHECK(result == expected);
  }
}
