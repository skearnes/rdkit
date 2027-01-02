//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Tests the locks that the Python bindings hold while they use a molecule,
// without Python, so that the rdmol-tsan CI job can run them under
// ThreadSanitizer.
#include <catch2/catch_all.hpp>

#include <GraphMol/RDMol.h>
#include <GraphMol/RDMolSubstanceGroup.h>
#include <GraphMol/StereoGroup.h>
#include <GraphMol/nbWrap/v2/MolLock.h>

#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

using namespace RDKit;
using python::MolHolder;

namespace {

//! Runs the threads without a GIL, whose handoffs could hide a race.
struct NoGil {
  struct Hold {
    // Defined so that a variable of this type counts as used.
    Hold() {}
  };
  struct Release {
    Release() {}
  };
};

//! Stands in for Python's GIL, which a thread holds when it calls a binding.
struct StandInGil {
  static inline std::mutex gil;
  struct Hold {
    std::scoped_lock<std::mutex> guard{gil};
  };
  struct Release {
    Release() { gil.unlock(); }
    ~Release() { gil.lock(); }
    Release(const Release &) = delete;
    Release &operator=(const Release &) = delete;
  };
};

constexpr int numRepeats = 300;

//! A molecule of two atoms whose isotopes the tests keep equal.
RDMol makeMol() {
  RDMol res;
  res.addAtom().setAtomicNum(6);
  res.addAtom().setAtomicNum(6);
  return res;
}

bool isConsistent(const RDMol &mol) {
  return mol.getNumAtoms() >= 2 &&
         mol.getAtom(0).getIsotope() == mol.getAtom(1).getIsotope();
}

void runThreads(const std::vector<std::function<void()>> &functions) {
  std::vector<std::thread> threads;
  for (const auto &function : functions) {
    threads.emplace_back(function);
  }
  for (auto &thread : threads) {
    thread.join();
  }
}

//! Whether another thread can take the holder's lock.
bool canLock(MolHolder &holder, bool exclusive) {
  bool res = false;
  runThreads({[&] {
    res = exclusive ? holder.lock.try_lock() : holder.lock.try_lock_shared();
    if (res) {
      exclusive ? holder.lock.unlock() : holder.lock.unlock_shared();
    }
  }});
  return res;
}

}  // namespace

TEMPLATE_TEST_CASE("Using molecules from several threads", "[threads]", NoGil,
                   StandInGil) {
  using Hold = typename TestType::Hold;
  using Release = typename TestType::Release;
  MolHolder first(makeMol());
  MolHolder second(makeMol());
  // Catch2's assertions are not safe to use from several threads.
  std::atomic<int> numInconsistent{0};

  // Calls that release the GIL may take it back for a while, as writing to a
  // log that is redirected to Python does.
  auto read = [&](MolHolder &holder, bool releaseGil) {
    for (int i = 0; i < numRepeats; ++i) {
      const Hold hold;
      numInconsistent += !python::detail::readMol<Release>(
          holder,
          [releaseGil](const RDMol &mol) {
            if (releaseGil) {
              const Hold holdForLog;
            }
            return isConsistent(mol);
          },
          releaseGil);
    }
  };
  auto readBoth = [&](const std::vector<MolHolder *> &holders,
                      bool releaseGil) {
    for (int i = 0; i < numRepeats; ++i) {
      const Hold hold;
      numInconsistent += !python::detail::readMols<Release>(
          holders,
          [releaseGil](const std::vector<const RDMol *> &mols) {
            if (releaseGil) {
              const Hold holdForLog;
            }
            bool res = true;
            for (const RDMol *mol : mols) {
              res = res && (mol == nullptr || isConsistent(*mol));
            }
            return res;
          },
          releaseGil);
    }
  };
  auto write = [&](MolHolder &holder, bool releaseGil) {
    for (int i = 0; i < numRepeats; ++i) {
      const Hold hold;
      python::detail::writeMol<Release>(
          holder,
          [releaseGil](RDMol &mol) {
            if (releaseGil) {
              const Hold holdForLog;
            }
            for (uint32_t atom : {0, 1}) {
              mol.getAtom(atom).setIsotope(mol.getAtom(atom).getIsotope() + 1);
            }
          },
          releaseGil);
    }
  };
  auto addAndRemove = [&](MolHolder &target, MolHolder &source,
                          bool releaseGil) {
    for (int i = 0; i < numRepeats; ++i) {
      const Hold hold;
      numInconsistent += !python::detail::writeMolFrom<Release>(
          target, source,
          [releaseGil](RDMol &mol, const RDMol &from) {
            if (releaseGil) {
              const Hold holdForLog;
            }
            mol.addAtom(from, 0);
            return isConsistent(mol) && isConsistent(from);
          },
          releaseGil);
      python::detail::writeMol<Release>(
          target, [](RDMol &mol) { mol.removeAtom(mol.getNumAtoms() - 1); },
          releaseGil);
    }
  };

  auto writeBoth = [&](const std::vector<MolHolder *> &targets,
                       const std::vector<MolHolder *> &sources) {
    for (int i = 0; i < numRepeats; ++i) {
      const Hold hold;
      numInconsistent += !python::detail::writeMols<Release>(
          targets, sources,
          [](const std::vector<RDMol *> &written,
             const std::vector<const RDMol *> &read) {
            const Hold holdForLog;
            bool res = true;
            for (const RDMol *mol : read) {
              res = res && isConsistent(*mol);
            }
            for (RDMol *mol : written) {
              mol->addAtom();
              res = res && isConsistent(*mol);
            }
            return res;
          });
      for (MolHolder *target : targets) {
        python::detail::writeMol<Release>(
            *target, [](RDMol &mol) { mol.removeAtom(mol.getNumAtoms() - 1); });
      }
    }
  };

  runThreads({
      [&] { read(first, true); },
      [&] { read(second, false); },
      [&] { readBoth({&first, nullptr, &second, &first}, true); },
      [&] { readBoth({&second, &first}, true); },
      [&] { readBoth({&second, &first}, false); },
      [&] { write(first, true); },
      [&] { write(first, false); },
      [&] { write(second, false); },
      [&] { addAndRemove(first, second, true); },
      [&] { addAndRemove(second, first, true); },
      [&] { addAndRemove(first, second, false); },
      [&] { addAndRemove(second, first, false); },
      [&] { addAndRemove(first, first, false); },
      [&] { writeBoth({&first, &second}, {}); },
      [&] { writeBoth({&second}, {&first, &second, &first}); },
  });

  CHECK(numInconsistent == 0);
  CHECK(first.mol.getNumAtoms() == 2);
  CHECK(second.mol.getNumAtoms() == 2);
  CHECK(first.mol.getAtom(0).getIsotope() == 2 * numRepeats);
  CHECK(second.mol.getAtom(0).getIsotope() == numRepeats);
  CHECK(first.removals.atoms == 4 * numRepeats);
  CHECK(second.removals.atoms == 4 * numRepeats);
  CHECK(first.removals.bonds == 0);
}

TEST_CASE("Writing several molecules gives them in the holders' order",
          "[threads]") {
  MolHolder holders[] = {MolHolder(makeMol()), MolHolder(makeMol()),
                         MolHolder(makeMol())};
  auto &[first, second, third] = holders;
  python::detail::writeMols<NoGil::Release>(
      {&third, &first}, {&second, &first, &second},
      [&](const std::vector<RDMol *> &written,
          const std::vector<const RDMol *> &read) {
        CHECK(written == std::vector<RDMol *>{&third.mol, &first.mol});
        CHECK(read ==
              std::vector<const RDMol *>{&second.mol, &first.mol, &second.mol});
        // A molecule to write is locked exclusively, and one to read is shared.
        CHECK(!canLock(first, false));
        CHECK(!canLock(third, false));
        CHECK(canLock(second, false));
        CHECK(!canLock(second, true));
        written[0]->removeAtom(1);
      });
  CHECK(third.removals.atoms == 1);
  CHECK(first.removals.atoms == 0);
  for (auto &holder : holders) {
    CHECK(canLock(holder, true));
  }
}

TEST_CASE("Removals are counted") {
  MolHolder holder(makeMol());
  const auto write = [&holder](auto &&f) {
    python::detail::writeMol<NoGil::Release>(holder, f);
  };
  write([](RDMol &mol) {
    mol.addConformer();
    mol.addConformer();
  });
  CHECK(holder.removals.conformers == 0);
  write([](RDMol &mol) { mol.setConformerId(0, 5); });
  CHECK(holder.removals.conformers == 0);
  write([](RDMol &mol) { mol.removeConformer(5); });
  CHECK(holder.removals.conformers == 1);
  write([](RDMol &mol) { mol.clearConformers(); });
  CHECK(holder.removals.conformers == 2);
  write([](RDMol &mol) { mol.clearConformers(); });
  CHECK(holder.removals.conformers == 2);
  write([](RDMol &mol) {
    auto groups = std::make_unique<StereoGroups>();
    groups->addGroup(StereoGroupType::STEREO_OR, {0}, {});
    groups->addGroup(StereoGroupType::STEREO_AND, {1}, {});
    mol.setStereoGroups(std::move(groups));
  });
  CHECK(holder.removals.stereoGroups == 0);
  write([](RDMol &mol) { mol.getStereoGroups()->removeGroup(0); });
  CHECK(holder.removals.stereoGroups == 1);
  write([](RDMol &mol) { mol.setStereoGroups(nullptr); });
  CHECK(holder.removals.stereoGroups == 2);
  write([](RDMol &mol) {
    addSubstanceGroup(mol, RDMolSubstanceGroup(&mol, "GEN"));
    addSubstanceGroup(mol, RDMolSubstanceGroup(&mol, "GEN"));
  });
  CHECK(holder.removals.substanceGroups == 0);
  write([](RDMol &mol) { mol.getSubstanceGroups().pop_back(); });
  CHECK(holder.removals.substanceGroups == 1);
  write([](RDMol &mol) { mol.getSubstanceGroups().clear(); });
  CHECK(holder.removals.substanceGroups == 2);
  CHECK(holder.removals.atoms == 0);
  CHECK(holder.removals.bonds == 0);
}
