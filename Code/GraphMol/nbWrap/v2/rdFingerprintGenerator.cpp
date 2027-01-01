//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/unique_ptr.h>

#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/SparseBitVect.h>
#include <DataStructs/SparseIntVect.h>
#include <GraphMol/Fingerprints/V2/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/V2/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/V2/MorganGenerator.h>
#include <GraphMol/Fingerprints/V2/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/V2/TopologicalTorsionGenerator.h>
#include <GraphMol/V2/RDMol.h>
#include <RDGeneral/Exceptions.h>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Arrays.h"
#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::v2::python {
namespace {

//! The C++ type behind v2's Python generator classes. nanobind gives each C++
//! type one Python class, and v1's module has those of FingerprintGenerator.
template <typename OutputType>
struct GeneratorHolder {
  std::unique_ptr<FingerprintGenerator<OutputType>> generator;
};
using Generator64 = GeneratorHolder<std::uint64_t>;

using Indices = std::unique_ptr<std::vector<std::uint32_t>>;

//! Returns the integers in \c values, or null for None or an empty sequence,
//! which v1's bindings also treat as not given. Raises TypeError, naming the
//! argument \c name, for an item that is not a uint32.
Indices toIndices(nb::handle values, const char *name) {
  if (values.is_none() || !nb::len(values)) {
    return nullptr;
  }
  auto result = std::make_unique<std::vector<std::uint32_t>>();
  result->reserve(nb::len(values));
  for (nb::handle item : values) {
    std::uint32_t value = 0;
    if (!nb::try_cast(item, value)) {
      throw nb::type_error(
          (std::string(name) + " must hold non-negative integers").c_str());
    }
    result->push_back(value);
  }
  return result;
}

//! Allocates in \c local each field that \c output has allocated.
void allocateLike(const AdditionalOutput &output, AdditionalOutput &local) {
  if (output.atomToBits) {
    local.allocateAtomToBits();
  }
  if (output.bitInfoMap) {
    local.allocateBitInfoMap();
  }
  if (output.bitPaths) {
    local.allocateBitPaths();
  }
  if (output.atomCounts) {
    local.allocateAtomCounts();
  }
  if (output.atomsPerBit) {
    local.allocateAtomsPerBit();
  }
}

//! Moves each field of \c local into the same field of \c output.
void moveInto(AdditionalOutput &local, AdditionalOutput &output) {
  if (output.atomToBits) {
    *output.atomToBits = std::move(*local.atomToBits);
  }
  if (output.bitInfoMap) {
    *output.bitInfoMap = std::move(*local.bitInfoMap);
  }
  if (output.bitPaths) {
    *output.bitPaths = std::move(*local.bitPaths);
  }
  if (output.atomCounts) {
    *output.atomCounts = std::move(*local.atomCounts);
  }
  if (output.atomsPerBit) {
    *output.atomsPerBit = std::move(*local.atomsPerBit);
  }
}

//! Fingerprints one molecule with the GIL released: \c f(mol, args) runs the
//! generator's method.
/*!
  The additional output is a Python object, which only a thread holding the
  GIL may touch, so \c f fills a local one that is moved into it afterward.
*/
template <class F>
auto fingerprint(MolHolder &holder, nb::handle fromAtoms,
                 nb::handle ignoreAtoms, int confId,
                 nb::handle customAtomInvariants,
                 nb::handle customBondInvariants,
                 nb::handle additionalOutput, F &&f) {
  const Indices from = toIndices(fromAtoms, "fromAtoms");
  const Indices ignore = toIndices(ignoreAtoms, "ignoreAtoms");
  const Indices atomInvariants =
      toIndices(customAtomInvariants, "customAtomInvariants");
  const Indices bondInvariants =
      toIndices(customBondInvariants, "customBondInvariants");
  AdditionalOutput *output = nullptr;
  if (!additionalOutput.is_none()) {
    output = nb::cast<AdditionalOutput *>(additionalOutput);
  }
  AdditionalOutput local;
  if (output) {
    allocateLike(*output, local);
  }
  auto result = readMol(holder, [&](const RDMol &mol) {
    FingerprintFuncArguments args(from.get(), ignore.get(), confId,
                                  output ? &local : nullptr,
                                  atomInvariants.get(), bondInvariants.get());
    return f(mol, args);
  });
  if (output) {
    moveInto(local, *output);
  }
  return result;
}

constexpr const char *fingerprintArguments = R"DOC(

ARGUMENTS:
    - mol: the v2.Mol to fingerprint
    - fromAtoms: if given, the atoms environments may start from
    - ignoreAtoms: if given, atoms that environments skip; Morgan
      fingerprints ignore it
    - confId: the conformer, for fingerprints that read coordinates
    - customAtomInvariants: if given, an invariant for each atom, in place of
      the atom invariants generator's
    - customBondInvariants: if given, an invariant for each bond, in place of
      the bond invariants generator's
    - additionalOutput: if given, an AdditionalOutput to fill with which atoms
      set each bit)DOC";

//! Adds a method that fingerprints one molecule, with v1's arguments.
template <class Class, class F>
void defineFingerprintMethod(Class &cls, const char *name, F &&f,
                             const std::string &doc) {
  cls.def(name, std::forward<F>(f), "mol"_a, "fromAtoms"_a = nb::none(),
          "ignoreAtoms"_a = nb::none(), "confId"_a = -1,
          "customAtomInvariants"_a = nb::none(),
          "customBondInvariants"_a = nb::none(),
          "additionalOutput"_a = nb::none(), doc.c_str());
}

//! Returns a method that fingerprints one molecule: \c method(generator, mol,
//! args) runs the generator's method.
template <typename OutputType, class Method>
auto fingerprintMethod(Method method) {
  return [method](const GeneratorHolder<OutputType> &self, MolHolder &holder,
                  nb::handle fromAtoms, nb::handle ignoreAtoms, int confId,
                  nb::handle customAtomInvariants,
                  nb::handle customBondInvariants,
                  nb::handle additionalOutput) {
    return fingerprint(holder, fromAtoms, ignoreAtoms, confId,
                       customAtomInvariants, customBondInvariants,
                       additionalOutput,
                       [&](const RDMol &mol, FingerprintFuncArguments &args) {
                         return method(*self.generator, mol, args);
                       });
  };
}

//! The holders of the v2 molecules in \c molList, null for each None.
std::vector<MolHolder *> toHolders(const nb::list &molList, const char *name) {
  std::vector<MolHolder *> holders;
  holders.reserve(molList.size());
  for (nb::handle item : molList) {
    MolHolder *holder = nullptr;
    if (!item.is_none() && !nb::try_cast(item, holder)) {
      throw nb::type_error(
          (std::string(name) + " must hold v2.Mol or None").c_str());
    }
    holders.push_back(holder);
  }
  return holders;
}

//! A Python list of the fingerprints, None for each null one.
template <class Fingerprints>
nb::list toList(Fingerprints &fingerprints) {
  nb::list result;
  for (auto &fp : fingerprints) {
    result.append(nb::cast(fp.release(), nb::rv_policy::take_ownership));
  }
  return result;
}

//! Returns a method that fingerprints many molecules: \c method(generator,
//! mols, numThreads) runs the generator's method.
template <typename OutputType, class Method>
auto fingerprintsMethod(Method method) {
  return [method](const GeneratorHolder<OutputType> &self, nb::handle mols,
                  int numThreads) {
    // The list keeps molecules that a generator yields alive.
    const nb::list molList(mols);
    auto fingerprints =
        readMols(toHolders(molList, "mols"),
                 [&](const std::vector<const RDMol *> &rdmols) {
                   return method(*self.generator, rdmols, numThreads);
                 });
    return nb::tuple(toList(fingerprints));
  };
}

//! Returns a function that fingerprints many molecules with a default
//! generator: \c function(mols, fpType) runs v2's function.
template <class Function>
auto defaultFingerprints(Function function) {
  return [function](nb::handle molecules, FPType fpType) {
    // The list keeps molecules that a generator yields alive.
    const nb::list molList =
        molecules.is_none() ? nb::list() : nb::list(molecules);
    auto fingerprints = readMols(
        toHolders(molList, "molecules"),
        [&](const std::vector<const RDMol *> &rdmols) {
          return function(rdmols, fpType);
        });
    return toList(fingerprints);
  };
}

template <typename OutputType>
void defineGenerator(nb::module_ &m, const char *name) {
  using Generator = FingerprintGenerator<OutputType>;
  using Holder = GeneratorHolder<OutputType>;
  nb::class_<Holder> cls(
      m, name,
      "Generates one style of fingerprint for v2 molecules, as "
      "rdFingerprintGenerator's generators do. Its options are v1's, and "
      "changing them while another thread fingerprints with the generator "
      "races with that thread.");
  defineFingerprintMethod(
      cls, "GetFingerprint",
      fingerprintMethod<OutputType>([](const Generator &generator,
                                       const RDMol &mol,
                                       FingerprintFuncArguments &args) {
        return generator.getFingerprint(mol, args);
      }),
      std::string("Returns the molecule's fingerprint as an "
                  "ExplicitBitVect.") +
          fingerprintArguments);
  defineFingerprintMethod(
      cls, "GetSparseFingerprint",
      fingerprintMethod<OutputType>([](const Generator &generator,
                                       const RDMol &mol,
                                       FingerprintFuncArguments &args) {
        return generator.getSparseFingerprint(mol, args);
      }),
      std::string("Returns the molecule's fingerprint, unfolded, as a "
                  "SparseBitVect.") +
          fingerprintArguments);
  defineFingerprintMethod(
      cls, "GetCountFingerprint",
      fingerprintMethod<OutputType>([](const Generator &generator,
                                       const RDMol &mol,
                                       FingerprintFuncArguments &args) {
        return generator.getCountFingerprint(mol, args);
      }),
      std::string("Returns the molecule's count fingerprint as a "
                  "UIntSparseIntVect.") +
          fingerprintArguments);
  defineFingerprintMethod(
      cls, "GetSparseCountFingerprint",
      fingerprintMethod<OutputType>([](const Generator &generator,
                                       const RDMol &mol,
                                       FingerprintFuncArguments &args) {
        return generator.getSparseCountFingerprint(mol, args);
      }),
      std::string("Returns the molecule's count fingerprint, unfolded, as a "
                  "sparse int vector.") +
          fingerprintArguments);

  defineFingerprintMethod(
      cls, "GetFingerprintAsNumPy",
      [](const Holder &self, MolHolder &holder, nb::handle fromAtoms,
         nb::handle ignoreAtoms, int confId, nb::handle customAtomInvariants,
         nb::handle customBondInvariants, nb::handle additionalOutput) {
        auto bits = fingerprint(
            holder, fromAtoms, ignoreAtoms, confId, customAtomInvariants,
            customBondInvariants, additionalOutput,
            [&self](const RDMol &mol, FingerprintFuncArguments &args) {
              const auto fp = self.generator->getFingerprint(mol, args);
              std::vector<std::uint8_t> values(fp->getNumBits());
              for (unsigned int i = 0; i < fp->getNumBits(); ++i) {
                values[i] = fp->getBit(i) ? 1 : 0;
              }
              return values;
            });
        const std::size_t size = bits.size();
        return newArray<std::uint8_t, 1>(std::move(bits), {size});
      },
      std::string("Returns the molecule's fingerprint as a numpy array of "
                  "uint8.") +
          fingerprintArguments);
  defineFingerprintMethod(
      cls, "GetCountFingerprintAsNumPy",
      [](const Holder &self, MolHolder &holder, nb::handle fromAtoms,
         nb::handle ignoreAtoms, int confId, nb::handle customAtomInvariants,
         nb::handle customBondInvariants, nb::handle additionalOutput) {
        auto counts = fingerprint(
            holder, fromAtoms, ignoreAtoms, confId, customAtomInvariants,
            customBondInvariants, additionalOutput,
            [&self](const RDMol &mol, FingerprintFuncArguments &args) {
              const auto fp = self.generator->getCountFingerprint(mol, args);
              std::vector<std::uint32_t> values(fp->getLength());
              for (const auto &[index, count] : fp->getNonzeroElements()) {
                values[index] = count;
              }
              return values;
            });
        const std::size_t size = counts.size();
        return newArray<std::uint32_t, 1>(std::move(counts), {size});
      },
      std::string("Returns the molecule's count fingerprint as a numpy array "
                  "of uint32.") +
          fingerprintArguments);

  constexpr const char *manyArguments = R"DOC(

ARGUMENTS:
    - mols: a sequence of v2.Mol, in which None gets None
    - numThreads: the number of threads; 0 or a negative number means the
      number of CPUs plus numThreads)DOC";
  cls.def("GetFingerprints",
          fingerprintsMethod<OutputType>(
              [](const Generator &generator,
                 const std::vector<const RDMol *> &mols, int numThreads) {
                return generator.getFingerprints(mols, numThreads);
              }),
          "mols"_a, "numThreads"_a = 1,
          (std::string("Returns a tuple of each molecule's fingerprint, as "
                       "GetFingerprint does.") +
           manyArguments)
              .c_str());
  cls.def("GetSparseFingerprints",
          fingerprintsMethod<OutputType>(
              [](const Generator &generator,
                 const std::vector<const RDMol *> &mols, int numThreads) {
                return generator.getSparseFingerprints(mols, numThreads);
              }),
          "mols"_a, "numThreads"_a = 1,
          (std::string("Returns a tuple of each molecule's fingerprint, as "
                       "GetSparseFingerprint does.") +
           manyArguments)
              .c_str());
  cls.def("GetCountFingerprints",
          fingerprintsMethod<OutputType>(
              [](const Generator &generator,
                 const std::vector<const RDMol *> &mols, int numThreads) {
                return generator.getCountFingerprints(mols, numThreads);
              }),
          "mols"_a, "numThreads"_a = 1,
          (std::string("Returns a tuple of each molecule's fingerprint, as "
                       "GetCountFingerprint does.") +
           manyArguments)
              .c_str());
  cls.def("GetSparseCountFingerprints",
          fingerprintsMethod<OutputType>(
              [](const Generator &generator,
                 const std::vector<const RDMol *> &mols, int numThreads) {
                return generator.getSparseCountFingerprints(mols, numThreads);
              }),
          "mols"_a, "numThreads"_a = 1,
          (std::string("Returns a tuple of each molecule's fingerprint, as "
                       "GetSparseCountFingerprint does.") +
           manyArguments)
              .c_str());

  cls.def(
      "GetInfoString",
      [](const Holder &self) { return self.generator->infoString(); },
      "Returns a description of the generator and its settings.");
  cls.def(
      "ToJSON",
      [](const Holder &self) { return generatorToJSON(*self.generator); },
      "Returns the generator as JSON. The text is what "
      "rdFingerprintGenerator's ToJSON returns for the same generator, so "
      "v1's and v2's FingerprintGeneratorFromJSON both read it.");
  cls.def(
      "GetOptions", [](Holder &self) { return self.generator->getOptions(); },
      nb::rv_policy::reference_internal,
      "Returns the generator's options, as rdFingerprintGenerator's "
      "FingerprintOptions or the subclass for its fingerprint. Changes to "
      "them apply to later calls.");
}

//! The count bounds a Python iterable holds, or v1's default for None.
std::vector<std::uint32_t> toCountBounds(nb::handle countBounds) {
  if (countBounds.is_none()) {
    return {1, 2, 4, 8};
  }
  std::vector<std::uint32_t> bounds;
  for (nb::handle item : countBounds) {
    bounds.push_back(nb::cast<std::uint32_t>(item));
  }
  return bounds;
}

void defineMorgan(nb::module_ &m) {
  m.def(
      "GetMorganGenerator",
      [](unsigned int radius, bool countSimulation, bool includeChirality,
         bool useBondTypes, bool onlyNonzeroInvariants,
         bool includeRingMembership, nb::handle countBounds,
         std::uint32_t fpSize,
         const AtomInvariantsGenerator *atomInvariantsGenerator,
         const BondInvariantsGenerator *bondInvariantsGenerator,
         bool includeRedundantEnvironments) {
        const MorganFingerprint::MorganAtomInvGenerator ringAtoms(
            includeRingMembership);
        const MorganFingerprint::MorganArguments arguments(
            radius, countSimulation, includeChirality, onlyNonzeroInvariants,
            toCountBounds(countBounds), fpSize, includeRedundantEnvironments,
            useBondTypes);
        return Generator64{MorganFingerprint::getMorganGenerator<std::uint64_t>(
            arguments,
            atomInvariantsGenerator ? atomInvariantsGenerator : &ringAtoms,
            bondInvariantsGenerator)};
      },
      "radius"_a = 3, "countSimulation"_a = false,
      "includeChirality"_a = false, "useBondTypes"_a = true,
      "onlyNonzeroInvariants"_a = false, "includeRingMembership"_a = true,
      "countBounds"_a = nb::none(), "fpSize"_a = 2048,
      "atomInvariantsGenerator"_a = nb::none(),
      "bondInvariantsGenerator"_a = nb::none(),
      "includeRedundantEnvironments"_a = false,
      R"DOC(Returns a Morgan fingerprint generator, a FingerprintGenerator64.

It works as rdFingerprintGenerator.GetMorganGenerator does.

ARGUMENTS:
    - radius: the number of times environments grow
    - countSimulation: whether the bit fingerprints simulate counts
    - includeChirality: whether bit IDs include CIP labels, which the module
      docstring describes
    - useBondTypes: whether the default bond invariants are bond types
    - onlyNonzeroInvariants: whether only atoms with nonzero invariants set
      bits
    - includeRingMembership: whether the default atom invariants include
      ring membership; v1 ignores it
    - countBounds: the counts at which simulated counts set each bit
    - fpSize: the size of the bit and count fingerprints
    - atomInvariantsGenerator: if given, computes the atom invariants
    - bondInvariantsGenerator: if given, computes the bond invariants
    - includeRedundantEnvironments: whether environments that cover the same
      bonds as an earlier one set bits

The generator keeps a copy of each invariants generator. Its additional
output fills atomToBits, atomCounts, bitInfoMap, and atomsPerBit.)DOC");

  m.def(
      "GetMorganAtomInvGen",
      [](bool includeRingMembership)
          -> std::unique_ptr<AtomInvariantsGenerator> {
        return std::make_unique<MorganFingerprint::MorganAtomInvGenerator>(
            includeRingMembership);
      },
      "includeRingMembership"_a = true,
      "Returns the Morgan atom invariants generator, as "
      "rdFingerprintGenerator.GetMorganAtomInvGen does. With "
      "includeRingMembership, an atom's invariant includes whether it is in a "
      "ring.");

  m.def(
      "GetMorganBondInvGen",
      [](bool useBondTypes,
         bool useChirality) -> std::unique_ptr<BondInvariantsGenerator> {
        return std::make_unique<MorganFingerprint::MorganBondInvGenerator>(
            useBondTypes, useChirality);
      },
      "useBondTypes"_a = true, "useChirality"_a = false,
      "Returns the Morgan bond invariants generator, as "
      "rdFingerprintGenerator.GetMorganBondInvGen does. With useBondTypes, a "
      "bond's invariant is its type. With useChirality, a double bond's "
      "invariant includes its stereo, from its CIP label as the module "
      "docstring describes.");

  m.def(
      "GetMorganFeatureAtomInvGen",
      [](nb::handle) -> std::unique_ptr<AtomInvariantsGenerator> {
        throw ValueErrorException(
            "Morgan's feature invariants need substructure matching, which "
            "v2 does not have yet");
      },
      "patterns"_a = nb::none(),
      "Raises ValueError: Morgan's feature invariants need substructure "
      "matching, which v2 does not have yet.");
}

void defineRDKitFP(nb::module_ &m) {
  m.def(
      "GetRDKitFPGenerator",
      [](unsigned int minPath, unsigned int maxPath, bool useHs,
         bool branchedPaths, bool useBondOrder, bool countSimulation,
         nb::handle countBounds, std::uint32_t fpSize,
         std::uint32_t numBitsPerFeature,
         const AtomInvariantsGenerator *atomInvariantsGenerator) {
        const RDKitFP::RDKitFPArguments arguments(
            minPath, maxPath, useHs, branchedPaths, useBondOrder,
            countSimulation, toCountBounds(countBounds), fpSize,
            numBitsPerFeature);
        return Generator64{RDKitFP::getRDKitFPGenerator<std::uint64_t>(
            arguments, atomInvariantsGenerator)};
      },
      "minPath"_a = 1, "maxPath"_a = 7, "useHs"_a = true,
      "branchedPaths"_a = true, "useBondOrder"_a = true,
      "countSimulation"_a = false, "countBounds"_a = nb::none(),
      "fpSize"_a = 2048, "numBitsPerFeature"_a = 2,
      "atomInvariantsGenerator"_a = nb::none(),
      R"DOC(Returns an RDKit fingerprint generator, a FingerprintGenerator64.

It works as rdFingerprintGenerator.GetRDKitFPGenerator does.

ARGUMENTS:
    - minPath: the fewest bonds in a path
    - maxPath: the most bonds in a path
    - useHs: whether paths include the molecule's explicit hydrogens
    - branchedPaths: whether to use branched subgraphs, not only linear paths
    - useBondOrder: whether bond orders enter the path hashes
    - countSimulation: whether the bit fingerprints simulate counts
    - countBounds: the counts at which simulated counts set each bit
    - fpSize: the size of the bit and count fingerprints
    - numBitsPerFeature: the number of bits each path sets in the bit
      fingerprints
    - atomInvariantsGenerator: if given, computes the atom invariants

The generator keeps a copy of the atom invariants generator. Its additional
output fills atomToBits, atomCounts, bitPaths, and atomsPerBit.)DOC");

  m.def(
      "GetRDKitAtomInvGen",
      []() -> std::unique_ptr<AtomInvariantsGenerator> {
        return std::make_unique<RDKitFP::RDKitFPAtomInvGenerator>();
      },
      "Returns the RDKit fingerprint's atom invariants generator, as "
      "rdFingerprintGenerator.GetRDKitAtomInvGen does: each atom's atomic "
      "number and aromaticity.");
}

void defineAtomPair(nb::module_ &m) {
  m.def(
      "GetAtomPairGenerator",
      [](unsigned int minDistance, unsigned int maxDistance,
         bool includeChirality, bool use2D, bool countSimulation,
         nb::handle countBounds, std::uint32_t fpSize,
         const AtomInvariantsGenerator *atomInvariantsGenerator) {
        const AtomPair::AtomPairArguments arguments(
            countSimulation, includeChirality, use2D, minDistance, maxDistance,
            toCountBounds(countBounds), fpSize);
        return Generator64{AtomPair::getAtomPairGenerator<std::uint64_t>(
            arguments, atomInvariantsGenerator)};
      },
      "minDistance"_a = 1, "maxDistance"_a = RDKit::AtomPairs::maxPathLen - 1,
      "includeChirality"_a = false, "use2D"_a = true,
      "countSimulation"_a = true, "countBounds"_a = nb::none(),
      "fpSize"_a = 2048, "atomInvariantsGenerator"_a = nb::none(),
      R"DOC(Returns a FingerprintGenerator64 for atom-pair fingerprints.

It works as rdFingerprintGenerator.GetAtomPairGenerator does.

ARGUMENTS:
    - minDistance: the shortest distance between the atoms of a pair
    - maxDistance: the longest distance between the atoms of a pair
    - includeChirality: whether bit IDs include CIP labels, which the module
      docstring describes
    - use2D: whether distances are topological, rather than from the
      conformer that confId names
    - countSimulation: whether the bit fingerprints simulate counts
    - countBounds: the counts at which simulated counts set each bit
    - fpSize: the size of the bit and count fingerprints
    - atomInvariantsGenerator: if given, computes the atom invariants

The generator keeps a copy of the atom invariants generator. Its additional
output fills atomToBits, atomCounts, bitInfoMap, and atomsPerBit.)DOC");

  m.def(
      "GetAtomPairAtomInvGen",
      [](bool includeChirality) -> std::unique_ptr<AtomInvariantsGenerator> {
        return std::make_unique<AtomPair::AtomPairAtomInvGenerator>(
            includeChirality);
      },
      "includeChirality"_a = false,
      "Returns the atom-pair atom invariants generator, as "
      "rdFingerprintGenerator.GetAtomPairAtomInvGen does: each atom's "
      "branches, pi electrons, and element. includeChirality adds CIP "
      "labels, which the module docstring describes, and needs them only "
      "when some atom has a chiral tag.");
}

void defineTopologicalTorsion(nb::module_ &m) {
  m.def(
      "GetTopologicalTorsionGenerator",
      [](bool includeChirality, std::uint32_t torsionAtomCount,
         bool countSimulation, nb::handle countBounds, std::uint32_t fpSize,
         const AtomInvariantsGenerator *atomInvariantsGenerator) {
        const TopologicalTorsion::TopologicalTorsionArguments arguments(
            includeChirality, torsionAtomCount, countSimulation,
            toCountBounds(countBounds), fpSize);
        return Generator64{
            TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>(
                arguments, atomInvariantsGenerator)};
      },
      "includeChirality"_a = false, "torsionAtomCount"_a = 4,
      "countSimulation"_a = true, "countBounds"_a = nb::none(),
      "fpSize"_a = 2048, "atomInvariantsGenerator"_a = nb::none(),
      R"DOC(Returns a FingerprintGenerator64 for topological torsions.

It works as rdFingerprintGenerator.GetTopologicalTorsionGenerator does.

ARGUMENTS:
    - includeChirality: whether bit IDs include CIP labels, which the module
      docstring describes
    - torsionAtomCount: the number of atoms in a torsion
    - countSimulation: whether the bit fingerprints simulate counts
    - countBounds: the counts at which simulated counts set each bit
    - fpSize: the size of the bit and count fingerprints
    - atomInvariantsGenerator: if given, computes the atom invariants

The generator keeps a copy of the atom invariants generator. Its additional
output fills atomToBits, atomCounts, bitPaths, and atomsPerBit.)DOC");
}

//! The docstring of a function that fingerprints with a default generator.
std::string defaultFingerprintsDoc(const char *kind, const char *v1Name) {
  return std::string("Returns the ") + kind +
         " fingerprints of v2 molecules, as rdFingerprintGenerator." +
         v1Name +
         " does, from a generator of fpType, an rdFingerprintGenerator.FPType, "
         "with its default arguments and Morgan's with radius 2. A None in "
         "molecules gives None.";
}

void defineJSON(nb::module_ &m) {
  m.def(
      "FingerprintGeneratorFromJSON",
      [](const std::string &json) {
        return Generator64{generatorFromJSON(json)};
      },
      "jsonString"_a,
      "Returns the generator that JSON from v1's or v2's ToJSON describes, "
      "with 64-bit bit IDs, as rdFingerprintGenerator's "
      "FingerprintGeneratorFromJSON does. Raises ValueError for JSON without "
      "arguments or an environment generator, and for a part with no type or "
      "an unknown one.");
}

void defineDefaultFingerprints(nb::module_ &m) {
  m.def("GetSparseCountFPs",
        defaultFingerprints([](const auto &mols, FPType fpType) {
          return getSparseCountFPBulk(mols, fpType);
        }),
        "molecules"_a = nb::none(), "fpType"_a = FPType::MorganFP,
        defaultFingerprintsDoc("sparse count", "GetSparseCountFPs").c_str());
  m.def("GetSparseFPs",
        defaultFingerprints([](const auto &mols, FPType fpType) {
          return getSparseFPBulk(mols, fpType);
        }),
        "molecules"_a = nb::none(), "fpType"_a = FPType::MorganFP,
        defaultFingerprintsDoc("sparse bit", "GetSparseFPs").c_str());
  m.def("GetCountFPs", defaultFingerprints([](const auto &mols, FPType fpType) {
          return getCountFPBulk(mols, fpType);
        }),
        "molecules"_a = nb::none(), "fpType"_a = FPType::MorganFP,
        defaultFingerprintsDoc("count", "GetCountFPs").c_str());
  m.def("GetFPs", defaultFingerprints([](const auto &mols, FPType fpType) {
          return getFPBulk(mols, fpType);
        }),
        "molecules"_a = nb::none(), "fpType"_a = FPType::MorganFP,
        defaultFingerprintsDoc("bit", "GetFPs").c_str());
}

}  // namespace
}  // namespace RDKit::v2::python

NB_MODULE(rdFingerprintGenerator, m) {
  m.doc() =
      "RDKit v2's fingerprint generators, with v1's Python names. They take "
      "v2 molecules and return v1's fingerprint types.\n\n"
      "The chirality options read the CIP labels that "
      "rdCIPLabeler.AssignCIPLabels stores, as v1's do without legacy stereo "
      "perception; v2 ignores that setting. v1 assigns what a molecule "
      "lacks: its stereochemistry, on a copy, and its labels. v2 raises "
      "ValueError there: run Chem.AssignStereochemistry on the v1 molecule "
      "before converting it, and rdkit.Chem.v2.rdCIPLabeler.AssignCIPLabels "
      "on the v2 molecule.";
  // v2.Mol; v1's fingerprint types; and v1's AdditionalOutput, options, and
  // invariants generators, which v2 shares.
  nb::module_::import_("rdkit.Chem.v2.rdchem");
  nb::module_::import_("rdkit.DataStructs.cDataStructs");
  const auto v1 = nb::module_::import_("rdkit.Chem.rdFingerprintGenerator");
  m.attr("AtomInvariantsGenerator") = v1.attr("AtomInvariantsGenerator");
  m.attr("BondInvariantsGenerator") = v1.attr("BondInvariantsGenerator");
  RDKit::v2::python::defineGenerator<std::uint32_t>(m,
                                                    "FingerprintGenerator32");
  RDKit::v2::python::defineGenerator<std::uint64_t>(m,
                                                    "FingerprintGenerator64");
  RDKit::v2::python::defineMorgan(m);
  RDKit::v2::python::defineRDKitFP(m);
  RDKit::v2::python::defineAtomPair(m);
  RDKit::v2::python::defineTopologicalTorsion(m);
  RDKit::v2::python::defineDefaultFingerprints(m);
  RDKit::v2::python::defineJSON(m);
}
