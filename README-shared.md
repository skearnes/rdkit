# Shared bodies: one algorithm for v1 and v2

This document records how the `rdkit-v2` branch ports v1's algorithms to `RDMol`: the design, code before and after a port, how v1 and v2 call in, what it costs, and what would change it. [README-v2.md](README-v2.md) summarizes the branch, and `CLAUDE.md` lists the rules each port follows.

## The decision

Each algorithm that both molecule types run has **one body**: a function template over the molecule type, in a header under a `Shared/` directory. The template reads and edits the molecule only through `MolAccessor<Mol>`, a struct of static members that each molecule type specializes. v1's source file builds the template for `ROMol` and keeps v1's entry point. A file under a `V2/` directory builds it for `RDMol` and defines v2's entry point.

```mermaid
flowchart LR
  v1user["v1 caller<br/>MolOps::f(ROMol)"] --> v1entry["v1 entry point<br/>Code/GraphMol/F.cpp"]
  v2user["v2 caller<br/>v2::MolOps::f(RDMol)"] --> v2entry["v2 entry point<br/>Code/GraphMol/V2/F.cpp"]
  v1entry --> body["Shared::F::f, a template over Mol<br/>Code/GraphMol/Shared/F.h"]
  v2entry --> body
  body -->|"Mol = ROMol"| v1acc["MolAccessor for ROMol<br/>MolAccess.h"]
  body -->|"Mol = RDMol"| v2acc["MolAccessor for RDMol<br/>V2/MolAccess.h"]
```

Every algorithm ported so far uses it:
- Ring finding, sanitization, Kekulization, aromaticity, and adding and removing hydrogens.
- Stereo cleanup, conjugation and hybridization, and the distance matrix.
- Subgraph enumeration, the fingerprint generators, and CIP labeling.

## Why one body

- **A v2 copy of each algorithm** never conflicts with upstream changes to v1's file, but misses them without notice. A shared body turns each upstream change into a merge conflict on `master`, which is the point at which someone has to look.
- **A standalone v2 codebase** would duplicate most of v1's core unchanged, and every later port would drift from v1's fixes.
- **NVIDIA's design, `ROMol` as a view over `RDMol` storage,** conflicts across the core files when merged into `master`, and ties `RDMol` to `ROMol`'s semantics.
- **Converting an `RDMol` to `ROMol`, running v1, and converting back** copies the molecule twice per call, and gives v2 none of `RDMol`'s speed or its thread-safety rule.

## Anatomy of a port

| Piece | Where | What it holds |
|---|---|---|
| Body | `Code/GraphMol/Shared/F.h`, or a `Shared/` directory beside the v1 code (`Fingerprints/Shared/`, `Subgraphs/Shared/`) | `template <class Mol> ... f(Mol &mol, ...)` in `RDKit::Shared::F`, inside an unnamed namespace |
| Accessor, primary template | `Code/GraphMol/Shared/MolAccessor.h` | `template <class Mol> struct MolAccessor;` and the conventions below |
| Accessor for v1 | `Code/GraphMol/MolAccess.h` | `MolAccessor<ROMol>`, and `MolAccessor<RWMol>` deriving from it |
| Accessor for v2 | `Code/GraphMol/V2/MolAccess.h` | `MolAccessor<v2::RDMol>` |
| v1 entry point | v1's own file, such as `Code/GraphMol/FindRings.cpp` | v1's signature, calling `Shared::F::f(mol, ...)` |
| v2 entry point | the file of the same name under `V2/`, declared in `V2/MolOps.h` or another `V2/` header | v2's signature, calling the same body |
| Tests | `V2/catch_rdmol_ops.cpp`, `Fingerprints/V2/catch_fingerprints.cpp`, `Subgraphs/V2/catch_subgraphs.cpp`, `SmilesParse/V2/catch_smiles_write.cpp` | each function run on both types for the same molecules, with the results compared |

Conventions the bodies rely on:
- **Descriptors, not indices.** An atom is an `Atom*` for `ROMol` and an `atomindex_t` for `RDMol`; a bond is a `Bond*` or a `std::uint32_t`. `A::atomBonds(mol, atom)` and the other iterating members yield descriptors, and `A::atomIndex` and `A::bondIndex` turn one into an index. `ROMol` finds a bond by index in linear time, so a body walks descriptors.
- **v1's enumerations.** `Atom::HybridizationType`, `Bond::BondType`, `Bond::BondStereo`, and the rest are v1's in both instantiations.
- **Static members that take the molecule.** An `Atom*` already knows its molecule, so v1's members ignore the argument, and v2's need it to read an index. Overloads on `const Mol &` and `Mol &` keep a body that holds a `const` molecule from calling a mutator. A body passes the molecule on to other bodies and to entry-point members anyway, and inlined, a passed argument costs the same as a stored reference. A class-heavy port can bind the molecule once in its own wrapper, which then makes every accessor call, as CIPLabeler's `CIPMol<Mol>` does.
- **An unnamed namespace.** Internal linkage, as for a function local to the including file, lets the compiler inline the body into each entry point.
- **v1 names nothing from v2.** v1's files include the bodies, so nothing under `Shared/` includes a `V2/` header or names `RDMol`, `AtomEnums`, `BondEnums`, `PropToken`, or `v2::detail`. The `rdmol` CI job checks every v1 file for these.

## How v1 and v2 call in

C++ callers reach a body only through an entry point:

```text
v1:  MolOps::symmetrizeSSSR(ROMol&, ...)            Code/GraphMol/FindRings.cpp
       -> Shared::FindRings::symmetrizeSSSR<ROMol>   Code/GraphMol/Shared/FindRings.h
            -> MolAccessor<ROMol>::ringInfo, ...     Code/GraphMol/MolAccess.h

v2:  v2::MolOps::symmetrizeSSSR(RDMol&, ...)        Code/GraphMol/V2/FindRings.cpp
       -> Shared::FindRings::symmetrizeSSSR<RDMol>   Code/GraphMol/Shared/FindRings.h
            -> MolAccessor<RDMol>::ringInfo, ...     Code/GraphMol/V2/MolAccess.h
```

Python goes through each version's wrapper to the same entry points:

```text
v1:  Chem.GetSymmSSSR(mol)       Code/GraphMol/Wrap/MolOps.cpp (Boost)
                                 or Code/GraphMol/nbWrap/MolOps.cpp (nanobind)
       -> MolOps::symmetrizeSSSR(ROMol&, ...)

v2:  v2.GetSymmSSSR(mol)         Code/GraphMol/nbWrap/v2/rdmolops.cpp
       -> writeMol(holder, ...)  releases the GIL and takes the molecule's exclusive lock
            -> v2::MolOps::symmetrizeSSSR(RDMol&, ...)
```

A body that runs another algorithm calls it through an **entry-point member** of `MolAccessor`, not through the other template. The call then reaches whichever entry point the molecule type has, with any checks that entry point makes. Sanitization's body finds the symmetrized SSSR this way:

```cpp
// Code/GraphMol/Shared/Sanitize.h, inside template <class Mol> sanitizeMol
A::symmetrizeSSSR(mol, arings, MolOps::SymmetrizeSSSRAlgorithm::DEFAULT,
                  recalcSSSR);

// Code/GraphMol/MolAccess.h
static int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                          MolOps::SymmetrizeSSSRAlgorithm algorithm,
                          bool recalcSSSR) {
  return MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
}

// Code/GraphMol/V2/MolAccess.h
static int symmetrizeSSSR(v2::RDMol &mol, VECT_INT_VECT &res,
                          MolOps::SymmetrizeSSSRAlgorithm algorithm,
                          bool recalcSSSR) {
  return v2::MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
}
```

## Example 1: a small body

`numPiElectrons` before the port, in v1's `Code/GraphMol/Atom.cpp`:

```cpp
unsigned int numPiElectrons(const Atom &atom) {
  unsigned int res = 0;
  if (atom.getIsAromatic()) {
    res = 1;
  } else if (atom.getHybridization() != Atom::SP3) {
    auto val =
        static_cast<unsigned int>(atom.getValence(Atom::ValenceType::EXPLICIT));
    unsigned int physical_bonds = atom.getNumExplicitHs();
    const auto &mol = atom.getOwningMol();
    for (const auto bond : mol.atomBonds(&atom)) {
      if (bond->getValenceContrib(&atom) != 0.0) {
        ++physical_bonds;
      }
    }
    CHECK_INVARIANT(val >= physical_bonds,
                    "explicit valence exceeds atom degree");
    res = val - physical_bonds;
  }
  return res;
}
```

After the port, the body in `Code/GraphMol/Shared/Atom.h` keeps v1's structure line for line, with a member call where v1 called a method:

```cpp
namespace RDKit::Shared::Atoms {
namespace {
template <class Mol, class AtomRef>
unsigned int numPiElectrons(const Mol &mol, AtomRef atom) {
  using A = MolAccessor<Mol>;
  unsigned int res = 0;
  if (A::atomIsAromatic(mol, atom)) {
    res = 1;
  } else if (A::hybridization(mol, atom) != Atom::SP3) {
    auto val = static_cast<unsigned int>(A::explicitValence(mol, atom));
    unsigned int physical_bonds = A::numExplicitHs(mol, atom);
    for (const auto bond : A::atomBonds(mol, atom)) {
      if (A::valenceContrib(mol, bond, atom) != 0.0) {
        ++physical_bonds;
      }
    }
    CHECK_INVARIANT(val >= physical_bonds,
                    "explicit valence exceeds atom degree");
    res = val - physical_bonds;
  }
  return res;
}
}  // namespace
}  // namespace RDKit::Shared::Atoms
```

v1's entry point keeps its signature, and keeps v1-only behavior in front of the body. Here v1 answers for an atom with no owning molecule, which `RDMol` has no equivalent of:

```cpp
// Code/GraphMol/Atom.cpp
#include "MolAccess.h"
#include "Shared/Atom.h"

unsigned int numPiElectrons(const Atom &atom) {
  // An aromatic or sp3 atom's count needs no molecule, so an atom without an
  // owner gets one too.
  if (!atom.hasOwningMol()) {
    if (atom.getIsAromatic()) {
      return 1;
    }
    if (atom.getHybridization() == Atom::SP3) {
      return 0;
    }
  }
  return Shared::Atoms::numPiElectrons(atom.getOwningMol(), &atom);
}
```

v2's entry point is one line:

```cpp
// Code/GraphMol/V2/Atom.cpp
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/Atom.h>

namespace RDKit::v2 {
unsigned int numPiElectrons(const RDMol &mol, atomindex_t atomIndex) {
  return RDKit::Shared::Atoms::numPiElectrons(mol, atomIndex);
}
}  // namespace RDKit::v2
```

Each accessor maps the members onto its own storage:

```cpp
// Code/GraphMol/MolAccess.h
static bool atomIsAromatic(const ROMol &, const Atom *atom) {
  return atom->getIsAromatic();
}
static unsigned int explicitValence(const ROMol &, const Atom *atom) {
  return atom->getValence(Atom::ValenceType::EXPLICIT);
}

// Code/GraphMol/V2/MolAccess.h
static bool atomIsAromatic(const v2::RDMol &mol, atomindex_t atomIdx) {
  return mol.getAtom(atomIdx).getIsAromatic();
}
static unsigned int explicitValence(const v2::RDMol &mol,
                                    atomindex_t atomIdx) {
  return v2::MolOps::details::explicitValenceWithFixedHs(mol, atomIdx);
}
```

`explicitValence` is where the two types differ. v1's explicit valence includes an atom's explicit-hydrogen count, which `RDMol` replaces with a fixed implicit count (README-v2.md's "Hydrogens"). v2's accessor adds that fixed count, so the body sees the valence v1 would, and stays the same for both types.

## Example 2: legacy modes

`symmetrizeSSSR` before the port, in v1's `Code/GraphMol/FindRings.cpp`:

```cpp
int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  auto ringInfo = mol.getRingInfo();
  if (ringInfo->isInitialized()) {
    ringInfo->reset(recalcSSSR);
  }
  ringInfo->initialize(FIND_RING_TYPE_SYMM_SSSR);

  if (algorithm == SymmetrizeSSSRAlgorithm::DEFAULT) {
    algorithm = getUseLegacyRingFinding() ? SymmetrizeSSSRAlgorithm::LEGACY
                                          : SymmetrizeSSSRAlgorithm::RDL;
  }

  if (algorithm != SymmetrizeSSSRAlgorithm::LEGACY) {
    if (!ringInfo->areRingFamiliesInitialized()) {
      ringInfo->preallocate(mol.getNumAtoms(), mol.getNumBonds());
      findRingFamilies(mol, includeDativeBonds, includeHydrogenBonds);
    }
    res = ringInfo->atomRelevantCycles();
    FindRings::storeRingsInfo(mol, res);
  } else {
    legacySymmetrizeSSSR(mol, res, includeDativeBonds, includeHydrogenBonds);
  }
  return rdcast<int>(res.size());
}
```

v2 has no legacy modes (README-v2.md's overview). Where v1 keeps a legacy path behind a global switch, v2 ports only the path v1 runs with the switch off. `MolAccessor<Mol>::hasLegacyModes` is `true` for `ROMol` and `RWMol` and `false` for `RDMol`, and the body tests it with `if constexpr`, so v2 builds no legacy code:

```cpp
// Code/GraphMol/Shared/FindRings.h
template <class Mol>
int symmetrizeSSSR(Mol &mol, VECT_INT_VECT &res,
                   MolOps::SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  using MolOps::SymmetrizeSSSRAlgorithm;
  if constexpr (!A::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      throw ValueErrorException(
          "v2 has no legacy ring finding: use the RDL or DEFAULT algorithm");
    }
  }
  auto ringInfo = A::ringInfo(mol);
  if (ringInfo->isInitialized()) {
    ringInfo->reset(recalcSSSR);
  }
  ringInfo->initialize(FIND_RING_TYPE_SYMM_SSSR);

  if constexpr (A::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::DEFAULT) {
      algorithm = MolOps::getUseLegacyRingFinding()
                      ? SymmetrizeSSSRAlgorithm::LEGACY
                      : SymmetrizeSSSRAlgorithm::RDL;
    }
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      legacySymmetrizeSSSR(mol, res, includeDativeBonds, includeHydrogenBonds);
      return rdcast<int>(res.size());
    }
  }

  if (!ringInfo->areRingFamiliesInitialized()) {
    ringInfo->preallocate(A::numAtoms(mol), A::numBonds(mol));
    findRingFamilies(mol, includeDativeBonds, includeHydrogenBonds);
  }
  res = ringInfo->atomRelevantCycles();
  storeRingsInfo(mol, res);
  return rdcast<int>(res.size());
}
```

Both entry points pass through:

```cpp
// Code/GraphMol/FindRings.cpp
int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  return Shared::FindRings::symmetrizeSSSR(mol, res, algorithm, recalcSSSR,
                                           includeDativeBonds,
                                           includeHydrogenBonds);
}

// Code/GraphMol/V2/FindRings.cpp
int symmetrizeSSSR(RDMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  return RDKit::Shared::FindRings::symmetrizeSSSR(
      mol, res, algorithm, recalcSSSR, includeDativeBonds,
      includeHydrogenBonds);
}
```

The body's v1 instantiation compiles to the same code as v1's function before the port. Ports check this by comparing the object code of each v1 function before and after.

## Example 3: behavior that differs by type

Some behavior can't be shared, because v1 does something that v2's rules forbid or that v2 has not ported. A class template that each type's file specializes carries the difference. Morgan's chirality options read CIP labels. v1 assigns missing labels by writing to its `const` input; v2 forbids that (README-v2.md's "Threads"), so it raises instead, and the caller labels the molecule with v2's `CIPLabeler`:

```cpp
// Code/GraphMol/Fingerprints/Shared/MorganGenerator.h
template <class Mol>
class MorganChirality;  // ensureLabels, atomCode, bondCode

// ...inside template <class Mol> getEnvironments
if (morganArguments->df_includeChirality && useCIPLabeler<Mol>()) {
  MorganChirality<Mol>::ensureLabels(mol);
}

// Code/GraphMol/Fingerprints/MorganGenerator.cpp (v1)
template <>
class MorganChirality<ROMol> {
 public:
  static void ensureLabels(const ROMol &mol) {
    if (!mol.hasProp(common_properties::_CIPComputed)) {
      CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
    }
  }
  // atomCode and bondCode read each atom's and bond's _CIPCode.
};

// Code/GraphMol/Fingerprints/V2/MorganGenerator.cpp (v2)
template <>
class MorganChirality<v2::RDMol> {
 public:
  static void ensureLabels(const v2::RDMol &mol) {
    v2::detail::requireCIPLabels(mol);  // raises without _CIPComputed
  }
  // atomCode and bondCode read _CIPCode through a PropToken.
};
```

The ways a port handles a difference, from lightest to heaviest:
1. **An accessor member** that each type implements its own way, such as `explicitValence`.
2. **A trait** tested with `if constexpr`, such as `hasLegacyModes`.
3. **Work in the entry point** before or after the body, such as v1's `numPiElectrons` answer for an atom without an owner.
4. **A per-type class template** that the body calls, such as `MorganChirality`, or `MolStackOps`, which builds and reads the canonical traversal's stack elements: v1's hold an `Atom *` or `Bond *`.
5. **Separate code under `V2/`** that calls shared pieces. v2's `FingerprintGenerator` has its own class hierarchy over `RDMol`, and calls the shared `FingerprintAssembly` functions, generator bodies, and JSON layout (`FingerprintJSON`).

## Rules, and what checks them

| Rule | Check |
|---|---|
| v1 names nothing from v2 | The `rdmol` CI job's "Check that v1 names nothing from v2" step |
| No writes behind `const` in v2 or `Shared/` | The `rdmol` CI job's "Check for writes behind const" step; the `rdmol-tsan` job runs the threaded tests under ThreadSanitizer |
| v1's behavior is unchanged | v1's own tests of each shared algorithm, which the `rdmol` job runs; the v1-versus-v2 comparisons |
| v1's speed is unchanged | The object code of each v1 function, compared before and after a port; `Code/Bench/molops.cpp`, `Code/Bench/fingerprint.cpp`, and `Code/Bench/stereo.cpp` |
| v2 has no legacy modes | `hasLegacyModes`; comparisons against v1 with each legacy switch off |
| Where v2 lacks a port, it raises rather than guessing | Tests that v2 raises wherever v1 would run the missing code |

## Costs

- **Upstream merges conflict by design.** With v1's body moved into `Shared/`, an upstream fix to v1's file conflicts on the next `master` merge, and resolving it means applying the fix to the shared body. That is the intended trade for never missing a fix, but each merge costs review time.
- **MolAccessor grows with each port.** Each specialization has over a hundred static members (counted 2026-12-09). A member added for one body must be added for both types, and a misused member shows up as a template error far from its cause.
- **Each file that calls a body compiles its own copy.** Internal linkage trades code size for inlining.
- **Templates are harder to read and debug** than plain functions. Errors from a body name `MolAccessor<Mol>` members, not `Atom` methods, and a debugger steps through each accessor's one-line forwarding function.
- **A port keeps v1's structure** to keep v1's speed. While v1 shares a body, it can't be restructured around `RDMol`'s flat arrays.

## What would change the design

- **Once v1's functions take `RDMol` and `ROMol` is retired**, the templates need only `RDMol`. `MolAccessor`'s v1 specializations, the conversions, and the v1 comparisons go, and the bodies can be rewritten for flat arrays (README-v2.md's "Temporary code").
- **If upstream won't carry `Shared/` in v1's tree**, the fallback is a v2 copy of each body. Each upstream change to a v1 file with a v2 copy would then be ported by hand, with a CI check that flags such changes.
- **If upstream wants legacy modes in v2**, `hasLegacyModes` becomes `true` for `RDMol`. The shared bodies keep v1's legacy branches, so they build for v2 as they are. v2-only code, such as the fingerprints' label checks, would need legacy paths of its own.
- **If an algorithm's speed matters more for v2 than for v1**, it can move out of `Shared/` into a v2-only implementation, with the v1-versus-v2 comparisons kept as the guard.

Open questions for review:
- Should `hasLegacyModes` stay one trait, or become one per switch if some legacy modes are worth keeping?
- Should a body that differs between the types by more than a member or a trait be shared at all, or split into a v2 implementation?
- Should `MolAccessor` become an object bound to one molecule, so calls read `a.atomicNum(atom)`? Every shared body and both accessors would change, for shorter calls and no change in speed.
- Is internal linkage worth the code size, or should a body that several files call get one explicit instantiation per type?
