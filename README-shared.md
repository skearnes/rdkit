# Shared bodies: one algorithm for v1 and v2

This document describes how the `rdkit-v2` branch shares each algorithm between v1 and v2: the design, examples, the rules and their checks, the costs, and what would change it. [README-v2.md](README-v2.md) summarizes the branch.

## The decision

Each algorithm that both molecule types run has **one body**: a function template over the molecule type, in a header under a `Shared/` directory. The body reads and edits the molecule, its atoms, and its bonds through handles, `MolHandle<Mol>`, `AtomHandle<Mol>`, and `BondHandle<Mol>` (`Shared/MolHandles.h`), which each molecule type specializes. v1's source file builds the body for `ROMol` and keeps v1's entry point. A file under a `V2/` directory builds it for `RDMol` and defines v2's entry point.

```mermaid
flowchart LR
  v1user["v1 caller<br/>MolOps::f(ROMol)"] --> v1entry["v1 entry point<br/>Code/GraphMol/F.cpp"]
  v2user["v2 caller<br/>v2::MolOps::f(RDMol)"] --> v2entry["v2 entry point<br/>Code/GraphMol/V2/F.cpp"]
  v1entry --> body["Shared::F::f, a template over Mol<br/>Code/GraphMol/Shared/F.h"]
  v2entry --> body
  body -->|"Mol = ROMol"| v1acc["handles for ROMol<br/>MolAccess.h"]
  body -->|"Mol = RDMol"| v2acc["handles for RDMol<br/>V2/MolAccess.h"]
```

## Why one body

- **A v2 copy of each algorithm** never conflicts with upstream changes to v1's file, but misses them without notice. A shared body turns each upstream change into a merge conflict, which is the point at which someone has to look.
- **A standalone v2 codebase** would duplicate most of v1's core and drift from v1's fixes.
- **NVIDIA's design, `ROMol` as a view over `RDMol` storage,** conflicts across the core files when merged into `master`, and ties `RDMol` to `ROMol`'s semantics.
- **Converting an `RDMol` to `ROMol`, running v1, and converting back** copies the molecule twice per call, and gives v2 none of `RDMol`'s speed or its thread-safety rule.

## Conventions

- **Handles with v1's names.** A body makes a handle of its molecule, `const MolHandle molecule(mol);`, and calls `molecule.getAtomWithIdx(i).getAtomicNum()` where v1 calls `mol.getAtomWithIdx(i)->getAtomicNum()`. A member has the name of the v1 method or function of the same meaning. Where v1 has none, the name says what the member does, such as `noBond()`; `propString(key)` stands for v1's `getProp<std::string>(key)`, which a template would have to call as `atom.template getProp<std::string>(key)`. The concepts in `MolHandles.h` list the members, with those that exist only for v1's model in `V1ModelAtomHandleApi` and `V1ModelMolHandleApi`, and a `static_assert` checks each type's specializations against them.
- **Descriptors.** A handle holds the molecule and a descriptor: an `Atom*` or `Bond*` for `ROMol`, an index for `RDMol`. `ROMol` finds a bond by index in linear time, so bodies walk `atom.bonds()` and `molecule.atoms()` rather than indices, and containers that outlive a loop hold descriptors.
- **v1's enums**, such as `Bond::BondType`, in both instantiations.
- **The handles are v2's public atom API too.** `v2::AtomHandle` and `v2::BondHandle` name `RDMol`'s specializations, so a member added for a shared body becomes available to v2's callers.
- **An unnamed namespace** around each body lets the compiler inline it into each entry point.
- **Entry points for other algorithms.** A body that runs another algorithm calls a member of `MolHandle`, such as `molecule.symmetrizeSSSR(...)`, which calls that type's entry point with its checks.
- **Kekulize is a trial of a smaller layout.** Its body is in v1's own `Kekulize.cpp`, as a template over `MolHandle<Mol>` that the file builds for both types, and `MolOps.h` declares an overload for each. Handles dereference to themselves, so the body keeps v1's `bond->getIdx()` and differs from upstream's file only where the types do.
- **v1 names nothing from v2**, apart from the trial. Nothing under `Shared/` includes a `V2/` header or names v2's types, so v1 builds without v2.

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

After the port, the body in `Code/GraphMol/Shared/Atom.h` keeps v1's lines. Only the loop over the atom's bonds changes, to go through the handle:

```cpp
template <class Mol, class AtomRef>
unsigned int numPiElectrons(const Mol &mol, AtomRef descriptor) {
  const AtomHandle<const Mol> atom(mol, descriptor);
  unsigned int res = 0;
  if (atom.getIsAromatic()) {
    res = 1;
  } else if (atom.getHybridization() != Atom::SP3) {
    auto val =
        static_cast<unsigned int>(atom.getValence(Atom::ValenceType::EXPLICIT));
    unsigned int physical_bonds = atom.getNumExplicitHs();
    for (const auto bond : atom.bonds()) {
      if (bond.getValenceContrib(atom) != 0.0) {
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

v1's entry point keeps its signature, and answers first for an atom without an owning molecule, which `RDMol` has no equivalent of. v2's entry point only calls the body:

```cpp
// Code/GraphMol/Atom.cpp
unsigned int numPiElectrons(const Atom &atom) {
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

// Code/GraphMol/V2/Atom.cpp
unsigned int numPiElectrons(const RDMol &mol, atomindex_t atomIndex) {
  return RDKit::Shared::Atoms::numPiElectrons(mol, atomIndex);
}
```

The explicit valence is where the types differ: v1's includes the explicit-hydrogen count, which `RDMol` replaces with a fixed implicit count (README-v2.md's "Hydrogens"). v2's atom handle adds that fixed count in `getValence`, so the body sees the valence v1 would.

## Example 2: legacy modes

v2 has no legacy modes. A body reads each legacy switch through a static member of `MolHandle<Mol>`, such as `useLegacyRingFinding()`, which reads v1's switch for `ROMol` and is `constexpr` `false` for `RDMol`. Where the legacy code must not build for v2, the body also tests `MolHandle<Mol>::hasLegacyModes`, `true` for `ROMol` and `false` for `RDMol`, with `if constexpr`. One trait is enough, since a molecule type has all of v1's legacy modes or none. v2's entry point raises when asked for a legacy algorithm:

```cpp
// Code/GraphMol/Shared/FindRings.h
template <class Mol>
int symmetrizeSSSR(Mol &mol, VECT_INT_VECT &res,
                   MolOps::SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  const MolHandle molecule(mol);
  using MolOps::SymmetrizeSSSRAlgorithm;
  if constexpr (MolHandle<Mol>::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::DEFAULT) {
      algorithm = MolHandle<Mol>::useLegacyRingFinding()
                      ? SymmetrizeSSSRAlgorithm::LEGACY
                      : SymmetrizeSSSRAlgorithm::RDL;
    }
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      // v1's legacy path
    }
  }
  return symmetrizeSSSR(mol, *molecule.getRingInfo(), res, recalcSSSR,
                        includeDativeBonds, includeHydrogenBonds);
}

// Code/GraphMol/V2/FindRings.cpp
int symmetrizeSSSR(RDMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
    throw ValueErrorException(
        "v2 has no legacy ring finding: use the RDL or DEFAULT algorithm");
  }
  return RDKit::Shared::FindRings::symmetrizeSSSR(
      mol, res, algorithm, recalcSSSR, includeDativeBonds,
      includeHydrogenBonds);
}
```

## Example 3: behavior that differs by type

Some behavior can't be shared, because v1 does something that v2's rules forbid. Morgan's chirality options read CIP labels. v1 assigns missing labels by writing to its `const` input, which v2 forbids (README-v2.md's "Threads"), so v2 raises instead. A class template that each type's file specializes carries the difference:

```cpp
// Code/GraphMol/Fingerprints/Shared/MorganGenerator.h, in getEnvironments
if (morganArguments->df_includeChirality && useCIPLabeler<Mol>()) {
  MorganChirality<Mol>::ensureLabels(mol);
}

// Code/GraphMol/Fingerprints/MorganGenerator.cpp, in MorganChirality<ROMol>
static void ensureLabels(const ROMol &mol) {
  if (!mol.hasProp(common_properties::_CIPComputed)) {
    CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
  }
}

// Code/GraphMol/Fingerprints/V2/MorganGenerator.cpp, in MorganChirality<RDMol>
static void ensureLabels(const v2::RDMol &mol) {
  v2::detail::requireCIPLabels(mol);  // raises without _CIPComputed
}
```

The ways a port handles a difference, from lightest to heaviest:

1. **A handle member** that each type implements its own way, such as `getValence`. Where a member would make `GraphMol` include a library above it, each type's library overloads a free function that the body calls unqualified, such as `findAllPathsOfLengthN`.
2. **A trait** tested with `if constexpr`, such as `hasLegacyModes` or NewCanon's `hasAtomPointers`.
3. **Work in the entry point** before or after the body, or a callable it passes in, such as v1's `numPiElectrons` answer for an atom without an owner, or the fingerprint bodies' `makeEnvironment`, which builds each type's environment.
4. **A per-type class template** that the body calls, such as `MorganChirality` or the canonical traversal's `MolStackOps`.
5. **Separate code under `V2/`** that calls shared pieces, such as v2's fingerprint generator classes.

Sharing pays while the types differ at a few call sites of a long body, as in Kekulize, Sanitize, and Aromaticity. It stops paying where each type would keep more of its own code than it shares, which is level 5.

## Rules, and what checks them

| Rule | Check |
|---|---|
| v1 names nothing from v2 | The `rdmol` CI job's "Check that v1 names nothing from v2" step |
| No writes behind `const` in v2 or `Shared/` | The `rdmol` CI job's "Check for writes behind const" step; the `rdmol-tsan` job runs the test cases tagged `[threads]` under ThreadSanitizer |
| v1's behavior is unchanged | v1's own tests; the v1-versus-v2 comparisons |
| v1's speed is unchanged | The object code of each v1 function, compared before and after a port; the benchmarks in `Code/Bench` |
| v2 has no legacy modes | `hasLegacyModes`; the `rdmol` CI job's "Check that shared bodies read legacy switches through handles" step; comparisons against v1 with each legacy switch off, and of v2 with each switch on and off |
| Where v2 lacks a port, it raises rather than guessing | Tests that v2 raises wherever v1 would run the missing code |

## Costs

- **Upstream merges conflict by design.** An upstream fix to a v1 file whose body moved to `Shared/` conflicts on the next `master` merge, and resolving it means applying the fix to the shared body.
- **The handles grow with each port**, and a member added for one body must be added for each type.
- **Internal linkage gives each file that uses a body its own copy.** A body that runs another algorithm calls that algorithm's entry point through `MolHandle`, so each algorithm is built once per type, in its entry point's file. Only small helpers, such as FindStereo's center tests, are built into each file that calls them.
- **Templates are harder to read and debug** than plain functions.
- **A port keeps v1's structure** to keep v1's speed, so a shared body can't be restructured around `RDMol`'s flat arrays.

## What would change the design

- **Once v1's functions take `RDMol` and `ROMol` is retired**, the bodies need only `RDMol` and can be rewritten for flat arrays (README-v2.md's "Temporary code"). Retiring it removes the members in `V1ModelAtomHandleApi` and `V1ModelMolHandleApi`, and the body code that calls them.
- **If upstream won't carry `Shared/` in v1's tree**, the fallback is a v2 copy of each body, with a CI check that flags upstream changes to the v1 files that have copies.
- **If upstream wants legacy modes in v2**, `hasLegacyModes` becomes `true` for `RDMol` and its switch members read v1's switches, and the shared bodies build v1's legacy paths for v2 as they are.
- **If an algorithm's speed matters more for v2 than for v1**, it can move out of `Shared/` into a v2-only implementation, with the v1-versus-v2 comparisons kept as the guard.

