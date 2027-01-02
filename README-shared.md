# Shared bodies: one algorithm for v1 and v2

This document describes how the `rdkit-v2` branch shares each algorithm between v1 and v2: the design, an example, the rules and their checks, the costs, and what would change it. [README-v2.md](README-v2.md) summarizes the branch.

## The decision

Each algorithm that both molecule types run has **one body, in v1's own source file**: upstream's function made a template over the molecule type. It reads and edits the molecule, its atoms, and its bonds through handles, `MolHandle<Mol>`, `AtomHandle<Mol>`, and `BondHandle<Mol>` (`Code/GraphMol/MolHandles.h`), which each molecule type specializes. The file defines an entry point for `ROMol` or `RWMol` and one for `RDMol`, and v1's header declares both as overloads.

```mermaid
flowchart LR
  v1user["MolOps::f(ROMol)"] --> body["f(MolHandle&lt;Mol&gt;)<br/>Code/GraphMol/F.cpp"]
  v2user["MolOps::f(RDMol)"] --> body
  body -->|"Mol = ROMol"| v1acc["handles for ROMol<br/>MolAccess.h"]
  body -->|"Mol = RDMol"| v2acc["handles for RDMol<br/>RDMolAccess.h"]
```

An algorithm gets [a version of its own for `RDMol`](#when-rdmol-gets-its-own-version) only when a benchmark shows that it pays.

The functions that read the value a query tests, such as `queryAtomAromatic`, are templates in `QueryOps.h`, in the namespace `QueryFunctions`. The functions that take `Atom` and `Bond` pointers forward to them under the same names: code passes those by address, which an overload for `RDMol` would make ambiguous.

## Why one body

- **A v2 copy of each algorithm** never conflicts with upstream changes to v1's file, but misses them without notice. In a shared body, upstream's change merges into the code that both types run. Between NVIDIA's branch point (2026-05-22) and the last merge of `master` (2026-12-30), upstream made 71 commits to the 54 v1 files that build code for `RDMol`, many of them bug fixes. One of them replaced the SSSR algorithm (rdkit/rdkit#9105) a month after NVIDIA's snapshot, so NVIDIA's port of ring finding was already out of date when this branch needed it (skearnes/rdkit#16).
- **A standalone v2 codebase** would duplicate most of v1's core and drift from v1's fixes.
- **NVIDIA's design, `ROMol` as a view over `RDMol` storage,** conflicts across the core files when merged into `master`, and ties `RDMol` to `ROMol`'s semantics.
- **Converting an `RDMol` to `ROMol`, running v1, and converting back** copies the molecule twice per call, and gives v2 none of `RDMol`'s speed or its thread-safety rule.

## Conventions

- **Upstream's text.** A handle has the members of the v1 class it stands for and dereferences to itself, so `atom->getIdx()` and `*atom` compile for both types. A body differs from upstream's only in its signature and where the types do.
- **Calls to other algorithms.** `MolHandle<Mol>` converts to `Mol &`, so `MolOps::symmetrizeSSSR(mol)` in a body picks the overload for its molecule type.
- **Members that v1 lacks** have names that say what they do, such as `stereoAtomSlot()`. `propString(key)` stands for v1's `getProp<std::string>(key)`, which a template would have to call as `atom->template getProp<std::string>(key)`. The concepts in `MolHandles.h` list the members, with those that exist only for v1's model in `V1ModelAtomHandleApi` and `V1ModelMolHandleApi`, and a `static_assert` checks each type's specializations against them.
- **Descriptors.** A handle holds the molecule and a descriptor: an `Atom*` or `Bond*` for `ROMol`, an index for `RDMol`. `ROMol` finds a bond by index in linear time, so bodies walk `mol.atomBonds(atom)` rather than indices.
- **v1's enums**, such as `Bond::BondType`, for both types.
- **The handles are v2's public atom API too.** `RDMol::AtomHandle` and `RDMol::BondHandle` name `RDMol`'s specializations, so a member added for a body becomes available to v2's callers.

## Example

`numPiElectrons` in upstream's `Code/GraphMol/Atom.cpp`:

```cpp
unsigned int numPiElectrons(const Atom &atom) {
  unsigned int res = 0;
  if (atom.getIsAromatic()) {
  ...
    const auto &mol = atom.getOwningMol();
    for (const auto bond : mol.atomBonds(&atom)) {
      if (bond->getValenceContrib(&atom) != 0.0) {
```

and on this branch, where the signature and the lines that take the atom's address or its molecule change:

```cpp
template <class Mol>
unsigned int numPiElectrons(Shared::AtomHandle<Mol> atom) {
  unsigned int res = 0;
  if (atom.getIsAromatic()) {
  ...
    const Shared::MolHandle mol(atom.mol());
    for (const auto bond : mol.atomBonds(atom)) {
      if (bond->getValenceContrib(atom) != 0.0) {
  ...
}
unsigned int numPiElectrons(const RDMol &mol, atomindex_t atomIndex) {
  return numPiElectrons(Shared::MolHandle(mol).getAtomWithIdx(atomIndex));
}
```

The explicit valence is where the types differ: v1's includes the explicit-hydrogen count, which `RDMol` replaces with a fixed implicit count (README-v2.md's "Hydrogens"). v2's atom handle adds that fixed count in `getValence`, so the body sees the valence v1 would.

## Behavior that differs by type

From lightest to heaviest:

1. **A handle member** that each type implements its own way, such as `getValence`.
2. **A trait** tested with `if constexpr`. v2 has no legacy modes, so `MolHandle<Mol>::hasLegacyModes` is `true` for `ROMol` and `false` for `RDMol`, and `RDMol`'s entry point raises when asked for a legacy algorithm. Static members such as `useLegacyRingFinding()` read v1's switch for `ROMol` and are `false` for `RDMol`.
3. **Work in the entry point** before or after the body, such as the fingerprint generator's `assignStereo`, which labels an `RDMol`'s copy.
4. **A class template** that the body calls and the file specializes for `RDMol`, such as `HydrogenCounts` for `removeHs`, or a pair of overloads, such as `ensureCIPLabels`, where v1 assigns missing CIP labels to its `const` input and v2 raises.
5. **Separate code in a file named after `RDMol`** that calls shared pieces, such as `RDMolQueries.h`'s query classes, `RDMolRecursiveMatches.h`, which holds a search's matches of recursive SMARTS, and `RDMolPickler.cpp`.

Sharing pays while the types differ at a few call sites of a long body. It stops paying where each type would keep more of its own code than it shares, which is level 5.

## When `RDMol` gets its own version

Every algorithm starts as a shared body. An `RDMol`-only version replaces it when:

- **A benchmark shows a gain that users would notice**, in work such as parsing or searching rather than in one fast step of it.
- **The gain needs `RDMol`'s layout.** If a better algorithm gives most of the gain on `ROMol` too, it belongs in the shared body, and in rdkit/rdkit first, so that upstream's text and the body stay the same.
- **The v1-versus-v2 comparisons stay**, since upstream's changes no longer reach `RDMol`.

Starting shared keeps the choice open. Giving `RDMol` its own version later replaces the code behind one overload and changes no caller. Going from two versions to one means finding and settling every difference between them.

### Measurements

Shared code costs `RDMol` little speed, and the one algorithm rewritten as a test got faster on both types:

| Question | Result |
|---|---|
| Is the shared code slow on `RDMol`? | No. Of 19 operations, 14 take 0.81 to 1.08 times as long on `RDMol` as on `ROMol`, and the other 5 take less, down to 0.45 for `setConjugation`. `sanitizeMol` takes 22.2 µs, against 23.8 on `ROMol`. |
| Are NVIDIA's hand-written ports, as this branch adapted them, faster? | One of three, slightly. `setAromaticity`: 1.99 µs, against 1.71 µs shared. `setConjugation`: 0.51 against 0.54 µs. `setHybridization`: 0.24 against 0.22 µs. |
| Does a faster algorithm need `RDMol`? | Not always. A Morgan fingerprint rewritten to use a few buffers, in place of about 700 allocations, went from 14.5 to 3.0 µs on `ROMol` and from 14.6 to 2.4 µs on `RDMol`, with the same bits (skearnes/rdkit#191). |

These are times per molecule for 300 molecules from `Code/Bench/data` (`rings_2`, `rings_4`, and `rings_6`), averaging 36 atoms, on one thread of an Apple M5 Pro on 2027-01-01, at skearnes/rdkit#192 with v1's legacy modes off. They cover three ports and one rewrite. The rewrite supports only the default options, so its gain is an upper bound.

### Pickling

Pickling had its own version from the start. `RDMol`'s format follows its arrays, and neither type reads the other's pickles, so the two share only the code for queries, monomer information, and property values. An `RDMol` takes 1.3 µs to write and 1.4 µs to read, against 4.9 and 5.1 µs for an `ROMol`, with the same molecules, machine, and date as above, at skearnes/rdkit#190.

### Parsing

`RDMolFromSmiles` parses into an `ROMol`, converts it, and then removes hydrogens, sanitizes, and perceives stereo on the `RDMol`. Parsing takes 8.8 µs and converting 1.0, of 52.7 in all, so a grammar that built an `RDMol` directly could save only part of those 9.8 µs. Finding ring families and ranking atoms take about a fifth of the time each, and their bodies are shared. These are for the same molecules, machine, and date as above, at skearnes/rdkit#193.

## Rules, and what checks them

| Rule | Check |
|---|---|
| No writes behind `const` in v2 or in a body it shares | The `rdmol` CI job's "Check for writes behind const" step; the `rdmol-tsan` job runs the test cases tagged `[threads]` under ThreadSanitizer |
| v1's behavior is unchanged | v1's own tests; the v1-versus-v2 comparisons |
| v1's speed is unchanged | The benchmarks in `Code/Bench`, before and after |
| v2 has no legacy modes | `hasLegacyModes`; comparisons against v1 with each legacy switch off, and of v2 with each switch on and off |
| Where v2 lacks a port, it raises rather than guessing | Tests that v2 raises wherever v1 would run the missing code |

## Costs

- **v1's files name `RDMol`**, in the overloads and in the bodies' second build, so v1 doesn't build without v2.
- **An overload makes the function's bare name ambiguous** where code takes its address, as `m.def("FastFindRings", MolOps::fastFindRings)` does. The Python wrappers cast it to the `ROMol` overload's type, and so must code outside RDKit.
- **The handles grow with each port**, and a member added for one body must be added for each type.
- **Templates are harder to read and debug** than plain functions.
- **A shared body keeps v1's structure**, so that upstream's changes merge and v1 keeps its speed. Code written around `RDMol`'s flat arrays needs [a version of its own](#when-rdmol-gets-its-own-version).

## What would change the design

- **Once v1's functions take `RDMol` and `ROMol` is retired**, the bodies need only `RDMol` and can be rewritten for flat arrays (README-v2.md's "Temporary code"). Retiring it removes the members in `V1ModelAtomHandleApi` and `V1ModelMolHandleApi`, and the body code that calls them.
- **If upstream won't take templates in v1's files**, the fallback is a v2 copy of each body, with a CI check that flags upstream changes to the v1 files that have copies.
- **If upstream wants legacy modes in v2**, `hasLegacyModes` becomes `true` for `RDMol` and its switch members read v1's switches, and the shared bodies build v1's legacy paths for v2 as they are.
