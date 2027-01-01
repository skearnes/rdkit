# Shared bodies: one algorithm for v1 and v2

This document describes how the `rdkit-v2` branch shares each algorithm between v1 and v2: the design, an example, the rules and their checks, the costs, and what would change it. [README-v2.md](README-v2.md) summarizes the branch.

## The decision

Each algorithm that both molecule types run has **one body, in v1's own source file**: upstream's function made a template over the molecule type. It reads and edits the molecule, its atoms, and its bonds through handles, `MolHandle<Mol>`, `AtomHandle<Mol>`, and `BondHandle<Mol>` (`Code/GraphMol/MolHandles.h`), which each molecule type specializes. The file defines an entry point for `ROMol` or `RWMol` and one for `RDMol`, and v1's header declares both as overloads.

```mermaid
flowchart LR
  v1user["MolOps::f(ROMol)"] --> body["f(MolHandle&lt;Mol&gt;)<br/>Code/GraphMol/F.cpp"]
  v2user["MolOps::f(RDMol)"] --> body
  body -->|"Mol = ROMol"| v1acc["handles for ROMol<br/>MolAccess.h"]
  body -->|"Mol = RDMol"| v2acc["handles for RDMol<br/>V2/MolAccess.h"]
```

The functions that read the value a query tests, such as `queryAtomAromatic`, are templates in `QueryOps.h`, in the namespace `QueryFunctions`. The functions that take `Atom` and `Bond` pointers forward to them under the same names: code passes those by address, which an overload for `RDMol` would make ambiguous.

## Why one body

- **A v2 copy of each algorithm** never conflicts with upstream changes to v1's file, but misses them without notice. In a shared body, upstream's change merges into the code that both types run.
- **A standalone v2 codebase** would duplicate most of v1's core and drift from v1's fixes.
- **NVIDIA's design, `ROMol` as a view over `RDMol` storage,** conflicts across the core files when merged into `master`, and ties `RDMol` to `ROMol`'s semantics.
- **Converting an `RDMol` to `ROMol`, running v1, and converting back** copies the molecule twice per call, and gives v2 none of `RDMol`'s speed or its thread-safety rule.

## Conventions

- **Upstream's text.** A handle has the members of the v1 class it stands for and dereferences to itself, so `atom->getIdx()` and `*atom` compile for both types. A body differs from upstream's only in its signature and where the types do.
- **Calls to other algorithms.** `MolHandle<Mol>` converts to `Mol &`, so `MolOps::symmetrizeSSSR(mol)` in a body picks the overload for its molecule type.
- **Members that v1 lacks** have names that say what they do, such as `stereoAtomSlot()`. `propString(key)` stands for v1's `getProp<std::string>(key)`, which a template would have to call as `atom->template getProp<std::string>(key)`. The concepts in `MolHandles.h` list the members, with those that exist only for v1's model in `V1ModelAtomHandleApi` and `V1ModelMolHandleApi`, and a `static_assert` checks each type's specializations against them.
- **Descriptors.** A handle holds the molecule and a descriptor: an `Atom*` or `Bond*` for `ROMol`, an index for `RDMol`. `ROMol` finds a bond by index in linear time, so bodies walk `mol.atomBonds(atom)` rather than indices.
- **v1's enums**, such as `Bond::BondType`, for both types.
- **The handles are v2's public atom API too.** `v2::AtomHandle` and `v2::BondHandle` name `RDMol`'s specializations, so a member added for a body becomes available to v2's callers.
- **v2's names.** `V2/MolOps.h` and the other `V2/` headers bring the `RDMol` overloads into `RDKit::v2` with `using` declarations.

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
unsigned int v2::numPiElectrons(const RDMol &mol, atomindex_t atomIndex) {
  return RDKit::numPiElectrons(
      Shared::MolHandle(mol).getAtomWithIdx(atomIndex));
}
```

The explicit valence is where the types differ: v1's includes the explicit-hydrogen count, which `RDMol` replaces with a fixed implicit count (README-v2.md's "Hydrogens"). v2's atom handle adds that fixed count in `getValence`, so the body sees the valence v1 would.

## Behavior that differs by type

From lightest to heaviest:

1. **A handle member** that each type implements its own way, such as `getValence`.
2. **A trait** tested with `if constexpr`. v2 has no legacy modes, so `MolHandle<Mol>::hasLegacyModes` is `true` for `ROMol` and `false` for `RDMol`, and `RDMol`'s entry point raises when asked for a legacy algorithm. Static members such as `useLegacyRingFinding()` read v1's switch for `ROMol` and are `false` for `RDMol`.
3. **Work in the entry point** before or after the body, such as the fingerprint generator's `assignStereo`, which labels an `RDMol`'s copy.
4. **A class template** that the body calls and the file specializes for `RDMol`, such as `HydrogenCounts` for `removeHs`, or a pair of overloads, such as `ensureCIPLabels`, where v1 assigns missing CIP labels to its `const` input and v2 raises.
5. **Separate code under `V2/`** that calls shared pieces, such as `V2/QueryOps.h`'s query classes.

Sharing pays while the types differ at a few call sites of a long body. It stops paying where each type would keep more of its own code than it shares, which is level 5.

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
- **A port keeps v1's structure** to keep v1's speed, so a shared body can't be restructured around `RDMol`'s flat arrays.

## What would change the design

- **Once v1's functions take `RDMol` and `ROMol` is retired**, the bodies need only `RDMol` and can be rewritten for flat arrays (README-v2.md's "Temporary code"). Retiring it removes the members in `V1ModelAtomHandleApi` and `V1ModelMolHandleApi`, and the body code that calls them.
- **If upstream won't take templates in v1's files**, the fallback is a v2 copy of each body, with a CI check that flags upstream changes to the v1 files that have copies.
- **If upstream wants legacy modes in v2**, `hasLegacyModes` becomes `true` for `RDMol` and its switch members read v1's switches, and the shared bodies build v1's legacy paths for v2 as they are.
- **If an algorithm's speed matters more for v2 than for v1**, it can move to a v2-only implementation under `V2/`, with the v1-versus-v2 comparisons kept as the guard.
