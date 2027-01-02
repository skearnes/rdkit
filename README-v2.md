# RDKit v2

The `rdkit-v2` branch of [skearnes/rdkit](https://github.com/skearnes/rdkit) moves RDKit onto a new base molecule type, `RDMol`, from NVIDIA's RDMol work. The plan is skearnes/rdkit#3, and `CLAUDE.md` describes how the work proceeds. This file summarizes what v2 adds and what to keep in mind when the work goes upstream to rdkit/rdkit. [README-rdmol.md](README-rdmol.md) lists what this branch changed in NVIDIA's code.

> [!IMPORTANT]
> **Open questions for upstream review**
>
> - **Raw pointers.** skearnes/rdkit#2 says to "only return unique or shared pointers". Some `RDMol` getters return raw pointers that own nothing, such as `getStereoGroups`, `getAtomMonomerInfo`, `getAtomQuery`, and `getConformerPositions`. Does the rule cover access that owns nothing?
> - **Legacy modes.** v2 has none (below). Upstream may want them.
> - **Parameter objects.** v2 takes v1's arguments in C++ and Python, so `MolToSmiles` takes either a `SmilesWriteParams` or v1's separate arguments for its fields, such as `kekuleSmiles=True`. Should v2 take only the object? If not, most Python arguments could become keyword-only, so that `MolToSmiles(mol, False, True)` cannot set flags by position. Either choice is separate from moving to `RDMol`.
> - **Python default.** When should `rdkit.Chem` become v2, and how long should v1 stay as `rdkit.V1`? `rdkit.V1` needs to be in a release before the switch, so that code can name v1 first.

## Overview

v1's molecule, `ROMol` (and `RWMol`), is a graph of `Atom` and `Bond` objects. v2's, `RDMol`, holds the same chemistry in flat arrays addressed by atom and bond index. The branch ports v1's algorithms to `RDMol` one at a time (skearnes/rdkit#14), working toward v1 itself adopting `RDMol`.

- **One body per algorithm.** v1 and v2 run the same code: a template over the molecule type in v1's own source file, built for both types, with an overload for `RDMol` in v1's header. [README-shared.md](README-shared.md) describes the design, and when an algorithm gets an `RDMol`-only version instead.
- **v2 runs on the `RDMol` itself.** v2 code never converts an `RDMol` to run v1 code on it.
- **v2 changes two rules.** Each atom holds one implicit-hydrogen count ([Hydrogens](#hydrogens)), and `const` methods are safe to call from several threads at once ([Threads](#threads)).
- **v2 has no legacy modes.** Where v1 keeps a legacy code path behind a global switch, such as `Chirality::setUseLegacyStereoPerception` or `MolOps::setUseLegacyRingFinding`, v2 ports only the path that v1 runs with the switch off, and never reads the switch.

## What v2 adds

In C++, v1 and v2 differ only in the molecule type, `ROMol` or `RDMol`, so `RDMol` and its overloads are in the `RDKit` namespace, in v1's headers and libraries. A type of `RDMol`'s own is named after it, such as `RDMolSubstanceGroup`. The `RDKit::v2` namespace is v1's newer parser API, whose functions return `RWMol`; `RDMolFromSmiles` and `RDMolFromMolBlock`, for example, are in `RDKit::v2::SmilesParse` and `RDKit::v2::FileParsers` beside them.

- `RDMol` (`Code/GraphMol/RDMol.h`): atoms and bonds as records addressed by index, with compressed adjacency lists, conformers in one buffer, and properties stored per property.
- Handles (`RDMol::AtomHandle` and `RDMol::BondHandle`, in `Code/GraphMol/RDMolAccess.h`): an atom or bond as its molecule and an index, with v1's member names. `RDMol`'s `atoms()`, `bonds()`, `atomNeighbors()`, and `atomBonds()` return them, and the shared bodies read and edit both molecule types through them.
- `RDMolReaction` (`Code/GraphMol/ChemReactions/Reaction.h`): a reaction whose templates are `RDMol`s, with `ChemicalReaction`'s members. `toRDMolReaction` copies one from a `ChemicalReaction`.
- `RDMolConformer` (`Code/GraphMol/RDMolConformer.h`): a conformer as its molecule and an index, which the conformer measurements take.
- `toRDMol` and `toRWMol` (`Code/GraphMol/RDMolConversion.h`): copies between the types that keep atom and bond order, and queries.
- Ports of v1's ring finding, sanitization, Kekulization, aromaticity, stereo cleanup and perception (also from coordinates and wedged bonds), adding and removing hydrogens, distance matrices, subgraph enumeration, canonical ranking, CIP labeling, fingerprint generators, molecular descriptors, substructure search, query adjustment, removing and replacing substructures, breaking bonds, chemical reactions, 2D coordinates, conformer measurements, alignment, the UFF and MMFF force fields, and SMILES, CXSMILES, SMARTS, mol block, and SD file writers. Each takes v1's arguments and gives v1's results, except that:
  - A v2 function never writes to a `const` molecule. What v1 stores on its input, such as the SMILES writers' output order, v2 returns. Where v1 would compute something on its input first, such as the CIP labels that the fingerprints' chirality options read, v2 raises `ValueErrorException`.
  - CoordGen does not draw an `RDMol`: `RDDepict::preferCoordGen` and `forceRDKit` have no effect. `RDDepict::ScopedBondLength` sets the bond length for one thread, where v1's Python functions change a global.
  - A v2 substructure search keeps the matches of recursive SMARTS to itself, where v1 stores them in the query behind a lock, so threads can share a query. An atom's own `Match` raises for a recursive query, and `useGenericMatchers` raises if a generic atom needs rings that have not been found.
- `rdkit.V2.Chem`: Python bindings ([Python](#python)).
- `Code/Bench/data`: NVIDIA's curated SMILES sets, on which the v2 tests compare each port with v1.

Bugs found in v1 along the way are filed as issues on the fork.

## Hydrogens

`RDMol` follows the hydrogen model in skearnes/rdkit#2:

- Explicit hydrogens are atoms in the graph; implicit hydrogens are the ones that are not. v1's stored explicit-hydrogen count has no counterpart.
- Each atom holds one implicit-hydrogen count, either computed from the valence model or fixed. `setNumImplicitHs(n)` fixes it at `n`, and `setImplicitHsFixed(false)` makes it computed again. A fixed count stays as set when the atom's bonds change, as a bracket atom's does in v1.
- `getAtomNumHs`, `getAtomDegree`, and `getAtomValence` take an `AtomEnums::NeighborType`: `EXPLICIT`, `IMPLICIT`, or `ALL`. The caller always names one, since v1's `getDegree` and `getTotalNumHs` leave out what `ALL` includes.
- Where v1 raises an atom's explicit-hydrogen count so that a hydrogen is not lost, v2 fixes the atom's count.
- The conversions map v1's `noImplicit` to and from a fixed count, so a v1 atom with explicit hydrogens but without `noImplicit` comes back from a round trip with `noImplicit` set. Its `AtomImplicitValence` query reads 0 in v2, where v1 gives the hydrogens it computes.

## Threads

`const` means safe to share across threads (skearnes/rdkit#2):

- Any number of threads may call `const` methods on one `RDMol` at once, as long as no thread calls a non-`const` method.
- Nothing behind a `const` method is computed lazily: caches are filled only by non-`const` calls such as `updatePropertyCache`.
- Ported v1 code that stores results on a `const` molecule takes a non-`const` `RDMol` or returns the result.
- CI checks this. The `rdmol` job fails on `mutable` or `const_cast` in v2's files, and the `rdmol-tsan` job runs the test cases tagged `[threads]` under ThreadSanitizer.

## Python

`rdkit.V2.Chem` binds `RDMol` and the ported functions with nanobind, under `rdkit.Chem`'s names (skearnes/rdkit#39). It is built by `-DRDK_BUILD_NANOBIND_WRAPPERS=ON`; there are no Boost.Python bindings. [README-v2-porting.md](README-v2-porting.md) shows how to port v1 code. The examples in both files run in CI.

```pycon
>>> from rdkit.V2 import Chem
>>> mol = Chem.MolFromSmiles("c1ccccc1O")
>>> mol.GetNumAtoms(), mol.GetNumBonds()
(7, 7)
>>> Chem.Kekulize(mol, clearAromaticFlags=True)
>>> Chem.MolToSmiles(mol, kekuleSmiles=True)
'OC1=CC=CC=C1'
```

`rdkit.V1` is another name for `rdkit`, for code that uses both versions: `rdkit.V1.Chem` is `rdkit.Chem`, the same module. Code that says `rdkit.V1` will keep its meaning if `rdkit.Chem` becomes v2. Compared with v1, where `ChemV1` is `rdkit.V1.Chem` and `ChemV2` is `rdkit.V2.Chem`:

- **Molecules come from v1's parsers.** `ChemV2.MolFromSmiles`, `MolFromMolBlock`, `MolFromMolFile`, and the SD file suppliers parse as v1's do, but sanitize and perceive stereo with v2, which has no legacy modes. `ChemV2.Mol(mol)` converts a `ChemV1.Mol`, and `ToV1()` converts back.
- **One hydrogen count.** `GetNumImplicitHs()` counts every hydrogen outside the graph, and `GetNumExplicitHs` and `GetNoImplicit` are gone.
- **Atoms, bonds, conformers, stereo groups, and substance groups are handles.** A `ChemV2.Atom`, for example, holds its molecule and an index, so it keeps the molecule alive, and two handles to the same item compare equal. `IsInRing` and `IsInRingSize` raise until the rings are found, where v1 finds them. `GetRingInfo()`, `GetMonomerInfo()`, and `GetMolSubstanceGroups()` return copies.
- **v1's types.** Enums, parameter classes, fingerprints, and exceptions are v1's Python types. Each v2 module exports the ones it uses, so `ChemV2.BondType` is `ChemV1.BondType`, and the enum values that v1 exports by name, such as `ChemV2.SANITIZE_ALL`.
- **Properties** have v1's methods, conversions, and errors. `_StereochemDone` and `__computedProps` are not among them, since v2 keeps what they hold outside its properties.
- **Functions release the GIL.** Calls that read a molecule run in parallel, and a call that changes it waits for them.
- **Inputs stay unchanged.** Where v1 stores results on a molecule it only reads, v2 leaves the molecule as it is. The SMILES and SMARTS writers' output order comes from `MolToSmilesWithOrder`, `MolToSmartsWithOrder`, and their fragment versions.
- **Arrays.** A `ChemV2.Mol` returns its adjacency lists, conformer positions, and per-atom and per-bond fields as new numpy arrays, which later edits to the molecule leave as they are.
- **Editing.** `ChemV2.Mol` has `RWMol`'s methods for adding, replacing, and removing atoms and bonds, and `ChemV2.Atom(6)` makes an atom to add. Removing an atom or bond shifts the indices of others, so an atom obtained before an atom was removed, or a bond obtained before either was, raises `RuntimeError` when used. So does a conformer or substance group obtained before one was removed, and a stereo group obtained before the groups were replaced or one was removed. A batch edit removes atoms and bonds when it ends.
- **Field values are checked.** Setting a charge, isotope, or other field to a number it cannot hold raises `TypeError`, where v1 stores a different number.
- **Pickles are v2's own.** `ToBinary`, `ChemV2.Mol(data)`, and `pickle` work as in v1, but neither version reads the other's pickles. Each raises `RuntimeError` for them.
- **Not bound yet:** conformers' properties and everything outside the ported functions. Use `ToV1()` for these.

## Branch-only files

Leave these out of pull requests to rdkit/rdkit:

- `README-v2.md`
- `README-shared.md`
- `README-rdmol.md`
- `CLAUDE.md`
- `.github/workflows/rdkit-v2.yml`

## Fork settings

- A ruleset protects `rdkit-v2`: changes arrive by pull request, and the `rdmol`, `rdmol-tsan`, and `rdmol-python` jobs in `rdkit-v2.yml` must pass. The ruleset names the checks by job name, so renaming a job means updating the ruleset.
- The full `Build and test` workflow is disabled on the fork. `gh workflow enable "Build and test" --repo skearnes/rdkit` turns it back on.
- Auto-merge and issues are enabled on the fork.

## Temporary code

Once v1's functions take `RDMol` and `ROMol` is retired, remove the conversions, the tests' comparisons with v1, `rdkit.V1`, v1's handle specializations (`Code/GraphMol/MolAccess.h`), and `ROMol`'s versions of types that `RDMol` has its own of, such as `SubstanceGroup`. The shared bodies then need only `RDMol`.

## Merging

- Squash pull requests into `rdkit-v2`, except one that copies more of NVIDIA's code. That one takes a merge commit, so the verbatim copy stays separate from the changes to it.
- Bring rdkit/rdkit `master` into `rdkit-v2` through a pull request too, with a merge commit. A squash would drop `master`'s history, and the next merge would conflict with the same changes again.
