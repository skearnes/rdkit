# RDKit v2

This branch moves RDKit onto a new base molecule type, `RDMol`, taken from NVIDIA's RDMol work, and then retires `ROMol`. It evolves v1 rather than breaking from it. The guiding principles are in skearnes/rdkit#2 and the plan is in skearnes/rdkit#3.

## Branches

- `rdkit-v2` on skearnes/rdkit is cut from rdkit/rdkit `master` and protected: changes reach it by pull request from feature branches.
- Pull requests go upstream to rdkit/rdkit from here. `README-v2.md` tracks what to keep in mind when they do, such as the branch-only files to leave out; add to it whenever a change creates something new to remember.
- `.github/workflows/rdkit-v2.yml` builds and tests only the RDMol targets, with a ccache seeded from `rdkit-v2`, once as is and once under ThreadSanitizer. Add new v2 tests to it.
- Plans live as issues on skearnes/rdkit, not as files in the repository: one issue per piece of work, with its tasks as checkboxes, linked from skearnes/rdkit#3. Tick tasks and edit the issue as the work proceeds and the plan changes.

## Code

- New code goes in new files in the existing tree, in the `RDKit::v2` namespace: `Code/GraphMol/RDMol.h`, `Code/GraphMol/RDMolSubstanceGroup.h`, `Code/RDGeneral/PropToken.h`.
- Leave existing v1 code alone, apart from the CMake lines that build the new files, until v1 is ready to accept `RDMol`.
- Where v2 needs its own version of a v1 type, define it in `RDKit::v2` (as `RDKit::v2::SubstanceGroup` does) rather than editing v1's.
- Reuse v1 definitions that need no change, such as `RingInfo`, `StereoGroupType`, and `ConformerException`, by including their headers, so `RDMol` and `ROMol` share them.
- `RDMol` counts hydrogens as `README-v2.md`'s "Hydrogens" section describes, not as v1 does: one implicit-hydrogen count per atom, computed or fixed, and `NeighborType` on `getAtomNumHs`, `getAtomDegree`, and `getAtomValence`. Ported v1 code that raises an atom's explicit-hydrogen count fixes the atom's count instead.
- `const` means safe to share across threads, as `README-v2.md`'s "Threads" section describes: no `mutable`, no `const_cast`, and nothing computed lazily behind a `const` method. Ported v1 code that stores results on a `const` molecule takes a non-`const` `RDMol` or returns the result.
- `RDMol` carries no `ROMol` compatibility layer. `toRDMol` and `toRWMol` (`Code/GraphMol/RDMolConversion.h`) convert between the two until v1 functions accept both; then `ROMol` is retired. Keep them carrying everything `RDMol` holds, and extend `catch_rdmol_conversion.cpp` when `RDMol` gains something new.

## Why not the alternatives

- A standalone v2 codebase that copies what it needs would duplicate most of v1's core unchanged, and every algorithm ported later would diverge from v1's fixes.
- NVIDIA's design makes `ROMol` a view over `RDMol` storage. Merging that branch into `master` conflicts across the core files, and it ties `RDMol` to `ROMol`'s semantics.

## NVIDIA's RDMol work

Neither upstream pull request merged; the stale bot closed both.

- rdkit/rdkit#9059, "New RDMol flat-array backend" (Max Rietmann and Matthias Noack, building on Nia Dickson's work). Branch `rietmann-nv/rdkit:minimal_rdmol_merge_master_rdkit_fixed`. Porting guide: `Docs/Code/PortingToRDMol.md` on that branch.
- `rietmann-nv/rdkit:rdmol_upload` is a superset of #9059's branch and the one to copy from. It adds Kevin Boyd's `RDMol` ports of `sanitizeMol`, `Kekulize`, `removeHs`, `setAromaticity`, and `SmilesToMol`, plus RDMol-versus-ROMol benchmarks under `Code/Bench/`. The code here comes from commit `536ad1acb9c2f374738c2144f149088e3e722299`.
- rdkit/rdkit#8591, "Replacing core GraphMol data structures with RDMol" (Nia Dickson), is the earlier draft, on `ndickson-nvidia/rdkit:minimal_rdmol`.
- `master` and `rdmol_upload` each flattened ring storage on their own (`master`'s `RingInfo` rewrite in rdkit/rdkit#9477, `RDMol`'s `RingInfoCache`). `RDMol` here holds `master`'s `RingInfo`; `README-v2.md` lists what that changes for NVIDIA's ring code. `master` also moved SSSR to RingDecomposerLib (rdkit/rdkit#9105) while `RDMol` ported the older Figueras algorithm.
- Review questions open on #9059 from Dave Cosgrove: benchmarks that justify the struct-of-arrays layout, whether the gains hold across platforms and reach Python callers, and whether properties, atoms, bonds, and stereo groups all need it.

Copy code from NVIDIA's branch verbatim, in a commit that names the source repository, commit, and paths, and change it in later commits.

## Building and testing

A C++-only build with tests:

```bash
cmake -S . -B build/cpp -G Ninja -DCMAKE_PREFIX_PATH=<conda environment> -DCMAKE_BUILD_TYPE=Debug -DRDK_BUILD_PYTHON_WRAPPERS=OFF -DRDK_BUILD_CPP_TESTS=ON -DRDK_INSTALL_INTREE=OFF
ninja -C build/cpp rdmolCatch
build/cpp/Code/GraphMol/rdmolCatch
```
