# RDKit v2

This branch moves RDKit onto a new base molecule type, `RDMol`, taken from NVIDIA's RDMol work, and then retires `ROMol`. It evolves v1 rather than breaking from it. The guiding principles are in skearnes/rdkit#2 and the plan is in skearnes/rdkit#3.

## Branches

- `rdkit-v2` on skearnes/rdkit is cut from rdkit/rdkit `master` and protected: changes reach it by pull request from feature branches.
- Pull requests go upstream to rdkit/rdkit from here. `README-v2.md` tracks what to keep in mind when they do, such as the branch-only files to leave out. Keep it, `README-shared.md`, and `README-v2-porting.md` short: add a rule or a one-line fact, not lists of files, functions, or edge cases, which the pull requests show.
- `.github/workflows/rdkit-v2.yml` builds and tests the RDMol targets, with a ccache seeded from `rdkit-v2`. The `rdmol` job runs every v2 test and v1's tests of the algorithms v1 and v2 share (`V1_TESTS`). The `rdmol-tsan` job runs the v2 test cases that start threads under ThreadSanitizer, which can report races only between threads: the cases tagged `[threads]` in the suites in `THREADED_TESTS`. Add new v2 tests to the `rdmol` job, and v1's tests of each algorithm that comes to share its body to `V1_TESTS`. Tag a v2 test case that starts threads `[threads]` and add its suite to `THREADED_TESTS`. Link each new v2 Catch2 suite with `v2CatchThreadsTag` (`Code/GraphMol/V2/catch_threads_tag.cpp`), which fails a case that starts a thread without the tag.
- `.github/workflows/asan.yml` and `ubsan.yml` run every C++ and Python test under AddressSanitizer and UndefinedBehaviorSanitizer on each pull request to `rdkit-v2`. A test case there can take many times as long as in a release build, so compute what a `CAPTURE` or `INFO` prints outside the inner loops: Catch2 evaluates it on every pass.
- Plans live as issues on skearnes/rdkit, not as files in the repository: one issue per piece of work, with its tasks as checkboxes, linked from skearnes/rdkit#3. Tick tasks and edit the issue as the work proceeds and the plan changes.

## Code

- New types go in new files in the `RDKit::v2` namespace, in a `V2/` directory beside the v1 directory they pair with: `Code/GraphMol/V2/RDMol.h`, `Code/GraphMol/V2/SubstanceGroup.h`. `Code/GraphMol/V2/` is built into `GraphMol`; every other `V2/` directory builds its own library on top of the v1 one, such as `SmilesParseV2`, `SubgraphsV2`, and `FingerprintsV2`.
- v1 names nothing from v2: no v1 file includes a `V2/` header or names `RDMol`, `AtomEnums`, `BondEnums`, or `v2::detail`. The `rdmol` job checks this. `Kekulize.cpp` and its declarations in `MolOps.h` are exceptions, as a trial of keeping each body in v1's file (`README-shared.md`).
- v1 and v2 share one body for each algorithm rather than v2 keeping a copy. The body is a template over the molecule type in a header in `Code/GraphMol/Shared/`, or in the `Shared/` directory beside the v1 directory it comes from (`Code/GraphMol/Subgraphs/Shared/`, `Code/GraphMol/Fingerprints/Shared/`, `Code/GraphMol/CIPLabeler/Shared/`), in an unnamed namespace so the compiler can inline it into each entry point, and reads and writes the molecule, its atoms, and its bonds through `MolHandle<Mol>`, `AtomHandle<Mol>`, and `BondHandle<Mol>` (`Shared/MolHandles.h`), using v1's enums. v1's file includes `MolAccess.h`, builds the body for `ROMol`, and defines v1's entry point; the file of the same name in `V2/` includes `V2/MolAccess.h`, builds it for `RDMol`, and defines v2's (`ConjugHybrid.cpp`, `AddHs.cpp`, `FindRings.cpp`, `MolOps.cpp`, `Aromaticity.cpp`, `Chirality.cpp`, `Atropisomers.cpp`, `Matrices.cpp`, `new_canon.cpp`, `Subgraphs/Subgraphs.cpp`, `Fingerprints/FingerprintGenerator.cpp`, `Fingerprints/MorganGenerator.cpp`, `Fingerprints/RDKitFPGenerator.cpp`, `CIPLabeler/CIPLabeler.cpp`, whose v2 entry point is in `CIPLabeler/V2/`). Where the molecule types mean different things, the shared header declares a class template that each file specializes, as `HydrogenCounts` does for `removeHs`'s hydrogen counts. `README-shared.md` explains the design with examples, and lists its costs and what would change it.
- v2 code runs on the `RDMol` itself, not on a `toRWMol` copy.
- v1's behavior and speed stay as they are. Keep the v1 body's structure and the order of its calls, and compare `Code/Bench/molops.cpp`'s benchmarks of each shared function before and after, in a Release build.
- Leave other v1 code alone, apart from the CMake lines that build the new files.
- Port only the path that v1 runs with a legacy switch off (`Chirality::getUseLegacyStereoPerception`, `MolOps::getUseLegacyRingFinding`), and never read the switch in v2; compare against v1 with the switch off. A shared body tests `MolHandle<Mol>::hasLegacyModes` with `if constexpr`, so v2 builds no legacy code. `README-v2.md`'s overview states the rule.
- Where v2 needs its own version of a v1 type, define it in `RDKit::v2` (as `RDKit::v2::SubstanceGroup` does) rather than editing v1's.
- Reuse v1 definitions that need no change, such as `RingInfo`, `StereoGroupType`, and `ConformerException`, by including their headers, so `RDMol` and `ROMol` share them.
- `RDMol` counts hydrogens as `README-v2.md`'s "Hydrogens" section describes, not as v1 does: one implicit-hydrogen count per atom, computed or fixed, and `NeighborType` on `getAtomNumHs`, `getAtomDegree`, and `getAtomValence`. Ported v1 code that raises an atom's explicit-hydrogen count fixes the atom's count instead.
- `const` means safe to share across threads, as `README-v2.md`'s "Threads" section describes: no `mutable`, no `const_cast`, and nothing computed lazily behind a `const` method. Ported v1 code that stores results on a `const` molecule takes a non-`const` `RDMol` or returns the result.
- `RDMol` carries no `ROMol` compatibility layer. `toRDMol` and `toRWMol` (`Code/GraphMol/V2/RDMolConversion.h`) convert between the two until v1 functions accept both; then `ROMol` is retired. Keep them carrying everything `RDMol` holds, and extend `catch_rdmol_conversion.cpp` when `RDMol` gains something new.

## Why not the alternatives

- A standalone v2 codebase that copies what it needs would duplicate most of v1's core unchanged, and every algorithm ported later would diverge from v1's fixes.
- v2 copies of individual v1 algorithms never conflict with upstream changes to v1's files, but they miss those changes without notice. A shared body turns each such change into a conflict when `master` merges in.
- NVIDIA's design makes `ROMol` a view over `RDMol` storage. Merging that branch into `master` conflicts across the core files, and it ties `RDMol` to `ROMol`'s semantics.

## NVIDIA's RDMol work

Neither upstream pull request merged; the stale bot closed both.

- rdkit/rdkit#9059, "New RDMol flat-array backend" (Max Rietmann and Matthias Noack, building on Nia Dickson's work). Branch `rietmann-nv/rdkit:minimal_rdmol_merge_master_rdkit_fixed`. Porting guide: `Docs/Code/PortingToRDMol.md` on that branch.
- `rietmann-nv/rdkit:rdmol_upload` is a superset of #9059's branch and the one to copy from. It adds Kevin Boyd's `RDMol` ports of `sanitizeMol`, `Kekulize`, `removeHs`, `setAromaticity`, and `SmilesToMol`, plus RDMol-versus-ROMol benchmarks under `Code/Bench/`. The code here comes from commit `536ad1acb9c2f374738c2144f149088e3e722299`.
- rdkit/rdkit#8591, "Replacing core GraphMol data structures with RDMol" (Nia Dickson), is the earlier draft, on `ndickson-nvidia/rdkit:minimal_rdmol`.
- `master` and `rdmol_upload` each flattened ring storage on their own (`master`'s `RingInfo` rewrite in rdkit/rdkit#9477, `RDMol`'s `RingInfoCache`). `RDMol` here holds `master`'s `RingInfo`, so NVIDIA's ring code goes through `RingInfo`'s API when it is ported; check where the two differ, such as the ring size they give an atom in no ring. `master` also moved SSSR to RingDecomposerLib (rdkit/rdkit#9105) while `RDMol` ported the older Figueras algorithm.
- Review questions open on #9059 from Dave Cosgrove: benchmarks that justify the struct-of-arrays layout, whether the gains hold across platforms and reach Python callers, and whether properties, atoms, bonds, and stereo groups all need it.

A shared body starts from v1's code, with NVIDIA's port as a guide to where `RDMol` differs. Code taken from NVIDIA's branch is copied verbatim, in a commit that names the source repository, commit, and paths, and changed in later commits. Each pull request that changes NVIDIA's code adds a one-line entry to `README-rdmol.md`, under its design changes, additions, or fixes, naming the pull request.

## Building and testing

A C++-only build with tests:

```bash
cmake -S . -B build/cpp -G Ninja -DCMAKE_PREFIX_PATH=<conda environment> -DCMAKE_BUILD_TYPE=Debug -DRDK_BUILD_PYTHON_WRAPPERS=OFF -DRDK_BUILD_CPP_TESTS=ON -DRDK_INSTALL_INTREE=OFF
ninja -C build/cpp rdmolCatch
build/cpp/Code/GraphMol/rdmolCatch
```
