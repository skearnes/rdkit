# RDKit v2

This branch moves RDKit onto a new base molecule type, `RDMol`, taken from NVIDIA's RDMol work, and then retires `ROMol`. It evolves v1 rather than breaking from it. The guiding principles are in skearnes/rdkit#2 and the plan is in skearnes/rdkit#3.

## Branches

- `rdkit-v2` on skearnes/rdkit is cut from rdkit/rdkit `master` and protected: changes reach it by pull request from feature branches.
- Pull requests go upstream to rdkit/rdkit from here. `README-v2.md` tracks what to keep in mind when they do, such as the branch-only files to leave out. Keep it, `README-shared.md`, and `README-v2-porting.md` short: add a rule or a one-line fact, not lists of files, functions, or edge cases, which the pull requests show.
- `.github/workflows/rdkit-v2.yml` builds and tests the RDMol targets, with a ccache seeded from `rdkit-v2`. The `rdmol` job runs every v2 test and v1's tests of the algorithms v1 and v2 share (`V1_TESTS`). The `rdmol-tsan` job runs the v2 test cases that start threads under ThreadSanitizer, which can report races only between threads: the cases tagged `[threads]` in the suites in `THREADED_TESTS`. Add new v2 tests to the `rdmol` job, and v1's tests of each algorithm that comes to share its body to `V1_TESTS`. Tag a v2 test case that starts threads `[threads]` and add its suite to `THREADED_TESTS`. Link each new Catch2 suite for `RDMol` with `threadsTagCatch` (`Code/GraphMol/catch_threads_tag.cpp`), which fails a case that starts a thread without the tag.
- `.github/workflows/asan.yml` and `ubsan.yml` run every C++ and Python test under AddressSanitizer and UndefinedBehaviorSanitizer on each pull request to `rdkit-v2`. A test case there can take many times as long as in a release build, so compute what a `CAPTURE` or `INFO` prints outside the inner loops: Catch2 evaluates it on every pass.
- Plans live as issues on skearnes/rdkit, not as files in the repository: one issue per piece of work, with its tasks as checkboxes, linked from skearnes/rdkit#3. Tick tasks and edit the issue as the work proceeds and the plan changes.

## Code

- "v1" means `ROMol` and "v2" means `RDMol`: the molecule type is the only difference, so C++ has no `v2` namespace or directory of its own. `RDMol`'s types and functions are in `RDKit`, in files named after `RDMol` beside v1's: `Code/GraphMol/RDMol.h`, `Code/GraphMol/RDMolSubstanceGroup.h`, and `catch_rdmol_*.cpp` for the tests. Python keeps the distinction, as `rdkit.V2.Chem` in `nbWrap/v2/`, since `rdkit.Chem.Mol` can name only one type. Tests and examples that use both versions import `rdkit.V1.Chem` as `ChemV1` and `rdkit.V2.Chem` as `ChemV2`.
- `RDKit::v2` is v1's newer parser API, whose functions return `RWMol`. `RDMolFromSmiles` and `RDMolFromSmarts` sit beside `MolFromSmiles` in `RDKit::v2::SmilesParse`. Put nothing else of this branch's there.
- v1 and v2 share one body for each algorithm rather than v2 keeping a copy. The body stays in v1's own `.cpp` file, with upstream's text, as a template over `MolHandle<Mol>`, `AtomHandle<Mol>`, and `BondHandle<Mol>` (`Code/GraphMol/MolHandles.h`) that the file builds for `ROMol` or `RWMol` and for `RDMol`. The file includes `MolAccess.h` and `RDMolAccess.h`. v1's header declares an overload for `RDMol` beside each function, documenting where it differs. Change upstream's lines only where the types require it, and check with `git diff` against upstream's file. Where the Python wrappers in `Wrap/` and `nbWrap/` bind the function by its bare name, cast it to the `ROMol` overload's type.
- The functions that read the value a query tests, such as `queryAtomAromatic`, are templates in `QueryOps.h`, in the namespace `QueryFunctions`. The functions that take `Atom` and `Bond` pointers forward to them under the same names: code passes those by address, which an overload for `RDMol` would make ambiguous.
- Where the molecule types mean different things, v1's file declares a class template and specializes it for `RDMol`, as `HydrogenCounts` in `AddHs.cpp` does. Code that only `RDMol` needs goes in the files named after it. Replace a shared body with an `RDMol`-only version only when a benchmark meets `README-shared.md`'s criteria. `README-shared.md` explains the design with examples, and lists its costs and what would change it.
- v2 code runs on the `RDMol` itself, not on a `toRWMol` copy.
- v1's behavior and speed stay as they are. Keep the v1 body's structure and the order of its calls, and compare `Code/Bench/molops.cpp`'s benchmarks of each shared function before and after, in a Release build.
- Leave other v1 code alone, apart from the overloads for `RDMol` and the CMake lines that build new files.
- Port only the path that v1 runs with a legacy switch off (`Chirality::getUseLegacyStereoPerception`, `MolOps::getUseLegacyRingFinding`), and never read the switch in v2; compare against v1 with the switch off. A shared body tests `MolHandle<Mol>::hasLegacyModes` with `if constexpr`, so v2 builds no legacy code. `README-v2.md`'s overview states the rule.
- Where `RDMol` needs its own version of a v1 type, or of a function whose arguments do not tell the two apart, name it after `RDMol` (`RDMolSubstanceGroup`) rather than editing v1's. Where v1's function returns a raw pointer to a new object, the version that returns a `std::unique_ptr` has a name of its own, as `makeMorganGenerator` does beside `getMorganGenerator`.
- Reuse v1 definitions that need no change, such as `RingInfo`, `StereoGroupType`, and `ConformerException`, by including their headers, so `RDMol` and `ROMol` share them.
- `RDMol` counts hydrogens as `README-v2.md`'s "Hydrogens" section describes, not as v1 does: one implicit-hydrogen count per atom, computed or fixed, and `NeighborType` on `getAtomNumHs`, `getAtomDegree`, and `getAtomValence`. Ported v1 code that raises an atom's explicit-hydrogen count fixes the atom's count instead.
- `const` means safe to share across threads, as `README-v2.md`'s "Threads" section describes: no `mutable`, no `const_cast`, and nothing computed lazily behind a `const` method. Ported v1 code that stores results on a `const` molecule takes a non-`const` `RDMol` or returns the result.
- `RDMol` carries no `ROMol` compatibility layer. `toRDMol` and `toRWMol` (`Code/GraphMol/RDMolConversion.h`) convert between the two until v1 functions accept both; then `ROMol` is retired. Keep them carrying everything `RDMol` holds, and extend `catch_rdmol_conversion.cpp` when `RDMol` gains something new.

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
