# RDKit v2

The `rdkit-v2` branch of [skearnes/rdkit](https://github.com/skearnes/rdkit) moves RDKit onto a new base molecule type, `RDMol`, from NVIDIA's RDMol work. The plan is skearnes/rdkit#3, and `CLAUDE.md` describes how the work proceeds. This file summarizes what v2 adds and tracks what to keep in mind when the branch's work goes upstream to rdkit/rdkit.

## What v2 adds

Everything is in new files, in the `RDKit::v2` namespace; v1 code is unchanged.

- `RDMol` (`Code/GraphMol/RDMol.{h,cpp}`): a molecule stored in flat arrays rather than as a graph of `Atom` and `Bond` objects.
  - Atoms and bonds are `AtomData` and `BondData` records addressed by index, with each atom's bonds and neighbors in compressed adjacency arrays.
  - Conformer coordinates share one buffer. Conformer IDs and 2D flags are stored only once some conformer's ID differs from its index or a conformer is 2D.
  - Atom and bond properties are per-property arrays, typed for scalars, named by `PropToken`; molecule properties hold one value each.
  - It also holds ring information (v1's `RingInfo`), stereo groups (`StereoGroups`), substance groups, monomer information, bookmarks, and atom and bond queries.
- `RDKit::v2::SubstanceGroup` (`Code/GraphMol/RDMolSubstanceGroup.{h,cpp}`): substance groups owned by an `RDMol`.
- `PropToken` (`Code/RDGeneral/PropToken.{h,cpp}`): a property name with a precomputed hash, so comparisons check the hash before the text, plus tokens for common property names.
- `AtomEnums` and `BondEnums` (`Code/GraphMol/GraphMolEnums.h`): the atom and bond enums, outside `Atom` and `Bond`.
- `eraseMultipleIndices` (`Code/RDGeneral/vector_utils.h`): removes several indices from a vector in one pass.
- `toRDMol` and `toRWMol` (`Code/GraphMol/RDMolConversion.{h,cpp}`): conversions between `ROMol` and `RDMol` that keep atom, bond, and conformer order, so v1 functions can run on an `RDMol` until they accept one. They throw for query molecules.

## Branch-only files

Leave these out of pull requests to rdkit/rdkit:

- `README-v2.md`
- `CLAUDE.md`
- `.github/workflows/rdkit-v2.yml`

## Fork settings

- `rdkit-v2` is protected by a ruleset: changes arrive by pull request, the `rdmol` job in `rdkit-v2.yml` must pass, and the branch cannot be force-pushed or deleted. The ruleset names the check by its job name, so renaming the job leaves pull requests waiting on a check that never reports until the ruleset is updated to match.
- The `Build and test` workflow (`build_and_test.yml`, the full matrix) is disabled on the fork, so pull requests into `rdkit-v2` run only `rdkit-v2.yml`. Re-enable it with `gh workflow enable "Build and test" --repo skearnes/rdkit` to run the full matrix on the fork.
- Auto-merge is allowed on the fork, so a pull request into `rdkit-v2` can be set to merge once `rdmol` passes.
- Issues are enabled on the fork for the guiding principles (skearnes/rdkit#2) and the plan.

## v1 files the branch changes

Existing v1 code is unchanged; these files only build the new ones:

- `Code/GraphMol/CMakeLists.txt`
- `Code/RDGeneral/CMakeLists.txt`

## Duplicates to reconcile when v1 adopts RDMol

- `RDKit::v2::SubstanceGroup` (`RDMolSubstanceGroup.{h,cpp}`) mirrors `RDKit::SubstanceGroup` with an `RDMol` owner in place of a `ROMol`.
- `RDKit::v2::AtomEnums` and `RDKit::v2::BondEnums` (`GraphMolEnums.h`) repeat the enums nested in v1's `Atom` and `Bond`. NVIDIA's branch defines `Atom`'s and `Bond`'s enumerators from them.
- `RDKit::v2::PropToken` and its tokens (`RDGeneral/PropToken.{h,cpp}`) live in `types.h` and `types.cpp` on NVIDIA's branch.

## Temporary code

Remove these once v1 functions accept `RDMol` and `ROMol` is retired:

- `Code/GraphMol/RDMolConversion.{h,cpp}` and `Code/GraphMol/catch_rdmol_conversion.cpp`.
- `RDMol::getConformerId`, `RDMol::getAtomBookmarks`, and `RDMol::getBondBookmarks`, unless other code has come to use them.

## Changes to NVIDIA's code

`RDMol::getConformerId`, `RDMol::getAtomBookmarks`, and `RDMol::getBondBookmarks` are additions, for the conversions.

`RDMol` holds v1's `RingInfo` (flattened in rdkit/rdkit#9477) where NVIDIA's branch has `RingInfoCache`, so both molecule types share one ring type and the conversions copy it whole, ring families included. NVIDIA's code that reads `RingInfoCache`'s vectors (`FindRings.cpp`, `Aromaticity.cpp`, `Kekulize.cpp`, `QueryOps.cpp`) goes through `RingInfo`'s API when it is ported. Differences to watch:

- `RingInfo` stores indices as `int` and keeps separate ring starts for atoms and bonds; ring finding fills it with `initialize` and `addRings`, and `RingInfoCache`'s scratch vectors become locals.
- `minAtomRingSize` and `minBondRingSize` return 0 for an atom or bond in no ring, where `RingInfoCache` returns `UINT32_MAX`.
- `numFusedBonds` counts each shared bond once per ring, where `RingInfoCache` counts it once per other ring sharing it; the two differ for a bond in three or more rings.
- `areRingsFused` and `numFusedBonds` compute fused-ring information on first use, so they are not `const`.

Fixes that NVIDIA's `rietmann-nv/rdkit:rdmol_upload` branch (a superset of rdkit/rdkit#9059's) does not have, each with a test in `catch_rdmol.cpp`:

- `RDMol` copy assignment copies queries and replaces the monomer info; the move operations carry queries.
- `clear()` and the move operations leave `atomBondStarts` holding its leading entry.
- Copying one conformer by ID keeps its ID when the source's conformer IDs are their indices.
- Removing an atom or bond removes every instance of its index from a bookmark.
- Removing an atom without monomer info shifts later atoms' monomer info.
- `PropToken::computeHash` copies bytes instead of reading through a misaligned `uint64_t` pointer; null tokens compare unequal to non-null ones and to strings; the conversion to `bool` is explicit.

## Merging

- Pull requests into `rdkit-v2` merge with a merge commit, not a squash, so the commits that copy NVIDIA's code verbatim stay separate from the ones that change it.
- Bring rdkit/rdkit `master` into `rdkit-v2` through a pull request too.
