# RDKit v2

The `rdkit-v2` branch of [skearnes/rdkit](https://github.com/skearnes/rdkit) moves RDKit onto a new base molecule type, `RDMol`, from NVIDIA's RDMol work. The plan is skearnes/rdkit#3, and `CLAUDE.md` describes how the work proceeds. This file tracks what to keep in mind when the branch's work goes upstream to rdkit/rdkit.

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

## Changes to NVIDIA's code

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
