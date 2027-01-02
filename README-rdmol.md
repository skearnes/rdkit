# Changes to NVIDIA's RDMol

`RDMol` and its supporting files come from NVIDIA's RDMol work: [rietmann-nv/rdkit@536ad1a](https://github.com/rietmann-nv/rdkit/tree/536ad1acb9c2f374738c2144f149088e3e722299) (branch `rdmol_upload`), the branch behind rdkit/rdkit#9059. This file lists what the `rdkit-v2` branch has changed in that code, so a reviewer can tell NVIDIA's work from this branch's. [README-v2.md](README-v2.md) describes v2 as a whole.

Each file was copied verbatim in a commit of its own, and every change came in a later commit. To see every change to a file, diff from its copy commit, naming its path there if it has moved since:

```bash
git diff -M deb31fc15 rdkit-v2 -- Code/GraphMol/RDMol.h
```

## Files

| File on `rdkit-v2` | Copied from | Copy commit |
|---|---|---|
| `Code/GraphMol/RDMol.h`, `RDMol.cpp` | `Code/GraphMol/RDMol.h`, `RDMol.cpp` | `deb31fc15` |
| `Code/GraphMol/catch_rdmol.cpp` | `Code/GraphMol/catch_rdmol.cpp` | `deb31fc15` |
| `Code/GraphMol/RDMolEnums.h` | `Code/GraphMol/GraphMolEnums.h` | `deb31fc15` |
| `Code/GraphMol/RDMolSubstanceGroup.h`, `RDMolSubstanceGroup.cpp` | `Code/GraphMol/SubstanceGroup.h`, `SubstanceGroup.cpp`, the `RDMol`-owned version without its `ROMol` overloads | `d5ed26c49` |
| `Code/Bench/data` | `Code/Bench/data` | `58ff37afc` |

Removed:

- `PropToken.h` and `PropToken.cpp`, copied from `Code/RDGeneral/types.h` in `4eed53552` ([#153](https://github.com/skearnes/rdkit/pull/153)). Property names are strings, and v1's constants name them.
- `vector_utils.h` ([#140](https://github.com/skearnes/rdkit/pull/140)), whose only caller went with single-element removal.
- `rdmol_throw.h` (`2892e07a5`), with the `ROMol` compatibility layer.
- NVIDIA's ports of v1's algorithms: `RDMolKekulize.cpp`, `RDMolAromaticity.cpp`, `RDMolConjugHybrid.cpp`, `RDMolMolOps.cpp`, `RDMolChirality.cpp`, and `RDMolAddHs.cpp`. They were copied and adapted, then replaced by v1's code shared through templates ([README-shared.md](README-shared.md)), so v2 runs v1's version of each algorithm.

## Design changes

- **No `ROMol` compatibility layer** (`2892e07a5`). `RDMol` sits beside `ROMol` rather than beneath it: no `asROMol`/`asRWMol`, no `CompatibilityData`, and no `Atom`, `Bond`, `QueryAtom`, or `QueryBond`. `getAtomMonomerInfo` and `setAtomMonomerInfo` replace the monomer access that went through `Atom`.
- **v1's types where they need no change** (`537a7b6e1`). `RDMol` shares v1's `ConformerException`, `FIND_RING_TYPE`, and `StereoGroupType` rather than redefining them.
- **v1's `RingInfo` in place of `RingInfoCache`** (`e451111b8`), so both molecule types share one ring type (rdkit/rdkit#9477).
- **One implicit-hydrogen count** (`4581313b6`). `AtomData` keeps `numImplicitHs` and `implicitHsFixed` in place of `numExplicitHs` and `noImplicit`; `getAtomNumHs`, `getAtomDegree`, and `getAtomValence` take an `AtomEnums::NeighborType`. See README-v2.md's "Hydrogens".
- **`const` is safe across threads** (`e58479f55`). `RDMolSubstanceGroup` inherits `RDProps` privately and wraps its setters in non-`const` methods.
- **Linear batch edit** ([#130](https://github.com/skearnes/rdkit/pull/130)). `commitBatchEdit` removes the marked bonds, then the marked atoms, in one pass each, rather than one call at a time; `RDMolSubstanceGroup` gains v1's batch removal methods.
- **Property storage owns its values** ([#139](https://github.com/skearnes/rdkit/pull/139)). `PropArray` keeps its values in a vector of their family's type, and a molecule value is an `OwnedRDValue`, so properties copy, move, and destroy through their default members. Names are `std::string_view`s, so lookups allocate nothing. Array access returns nullptr unless every element is set, and `addAtomProp` and `addBondProp` fill an existing property's unset elements. `copyProp`, `copySingleProp`, and `Property`'s unused type accessors are gone.
- **One removal path** ([#140](https://github.com/skearnes/rdkit/pull/140)). `removeAtom` and `removeBond` remove a one-element set through the batch edit's code, so `PropArray::removeElement`, `StereoGroups::removeAtomFromGroups`, and `removeBondFromGroups` are gone. The bookmark getters are `const`.
- **One computed flag per value** ([#151](https://github.com/skearnes/rdkit/pull/151)). Each atom's and bond's value has its own flag, where NVIDIA's code has one for the whole property, so `clearComputedProps` keeps the values that are not computed. As in v1, a value set as computed stays computed until it is cleared.
- **Values of any type** ([#151](https://github.com/skearnes/rdkit/pull/151)). `setSingleAtomProp` and `setSingleBondProp` take a value of another type than the property's, as v1 does, by storing the property's values as `RDValue`s. The `supportTypeMismatch` argument, without which this raised, is gone.
- **One atom and bond API** ([#153](https://github.com/skearnes/rdkit/pull/153)). `atoms()`, `bonds()`, `atomNeighbors()`, and `atomBonds()` return the shared bodies' handles, which have v1's member names, and queries match them. NVIDIA's `RDMolAtom`, `ConstRDMolAtom`, `RDMolBond`, and `ConstRDMolBond`, which gave access only to the data record, are gone.
- **v1's enums** ([#153](https://github.com/skearnes/rdkit/pull/153)). `AtomEnums` and `BondEnums` name v1's enums rather than copying them, so no code casts between the two.
- **No default `NeighborType`** ([#153](https://github.com/skearnes/rdkit/pull/153)). `getAtomNumHs`, `getAtomDegree`, and `getAtomValence` take it from the caller; the default, `ALL`, gave a different count than v1's functions of similar names.
- **No Boost graph interface** ([#153](https://github.com/skearnes/rdkit/pull/153)). `getTopology`, the vertex and edge descriptors, and their iterators had no callers, nor did anything depend on `updateBondPropertyCache`, which did nothing.

## Additions

- `getConformerId`, `getAtomBookmarks`, and `getBondBookmarks`, for the conversions (`ca4e1efce`).
- `getConformerAtomCapacity`, for the Python bindings' conformer arrays (`37ff1e85c`).
- `addAtom(other, atomIndex)`, which copies an atom with its properties, query, and monomer information, for the Python bindings' `AddAtom` ([#158](https://github.com/skearnes/rdkit/pull/158)).
- `replaceAtom`, `replaceBond`, and `insertMol`, with v1's behavior on indices instead of pointers ([#162](https://github.com/skearnes/rdkit/pull/162)).
- `QueryOps::isMetal`, `hasComplexBondTypeQuery`, `hasBondTypeQuery`, and `isComplexQuery` for atom and bond queries (`87e582f40`, `057c89df6`, `a7b178274`).
- `Code/GraphMol/RDMolQueries.h`: ring and recursive query classes, and conversions of queries to and from v1's ([#168](https://github.com/skearnes/rdkit/pull/168)). A recursive query holds its molecule but not its matches, so threads can share it.
- `Code/GraphMol/RDMolPickler.cpp`: pickles, in a format of `RDMol`'s own ([#190](https://github.com/skearnes/rdkit/pull/190)).
- `getConformerPositionsByIndex`, `is3DConformerByIndex`, `setConformerId`, `setConformerIs3D`, and a public `findConformerIndex`, since conformers can share an ID, and `hasQuery` for the molecule ([#197](https://github.com/skearnes/rdkit/pull/197)).
- A `StereoGroups::addGroup` that copies a group, IDs included ([#200](https://github.com/skearnes/rdkit/pull/200)).
- `renumberAtoms`, which renumbers the atoms in place, with everything that refers to them by index ([#222](https://github.com/skearnes/rdkit/pull/222)).
- `updateBondProps`, v1's `Bond::updateProps`, which copies a bond's properties from a bond of another molecule ([#241](https://github.com/skearnes/rdkit/pull/241)).

## Fixes

Each has a test in one of the `catch_rdmol*.cpp` files.

- Copy assignment copies queries and replaces the monomer information, and the move operations carry queries (`2892e07a5`).
- `clear()` and the move operations leave `atomBondStarts` holding its leading entry, so adding an atom afterward stays in bounds (`2892e07a5`, `d229e5d00`).
- Removing an atom or bond removes every instance of its index from a bookmark (`2892e07a5`).
- Removing an atom without monomer information still renumbers the monomer information of the atoms after it (`2892e07a5`).
- Copying one conformer by ID keeps its ID when the source has no explicit ID table (`d229e5d00`).
- Dative, other, and three-center bonds contribute to valence as v1's `getBondTypeAsDouble` says (`3132c1da6`).
- A bond whose query allows for other bond types, such as SMARTS's `-,=`, adds nothing to its atoms' valences, as in v1 ([#222](https://github.com/skearnes/rdkit/pull/222)).
- An aromatic atom is over its valence if its bonds are too many however the ring is drawn, as in v1 since [rdkit/rdkit#9736](https://github.com/rdkit/rdkit/pull/9736) ([#232](https://github.com/skearnes/rdkit/pull/232)).
- As atoms are removed, inserted, or renumbered, the molecule's link nodes and the inserted bonds' `_MolFileBondEndPts` keep naming the right atoms, which v1 leaves stale ([#222](https://github.com/skearnes/rdkit/pull/222)).
- The implicit valence of an atom without a valence cache uses the explicit valence it computes (`4581313b6`).
- An atom with a query and no computed valence counts no implicit hydrogens, as in v1, rather than raising (`31903c70c`).
- `getAtomMapNum` ignores a cleared map number; removing an element of a property array updates its count of set elements; setting an element twice counts it once ([#129](https://github.com/skearnes/rdkit/pull/129)).
- Clearing a molecule property or computed properties releases their values; copy-assigning a property copies its values; an out-of-range atom or bond index throws `IndexErrorException` rather than reading or writing past the arrays ([#139](https://github.com/skearnes/rdkit/pull/139)).
- As in v1, a bookmark goes when its last atom or bond does; `clearComputedProps` resets `isStereochemDone`; a batch edit that removes anything clears computed properties; and `removeConformer` keeps the other conformers in order ([#140](https://github.com/skearnes/rdkit/pull/140)).
- Setting a property with an empty name throws `ValueErrorException`, as in v1 ([#157](https://github.com/skearnes/rdkit/pull/157)).
- Moving a substance group keeps whether it is valid ([#190](https://github.com/skearnes/rdkit/pull/190)).
- Removing a stereo atom of an E or Z bond clears the bond's stereo, as for a cis or trans bond. v1 leaves the label without stereo atoms, and `findPotentialStereo` then raises ([#233](https://github.com/skearnes/rdkit/issues/233)) ([#232](https://github.com/skearnes/rdkit/pull/232)).
- `insertMol` and the `addConformer` that returns positions use the right conformer when several share an ID, and `addConformer` can copy one of the molecule's own ([#197](https://github.com/skearnes/rdkit/pull/197)).
- `StereoGroups::addGroup` raises for an atom or bond given twice, as v1's `StereoGroup` does, and `setStereoGroups` merges absolute groups ([#200](https://github.com/skearnes/rdkit/pull/200)).
- `addSubstanceGroup` raises for a group with atoms or bonds that the molecule doesn't have, which v1 stores, and `RDMolSubstanceGroup`'s errors have v1's text ([#202](https://github.com/skearnes/rdkit/pull/202)).
