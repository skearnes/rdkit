# RDKit v2

The `rdkit-v2` branch of [skearnes/rdkit](https://github.com/skearnes/rdkit) moves RDKit onto a new base molecule type, `RDMol`, from NVIDIA's RDMol work. The plan is skearnes/rdkit#3, and `CLAUDE.md` describes how the work proceeds. This file summarizes what v2 adds and tracks what to keep in mind when the branch's work goes upstream to rdkit/rdkit.

## Overview

v1 and v2 live side by side on the branch. v1's molecule, `ROMol` (and `RWMol`), is a graph of `Atom` and `Bond` objects. v2's, `RDMol`, holds the same chemistry in flat arrays addressed by atom and bond index. The branch ports v1's algorithms to `RDMol` one at a time (skearnes/rdkit#14), working toward v1 itself adopting `RDMol`.

- **One body per algorithm.** An algorithm that both molecule types run is a template over the molecule type in a `Shared/` header, which v1's file builds for `ROMol` and a file under `V2/` builds for `RDMol`. v1 names nothing from v2. [README-shared.md](README-shared.md) describes the design, the handles of the molecule and its atoms and bonds, the rules and the checks that enforce them, the costs, and what would change it.
- **v2 runs on the RDMol itself.** `toRDMol` and `toRWMol` copy a molecule between the types, keeping atom and bond order. v2 code does not convert an `RDMol` to run v1 code on it.
- **v2 changes two rules.** Each atom holds one implicit-hydrogen count, computed or fixed, in place of v1's explicit and implicit counts ([Hydrogens](#hydrogens)). `const` methods on an `RDMol` are safe to call from several threads at once ([Threads](#threads)).
- **v2 has no legacy modes.** Where v1 keeps a legacy code path behind a global switch, v2 ports only the path that v1 runs with the switch off, and never reads the switch. This keeps each port to one path and one set of tests. Upstream review may revisit the choice. So far, the fingerprints' chirality options read CIPLabeler's labels and `assignStereochemistry` runs the non-legacy perception whatever `Chirality::setUseLegacyStereoPerception` says, and `symmetrizeSSSR` takes RingDecomposerLib's relevant cycles whatever `MolOps::setUseLegacyRingFinding` says, raising for the `LEGACY` algorithm. [README-shared.md](README-shared.md#example-2-legacy-modes) shows how a shared body leaves the legacy path out of v2.

## What v2 adds

New types are in the `RDKit::v2` namespace, in `Code/GraphMol/V2/`, which builds the `GraphMolV2` library on top of `GraphMol`; `Code/GraphMol/SmilesParse/V2/` builds `SmilesParseV2` on top of `SmilesParse`, `Code/GraphMol/Subgraphs/V2/` builds `SubgraphsV2`, and `Code/GraphMol/Fingerprints/V2/` builds `FingerprintsV2`. A v1 directory below `Code/GraphMol` keeps its shared bodies in a `Shared/` directory of its own, such as `Code/GraphMol/Subgraphs/Shared/`. Algorithms that both molecule types run share one body; [v1 files the branch changes](#v1-files-the-branch-changes) lists them.

- `RDMol` (`Code/GraphMol/V2/RDMol.{h,cpp}`): a molecule stored in flat arrays rather than as a graph of `Atom` and `Bond` objects.
  - Atoms and bonds are `AtomData` and `BondData` records addressed by index, with each atom's bonds and neighbors in compressed adjacency arrays.
  - Conformer coordinates share one buffer. Conformer IDs and 2D flags are stored only once some conformer's ID differs from its index or a conformer is 2D.
  - Atom and bond properties are per-property arrays, typed for scalars, named by `PropToken`; molecule properties hold one value each.
  - It also holds ring information (v1's `RingInfo`), stereo groups (`StereoGroups`), substance groups, monomer information, bookmarks, and atom and bond queries.
  - It counts hydrogens as [Hydrogens](#hydrogens) describes, not as v1 does.
  - Its `const` methods are safe to call from several threads at once, as [Threads](#threads) describes.
- `RDKit::v2::SubstanceGroup` (`Code/GraphMol/V2/SubstanceGroup.{h,cpp}`): substance groups owned by an `RDMol`.
- `PropToken` (`Code/GraphMol/V2/PropToken.{h,cpp}`): a property name with a precomputed hash, so comparisons check the hash before the text, plus tokens for common property names.
- `AtomEnums` and `BondEnums` (`Code/GraphMol/V2/GraphMolEnums.h`): the atom and bond enums, outside `Atom` and `Bond`.
- `eraseMultipleIndices` (`Code/GraphMol/V2/vector_utils.h`): removes several indices from a vector in one pass.
- `MolHandle<Mol>`, `AtomHandle<Mol>`, and `BondHandle<Mol>` (`Code/GraphMol/Shared/MolHandles.h`): how a body in `Shared/` reads and edits the molecule, its atoms, and its bonds, so one algorithm body, a template over the molecule type, serves both. `Code/GraphMol/MolAccess.h` specializes all three for `ROMol` and `RWMol` and `Code/GraphMol/V2/MolAccess.h` for `RDMol`. An atom or bond handle binds the atom or bond to its molecule; the atom or bond is an `Atom*` or `Bond*` for an `ROMol`, which finds a bond by index in linear time, and an index for an `RDMol`.
- `toRDMol` and `toRWMol` (`Code/GraphMol/V2/RDMolConversion.{h,cpp}`): conversions between `ROMol` and `RDMol` that keep atom, bond, and conformer order, so v1 functions can run on an `RDMol` until they accept one. They throw for query molecules.
- `RDKit::v2::MolOps` (`Code/GraphMol/V2/MolOps.h`): v1's `MolOps` functions ported to `RDMol`, each filling an `RDMol` as its v1 counterpart fills an `ROMol` (skearnes/rdkit#14). So far:
  - Ring finding: `findSSSR`, `symmetrizeSSSR`, `fastFindRings`, and `findRingFamilies` (`Shared/FindRings.h`, built in `V2/FindRings.cpp`). `V2/Rings.h` declares `RingUtils::convertToBonds` for an `RDMol`, which the shared aromaticity body calls, and a `fastFindRings` and a `symmetrizeSSSR` that fill a `RingInfo` the caller passes, leaving the molecule's as it is.
  - The sanitization steps that need no aromaticity: `cleanUp`, `cleanUpOrganometallics`, `assignRadicals`, and `adjustHs` (`Shared/Sanitize.h`, built in `V2/MolOps.cpp`); `setConjugation`, `setHybridization`, and `atomHasConjugatedBond` (`Shared/ConjugHybrid.h`, built in `V2/ConjugHybrid.cpp`); and `countAtomElec` (`Shared/Aromaticity.h`, built in `V2/Aromaticity.cpp`).
  - Kekulization: `Kekulize`, `KekulizeIfPossible`, and `details::KekulizeFragment` (`Shared/Kekulize.h`, built in `V2/Kekulize.cpp`).
  - Aromaticity: `setAromaticity`, with every v1 model, and `setMMFFAromaticity` (`Shared/Aromaticity.h`, built in `V2/Aromaticity.cpp`).
  - Stereochemistry cleanup: `cleanupChirality` and `cleanupAtropisomers`, with `RDKit::v2::Chirality::cleanupStereoGroups` and `RDKit::v2::Atropisomers::cleanupAtropisomerStereoGroups` (`Shared/Chirality.h` and `Shared/Atropisomers.h`, built in `V2/Chirality.cpp` and `V2/Atropisomers.cpp`; `cleanupAtropisomers` from `Shared/Sanitize.h`, built in `V2/MolOps.cpp`). v1's `MolOps::Hybridizations` has no counterpart: `cleanupAtropisomers` computes the hybridizations itself, with the body of `Hybridizations`' constructor, as v1's overload without one does.
  - Stereo perception: `assignStereochemistry` and `setBondStereoFromDirections`, with `RDKit::v2::Chirality::findPotentialStereo` (`Shared/Chirality.h` and `Shared/FindStereo.h`, built in `V2/Chirality.cpp`). They store no `_potentialStereo`, and `assignStereochemistry` marks the molecule with `RDMol::setIsStereochemDone`. `findPotentialStereo` on a `const` molecule sets no properties and raises `ValueErrorException` when its property cache needs updating; it reads the molecule's rings when they are the symmetrized SSSR and otherwise finds them for the call.
  - Sanitization: `sanitizeMol`, with v1's `SanitizeFlags` and `operationThatFailed` (`Shared/Sanitize.h`, built in `V2/MolOps.cpp`).
  - Hydrogen removal: `removeHs`, with v1's `RemoveHsParameters`, and `removeAllHs` (`Shared/AddHs.h`, built in `V2/AddHs.cpp`).
  - The distance matrices: `getDistanceMat` and `get3DDistanceMat` (`Shared/Matrices.h`, built in `V2/Matrices.cpp`). They return the matrix and store nothing on the molecule, where v1 caches it as a property.
- `RDKit::v2::numPiElectrons` (`Code/GraphMol/V2/RDMol.h`, body in `Shared/Atom.h`, built in `V2/Atom.cpp`): an atom's pi electrons, as v1's `numPiElectrons` counts them.
- `RDKit::v2::findAllSubgraphsOfLengthN`, `findAllSubgraphsOfLengthsMtoN`, `findAllPathsOfLengthN`, and `findAllPathsOfLengthsMtoN` (`Code/GraphMol/Subgraphs/V2/Subgraphs.h`, bodies in `Subgraphs/Shared/Subgraphs.h`): subgraph and path enumeration, as v1's functions of the same names. `onlyShortestPaths` computes the distance matrix for the call, and `ignoreAtoms` is a pointer to const.
- `RDKit::v2::FingerprintGenerator`, `v2::MorganFingerprint::getMorganGenerator`, `v2::RDKitFP::getRDKitFPGenerator`, `v2::AtomPair::getAtomPairGenerator`, and `v2::TopologicalTorsion::getTopologicalTorsionGenerator` (`Code/GraphMol/Fingerprints/V2/`, bodies in `Fingerprints/Shared/`): v1's fingerprint generator classes and its Morgan, RDKit, atom-pair, and topological torsion fingerprint generators, taking an `RDMol`.
  - They take v1's `MorganArguments`, `RDKitFPArguments`, `AtomPairArguments`, and `TopologicalTorsionArguments`, return v1's bit and count vectors, and fill v1's `AdditionalOutput`.
  - `v2::getSparseCountFP`, `getSparseFP`, `getCountFP`, and `getFP`, and their `Bulk` forms, fingerprint with a default generator of a v1 `FPType`, as v1's functions of those names do.
  - The factories and environments return `std::unique_ptr`, and a generator keeps a copy of each invariant generator it is given, where v1 takes ownership flags.
  - `includeChirality` and the bond invariants' `useChirality` read the CIP labels that CIPLabeler stores, as v1's do without legacy stereo perception. For a molecule whose stereochemistry is not assigned, the environments read a copy with its stereochemistry and labels assigned, as v1's do. Where an option reads labels that the molecule itself lacks, v1 labels it and v2 raises `ValueErrorException`, since the generators take a `const` molecule: the caller assigns the labels with `v2::CIPLabeler::assignCIPLabels`. There is no generator for feature invariants, which need substructure matching.
  - `v2::generatorToJSON` writes the JSON that v1's `generatorToJSON` writes for the same generator, and `v2::generatorFromJSON` reads JSON from either version. It raises `ValueErrorException` for Morgan's feature invariants, and for JSON without arguments or an environment generator, where v1 dereferences a null pointer (skearnes/rdkit#70).
  - The RDKit fingerprint sets no bits for a path through a bond or atom with a complex query, as v1's does, by `v2::QueryOps::isComplexQuery`.
- `RDKit::v2::CIPLabeler::assignCIPLabels` (`Code/GraphMol/CIPLabeler/V2/CIPLabeler.h`, body in `CIPLabeler/Shared/`): v1's CIP labeler, for all of an `RDMol` or a selection of its atoms and bonds. It stores v1's `_CIPCode`, `_CIPNeighborOrder`, and `_CIPComputed` properties, sets the stereo of the double bonds it labels as v1's does, and raises v1's `CIPLabeler::MaxIterationsExceeded` and `TooManyNodesException`.
- `RDKit::v2::Canon::rankMolAtoms` and `rankFragmentAtoms` (`Code/GraphMol/V2/new_canon.h`, bodies in `Shared/NewCanon.h`): canonical atom ranks, as v1's functions of the same names. For a molecule without rings that `fastFindRings` or a fuller search found, they find the rings for the call and leave the molecule's ring info as it is, so they write nothing to a `const RDMol`.
- `RDKit::v2::SmilesParse::RDMolFromSmiles` (`Code/GraphMol/SmilesParse/V2/SmilesParse.h`): parses a SMILES into an `RDMol` with v1's `MolFromSmiles` and `toRDMol`, taking the same `SmilesParserParams` (skearnes/rdkit#45). It returns null and throws where `MolFromSmiles` does, and throws `ValueErrorException` for a molecule with queries.
- `RDKit::v2::MolToSmiles`, `MolFragmentToSmiles`, and `MolToRandomSmilesVect` (`Code/GraphMol/SmilesParse/V2/SmilesWrite.h`, bodies in `SmilesParse/Shared/SmilesWrite.h` and `Shared/Canon.h`): v1's SMILES writer for a `const RDMol`, taking v1's `SmilesWriteParams`.
  - They write from a copy and change nothing on the molecule. The output order comes back through an optional `v2::SmilesOutputOrder`, where v1 stores `_smilesAtomOutputOrder` and `_smilesBondOutputOrder` on the molecule.
  - They raise `ValueErrorException` for a molecule with query atoms or bonds, which v1 writes partly from the queries: `*O` for `[C,N]O`, `C~O` for `[#6]~[#8]`.
  - `MolFragmentToSmiles` raises `Invar::Invariant` for an atom or bond index out of range, where v1 sets a bit past its bitset (skearnes/rdkit#95).
  - Each fragment of a molecule with several is written from a copy of the whole molecule with the other fragments removed one atom at a time, so a large molecule with many fragments writes slowly (skearnes/rdkit#98).
  - `params.doRandom` and `MolToRandomSmilesVect` draw from the random number generator all of RDKit shares, so only one thread at a time may write that way.
  - With `ignoreAtomMapNumbers`, the atoms of a molecule with several fragments are ranked by any map numbers they carry, where v1 ignores those (skearnes/rdkit#109).
- `RDKit::v2::MolToCXSmiles` and `MolFragmentToCXSmiles` (`Code/GraphMol/SmilesParse/V2/SmilesWrite.h`, bodies in `SmilesParse/Shared/CXSmilesWrite.h`, `Shared/WedgeBonds.h`, and `Shared/JointRing.h`, the last two built in `V2/WedgeBonds.cpp` and `V2/JointRing.cpp`): v1's CXSMILES writer for a `const RDMol`, taking v1's `SmilesWriteParams`, `CXSmilesFields` flags, and `RestoreBondDirOption`.
  - They write from copies and change nothing on the molecule. `MolFragmentToCXSmiles` returns the output order through an optional `v2::SmilesOutputOrder`, and picks the wedges on its copy, where v1's picks them on the molecule (skearnes/rdkit#104).
  - `MolToCXSmiles` with `cleanStereo` assigns the copy's stereochemistry with v2's `assignStereochemistry`, so its output matches v1's without legacy stereo perception.
  - They raise `ValueErrorException` for query atoms or bonds, as `MolToSmiles` does. The CXSMILES parser makes query atoms for joint ring atoms and for dummy atoms with labels such as `star_e`, which `toRDMol` does not convert.
  - They keep v1's bugs: `MolFragmentToCXSmiles` writes groups whose atoms are outside the fragment, numbering those atoms 0 (skearnes/rdkit#101), and its dative bonds twice (skearnes/rdkit#102); both swap ring cis/trans labels (skearnes/rdkit#106) and map polymer crossing bonds through the wrong order (skearnes/rdkit#107).
- `RDKit::v2::QueryOps` (`Code/GraphMol/V2/RDMol.h`): `isMetal` for an `AtomData`, `isAtomDummy` for an `RDMol` atom, `hasBondTypeQuery` and `hasComplexBondTypeQuery` for an `RDMol` bond query, and `isComplexQuery` for an `RDMol` atom or bond query, as v1 has them for v1 atoms, bonds, and bond queries.
- `rdkit.Chem.v2` (`Code/GraphMol/nbWrap/v2`, `rdkit/Chem/v2`): nanobind bindings to `RDMol`, `v2::MolOps`, `RDMolFromSmiles`, the SMILES writers, canonical ranking, the fingerprint generators, and CIPLabeler, which [Python](#python) describes.
- `Code/Bench/data`: NVIDIA's curated SMILES sets (hard Kekulé structures, organometallics, radicals, hypervalent atoms, atropisomers, and molecules binned by ring count and size), on which `catch_rdmol_ops.cpp` and the other v2 tests compare each port with v1.

## Hydrogens

`RDMol` follows the hydrogen model in skearnes/rdkit#2:

- Explicit hydrogens are atoms in the graph; implicit hydrogens are the ones that are not. v1's stored explicit-hydrogen count has no counterpart.
- Each atom holds one implicit-hydrogen count, either computed or fixed.
  - A computed count comes from the valence model and is cached by `updatePropertyCache`.
  - `setNumImplicitHs(n)` fixes the count at `n`; `setImplicitHsFixed(true)` fixes it at its current value; `setImplicitHsFixed(false)` makes it computed again.
  - A fixed count stays as set when the atom's bonds change, as a bracket atom's hydrogen count does in v1.
- Explicit valence counts graph bonds only. A computed atom gets the implicit count v1 gives an atom with no explicit hydrogens; a fixed atom's bonds plus its count must make an allowed valence, as for v1's `noImplicit` atoms.
- `RDMol::getAtomNumHs`, `getAtomDegree`, and `getAtomValence` take one `AtomEnums::NeighborType`: `EXPLICIT` (graph neighbors), `IMPLICIT`, or `ALL`. `ALL` is the default for all three, so `getAtomDegree()` counts implicit hydrogens, unlike v1's `Atom::getDegree()`.
- Where v1 raises an atom's explicit count so that a hydrogen is not lost (`adjustHs` after aromaticity perception, `setMMFFAromaticity` on heteroatoms in aromatic rings, and `removeHs` with `updateExplicitCount`, on atoms with fixed counts, on stereocenters, on aromatic N or P, on aromatic atoms in valence 3 with one single and two aromatic bonds, and on atoms outside their default valence), v2 fixes the atom's count instead. Where v1's `removeHs` then clears the explicit count of a stereocenter without `noImplicit` that gained more than one hydrogen, v2 makes the count computed again.
- v1's explicit valence includes an atom's explicit-hydrogen count, and `assignRadicals` looks only at `noImplicit` atoms. Ported code uses the fixed count in both places: `MolOps::details::explicitValenceWithFixedHs` adds it wherever v1 compares an explicit valence with allowed valences or with the degree, and `assignRadicals` looks at atoms with fixed counts.
- v1's implicit valence leaves out the explicit-hydrogen count, so where `Kekulize` reads it, v2 reads the computed count, or zero for a fixed count. Where v1's `Kekulize` clears the explicit hydrogen of a neutral N or P that loses its aromatic flag (GitHub Issue 141), v2 makes the atom's count computed again.
- The conversions map v1's `noImplicit` to and from a fixed count. A v1 atom with explicit hydrogens and without `noImplicit` becomes fixed at its total implicit count, so a round trip through `RDMol` changes that atom.

## Threads

`const` means safe to share across threads (skearnes/rdkit#2):

- Any number of threads may call `const` methods on one `RDMol` at once, as long as no thread calls a non-`const` method.
- Nothing behind a `const` method is computed lazily. Caches such as the valence counts are filled only by non-`const` calls like `updatePropertyCache`, and `const` accessors return `const` pointers and references.
- A substance group's properties change only through a non-`const` group.
- CI checks this. The `rdmol` job fails on `mutable` or `const_cast` in the core v2 files, and the `rdmol-tsan` job runs the tests that start threads under ThreadSanitizer, such as one that reads each test molecule from four threads at once.
- Ported v1 code that stores results on a `const` molecule (computed properties, lazily found rings) takes a non-`const` `RDMol` or returns the result.

## Python

`rdkit.Chem.v2` binds `RDMol`, the ported `v2::MolOps` functions, `RDMolFromSmiles`, the SMILES and CXSMILES writers, and canonical ranking with nanobind, under v1's Python names (skearnes/rdkit#39), and `rdkit.Chem.v2.rdFingerprintGenerator` binds the Morgan, RDKit, atom-pair, and topological torsion fingerprint generators. It is built by `-DRDK_BUILD_NANOBIND_WRAPPERS=ON`; there are no Boost.Python bindings. [README-v2-porting.md](README-v2-porting.md) shows how to port v1 code. The examples in both files run in CI.

```pycon
>>> from rdkit import Chem
>>> from rdkit.Chem import v2
>>> mol = v2.MolFromSmiles("c1ccccc1O")
>>> mol.GetNumAtoms(), mol.GetNumBonds()
(7, 7)
>>> v2.Kekulize(mol, clearAromaticFlags=True)
>>> v2.MolToSmiles(mol, kekuleSmiles=True)
'OC1=CC=CC=C1'
```

### Python API changes

Compared with v1's `rdkit.Chem`:

- **Molecules come from v1's parser.** `v2.MolFromSmiles` parses as `Chem.MolFromSmiles` does and converts, so it returns `None` where v1's does; a molecule with queries raises `ValueError`. `v2.Mol(chem_mol)` converts a `Chem.Mol`, `v2.Mol(v2_mol)` copies, and `mol.ToV1()` converts back to a `Chem.Mol`.
- **One hydrogen count.** `Atom.GetNumImplicitHs()` counts every hydrogen outside the graph, including those v1 counts as explicit, and `GetImplicitHsFixed`/`SetImplicitHsFixed` say whether the count is fixed. `SetNumImplicitHs(n)` fixes it at `n`. `GetNoImplicit`, `SetNoImplicit`, `GetNumExplicitHs`, and `SetNumExplicitHs` are gone. `GetTotalNumHs`, `GetDegree`, and `GetTotalDegree` keep v1's meanings.
- **No legacy modes.** v2's functions ignore v1's legacy switches, such as `Chem.SetUseLegacyStereoPerception`, and behave as v1's do with them off ([Overview](#overview)). `GetSymmSSSR` raises `ValueError` for the `LEGACY` algorithm.
- **Atoms and bonds are handles.** A `v2.Atom` or `v2.Bond` holds its molecule and an index, so it keeps the molecule alive and never dangles. `GetAtoms()` and `GetBonds()` return lists.
- **v1's types where v2 shares them.** Arguments and results that v2 shares with v1 are v1's Python types: the enums (`Chem.BondType`, `Chem.HybridizationType`, and the rest), `Chem.SanitizeFlags`, `Chem.AromaticityModel`, `Chem.SymmetrizeSSSRAlgorithm`, `Chem.RemoveHsParameters`, and the sanitization exceptions. `GetRingInfo()` returns a copy, as a `Chem.RingInfo`.
- **Functions release the GIL.** Calls that read a molecule run in parallel, and a call that changes it waits for them; [Threads](#threads) gives the rule in C++. v1's MolOps functions hold the GIL.
- **Fingerprint generators.** `rdkit.Chem.v2.rdFingerprintGenerator` has v1's generator functions for Morgan, RDKit, atom-pair, and topological torsion fingerprints, its generator methods, and `GetFPs` and the module's other functions for default generators, and returns v1's fingerprint types; `AdditionalOutput` and the options are `rdFingerprintGenerator`'s. The methods release the GIL. `GetMorganGenerator` applies `includeRingMembership`, which v1 accepts and ignores, and a molecule or index of the wrong type raises `TypeError` where v1 raises `RuntimeError`. `includeChirality` and `useChirality` raise where v1 adds CIP labels to the molecule, which v2's `rdCIPLabeler.AssignCIPLabels` labels first ([Fingerprints](README-v2-porting.md#fingerprints)), and `GetMorganFeatureAtomInvGen` raises `ValueError`. A generator's `ToJSON` writes v1's JSON, and each version's `FingerprintGeneratorFromJSON` reads the other's, except that v2's raises `ValueError` for Morgan's feature invariants.
- **CIP labels.** `rdkit.Chem.v2.rdCIPLabeler.AssignCIPLabels` labels a `v2.Mol` in place, as `rdCIPLabeler.AssignCIPLabels` does, and releases the GIL. An index past the molecule raises `IndexError`, and `MaxIterationsExceeded` is `rdCIPLabeler`'s ([CIP labels](README-v2-porting.md#cip-labels)).
- **Stereo perception.** `AssignStereochemistry`, `SetBondStereoFromDirections`, and `FindPotentialStereo` take v1's arguments and release the GIL. `FindPotentialStereo` returns v1's `Chem.StereoInfo` objects. Without `cleanIt` it leaves the molecule as it is, where v1 sets properties on it, and raises `ValueError` if the molecule's property cache needs updating ([Stereo perception](README-v2-porting.md#stereo-perception)).
- **Canonical ranking.** `CanonicalRankAtoms` and `CanonicalRankAtomsInFragment` take v1's arguments and release the GIL. A negative index in `atomsToUse` or `bondsToUse` raises `ValueError` ([Canonical ranking](README-v2-porting.md#canonical-ranking)).
- **SMILES writers.** `MolToSmiles`, `MolFragmentToSmiles`, `MolToCXSmiles`, and `MolFragmentToCXSmiles` take v1's arguments or a `Chem.SmilesWriteParams`, and `MolToCXSmiles` v1's `Chem.CXSmilesFields` and `Chem.RestoreBondDirOption`. They release the GIL, except while they write random SMILES, which draw from the generator v1's writers share. They leave the molecule as it is, where v1 stores the output order on it and `MolFragmentToCXSmiles` wedges it, and a negative index in `atomsToUse` or `bondsToUse` raises `ValueError` ([SMILES](README-v2-porting.md#smiles)).
- **Arrays.** A `v2.Mol` returns its adjacency and conformer positions as read-only numpy views, and per-atom and per-bond fields as new arrays ([Arrays](#arrays)).
- **Not bound yet.** Properties, conformer objects and writing positions, stereo and substance groups, editing, pickling, and everything outside `MolOps`, stereo perception, `MolFromSmiles`, the SMILES and CXSMILES writers, canonical ranking, the fingerprint generators, and `AssignCIPLabels`. Use `ToV1()` for these.

### Arrays

`GetAdjacency()` returns read-only views of the molecule's compressed neighbor lists, and `GetConformerPositions(confId)` a read-only `(numAtoms, 3)` view of one conformer's positions. The views share the molecule's memory and keep it alive; copy one with `np.array(view)` to change it. `GetAllConformerPositions()` views every conformer at once, in the order `GetConformerId(i)` gives. `GetAtomicNums()`, `GetFormalCharges()`, `GetBondAtomIndices()`, and `GetBondTypes()` return new arrays.

```pycon
>>> import numpy as np
>>> acid = v2.Mol(Chem.MolFromSmiles("CC(=O)O"))
>>> starts, neighbors, bonds = acid.GetAdjacency()
>>> np.diff(starts)
array([1, 3, 1, 1], dtype=uint32)
>>> neighbors[starts[1]:starts[2]], bonds[starts[1]:starts[2]]
(array([0, 2, 3], dtype=uint32), array([0, 1, 2], dtype=uint32))
>>> acid.GetAtomicNums()
array([6, 6, 8, 8], dtype=uint8)
>>> ethanol = Chem.MolFromSmiles("CCO")
>>> conf = Chem.Conformer(3)
>>> conf.SetPositions(np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0]]))
>>> conf_id = ethanol.AddConformer(conf)
>>> positions = v2.Mol(ethanol).GetConformerPositions()
>>> positions[2], positions.flags.writeable
(array([2. , 1.4, 0. ]), False)
```

## Branch-only files

Leave these out of pull requests to rdkit/rdkit:

- `README-v2.md`
- `README-shared.md`
- `CLAUDE.md`
- `.github/workflows/rdkit-v2.yml`

## Fork settings

- `rdkit-v2` is protected by a ruleset: changes arrive by pull request, the `rdmol`, `rdmol-tsan`, and `rdmol-python` jobs in `rdkit-v2.yml` must pass, and the branch cannot be force-pushed or deleted. The ruleset names each check by its job name, so renaming one of those jobs leaves pull requests waiting on a check that never reports until the ruleset is updated to match.
- The `Build and test` workflow (`build_and_test.yml`, the full matrix) is disabled on the fork, so pull requests into `rdkit-v2` run only `rdkit-v2.yml`. Re-enable it with `gh workflow enable "Build and test" --repo skearnes/rdkit` to run the full matrix on the fork.
- Auto-merge is allowed on the fork, so a pull request into `rdkit-v2` can be set to merge once both checks pass.
- Issues are enabled on the fork for the guiding principles (skearnes/rdkit#2) and the plan.

## v1 files the branch changes

These files build the new ones:

- `Code/GraphMol/CMakeLists.txt`
- `Code/GraphMol/SmilesParse/CMakeLists.txt`

`Code/GraphMol/Atom.h` defines `detail::AtomValenceCaches` and makes it a friend. It reads and sets an atom's valence caches, which `Atom` keeps private, so that `toRDMol` and `toRWMol` can copy them.

`Code/GraphMol/Chirality.h` declares `Chirality::detail::chiralPermutationForOrder`, the body of `getChiralPermutation` taking the center's bonds as indices, which `NontetrahedralStereo.cpp` defines and both molecule types call.

`Code/GraphMol/MolAccess.h` specializes the handles for `ROMol` and `RWMol`. These build a body from `Code/GraphMol/Shared/` for v1's molecules through them and define v1's entry points; the file of the same name in `V2/` builds the body for `RDMol`. v1's behavior is unchanged.

- `Code/GraphMol/ConjugHybrid.cpp` (`Shared/ConjugHybrid.h`): `setConjugation`, `setHybridization`, and `atomHasConjugatedBond`.
- `Code/GraphMol/FindRings.cpp` (`Shared/FindRings.h`): `findSSSR`, `symmetrizeSSSR`, `fastFindRings`, `findRingFamilies`, and `RingUtils::convertToBonds`. `molFrags`, which each file specializes, lists the connected components: v1 calls `MolOps::getMolFrags`, v2 walks atom indices.
- `Code/GraphMol/MolOps.cpp` (`Shared/Sanitize.h`): `cleanUp`, `cleanUpOrganometallics`, `assignRadicals`, `adjustHs`, `sanitizeMol`, `cleanupAtropisomers`, and `Hybridizations`' constructor. `LostHydrogens`, which each file specializes, holds what `adjustHs` does to an atom that lost implicit hydrogens: v1 adds them to its explicit count, v2 fixes the count.
- `Code/GraphMol/Kekulize.cpp` (`Shared/Kekulize.h`): `Kekulize`, `KekulizeIfPossible`, and `details::KekulizeFragment`. `KekuleHydrogens`, which each file specializes, makes the hydrogen count of GitHub Issue 141's atom computed.
- `Code/GraphMol/Aromaticity.cpp` (`Shared/Aromaticity.h`): `setAromaticity`, `setMMFFAromaticity`, and `countAtomElec`. `AromaticHydrogens`, which each file specializes, holds what MMFF94 aromaticity does to the hydrogens a heteroatom computed: v1 makes them explicit, v2 fixes the count.
- `Code/GraphMol/AddHs.cpp` (`Shared/AddHs.h`): `removeHs` and `removeAllHs`. `HydrogenCounts`, which each file specializes, holds what each molecule type does to a heavy atom's hydrogen count: v1 raises the explicit count, v2 fixes the count.
- `Code/GraphMol/Chirality.cpp` (`Shared/Chirality.h` and `Shared/FindStereo.h`): `cleanupChirality`, `Chirality::cleanupStereoGroups`, `Chirality::findStereoAtoms`, `Chirality::detail::bondAffectsAtomChirality`, `getAtomNonzeroDegree`, `has_protium_neighbor`, and the search for ring stereo candidates that legacy perception runs; `MolOps::setBondStereoFromDirections`, `Chirality::getNeighboringDirectedBond`, `Chirality::hasStereoBondDir`, and the non-legacy perception of `MolOps::assignStereochemistry`, which v1 runs on the molecule's symmetrized rings and first conformer. v1's `assignStereochemistry` keeps the legacy switch and the `_StereochemDone` check.
- `Code/GraphMol/FindStereo.cpp` (`Shared/FindStereo.h`): `Chirality::findPotentialStereo` and the predicates it applies, `Chirality::detail::isAtomPotentialTetrahedralCenter`, `isAtomPotentialNontetrahedralCenter`, `isAtomPotentialStereoAtom`, `isBondPotentialStereoBond`, and `getStereoInfo`. The bodies take the rings as a `RingInfo`; v1 passes the molecule's own, symmetrizing them first for `findPotentialStereo`, and finds bridgeheads with `queryIsAtomBridgehead`. Only `findPotentialStereo` takes a `const` molecule, for v2, and then cleans nothing and sets no properties.
- `Code/GraphMol/Bridgeheads.cpp` (`Shared/Bridgeheads.h`): `MolOps::findBridgeheads` and `MolOps::details::findRingPairs`, which take the rings as a `RingInfo`. v1 passes the molecule's own, symmetrizing them first for `findBridgeheads`.
- `Code/GraphMol/Atropisomers.cpp` (`Shared/Atropisomers.h`): `Atropisomers::cleanupAtropisomerStereoGroups`, `Atropisomers::getAtropisomerAtomsAndBonds`, and `Atropisomers::detectAtropisomerChirality` with the geometry its wedging shares. The bodies read a conformer through the accessor; v1 names one by pointer, null for none.
- `Code/GraphMol/WedgeBonds.cpp`, `Atropisomers.cpp`, and `Chirality.cpp` (`Shared/WedgeBonds.h`): `Chirality::pickBondsToWedge`, with `Chirality::detail::countChiralNbrs`, `pickBondToWedge`, and `determineBondWedgeState`; `Chirality::reapplyMolBlockWedging`; `Atropisomers::wedgeBondsFromAtropisomers` and `getAllAtomIdsForStereoGroup`; `MolOps::clearDirFlags`; `Chirality::detail::hasUnknownStereoAnnotation` and `isWigglyBond`; and `Chirality::GetMolFileBondStereoInfo`'s branches, with `Chirality::shouldBeACrossedBond`. `pickBondsToWedge` and `wedgeBondsFromAtropisomers` set bond directions, swap the atoms of the bonds they wedge, and find rings, so their bodies take a mutable molecule; v1's entry points, which take a `const` one, cast it (skearnes/rdkit#104).
- `Code/GraphMol/SmilesParse/CXSmilesOps.cpp` and `JointRing.cpp` (`SmilesParse/Shared/CXSmilesWrite.h`, `Shared/JointRing.h`): `SmilesWrite::getCXExtensions` for one molecule, with every block it writes, and `collectJRConstraints`. `MolEnumerator/LinkNode.h` splits `MolEnumerator::utils::parseLinkNodes`, which reads link-node text, out of `getMolLinkNodes`, which reads it from a molecule. The writer numbers the substance groups it writes in a map of its own, so it sets no properties on them; it picks the bonds to wedge, so its body takes a mutable molecule, and v1's `getCXExtensions` casts its `const` one (skearnes/rdkit#104). The CXSMILES parser reads the writer's table of polymer types.
- `Code/GraphMol/FileParsers/MolFileWriter.cpp` and `GenericGroups/GenericGroups.cpp` (`FileParsers/Shared/MolFileWrite.h`, `FileParsers/Shared/MolSGroupWrite.h`, and `GenericGroups/Shared/GenericGroups.h`): the mol block writer that `MolToMolBlock` and `MolToV2KMolBlock` run on their copy, `FileParserUtils::getV3000CTAB`, `FileParserUtils::moveAdditionalPropertiesToSGroups`, and `GenericGroups::convertGenericQueriesToSubstanceGroups`. The substance-group lines are templates over the substance-group type too, which `v2::SubstanceGroup` mirrors. A query policy, which `MolFileWriter.cpp` defines for v1, reads atom and bond queries and adds the SMARTSQ groups, so the shared headers need no SMARTS writer. The writer picks the bonds to wedge on the molecule it writes, so its body takes a mutable molecule, and `getV3000CTAB` casts its `const` one (skearnes/rdkit#104).
- `Code/GraphMol/new_canon.cpp` (`Shared/NewCanon.h`): `Canon::rankMolAtoms` and `Canon::rankFragmentAtoms`, with the canon atoms' setup, the three atom comparisons, and `Canon::detail::rankWithFunctor`. The bodies take the molecule's rings; v1 finds them with `fastFindRings` when the molecule has none and clears them afterward, and v2 finds them into a `RingInfo` of its own. `new_canon.h` declares the comparison functors' `operator()`, which `new_canon.cpp` defines, and gives `RefinePartitions` and `BreakTies` an overload taking the atom count.
- `Code/GraphMol/Canon.cpp` (`Shared/Canon.h`): `Canon::canonicalizeFragment`, the traversal that orders a fragment's atoms and bonds for writing, with the canonicalization of its double bond directions and chiral tags, `Canon::chiralAtomNeedsTagInversion`, and `Canon::canonicalizeEnhancedStereo`. `MolStackOps`, which each stack element type specializes, builds and reads the traversal's stack: v1's is `Canon::MolStackElem`.
- `Code/GraphMol/SmilesParse/SmilesWrite.cpp` (`SmilesParse/Shared/SmilesWrite.h`): `SmilesWrite::GetAtomSmiles`, `SmilesWrite::GetBondSmiles`, `SmilesWrite::detail::MolToSmiles`, and `MolFragmentToSmiles`. The last two write each fragment from an edited copy and return the atom and bond output orders, which v1's functions store on the molecule as `_smilesAtomOutputOrder` and `_smilesBondOutputOrder`.
- `Code/GraphMol/Atom.cpp` (`Shared/Atom.h`): `numPiElectrons`. v1 answers for an aromatic or sp3 atom without an owning molecule before calling the body.
- `Code/GraphMol/Matrices.cpp` (`Shared/Matrices.h`): `getDistanceMat` for the whole molecule, the Floyd-Warshall search that its overload for a subset of the atoms also runs, and `get3DDistanceMat`'s distances. v1 passes `get3DDistanceMat`'s body the positions of a `Conformer`, v2 those of `getConformerPositions`.
- `Code/GraphMol/Subgraphs/Subgraphs.cpp` (`Subgraphs/Shared/Subgraphs.h`): `findAllSubgraphsOfLengthN`, `findAllSubgraphsOfLengthsMtoN`, and `findAllPathsOfLengthsMtoN`, with the searches they run. v1 passes `findAllPathsOfLengthsMtoN`'s body the distance matrix it caches, v2 one it computes.
- `Code/GraphMol/CIPLabeler/CIPLabeler.cpp` (`CIPLabeler/Shared/`): the whole labeler, with its digraph, sequence rules, and configurations. `CIPMol<Mol>` binds the molecule, and the bodies read and label it through handles; v1's tests reach the templates through aliases for `ROMol`.
- `Code/GraphMol/Fingerprints/FingerprintGenerator.cpp` (`Fingerprints/Shared/FingerprintGenerator.h` and `FingerprintJSON.h`): assembling each kind of fingerprint from a generator's environments, with count simulation and additional output, fingerprinting many molecules on threads, and a generator's JSON: its keys, the argument types, and the errors for a part with no type or an unknown one.
- `Code/GraphMol/Fingerprints/MorganGenerator.cpp` (`Fingerprints/Shared/MorganGenerator.h`) and `FingerprintUtil.cpp` (`Fingerprints/Shared/FingerprintUtil.h`): Morgan's environments, bond invariants, additional output, and connectivity invariants. `MorganChirality`, which each file specializes, supplies the CIP labels for the chirality options: v1 labels the input molecule unless legacy stereo perception is on, and v2 reads the stored labels and raises for a molecule without them.
- `Code/GraphMol/Fingerprints/RDKitFPGenerator.cpp` and `FingerprintUtil.cpp` (`Fingerprints/Shared/RDKitFPGenerator.h`): the RDKit fingerprint's atom invariants, path enumeration, query bonds, bond hashes, environments, and additional output.
- `Code/GraphMol/Fingerprints/AtomPairGenerator.cpp` and `FingerprintUtil.cpp` (`Fingerprints/Shared/AtomPairGenerator.h`): the atom code, environments, bit IDs, and additional output of atom pairs. The atom code takes an atom's fields, not the atom, so v1's `getAtomCode` also serves an atom without an owning molecule.
- `Code/GraphMol/Fingerprints/TopologicalTorsionGenerator.cpp` (`Fingerprints/Shared/TopologicalTorsionGenerator.h`): the environments and additional output of topological torsions.

`Code/Bench/molops.cpp`, `Code/Bench/fingerprint.cpp`, and `Code/Bench/stereo.cpp` benchmark the shared v1 functions, to check that their speed holds.

## Duplicates to reconcile when v1 adopts RDMol

- `RDKit::v2::SubstanceGroup` (`V2/SubstanceGroup.{h,cpp}`) mirrors `RDKit::SubstanceGroup` with an `RDMol` owner in place of a `ROMol`.
- `RDKit::v2::AtomEnums` and `RDKit::v2::BondEnums` (`V2/GraphMolEnums.h`) repeat the enums nested in v1's `Atom` and `Bond`. NVIDIA's branch defines `Atom`'s and `Bond`'s enumerators from them.
- `RDKit::v2::PropToken` and its tokens (`V2/PropToken.{h,cpp}`) live in `types.h` and `types.cpp` on NVIDIA's branch.
- `hasNonTetrahedralStereo` for an `RDMol`, in `V2/MolAccess.h`, repeats the chiral tags that v1's `Chirality::hasNonTetrahedralStereo` checks.
- `isAtomBridgehead` for an `RDMol`, in `V2/Chirality.cpp`, repeats the degree and ring bond checks of v1's `queryIsAtomBridgehead` before calling the shared bridgehead finder, and `symbol`, in `V2/MolAccess.h`, repeats v1's `Atom::getSymbol`.
- `molFrags` for an `RDMol`, in `V2/FindRings.cpp`, repeats v1's `MolOps::getMolFrags` for atom indices, and `fragmentIndices` and `fragmentCopies`, in `V2/MolAccess.h`, repeat its numbering of the fragments and its copies of them for the SMILES writer.
- `RDKit::v2::detail::MolStackElem` (`V2/Canon.h`) repeats v1's `Canon::MolStackElem` with an atom or bond index in place of a pointer.
- `RDKit::v2::QueryOps::isMetal` repeats the element list of v1's `M` query, and `RDKit::v2::QueryOps::isAtomDummy`, `hasBondTypeQuery`, `hasComplexBondTypeQuery`, and `isComplexQuery` repeat v1's functions of those names for `RDMol` atoms and queries.
- v2's fingerprint generator classes (`Fingerprints/V2/FingerprintGenerator.h`, `MorganGenerator.h`, `RDKitFPGenerator.h`, `AtomPairGenerator.h`, and `TopologicalTorsionGenerator.h`) repeat v1's declarations for an `RDMol`, since a virtual method cannot be a template over the molecule type. Their bodies are shared; only the classes and their small methods (`infoString`, `clone`, `getResultSize`, the factories) are repeated, with `defaultGenerator`'s switch in `Fingerprints/V2/FingerprintGenerator.cpp` repeating the one in v1's default-generator functions.

## Temporary code

Remove these once v1 functions accept `RDMol` and `ROMol` is retired:

- `Code/GraphMol/V2/RDMolConversion.{h,cpp}` and `Code/GraphMol/V2/catch_rdmol_conversion.cpp`.
- The v1 comparisons in `Code/GraphMol/V2/catch_rdmol_ops.cpp` and `Code/GraphMol/SmilesParse/V2/catch_smiles_write.cpp`, which need the conversions and v1's functions.
- `Code/GraphMol/MolAccess.h`, the handles, and the templates in `Shared/`, which then need only `RDMol`.
- `RDMolFromSmiles` parses with v1's `MolFromSmiles` and converts with `toRDMol`, so it throws for SMILES with queries, until the parser builds an `RDMol`. #14 has NVIDIA's parser as a later fast path.
- `RDMol::getConformerId`, `RDMol::getAtomBookmarks`, and `RDMol::getBondBookmarks`, unless other code has come to use them.

## Changes to NVIDIA's code

`RDMol::getConformerId`, `RDMol::getAtomBookmarks`, and `RDMol::getBondBookmarks` are additions, for the conversions.

`RDMol` counts hydrogens as [Hydrogens](#hydrogens) describes. `AtomData` has no `numExplicitHs`; `noImplicit` is `implicitHsFixed`; `getAtomNumHs`, `getAtomDegree`, and `getAtomValence` take `NeighborType` in place of `getAtomTotalNumHs`, `getAtomTotalDegree`, and `AtomData`'s valence getters. NVIDIA's ported code that reads those goes through the new API.

NVIDIA's ports test for metals with an `RDMol` atom query (`makeMAtomQuery2`). `RDKit::v2::QueryOps::isMetal` checks the atomic number against the same list instead, since v2 has no atom query constructors yet.

`RDKit::v2::SubstanceGroup` inherits `RDProps` privately, so its properties are set and cleared only through non-`const` methods, and `getOwningMol` returns a `const RDMol &` from a `const` group. See [Threads](#threads).

`RDMol` holds v1's `RingInfo` (flattened in rdkit/rdkit#9477) where NVIDIA's branch has `RingInfoCache`, so both molecule types share one ring type and the conversions copy it whole, ring families included. NVIDIA's code that reads `RingInfoCache`'s vectors (`FindRings.cpp`, `Aromaticity.cpp`, `Kekulize.cpp`, `QueryOps.cpp`) goes through `RingInfo`'s API when it is ported. Differences to watch:

- `RingInfo` stores indices as `int` and keeps separate ring starts for atoms and bonds; ring finding fills it with `initialize` and `addRings`, and `RingInfoCache`'s scratch vectors become locals.
- `minAtomRingSize` and `minBondRingSize` return 0 for an atom or bond in no ring, where `RingInfoCache` returns `UINT32_MAX`.
- `numFusedBonds` counts each shared bond once per ring, where `RingInfoCache` counts it once per other ring sharing it; the two differ for a bond in three or more rings.
- `areRingsFused` and `numFusedBonds` compute fused-ring information on first use, so they are not `const`.

Fixes that NVIDIA's `rietmann-nv/rdkit:rdmol_upload` branch (a superset of rdkit/rdkit#9059's) does not have, each with a test in `catch_rdmol.cpp`, `catch_rdmol_conversion.cpp`, or `catch_rdmol_ops.cpp`:

- `RDMol` copy assignment copies queries and replaces the monomer info; the move operations carry queries.
- `clear()` and the move operations leave `atomBondStarts` holding its leading entry.
- Copying one conformer by ID keeps its ID when the source's conformer IDs are their indices.
- Removing an atom or bond removes every instance of its index from a bookmark.
- Removing an atom without monomer info shifts later atoms' monomer info.
- The implicit-valence calculation uses the explicit valence it computes when the atom's cache is unset, rather than the unset cache, so `hasAtomValenceViolation` accepts valid atoms that have no cache. v1's `calculateImplicitValence` in `Atom.cpp` reads its cache the same way.
- `getTwiceBondType` gives `DATIVEL`, `DATIVER`, `OTHER`, and `THREECENTER` bonds v1's valence contributions, where NVIDIA's fails on them.
- `PropToken::computeHash` copies bytes instead of reading through a misaligned `uint64_t` pointer; null tokens compare unequal to non-null ones and to strings; the conversion to `bool` is explicit.
- Aromaticity perception counts each bond of a fused ring system once, as v1 does, so its search over ring combinations stops once every bond is aromatic. NVIDIA's counts a bond once per ring that holds it, so its search never stops early when rings share bonds, and its `numArom` counts the central ring of [4]circulene, which v1's does not.
- `cleanupAtropisomers` gives the copy on which it computes hybridizations a non-strict property cache, as v1's `sanitizeMol` does, so it works on a molecule without one. NVIDIA's skips the cache and fails on such a molecule.

## Merging

- Pull requests into `rdkit-v2` merge with a merge commit, not a squash, so the commits that copy NVIDIA's code verbatim stay separate from the ones that change it.
- Bring rdkit/rdkit `master` into `rdkit-v2` through a pull request too.
