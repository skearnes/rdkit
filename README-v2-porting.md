# Porting Python code to RDKit v2

This guide shows v1 code that uses `rdkit.Chem` next to the same code with `rdkit.Chem.v2`. v2 binds only part of v1's API so far ([README-v2.md](README-v2.md#python) lists what), so a port converts at the edges: build a v2 molecule from a v1 one, run the v2 functions, and convert back for anything v2 does not have yet. The examples run in CI, in order, sharing one namespace.

## Checklist

1. Parse with `v2.MolFromSmiles(smiles)`, or convert a v1 molecule with `v2.Mol(mol)`.
2. Replace `Chem.F(mol, ...)` with `v2.F(mol, ...)` for each [bound function](#molops-functions). Arguments, keywords, and defaults are unchanged.
3. Replace v1's explicit-hydrogen calls ([Hydrogens](#hydrogens)).
4. Convert back with `mol.ToV1()` for everything else, such as reading properties.

## Molecules

`v2.MolFromSmiles` takes the arguments of `Chem.MolFromSmiles` and returns `None` where it does. It parses with v1's parser and converts, so a SMILES with queries, such as a `~` bond, raises `ValueError`.

```pycon
>>> from rdkit import Chem
>>> from rdkit.Chem import v2
>>> mol = v2.MolFromSmiles("c1ccccc1O")
>>> copy = v2.Mol(mol)
>>> v2.MolToSmiles(copy)
'Oc1ccccc1'
>>> v2.MolFromSmiles("c1cccc1") is None
True
```

`v2.Mol` of a `Chem.Mol` converts it; `v2.Mol` of a `v2.Mol` copies it. `ToV1()` returns a new `Chem.Mol`; call `Chem.RWMol(mol.ToV1())` for an editable one.

Atoms and bonds read as in v1:

```pycon
>>> [atom.GetAtomicNum() for atom in mol.GetAtoms()]
[6, 6, 6, 6, 6, 6, 8]
>>> atom = mol.GetAtomWithIdx(6)
>>> atom.GetDegree(), atom.GetTotalNumHs(), [n.GetIdx() for n in atom.GetNeighbors()]
(1, 1, [5])
>>> mol.GetBondBetweenAtoms(5, 6).GetIdx()
5
```

A `v2.Atom` or `v2.Bond` holds its molecule, so it stays valid after the molecule's last name is gone.

## MolOps functions

These take a `v2.Mol` where v1's take a `Chem.Mol`:

| Changes the molecule in place | Returns a new molecule |
| --- | --- |
| `SanitizeMol`, `Kekulize`, `KekulizeIfPossible`, `SetAromaticity`, `Cleanup`, `CleanupOrganometallics`, `AssignRadicals`, `SetConjugation`, `SetHybridization`, `CleanupChirality`, `CleanupAtropisomers`, `AssignStereochemistry`, `SetBondStereoFromDirections`, `FastFindRings`, `FindRingFamilies`, `GetSSSR`, `GetSymmSSSR` | `RemoveHs`, `RemoveAllHs` |

`GetDistanceMatrix` returns a numpy array as v1's does, but takes no `force` or `prefix`: v2 computes the matrix on each call and stores nothing on the molecule.

```pycon
>>> mol = v2.Mol(Chem.MolFromSmiles("c1ccccc1C1CC1", sanitize=False))
>>> v2.SanitizeMol(mol)
SanitizeFlags.SANITIZE_NONE
>>> v2.GetSSSR(mol)
[[6, 7, 8], [0, 1, 2, 3, 4, 5]]
>>> with_hs = v2.Mol(Chem.AddHs(Chem.MolFromSmiles("CO")))
>>> without_hs = v2.RemoveHs(with_hs)
>>> with_hs.GetNumAtoms(), without_hs.GetNumAtoms()
(6, 2)
>>> v2.GetDistanceMatrix(without_hs)
array([[0., 1.],
       [1., 0.]])
```

Failures raise v1's exceptions, and `catchErrors` works as in v1:

```pycon
>>> bad = v2.Mol(Chem.MolFromSmiles("c1cccc1", sanitize=False))
>>> v2.SanitizeMol(bad)
Traceback (most recent call last):
    ...
rdkit.Chem.rdchem.KekulizeException: Can't kekulize mol.  Unkekulized atoms: 0 1 2 3 4
>>> v2.SanitizeMol(v2.Mol(Chem.MolFromSmiles("c1cccc1", sanitize=False)), catchErrors=True)
SanitizeFlags.SANITIZE_KEKULIZE
```

As in v1, a failed sanitization can leave the molecule partly changed (here, its ring's bonds become single), so retry on a fresh copy.

## Stereo perception

`AssignStereochemistry`, `SetBondStereoFromDirections`, and `FindPotentialStereo` take v1's arguments and run v1's perception without legacy stereo perception, whatever `Chem.SetUseLegacyStereoPerception` says. Like v1's, `AssignStereochemistry` then sets no CIP labels: assign them with `AssignCIPLabels` ([CIP labels](#cip-labels)). `FindPotentialStereo` returns v1's `Chem.StereoInfo` objects. Without `cleanIt` it leaves the molecule as it is, where v1 sets properties such as `_ChiralAtomRank`, so it can run while other threads read the molecule:

```pycon
>>> ring = Chem.MolFromSmiles("C[C@H]1CC[C@@H](C)CC1")
>>> v2_ring = v2.Mol(ring)
>>> [(info.type.name, info.centeredOn) for info in v2.FindPotentialStereo(v2_ring)]
[('Atom_Tetrahedral', 1), ('Atom_Tetrahedral', 4)]
>>> def describe(infos):
...     return [(info.type, info.centeredOn, info.descriptor) for info in infos]
>>> describe(v2.FindPotentialStereo(v2_ring)) == describe(Chem.FindPotentialStereo(ring))
True
```

## Hydrogens

v1 gives an atom two hydrogen counts, explicit (stored) and implicit (computed), and a `noImplicit` flag that turns the computed one off. v2 gives it one count of hydrogens outside the graph, either computed or fixed:

| v1 | v2 |
| --- | --- |
| `atom.GetNumExplicitHs() + atom.GetNumImplicitHs()` | `atom.GetNumImplicitHs()` |
| `atom.GetNoImplicit()` | `atom.GetImplicitHsFixed()` |
| `atom.SetNumExplicitHs(n)` and `atom.SetNoImplicit(True)` | `atom.SetNumImplicitHs(n)` |
| `atom.SetNoImplicit(False)` | `atom.SetImplicitHsFixed(False)` |
| `atom.GetTotalNumHs()` | `atom.GetTotalNumHs()` |

```pycon
>>> v1 = Chem.MolFromSmiles("[CH3]C")
>>> [(a.GetNumExplicitHs(), a.GetNumImplicitHs(), a.GetNoImplicit()) for a in v1.GetAtoms()]
[(3, 0, True), (0, 3, False)]
>>> mol = v2.Mol(v1)
>>> [(a.GetNumImplicitHs(), a.GetImplicitHsFixed()) for a in mol.GetAtoms()]
[(3, True), (3, False)]
```

`GetNumImplicitHs` keeps its name but changes its meaning: for the bracket atom above, v1 returns 0 and v2 returns 3. Port each call by what it meant, using the table.

A v1 atom with explicit hydrogens but without `noImplicit`, like pyrrole's `[nH]`, becomes fixed in v2, so it comes back with `noImplicit` set. Its hydrogen count does not change:

```pycon
>>> pyrrole = Chem.MolFromSmiles("c1cc[nH]c1")
>>> n = pyrrole.GetAtomWithIdx(3)
>>> n.GetNoImplicit(), n.GetTotalNumHs()
(False, 1)
>>> n = v2.Mol(pyrrole).ToV1().GetAtomWithIdx(3)
>>> n.GetNoImplicit(), n.GetTotalNumHs()
(True, 1)
```

## Arrays

v1's `conf.GetPositions()` copies a conformer's positions. v2's `mol.GetConformerPositions(confId)` is a read-only view of the molecule's own, so it copies nothing and keeps the molecule alive; `np.array(positions)` gives a copy to change. A loop over atoms or bonds that reads one field becomes one call:

```pycon
>>> import numpy as np
>>> ethanol = Chem.MolFromSmiles("CCO")
>>> conf = Chem.Conformer(3)
>>> conf.SetPositions(np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0]]))
>>> conf_id = ethanol.AddConformer(conf)
>>> ethanol.GetConformer(conf_id).GetPositions()[2]
array([2. , 1.4, 0. ])
>>> mol = v2.Mol(ethanol)
>>> mol.GetConformerPositions(conf_id)[2]
array([2. , 1.4, 0. ])
>>> [atom.GetAtomicNum() for atom in ethanol.GetAtoms()]
[6, 6, 8]
>>> mol.GetAtomicNums()
array([6, 6, 8], dtype=uint8)
>>> [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in ethanol.GetBonds()]
[(0, 1), (1, 2)]
>>> mol.GetBondAtomIndices().tolist()
[[0, 1], [1, 2]]
```

`GetFormalCharges()` and `GetBondTypes()` work the same way; a bond type is the value of its `Chem.BondType`. `GetAdjacency()` views the neighbor lists that `GetNeighbors()` walks ([Arrays](README-v2.md#arrays)).

## Canonical ranking

`v2.CanonicalRankAtoms` and `v2.CanonicalRankAtomsInFragment` take v1's arguments and return v1's ranks, with -1 for each atom outside the fragment. A negative index raises `ValueError`.

```pycon
>>> diol = v2.MolFromSmiles("OCCO")
>>> list(v2.CanonicalRankAtoms(diol, breakTies=False))
[0, 2, 2, 0]
>>> list(v2.CanonicalRankAtoms(diol))
[0, 2, 3, 1]
>>> list(v2.CanonicalRankAtomsInFragment(diol, atomsToUse=[0, 1], bondsToUse=[0]))
[3, 2, -1, -1]
```

## SMILES

`v2.MolToSmiles`, `v2.MolFragmentToSmiles`, `v2.MolToCXSmiles`, and `v2.MolFragmentToCXSmiles` take v1's arguments, or a `Chem.SmilesWriteParams`, and write v1's SMILES and CXSMILES:

```pycon
>>> serine = v2.MolFromSmiles("N[C@@H](CO)C(=O)O")
>>> v2.MolToSmiles(serine)
'N[C@@H](CO)C(=O)O'
>>> v2.MolToSmiles(serine, isomericSmiles=False)
'NC(CO)C(=O)O'
>>> params = Chem.SmilesWriteParams()
>>> params.allHsExplicit = True
>>> v2.MolFragmentToSmiles(serine, params, atomsToUse=[0, 1, 2, 3])
'[NH2][CH][CH2][OH]'
>>> lactate = v2.MolFromSmiles("C[C@H](O)C(=O)O |&1:1|")
>>> v2.MolToCXSmiles(lactate)
'C[C@H](O)C(=O)O |&1:1|'
>>> v2.MolToCXSmiles(lactate, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_NONE)
'C[C@H](O)C(=O)O'
```

`MolToCXSmiles` takes v1's `Chem.CXSmilesFields` and `Chem.RestoreBondDirOption`. The writers leave the molecule as it is, where v1 stores the output order on it as `_smilesAtomOutputOrder` and `_smilesBondOutputOrder`, and v1's `MolFragmentToCXSmiles` wedges its bonds. A negative index in `atomsToUse` or `bondsToUse` raises `ValueError`. Random SMILES (`doRandom`) draw from the generator that v1's writers share, so v2 writes them with the GIL held, as v1 does.

## CIP labels

`rdkit.Chem.v2.rdCIPLabeler.AssignCIPLabels` labels a v2 molecule in place, with v1's arguments, and stores v1's labels. A `v2.Mol` has no `GetProp` yet, so read them from `ToV1()`:

```pycon
>>> from rdkit.Chem import rdCIPLabeler
>>> from rdkit.Chem.v2 import rdCIPLabeler as v2CIPLabeler
>>> mol = Chem.MolFromSmiles("C/C=C/[C@@H](F)Cl")
>>> v2_mol = v2.Mol(mol)
>>> rdCIPLabeler.AssignCIPLabels(mol)
>>> v2CIPLabeler.AssignCIPLabels(v2_mol)
>>> labeled = v2_mol.ToV1()
>>> [(atom.GetIdx(), atom.GetProp("_CIPCode")) for atom in labeled.GetAtoms() if atom.HasProp("_CIPCode")]
[(3, 'S')]
>>> [(bond.GetIdx(), bond.GetProp("_CIPCode")) for bond in labeled.GetBonds() if bond.HasProp("_CIPCode")]
[(1, 'E')]
```

## Fingerprints

`rdkit.Chem.v2.rdFingerprintGenerator` has v1's Morgan, RDKit, atom-pair, and topological torsion fingerprint generators, and its `GetFPs` functions, under v1's names. Its generators take v2 molecules and return v1's fingerprint types, so code that compares or stores fingerprints is unchanged, and `AdditionalOutput` and the options are v1's classes:

```pycon
>>> from rdkit.Chem import rdFingerprintGenerator
>>> from rdkit.Chem.v2 import rdFingerprintGenerator as v2FingerprintGenerator
>>> aspirin = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
>>> generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
>>> v2_generator = v2FingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
>>> v2_generator.GetFingerprint(v2.Mol(aspirin)) == generator.GetFingerprint(aspirin)
True
>>> output = rdFingerprintGenerator.AdditionalOutput()
>>> output.AllocateAtomCounts()
>>> fp = v2_generator.GetFingerprint(v2.Mol(aspirin), additionalOutput=output)
>>> output.GetAtomCounts()
(2, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2)
>>> rdkit_generator = rdFingerprintGenerator.GetRDKitFPGenerator(maxPath=5)
>>> v2_rdkit_generator = v2FingerprintGenerator.GetRDKitFPGenerator(maxPath=5)
>>> v2_rdkit_generator.GetFingerprint(v2.Mol(aspirin)) == rdkit_generator.GetFingerprint(aspirin)
True
>>> pairs = rdFingerprintGenerator.GetAtomPairGenerator(maxDistance=5)
>>> v2_pairs = v2FingerprintGenerator.GetAtomPairGenerator(maxDistance=5)
>>> v2_pairs.GetSparseCountFingerprint(v2.Mol(aspirin)) == pairs.GetSparseCountFingerprint(aspirin)
True
>>> fp_type = rdFingerprintGenerator.FPType.TopologicalTorsionFP
>>> v2FingerprintGenerator.GetFPs([v2.Mol(aspirin)], fp_type) == rdFingerprintGenerator.GetFPs([aspirin], fp_type)
True
```

The chirality options read the CIP labels that `AssignCIPLabels` stores, as v1's do without legacy stereo perception, and v2 ignores that setting. For a molecule whose stereochemistry is not assigned, v1 and v2 assign it and the labels on a copy, which Morgan's environments read. Where an option reads labels that the molecule itself lacks, v1 adds them to the molecule and v2 raises `ValueError`, since its generators leave the molecule unchanged. Label the v2 molecule first:

```pycon
>>> alanine = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
>>> v2_alanine = v2.Mol(alanine)
>>> chiral = v2FingerprintGenerator.GetMorganGenerator(includeChirality=True)
>>> chiral.GetFingerprint(v2_alanine)
Traceback (most recent call last):
    ...
rdkit.rdBase.ValueErrorException: the chirality options need CIPLabeler's labels: assign them first with v2's CIPLabeler
>>> v2CIPLabeler.AssignCIPLabels(v2_alanine)
>>> legacy = Chem.GetUseLegacyStereoPerception()
>>> Chem.SetUseLegacyStereoPerception(False)
>>> v1_chiral = rdFingerprintGenerator.GetMorganGenerator(includeChirality=True)
>>> chiral.GetFingerprint(v2_alanine) == v1_chiral.GetFingerprint(alanine)
True
>>> Chem.SetUseLegacyStereoPerception(legacy)
```

## Threads

v1's MolOps functions hold the GIL, so Python threads take turns running them. v2's release it: calls that only read a molecule run at the same time, and a call that changes a molecule waits until no other call is using it. Here, eight threads copy one shared molecule at once and kekulize their own copies:

```pycon
>>> from concurrent.futures import ThreadPoolExecutor
>>> shared = v2.Mol(Chem.MolFromSmiles("c1ccc2ccccc2c1"))
>>> def kekulized_copy(_):
...     copy = v2.Mol(shared)
...     v2.Kekulize(copy, clearAromaticFlags=True)
...     return v2.MolToSmiles(copy)
>>> with ThreadPoolExecutor(8) as pool:
...     sorted(set(pool.map(kekulized_copy, range(100))))
['C1=CC=C2C=CC=CC2=C1']
```

## Not bound yet

Convert with `ToV1()` to use these with a v2 molecule:

- writing mol blocks and random SMILES lists (`MolToMolBlock`, `MolToRandomSmilesVect`), and parsing anything but SMILES (`MolFromSmarts`, mol blocks);
- properties (`GetProp`, `SetProp`, and their kinds);
- conformer objects (`GetConformer`, `GetConformers`) and writing positions, stereo groups, and substance groups;
- editing (`RWMol`), pickling, and copying with `copy.deepcopy`;
- everything outside `MolOps`, stereo perception, the SMILES writers, canonical ranking, the fingerprint generators, and `AssignCIPLabels`: substructure search, the other fingerprints, descriptors, and drawing.
