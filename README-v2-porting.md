# Porting Python code to RDKit v2

This guide shows v1 code that uses `rdkit.Chem` next to the same code with `rdkit.V2.Chem`. v2 binds only part of v1's API so far, so a port converts at the edges: build a v2 molecule, run the v2 functions, and convert back for anything else. The examples run in CI, in order.

## Checklist

1. Import `rdkit.V2.Chem` ([Imports](#imports)).
2. Parse with `ChemV2.MolFromSmiles(smiles)` or `ChemV2.MolFromMolBlock(block)`, or convert a v1 molecule with `ChemV2.Mol(mol)`.
3. Replace `ChemV1.F(mol, ...)` with `ChemV2.F(mol, ...)` for each function v2 binds. Arguments, keywords, and defaults are unchanged.
4. Replace v1's explicit-hydrogen calls ([Hydrogens](#hydrogens)).
5. Convert back with `mol.ToV1()` for everything else, such as drawing.

## Imports

Code that needs only what v2 binds changes its imports and keeps its calls, apart from those for explicit [hydrogens](#hydrogens). `rdkit.V2.Chem` and its modules have v1's names, and export the v1 types that their functions use, such as `BondType` and `SmilesWriteParams`:

```pycon
>>> from rdkit.V2 import Chem
>>> from rdkit.V2.Chem import rdFingerprintGenerator
>>> mol = Chem.MolFromSmiles("c1ccccc1O")
>>> params = Chem.SmilesWriteParams()
>>> params.doKekule = True
>>> Chem.MolToSmiles(mol, params)
'OC1=CC=CC=C1'
```

Code that needs both versions names each. `rdkit.V1` is another name for `rdkit`, so `rdkit.V1.Chem` is the same module as `rdkit.Chem`. Code that says `rdkit.V1` keeps its meaning if `rdkit.Chem` becomes v2. In the rest of this guide, `ChemV1` is v1 and `ChemV2` is v2:

```pycon
>>> from rdkit.V1 import Chem as ChemV1
>>> from rdkit.V2 import Chem as ChemV2
```

## Molecules

`ChemV2.MolFromSmiles`, `MolFromMolBlock`, `MolFromMolFile`, and the SD file suppliers parse with v1's parsers, convert, and then sanitize and perceive stereo without legacy modes, whatever `ChemV1.SetUseLegacyRingFinding` and `ChemV1.SetUseLegacyStereoPerception` say. `ChemV2.Mol` converts a `ChemV1.Mol` or copies a `ChemV2.Mol`, and `ToV1()` returns a new `ChemV1.Mol`. Atoms and bonds have most of v1's getters, under v1's names. There is no `HasOwningMol`, since every atom, bond, and conformer has a molecule:

```pycon
>>> mol = ChemV2.MolFromSmiles("c1ccccc1O")
>>> [atom.GetAtomicNum() for atom in mol.GetAtoms()]
[6, 6, 6, 6, 6, 6, 8]
>>> mol.GetBondBetweenAtoms(5, 6).GetIdx()
5
>>> ChemV1.MolToSmiles(mol.ToV1())
'Oc1ccccc1'
```

## MolOps functions

v2 binds v1's sanitization, Kekulization, aromaticity, ring-finding, stereo, and hydrogen functions under v1's names. Those that change the molecule do so in place, as v1's do; `AddHs`, `RemoveHs`, and `RemoveAllHs` return a new one. Failures raise v1's exceptions.

```pycon
>>> mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccccc1C1CC1", sanitize=False))
>>> ChemV2.SanitizeMol(mol)
SanitizeFlags.SANITIZE_NONE
>>> ChemV2.GetSSSR(mol)
[[6, 7, 8], [0, 1, 2, 3, 4, 5]]
>>> with_hs = ChemV2.AddHs(ChemV2.MolFromSmiles("CO"))
>>> with_hs.GetNumAtoms(), ChemV2.RemoveHs(with_hs).GetNumAtoms()
(6, 2)
```

Functions that only read a molecule store nothing on it. `GetDistanceMatrix`, `Get3DDistanceMatrix`, and `GetAdjacencyMatrix` compute the matrix on each call, and `FindMesoCenters` returns its pairs without setting `_mesoOtherAtom`:

```pycon
>>> tartaric_acid = ChemV2.MolFromSmiles("OC(=O)[C@H](O)[C@H](O)C(=O)O")
>>> ChemV2.FindMesoCenters(tartaric_acid)
((3, 5),)
>>> tartaric_acid.GetAtomWithIdx(3).HasProp("_mesoOtherAtom")
False
```

`GetMolFrags`, `RenumberAtoms`, and `CombineMols` return new molecules and keep more than v1's. `RenumberAtoms` keeps the molecule's substance groups and its properties, except computed ones. Every fragment has the molecule's properties, which v1 drops from fragments of one atom:

```pycon
>>> salt = ChemV2.MolFromSmiles("CC(=O)[O-].[Na+]")
>>> salt.SetProp("_Name", "sodium acetate")
>>> [(ChemV2.MolToSmiles(fragment), fragment.GetProp("_Name")) for fragment in ChemV2.GetMolFrags(salt, asMols=True)]
[('CC(=O)[O-]', 'sodium acetate'), ('[Na+]', 'sodium acetate')]
>>> ChemV2.MolToSmiles(ChemV2.RenumberAtoms(salt, [4, 3, 1, 2, 0]), canonical=False)
'[Na+].[O-]C(=O)C'
```

`DeleteSubstructs`, `ReplaceSubstructs`, `ReplaceSidechains`, `ReplaceCore`, `MurckoDecompose`, `FragmentOnBonds`, `FragmentOnSomeBonds`, and `FragmentOnBRICSBonds` return new molecules as v1's do. `DeleteSubstructs` leaves an atom's fixed hydrogen count, such as that of `[nH]`, as it is, where v1 adds computed hydrogens for the bonds that the atom loses. When one core atom has several sidechains, `ReplaceCore` numbers them in the order in which it finds them, where v1's numbers vary from call to call:

```pycon
>>> mol = ChemV2.MolFromSmiles("NC(O)F")
>>> ChemV2.MolToSmiles(ChemV2.ReplaceCore(mol, ChemV2.MolFromSmarts("[#6]")))
'[1*]N.[2*]O.[3*]F'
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

v1's `GetValence`, `GetExplicitValence`, and `GetImplicitValence` split the valence between the two counts, so v2 has only `GetTotalValence()`. `GetNumImplicitHs` keeps its name but changes its meaning, so port each call by what it meant:

```pycon
>>> v1 = ChemV1.MolFromSmiles("[CH3]C")
>>> [(a.GetNumExplicitHs(), a.GetNumImplicitHs(), a.GetNoImplicit()) for a in v1.GetAtoms()]
[(3, 0, True), (0, 3, False)]
>>> [(a.GetNumImplicitHs(), a.GetImplicitHsFixed()) for a in ChemV2.Mol(v1).GetAtoms()]
[(3, True), (3, False)]
```

## Arrays

A loop over atoms or bonds that reads one field becomes one call that returns a numpy array. Each call copies, so keep the array rather than calling again in a loop, and changing it leaves the molecule as it is.

```pycon
>>> import numpy as np
>>> mol = ChemV2.MolFromSmiles("CCO")
>>> conf = ChemV2.Conformer(3)
>>> conf.SetPositions(np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0]]))
>>> conf_id = mol.AddConformer(conf)
>>> mol.GetConformerPositions(conf_id)[2]
array([2. , 1.4, 0. ])
>>> mol.GetAtomicNums()
array([6, 6, 8], dtype=uint8)
>>> mol.GetBondAtomIndices().tolist()
[[0, 1], [1, 2]]
```

## Conformers

`ChemV2.Conformer` has v1's other methods, apart from those for properties. As in v1, `AddConformer` copies a conformer and keeps its ID, even if another conformer has it, unless `assignId` is true:

```pycon
>>> mol.AddConformer(conf, assignId=True)
1
>>> mol.GetConformer(1).SetAtomPosition(2, [2.0, -1.4, 0.0])
>>> [conf.GetPositions()[2].tolist() for conf in mol.GetConformers()]
[[2.0, 1.4, 0.0], [2.0, -1.4, 0.0]]
```

## Stereo groups

Stereo groups have v1's methods and functions. A group from `GetStereoGroups` raises once the molecule's groups have been replaced or one has been removed, where v1's refers to freed memory:

```pycon
>>> mol = ChemV2.MolFromSmiles("C[C@H](F)[C@H](Cl)Br |o1:1|")
>>> group = ChemV2.CreateStereoGroup(ChemV2.StereoGroupType.STEREO_AND, mol, [3])
>>> mol.SetStereoGroups(mol.GetStereoGroups() + [group])
>>> [[atom.GetIdx() for atom in group.GetAtoms()] for group in mol.GetStereoGroups()]
[[1], [3]]
```

`SetStereoGroups` also raises for a group of another molecule's bonds, which v1 takes.

## Substance groups

Substance groups have v1's methods and functions. As in v1, `GetMolSubstanceGroups` returns copies, and the other functions return groups of the molecule:

```pycon
>>> mol = ChemV2.MolFromSmiles("CCOC")
>>> group = ChemV2.CreateMolDataSubstanceGroup(mol, "pKa", "4.5")
>>> group.SetAtoms([1, 2])
>>> ChemV2.MolToCXSmiles(mol)
'CCOC |SgD:1,2:pKa:4.5::::|'
```

A group of the molecule raises once any substance group has been removed from it, and keeps working after others are added, where v1's refers to freed memory in both cases. `AddMolSubstanceGroup` raises `ValueError` for a group with atoms or bonds that the molecule doesn't have, which v1 stores. Reading a property as the wrong type raises `ValueError`, where v1 raises `RuntimeError`.

## Monomer information

`GetMonomerInfo()` and `GetPDBResidueInfo()` return copies, where v1 returns the atom's own. Store a change with the setter:

```pycon
>>> nitrogen = ChemV2.Mol(ChemV1.MolFromSequence("AG")).GetAtomWithIdx(0)
>>> info = nitrogen.GetPDBResidueInfo()
>>> info.SetChainId("B")
>>> nitrogen.GetPDBResidueInfo().GetChainId()
'A'
>>> nitrogen.SetPDBResidueInfo(info)
>>> nitrogen.GetPDBResidueInfo().GetChainId()
'B'
```

## Editing

`ChemV2.Mol` stands in for both `ChemV1.Mol` and `ChemV1.RWMol`, and `ChemV2.Atom` for `ChemV1.Atom`:

```pycon
>>> mol = ChemV2.MolFromSmiles("CCO")
>>> mol.AddBond(1, mol.AddAtom(ChemV2.Atom("N")), ChemV1.BondType.SINGLE)
3
>>> ChemV2.SanitizeMol(mol)
SanitizeFlags.SANITIZE_NONE
>>> ChemV2.MolToSmiles(mol)
'CC(N)O'
```

There is no `GetMol()`, since the molecule needs no conversion. Drop the call, or use `ChemV2.Mol(mol)` where the copy matters.

An atom or bond obtained before a removal raises when used after it, since its index may have changed. So does a conformer once conformers have been removed. Remove in a batch edit to keep using them until it ends:

```pycon
>>> atom = mol.GetAtomWithIdx(3)
>>> with mol:
...     for neighbor in mol.GetAtomWithIdx(1).GetNeighbors():
...         if neighbor.GetAtomicNum() != 6:
...             mol.RemoveAtom(neighbor.GetIdx())
>>> ChemV2.MolToSmiles(mol)
'CC'
>>> atom.GetSymbol()
Traceback (most recent call last):
    ...
RuntimeError: Atoms or bonds have been removed from the molecule since this atom or bond was obtained from it, so its index may have changed. Get it from the molecule again.
```

`ReplaceAtom` and `ReplaceBond` with `preserveProps=True` keep the old properties that the new atom or bond does not have, as v1 documents; v1 drops the new one's properties ([#159](https://github.com/skearnes/rdkit/issues/159)). `ReplaceBond` takes the new bond's stereo atoms only if they are neighbors of the bond's atoms. `InsertMol` also takes the molecule itself.

## SMILES, SMARTS, and canonical ranking

The SMILES, CXSMILES, SMARTS, and CXSMARTS writers and the canonical ranking functions take v1's arguments and give v1's results. They leave the molecule as it is, where v1 stores the output order on it; `MolToSmilesWithOrder`, `MolFragmentToSmilesWithOrder`, and `MolFragmentToCXSmilesWithOrder` return the order with the SMILES instead, and `MolToSmartsWithOrder` and `MolFragmentToSmartsWithOrder` with the SMARTS.

```pycon
>>> serine = ChemV2.MolFromSmiles("N[C@@H](CO)C(=O)O")
>>> ChemV2.MolToSmiles(serine, isomericSmiles=False)
'NC(CO)C(=O)O'
>>> ChemV2.MolToCXSmiles(ChemV2.MolFromSmiles("C[C@H](O)C(=O)O |&1:1|"))
'C[C@H](O)C(=O)O |&1:1|'
>>> amide = ChemV2.MolFromSmarts("[#6]C(=O)[N;!H0]")
>>> ChemV2.MolToSmarts(amide)
'[#6]C(=O)[N&!H0]'
>>> amide.GetAtomWithIdx(3).GetSmarts()
'[N&!H0]'
>>> list(ChemV2.CanonicalRankAtoms(ChemV2.MolFromSmiles("OCCO")))
[0, 2, 3, 1]
>>> ethanol = ChemV1.MolFromSmiles("OCC")
>>> ChemV1.MolToSmiles(ethanol)
'CCO'
>>> list(ethanol.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
[2, 1, 0]
>>> ChemV2.MolToSmilesWithOrder(ChemV2.Mol(ethanol))
('CCO', [2, 1, 0], [1, 0])
```

## Mol blocks

`MolToMolBlock`, `MolToV2KMolBlock`, `MolToV3KMolBlock`, `MolToMolFile`, and `MolToV3KMolFile` take v1's arguments: a `ChemV1.MolWriterParams` or v1's keywords for its fields, and a conformer ID. As in v1, a molecule without a conformer is written with 2D coordinates unless `includeStereo` is off:

```pycon
>>> ethanol = ChemV1.MolFromSmiles("CCO")
>>> block = ChemV2.MolToMolBlock(ChemV2.Mol(ethanol), forceV3000=True)
>>> block == ChemV1.MolToMolBlock(ethanol, forceV3000=True)
True
```

`MolFromMolBlock` and `MolFromMolFile` take v1's arguments, and return `None` or raise where v1's do:

```pycon
>>> ChemV2.MolToSmiles(ChemV2.MolFromMolBlock(block))
'CCO'
>>> ChemV2.MolFromMolBlock(block.replace("M  END", "")) is None
True
```

v2 tells whether an unspecified double bond is crossed from the atom ranks of stereo perception without legacy mode, which `ChemV2.MolFromSmiles` runs. A v1 molecule parsed with legacy perception on, v1's default, lacks those ranks, so v2 may cross a double bond in `ChemV2.Mol(mol)` that v1 does not; turn it off with `ChemV1.SetUseLegacyStereoPerception(False)` before parsing to match v1.

## SD files

`SDMolSupplier`, `ForwardSDMolSupplier`, and `SDWriter` take v1's arguments and have v1's methods:

```pycon
>>> supplier = ChemV2.SDMolSupplier()
>>> supplier.SetData(block + ">  <boiling point>\n78.2\n\n$$$$\n")
>>> [(ChemV2.MolToSmiles(mol), mol.GetProp("boiling point")) for mol in supplier]
[('CCO', '78.2')]
>>> import io
>>> file = io.StringIO()
>>> with ChemV2.SDWriter(file) as writer:
...     for mol in supplier:
...         writer.write(mol)
>>> file.getvalue().splitlines()[-4:]
['>  <boiling point>  (1) ', '78.2', '', '$$$$']
```

What differs:

- An error that a Python file object raises while `ForwardSDMolSupplier` reads it ends the iteration and raises from `next`.
- Threads can share a supplier. Each record goes to one of the threads that call `next`, and the GIL is released while a record is read, unless the supplier reads a Python file object.
- `SDWriter` passes each record to a Python file object as it writes it, so an error that the object raises comes from `write`. v1 collects several records first.
- Threads can share an `SDWriter`, which writes one record at a time.

## Substructure search

`MolFromSmarts`, `HasSubstructMatch`, `GetSubstructMatch`, and `GetSubstructMatches` take v1's arguments, either a `ChemV1.SubstructMatchParameters` or the separate ones, and give v1's matches in v1's order:

```pycon
>>> mol = ChemV2.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
>>> mol.GetSubstructMatches(ChemV2.MolFromSmarts("[$(C=O)]O"))
[[1, 3], [10, 12]]
>>> params = ChemV1.SubstructMatchParameters()
>>> params.maxMatches = 1
>>> mol.GetSubstructMatches(ChemV2.MolFromSmarts("[$(C=O)]O"), params)
[[1, 3]]
```

Three cases raise `ValueError` where v1 gives an answer:

- The parameters have a Python function, such as one from `setExtraFinalCheck`. Search `mol.ToV1()` instead.
- `useGenericMatchers` is set and a generic atom needs rings that have not been found. Call `ChemV2.FastFindRings(mol)` first.
- `Match` is called on an atom with a recursive query, for which v1 returns `False`. Search for the query instead.

## Reactions

`rdkit.V2.Chem.rdChemReactions` has v1's `ChemicalReaction`, its SMARTS, SMILES, and RXN readers and writers, and the functions that compare reactions. They take and return v2 molecules:

```pycon
>>> from rdkit.V2.Chem import rdChemReactions
>>> rxn = rdChemReactions.ReactionFromSmarts("[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]")
>>> reactants = [ChemV2.MolFromSmiles(smiles) for smiles in ("CC(=O)O", "NCC")]
>>> [[ChemV2.MolToSmiles(product) for product in products] for products in rxn.RunReactants(reactants)]
[['CCNC(C)=O']]
```

`ChemicalReaction(v1_reaction)` converts a v1 reaction. As in v1, a reaction shares its templates with Python, so editing one changes the reaction. These differ from v1:

- `RunReactants`, `RunReactant`, and the writers leave the reactants unchanged. Only `Initialize`, which running a reaction calls if needed, and the functions whose names say so change a template.
- Running a reaction raises `ValueError` if `GetSubstructParams()` has a Python function, as a substructure search does.

These are not in v2: pickling, fingerprints, `SanitizeRxn`, `PreprocessReaction`, `AddRecursiveQueriesToReaction`, library enumeration, and the MRV, CDXML, and PNG formats.

## Stereo and CIP labels

`AssignStereochemistry`, `SetBondStereoFromDirections`, and `FindPotentialStereo` run v1's perception without legacy stereo perception, whatever `ChemV1.SetUseLegacyStereoPerception` says. `AssignCIPLabels`, also in `rdkit.V2.Chem.rdCIPLabeler`, stores v1's CIP labels as properties:

```pycon
>>> v2_mol = ChemV2.MolFromSmiles("C/C=C/[C@@H](F)Cl")
>>> ChemV2.AssignCIPLabels(v2_mol)
>>> [(atom.GetIdx(), atom.GetProp("_CIPCode")) for atom in v2_mol.GetAtoms() if atom.HasProp("_CIPCode")]
[(3, 'S')]
```

`AssignStereochemistryFrom3D`, `AssignAtomChiralTagsFromStructure`, `AssignChiralTypesFromBondDirs`, and `AssignAtomChiralTagsFromMolParity` perceive stereo from coordinates, wedged bonds, and parities, as in v1. `RemoveStereochemistry` removes it:

```pycon
>>> wedged = ChemV2.MolFromSmiles("CC(F)Cl |(0,0,;1,0,;2,0.5,;1,-1,),wU:1.1|")
>>> wedged.GetAtomWithIdx(1).GetChiralTag().name
'CHI_TETRAHEDRAL_CW'
>>> ChemV2.RemoveStereochemistry(wedged)
>>> wedged.GetAtomWithIdx(1).GetChiralTag().name
'CHI_UNSPECIFIED'
```

v2 has neither of v1's deprecated `DetectBondStereochemistry` and `DetectBondStereoChemistry`. Call `SetDoubleBondNeighborDirections` with a conformer:

```pycon
>>> butene = ChemV2.MolFromSmiles("CC=CC |(0,0,;1,1,;2,1,;3,0,)|")
>>> ChemV2.SetDoubleBondNeighborDirections(butene, butene.GetConformer())
>>> [bond.GetBondDir().name for bond in butene.GetBonds()]
['ENDUPRIGHT', 'NONE', 'ENDDOWNRIGHT']
```

## Fingerprints

`rdkit.V2.Chem.rdFingerprintGenerator` has v1's Morgan, RDKit, atom-pair, and topological torsion generators under v1's names. They take v2 molecules and return v1's fingerprint types:

```pycon
>>> from rdkit.V1.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV1
>>> from rdkit.V2.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV2
>>> aspirin = ChemV1.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
>>> v1_generator = rdFingerprintGeneratorV1.GetMorganGenerator(radius=2, fpSize=1024)
>>> v2_generator = rdFingerprintGeneratorV2.GetMorganGenerator(radius=2, fpSize=1024)
>>> v2_generator.GetFingerprint(ChemV2.Mol(aspirin)) == v1_generator.GetFingerprint(aspirin)
True
```

The chirality options read the CIP labels of stereo centers and double bonds. Where the molecule lacks them, v1 adds them to it and v2 raises `ValueError` on reaching one, so label the v2 molecule first:

```pycon
>>> alanine = ChemV2.MolFromSmiles("C[C@H](N)C(=O)O")
>>> chiral = rdFingerprintGeneratorV2.GetMorganGenerator(includeChirality=True)
>>> chiral.GetFingerprint(alanine)
Traceback (most recent call last):
    ...
rdkit.rdBase.ValueErrorException: the chirality options need CIPLabeler's labels: assign them first with CIPLabeler
>>> ChemV2.AssignCIPLabels(alanine)
>>> fp = chiral.GetFingerprint(alanine)
```

## Descriptors

`rdkit.V2.Chem.rdMolDescriptors` has v1's masses, formula, atom, bond, and ring counts, surface areas, Crippen descriptors, connectivity and shape indices, EState indices, and partial charge extremes, under v1's names. v2 stores none of them on the molecule, so each call computes its result, and `force` has no effect:

```pycon
>>> from rdkit.V2.Chem import rdMolDescriptors
>>> aspirin = ChemV2.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
>>> rdMolDescriptors.CalcMolFormula(aspirin), rdMolDescriptors.CalcNumRotatableBonds(aspirin)
('C9H8O4', 2)
>>> round(rdMolDescriptors.CalcTPSA(aspirin), 1)
63.6
>>> round(rdMolDescriptors.CalcChi1v(aspirin), 3), round(rdMolDescriptors.CalcKappa2(aspirin), 3)
(3.617, 3.709)
```

These are not in v2: 3D descriptors, `CalcAUTOCORR2D`, `BCUT2D`, `GetAtomFeatures`, `CalcQED`, `CalcSAScore`, `CalcSPS`, the fragment descriptors, and `Properties`. v1's fingerprint functions in this module are not either; use `rdFingerprintGenerator`.

`rdkit.V2.Chem.rdPartialCharges` has v1's `ComputeGasteigerCharges`, which stores the charges on the atoms as v1's does:

```pycon
>>> from rdkit.V2.Chem import rdPartialCharges
>>> rdPartialCharges.ComputeGasteigerCharges(aspirin)
>>> round(aspirin.GetAtomWithIdx(2).GetDoubleProp("_GasteigerCharge"), 3)
-0.252
```

## 2D coordinates

`rdkit.V2.Chem.rdDepictor` has v1's functions, which take v1's arguments and give v1's coordinates:

```pycon
>>> from rdkit.V2.Chem import rdDepictor
>>> mol = ChemV2.MolFromSmiles("CCO")
>>> rdDepictor.Compute2DCoords(mol)
0
>>> mol.GetConformer().GetPositions().round(2).tolist()
[[-1.3, -0.25, 0.0], [0.0, 0.5, 0.0], [1.3, -0.25, 0.0]]
>>> larger = ChemV2.MolFromSmiles("CCOC")
>>> rdDepictor.GenerateDepictionMatching2DStructure(larger, mol)
((0, 0), (1, 1), (2, 2))
>>> larger.GetConformer().GetPositions()[:3].round(2).tolist()
[[-1.3, -0.25, 0.0], [0.0, 0.5, 0.0], [1.3, -0.25, 0.0]]
```

These differ from v1:

- RDKit always draws v2's molecules, so `forceRDKit` has no effect, and `SetPreferCoordGen` and the other CoordGen functions are not in v2.
- `bondLength` applies to one call. In v1 it can change the coordinates of later calls (skearnes/rdkit#244).
- Random samples drawn without a positive `sampleSeed` differ from v1's.
- `SetRingSystemTemplates`, `AddRingSystemTemplates`, and `LoadDefaultRingSystemTemplates` are v1's, and change the templates of both versions.
- An `atomMap` can be empty, which crashes v1 (skearnes/rdkit#255).

## Measuring and aligning conformers

`rdkit.V2.Chem.rdMolTransforms` takes v2's conformers, and `rdkit.V2.Chem.rdMolAlign` takes v2's molecules. Both have v1's arguments and give v1's results:

```pycon
>>> from rdkit.V2.Chem import rdMolAlign, rdMolTransforms
>>> probe = ChemV2.MolFromSmiles("CCO")
>>> reference = ChemV2.MolFromSmiles("OCC")
>>> for mol in (probe, reference):
...     _ = rdDepictor.Compute2DCoords(mol)
>>> rdMolTransforms.SetBondLength(probe.GetConformer(), 1, 2, 1.4)
>>> round(rdMolTransforms.GetBondLength(probe.GetConformer(), 1, 2), 3)
1.4
>>> round(rdMolAlign.GetBestRMS(probe, reference), 3)
0.045
```

Nothing is stored on the molecule, so `ComputePrincipalAxesAndMoments` computes the axes each time.

These are not in v2: Open3DALIGN (`GetO3A` and the functions around it) and `RandomTransform`.

## Force fields

`rdkit.V2.Chem.rdForceFieldHelpers` has v1's functions for UFF, MMFF, and empty force fields, which take v1's arguments and give v1's results. v2 has no embedding, so the conformers come from v1:

```pycon
>>> from rdkit.V1.Chem import rdDistGeom
>>> from rdkit.V2.Chem import rdForceFieldHelpers
>>> v1_mol = ChemV1.AddHs(ChemV1.MolFromSmiles("CCO"))
>>> rdDistGeom.EmbedMolecule(v1_mol, randomSeed=42)
0
>>> mol = ChemV2.Mol(v1_mol)
>>> rdForceFieldHelpers.UFFOptimizeMolecule(mol)
0
>>> field = rdForceFieldHelpers.UFFGetMoleculeForceField(mol)
>>> energy = field.CalcEnergy()
>>> field.UFFAddDistanceConstraint(0, 2, False, 2.5, 2.6, 1000.0)
>>> field.CalcEnergy() > energy
True
>>> field.Minimize()
0
>>> field.Positions()[:3] == tuple(mol.GetConformer().GetPositions()[0])
True
```

These differ from v1:

- The classes are `rdForceFieldHelpers.ForceField` and `rdForceFieldHelpers.MMFFMolProperties`.
- A `ForceField` keeps its molecule alive, and raises `RuntimeError` once the molecule has gained or lost atoms or lost conformers.
- It needs no `Initialize`. v1 needs it after `AddExtraPoint`, and when the conformer has moved, or `CalcEnergy` and `CalcGrad` use distances from its earlier positions (skearnes/rdkit#271).
- `OptimizeMoleculeConfs` raises `ValueError` if the molecule has another number of atoms than the force field.

The MMFF functions change a molecule's aromaticity to MMFF's, as v1's do.

## Pickling

`pickle`, `ToBinary`, and the property flags work as in v1. v2 writes its own format, and neither version reads the other's, so read a v1 pickle with v1 and convert the molecule.

```pycon
>>> import pickle
>>> mol = ChemV2.MolFromSmiles("c1ccccc1O")
>>> ChemV2.MolToSmiles(pickle.loads(pickle.dumps(mol)))
'Oc1ccccc1'
>>> v1_data = ChemV1.MolFromSmiles("CO").ToBinary()
>>> v2_data = ChemV2.Mol(ChemV1.Mol(v1_data)).ToBinary()
>>> ChemV2.MolToSmiles(ChemV2.Mol(v2_data))
'CO'
```

## Threads

v1's MolOps functions hold the GIL. v2's release it: calls that only read a molecule run at the same time, and a call that changes a molecule waits until no other call is using it.

```pycon
>>> from concurrent.futures import ThreadPoolExecutor
>>> shared = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccc2ccccc2c1"))
>>> def kekulized_copy(_):
...     copy = ChemV2.Mol(shared)
...     ChemV2.Kekulize(copy, clearAromaticFlags=True)
...     return ChemV2.MolToSmiles(copy)
>>> with ThreadPoolExecutor(8) as pool:
...     sorted(set(pool.map(kekulized_copy, range(100))))
['C1=CC=C2C=CC=CC2=C1']
```

## Not bound yet

Convert with `ToV1()` for conformers' properties, reading formats other than SMILES, SMARTS, mol blocks, and SD files, building queries, and everything else outside the functions above.
