#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Checks that v2's fingerprint generators match v1's in Python."""

import contextlib
import re
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from rdkit import DataStructs
from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdCIPLabeler as rdCIPLabelerV1
from rdkit.V1.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdCIPLabeler as rdCIPLabelerV2
from rdkit.V2.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV2

SMILES = [
  "c1ccccc1O",
  "c1ccc2ccccc2c1",
  "c1cc[nH]c1",
  "C[N+](C)(C)C",
  "[O-]C(=O)CC",
  "[13CH3]C",
  "[2H]C([2H])([2H])O",
  "C[C@H](N)C(=O)O",
  "F/C=C/F",
  "C1CC2CCC1CC2",
  "CC(=O)Oc1ccccc1C(=O)O",
  "C1CC1.C",
  "[Na+].[O-]c1ccccc1",
]

# Keyword arguments that each set a Morgan option other than its default.
MORGAN_OPTIONS = [
  {},
  {"radius": 0},
  {"radius": 1},
  {"radius": 4},
  {"countSimulation": True},
  {"useBondTypes": False},
  {"onlyNonzeroInvariants": True},
  {"includeRedundantEnvironments": True},
  {"fpSize": 64},
  {"countBounds": [1, 3]},
  {"countSimulation": True, "countBounds": [2, 5], "fpSize": 128},
]

# Keyword arguments that each set an RDKit fingerprint option other than its
# default.
RDKIT_FP_OPTIONS = [
  {},
  {"minPath": 2},
  {"maxPath": 3},
  {"minPath": 3, "maxPath": 5},
  {"useHs": False},
  {"branchedPaths": False},
  {"useBondOrder": False},
  {"countSimulation": True},
  {"fpSize": 64},
  {"numBitsPerFeature": 1},
  {"countSimulation": True, "countBounds": [2, 5], "fpSize": 128, "numBitsPerFeature": 3},
]

# Keyword arguments that each set an atom-pair option other than its default.
ATOM_PAIR_OPTIONS = [
  {},
  {"minDistance": 2},
  {"maxDistance": 3},
  {"minDistance": 2, "maxDistance": 4},
  {"countSimulation": False},
  {"fpSize": 64},
  {"countBounds": [1, 3]},
  {"minDistance": 3, "maxDistance": 8, "countSimulation": False, "fpSize": 128},
]

# Keyword arguments that each set a topological torsion option other than its
# default.
TORSION_OPTIONS = [
  {},
  {"torsionAtomCount": 3},
  {"torsionAtomCount": 5},
  {"countSimulation": False},
  {"fpSize": 64},
  {"countBounds": [1, 3]},
  {"torsionAtomCount": 5, "countSimulation": False, "fpSize": 128},
]

FP_TYPES = [
  rdFingerprintGeneratorV1.FPType.AtomPairFP,
  rdFingerprintGeneratorV1.FPType.MorganFP,
  rdFingerprintGeneratorV1.FPType.RDKitFP,
  rdFingerprintGeneratorV1.FPType.TopologicalTorsionFP,
]


@contextlib.contextmanager
def legacy_stereo(value):
  """Sets whether v1 uses legacy stereo perception, restoring the setting on exit."""
  previous = ChemV1.GetUseLegacyStereoPerception()
  ChemV1.SetUseLegacyStereoPerception(value)
  try:
    yield
  finally:
    ChemV1.SetUseLegacyStereoPerception(previous)


def molecules(labeled=False):
  """Returns pairs of each test molecule in v1 and v2, some with hydrogens.

  Args:
    labeled: whether to assign each molecule's stereochemistry and CIP labels, as v1's
      chirality options do without legacy stereo perception.
  """
  pairs = []
  for i, smi in enumerate(SMILES):
    mol = ChemV1.MolFromSmiles(smi)
    if i % 3 == 0:
      mol = ChemV1.AddHs(mol)
    if labeled:
      with legacy_stereo(False):
        ChemV1.AssignStereochemistry(mol)
        rdCIPLabelerV1.AssignCIPLabels(mol)
    pairs.append((mol, ChemV2.Mol(mol)))
  return pairs


def unassigned(pairs, keep_bond_stereo=False):
  """Returns copies of the pairs whose stereochemistry is unassigned.

  The copies have no _StereochemDone. Their double bonds have no stereo, while their
  neighbors keep their directions.

  Args:
    pairs: pairs of a v1 molecule and its v2 copy, as molecules returns them.
    keep_bond_stereo: whether the double bonds keep their stereo.
  """
  result = []
  for v1_mol, _ in pairs:
    mol = ChemV1.Mol(v1_mol)
    mol.ClearProp("_StereochemDone")
    if not keep_bond_stereo:
      for bond in mol.GetBonds():
        if bond.GetBondType() == ChemV1.BondType.DOUBLE:
          bond.SetStereo(ChemV1.BondStereo.STEREONONE)
    result.append((mol, ChemV2.Mol(mol)))
  return result


def with_conformers(mol):
  """Returns a copy of a v1 molecule with two conformers, the second with ID 7."""
  mol = ChemV1.Mol(mol)
  for conf_id in (0, 7):
    conf = ChemV1.Conformer(mol.GetNumAtoms())
    conf.SetId(conf_id)
    for i in range(mol.GetNumAtoms()):
      conf.SetAtomPosition(i, (1.1 * i, 0.4 * ((i * 7) % 5), 0.3 * (conf_id + 1) * (i % 4)))
    mol.AddConformer(conf, assignId=False)
  return mol


def has_stereo(mol):
  """Returns whether any atom of mol has a chiral tag or any bond has stereo."""
  return (any(atom.GetChiralTag() != ChemV1.ChiralType.CHI_UNSPECIFIED for atom in mol.GetAtoms())
          or any(bond.GetStereo() != ChemV1.BondStereo.STEREONONE for bond in mol.GetBonds()))


def full_output():
  output = rdFingerprintGeneratorV1.AdditionalOutput()
  output.AllocateAtomToBits()
  output.AllocateBitInfoMap()
  output.AllocateBitPaths()
  output.AllocateAtomCounts()
  output.AllocateAtomsPerBit()
  return output


def describe_output(output):
  return (output.GetAtomToBits(), output.GetBitInfoMap(), output.GetBitPaths(),
          output.GetAtomCounts(), output.GetAtomsPerBit())


def fingerprints(generator, mol, **kwargs):
  """Returns each kind of fingerprint of the molecule, in comparable form."""
  return (
    generator.GetFingerprint(mol, **kwargs).ToBitString(),
    list(generator.GetSparseFingerprint(mol, **kwargs).GetOnBits()),
    generator.GetCountFingerprint(mol, **kwargs).GetNonzeroElements(),
    generator.GetSparseCountFingerprint(mol, **kwargs).GetNonzeroElements(),
    generator.GetFingerprintAsNumPy(mol, **kwargs).tolist(),
    generator.GetCountFingerprintAsNumPy(mol, **kwargs).tolist(),
  )


class GeneratorTestCase(unittest.TestCase):

  def assertJSONMatches(self, v1_generator, v2_generator):
    """Checks that v2 writes v1's JSON, and that each version reads the other's."""
    json = v1_generator.ToJSON()
    self.assertEqual(v2_generator.ToJSON(), json)
    self.assertEqual(rdFingerprintGeneratorV2.FingerprintGeneratorFromJSON(json).ToJSON(), json)
    self.assertEqual(
      rdFingerprintGeneratorV1.FingerprintGeneratorFromJSON(v2_generator.ToJSON()).ToJSON(), json)

  def assertMatches(self, v1_generator, v2_generator, pairs=None, **kwargs):
    self.assertEqual(v2_generator.GetInfoString(), v1_generator.GetInfoString())
    self.assertJSONMatches(v1_generator, v2_generator)
    for v1_mol, v2_mol in molecules() if pairs is None else pairs:
      with self.subTest(smiles=ChemV1.MolToSmiles(v1_mol)):
        self.assertEqual(fingerprints(v2_generator, v2_mol, **kwargs),
                         fingerprints(v1_generator, v1_mol, **kwargs))
        v1_output = full_output()
        v2_output = full_output()
        v1_generator.GetFingerprint(v1_mol, additionalOutput=v1_output, **kwargs)
        v2_generator.GetFingerprint(v2_mol, additionalOutput=v2_output, **kwargs)
        self.assertEqual(describe_output(v2_output), describe_output(v1_output))

  def assertChiralityMatches(self, v1_generator, v2_generator, reads_every_label=True):
    """Checks chirality options against v1's without legacy stereo perception.

    For each test molecule, as parsed and with its stereochemistry unassigned, v2 leaves the
    molecule as it was, and matches v1 except where it reads a label that v1 assigns to the
    caller's molecule with CIPLabeler: there it raises. With reads_every_label, as for atom
    pairs and torsions, v1 labels a molecule only to read its labels, so v2 raises wherever
    v1 labels. Morgan's v1 labels every molecule, and v2 reads labels only in one with
    stereo, where it raises or matches v1. With the labels assigned, v2 matches v1, whether
    or not the stereochemistry is. v2 ignores the legacy setting.
    """
    self.assertJSONMatches(v1_generator, v2_generator)
    labeled = molecules(labeled=True)
    with legacy_stereo(False):
      self.assertMatches(v1_generator, v2_generator, pairs=labeled)
      self.assertMatches(v1_generator, v2_generator,
                         pairs=unassigned(labeled, keep_bond_stereo=True))
      expected = [fingerprints(v2_generator, v2_mol) for _, v2_mol in labeled]
    with legacy_stereo(True):
      self.assertEqual([fingerprints(v2_generator, v2_mol) for _, v2_mol in labeled], expected)
      v2_mols = [v2_mol for _, v2_mol in labeled]
      self.assertEqual(
        [fp.GetNonzeroElements() for fp in v2_generator.GetSparseCountFingerprints(v2_mols, 4)],
        [fp[3] for fp in expected])

    parsed = molecules()
    for v1_mol, v2_mol in parsed + unassigned(parsed):
      assigned = v1_mol.HasProp("_StereochemDone")
      with self.subTest(unlabeled=ChemV1.MolToCXSmiles(v1_mol), assigned=assigned):
        copy = ChemV1.Mol(v1_mol)
        with legacy_stereo(False):
          v1_counts = v1_generator.GetSparseCountFingerprint(copy).GetNonzeroElements()
        before = ChemV1.MolToCXSmiles(v2_mol.ToV1())
        for legacy in (False, True):
          with legacy_stereo(legacy):
            if not copy.HasProp("_CIPComputed") or not (reads_every_label
                                                        or has_stereo(v1_mol)):
              self.assertEqual(
                v2_generator.GetSparseCountFingerprint(v2_mol).GetNonzeroElements(), v1_counts)
            elif reads_every_label:
              with self.assertRaisesRegex(ValueError, "CIPLabeler's labels"):
                v2_generator.GetSparseCountFingerprint(v2_mol)
            else:
              # Morgan reads the label of a center whose environment looks chiral or of a stereo
              # double bond.
              try:
                v2_counts = v2_generator.GetSparseCountFingerprint(v2_mol).GetNonzeroElements()
              except ValueError as error:
                self.assertIn("CIPLabeler's labels", str(error))
              else:
                self.assertEqual(v2_counts, v1_counts)
        after = v2_mol.ToV1()
        self.assertEqual(ChemV1.MolToCXSmiles(after), before)
        self.assertEqual(after.HasProp("_StereochemDone"), assigned)
        self.assertFalse(after.HasProp("_CIPComputed"))


class TestMorgan(GeneratorTestCase):

  def test_options(self):
    for options in MORGAN_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGeneratorV1.GetMorganGenerator(**options),
                           rdFingerprintGeneratorV2.GetMorganGenerator(**options))

  def test_invariants_generators(self):
    self.assertMatches(
      rdFingerprintGeneratorV1.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(False),
        bondInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganBondInvGen(False)),
      rdFingerprintGeneratorV2.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganAtomInvGen(False),
        bondInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganBondInvGen(False)))

  def test_include_ring_membership(self):
    # v1 ignores includeRingMembership, so its generator takes the atom
    # invariants generator that v2 builds from it.
    self.assertMatches(
      rdFingerprintGeneratorV1.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(False)),
      rdFingerprintGeneratorV2.GetMorganGenerator(includeRingMembership=False))
    mol = ChemV2.MolFromSmiles("C1CCC1CC")
    self.assertNotEqual(
      fingerprints(rdFingerprintGeneratorV2.GetMorganGenerator(), mol),
      fingerprints(rdFingerprintGeneratorV2.GetMorganGenerator(includeRingMembership=False), mol))

  def test_call_arguments(self):
    self.assertMatches(rdFingerprintGeneratorV1.GetMorganGenerator(),
                       rdFingerprintGeneratorV2.GetMorganGenerator(), fromAtoms=[0, 1])
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=ChemV1.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
          "customBondInvariants": [i % 2 for i in range(v1_mol.GetNumBonds())],
        }
        self.assertEqual(
          fingerprints(rdFingerprintGeneratorV2.GetMorganGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGeneratorV1.GetMorganGenerator(), v1_mol, **kwargs))

  def test_options_object(self):
    generator = rdFingerprintGeneratorV2.GetMorganGenerator(radius=2)
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGeneratorV1.MorganFingerprintOptions)
    options.radius = 1
    options.numBitsPerFeature = 2
    v1_generator = rdFingerprintGeneratorV1.GetMorganGenerator(radius=1)
    v1_generator.GetOptions().numBitsPerFeature = 2
    self.assertMatches(v1_generator, generator)

  def test_types(self):
    generator = rdFingerprintGeneratorV2.GetMorganGenerator()
    self.assertIsInstance(generator, rdFingerprintGeneratorV2.FingerprintGenerator64)
    mol = ChemV2.MolFromSmiles("CCO")
    self.assertIsInstance(generator.GetFingerprint(mol), DataStructs.ExplicitBitVect)
    self.assertIsInstance(generator.GetSparseFingerprint(mol), DataStructs.SparseBitVect)
    self.assertIsInstance(generator.GetCountFingerprint(mol), DataStructs.UIntSparseIntVect)
    self.assertIsInstance(generator.GetSparseCountFingerprint(mol),
                          DataStructs.ULongSparseIntVect)
    self.assertEqual(generator.GetFingerprintAsNumPy(mol).dtype, np.uint8)
    self.assertEqual(generator.GetCountFingerprintAsNumPy(mol).dtype, np.uint32)
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      generator.GetFingerprint(ChemV1.MolFromSmiles("CCO"))
    with self.assertRaisesRegex(TypeError, "mols must hold v2 Mols or None"):
      generator.GetFingerprints([mol, ChemV1.MolFromSmiles("CCO")])
    for name in ("fromAtoms", "ignoreAtoms", "customAtomInvariants", "customBondInvariants"):
      with self.subTest(argument=name):
        with self.assertRaisesRegex(TypeError, f"{name} must hold non-negative integers"):
          generator.GetFingerprint(mol, **{name: [0, -1]})
    self.assertMatches(
      rdFingerprintGeneratorV1.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(False)),
      rdFingerprintGeneratorV2.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(False)))

  def test_chirality(self):
    for options in ({"includeChirality": True}, {"includeChirality": True, "radius": 3}):
      with self.subTest(**options):
        self.assertChiralityMatches(rdFingerprintGeneratorV1.GetMorganGenerator(**options),
                                    rdFingerprintGeneratorV2.GetMorganGenerator(**options),
                                    reads_every_label=False)
    with self.subTest("bond invariants"):
      self.assertChiralityMatches(
        rdFingerprintGeneratorV1.GetMorganGenerator(
          bondInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganBondInvGen(useChirality=True)),
        rdFingerprintGeneratorV2.GetMorganGenerator(
          bondInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganBondInvGen(useChirality=True)),
        reads_every_label=False)
    with self.subTest("options object"):
      v1_generator = rdFingerprintGeneratorV1.GetMorganGenerator()
      v1_generator.GetOptions().includeChirality = True
      generator = rdFingerprintGeneratorV2.GetMorganGenerator()
      generator.GetOptions().includeChirality = True
      self.assertChiralityMatches(v1_generator, generator, reads_every_label=False)

  def test_chirality_raises_only_where_labels_are_read(self):
    v1_generator = rdFingerprintGeneratorV1.GetMorganGenerator(radius=2, includeChirality=True)
    generator = rdFingerprintGeneratorV2.GetMorganGenerator(radius=2, includeChirality=True)
    for smiles in ("CCO", "CC(F)Cl", "c1ccccc1O"):
      with self.subTest(smiles=smiles):
        v1_mol = ChemV1.MolFromSmiles(smiles)
        with legacy_stereo(False):
          expected = v1_generator.GetSparseCountFingerprint(v1_mol).GetNonzeroElements()
        self.assertEqual(
          generator.GetSparseCountFingerprint(ChemV2.MolFromSmiles(smiles)).GetNonzeroElements(),
          expected)
    for smiles in ("C[C@H](F)Cl", "F/C=C/Cl"):
      with self.subTest(smiles=smiles):
        with self.assertRaisesRegex(ValueError, "CIPLabeler's labels"):
          generator.GetFingerprint(ChemV2.MolFromSmiles(smiles))

  def test_chirality_after_assigning_in_each_version(self):
    """A molecule whose stereochemistry and labels each version assigns gives v1's fingerprint."""
    v1_generator = rdFingerprintGeneratorV1.GetMorganGenerator(
      includeChirality=True,
      bondInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganBondInvGen(useChirality=True))
    v2_generator = rdFingerprintGeneratorV2.GetMorganGenerator(
      includeChirality=True,
      bondInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganBondInvGen(useChirality=True))
    for v1_mol, v2_mol in unassigned(molecules()):
      with self.subTest(smiles=ChemV1.MolToCXSmiles(v1_mol)):
        with legacy_stereo(False):
          ChemV1.AssignStereochemistry(v1_mol)
          rdCIPLabelerV1.AssignCIPLabels(v1_mol)
          expected = fingerprints(v1_generator, v1_mol)
        ChemV2.AssignStereochemistry(v2_mol)
        rdCIPLabelerV2.AssignCIPLabels(v2_mol)
        self.assertEqual(fingerprints(v2_generator, v2_mol), expected)

  def test_unsupported_options(self):
    with self.assertRaisesRegex(ValueError, "substructure matching"):
      rdFingerprintGeneratorV2.GetMorganFeatureAtomInvGen()
    generator = rdFingerprintGeneratorV2.GetMorganGenerator(
      atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganFeatureAtomInvGen())
    with self.assertRaisesRegex(ValueError, "substructure matching"):
      generator.GetFingerprint(ChemV2.MolFromSmiles("CCO"))


class TestRDKitFP(GeneratorTestCase):

  def test_options(self):
    for options in RDKIT_FP_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGeneratorV1.GetRDKitFPGenerator(**options),
                           rdFingerprintGeneratorV2.GetRDKitFPGenerator(**options))

  def test_atom_invariants_generator(self):
    self.assertMatches(
      rdFingerprintGeneratorV1.GetRDKitFPGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(True)),
      rdFingerprintGeneratorV2.GetRDKitFPGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganAtomInvGen(True)))
    self.assertMatches(
      rdFingerprintGeneratorV1.GetRDKitFPGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetRDKitAtomInvGen()),
      rdFingerprintGeneratorV2.GetRDKitFPGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV2.GetRDKitAtomInvGen()))

  def test_call_arguments(self):
    calls = [{"fromAtoms": [0, 1]}, {"ignoreAtoms": [1]}, {"fromAtoms": [0, 2], "ignoreAtoms": [1]}]
    for kwargs in calls:
      with self.subTest(**kwargs):
        self.assertMatches(rdFingerprintGeneratorV1.GetRDKitFPGenerator(maxPath=5),
                           rdFingerprintGeneratorV2.GetRDKitFPGenerator(maxPath=5), **kwargs)
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=ChemV1.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
        }
        self.assertEqual(
          fingerprints(rdFingerprintGeneratorV2.GetRDKitFPGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGeneratorV1.GetRDKitFPGenerator(), v1_mol, **kwargs))

  def test_options_object(self):
    generator = rdFingerprintGeneratorV2.GetRDKitFPGenerator()
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGeneratorV1.RDKitFingerprintOptions)
    options.maxPath = 4
    options.branchedPaths = False
    self.assertMatches(rdFingerprintGeneratorV1.GetRDKitFPGenerator(maxPath=4, branchedPaths=False),
                       generator)

  def test_types(self):
    generator = rdFingerprintGeneratorV2.GetRDKitFPGenerator()
    self.assertIsInstance(generator, rdFingerprintGeneratorV2.FingerprintGenerator64)
    self.assertIsInstance(generator.GetSparseCountFingerprint(ChemV2.MolFromSmiles("CCO")),
                          DataStructs.ULongSparseIntVect)
    with self.assertRaisesRegex(RuntimeError, "minPath==0"):
      rdFingerprintGeneratorV2.GetRDKitFPGenerator(minPath=0)


class TestAtomPair(GeneratorTestCase):

  def test_options(self):
    for options in ATOM_PAIR_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGeneratorV1.GetAtomPairGenerator(**options),
                           rdFingerprintGeneratorV2.GetAtomPairGenerator(**options))

  def test_atom_invariants_generator(self):
    self.assertMatches(
      rdFingerprintGeneratorV1.GetAtomPairGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(True)),
      rdFingerprintGeneratorV2.GetAtomPairGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganAtomInvGen(True)))
    self.assertMatches(
      rdFingerprintGeneratorV1.GetAtomPairGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetAtomPairAtomInvGen()),
      rdFingerprintGeneratorV2.GetAtomPairGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV2.GetAtomPairAtomInvGen()))

  def test_call_arguments(self):
    calls = [{"fromAtoms": [0, 1]}, {"ignoreAtoms": [1]}, {"fromAtoms": [0, 2], "ignoreAtoms": [1]}]
    for kwargs in calls:
      with self.subTest(**kwargs):
        self.assertMatches(rdFingerprintGeneratorV1.GetAtomPairGenerator(),
                           rdFingerprintGeneratorV2.GetAtomPairGenerator(), **kwargs)
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=ChemV1.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
        }
        self.assertEqual(
          fingerprints(rdFingerprintGeneratorV2.GetAtomPairGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGeneratorV1.GetAtomPairGenerator(), v1_mol, **kwargs))

  def test_3d_distances(self):
    v1_generator = rdFingerprintGeneratorV1.GetAtomPairGenerator(use2D=False)
    v2_generator = rdFingerprintGeneratorV2.GetAtomPairGenerator(use2D=False)
    for v1_mol, _ in molecules():
      v1_mol = with_conformers(v1_mol)
      v2_mol = ChemV2.Mol(v1_mol)
      for conf_id in (-1, 7):
        with self.subTest(smiles=ChemV1.MolToSmiles(v1_mol), confId=conf_id):
          self.assertEqual(fingerprints(v2_generator, v2_mol, confId=conf_id),
                           fingerprints(v1_generator, v1_mol, confId=conf_id))
    with self.assertRaisesRegex(ValueError, "No conformations available on the molecule"):
      v2_generator.GetFingerprint(ChemV2.MolFromSmiles("CCO"))

  def test_options_object(self):
    generator = rdFingerprintGeneratorV2.GetAtomPairGenerator()
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGeneratorV1.AtomPairFingerprintOptions)
    options.minDistance = 2
    options.maxDistance = 4
    self.assertMatches(rdFingerprintGeneratorV1.GetAtomPairGenerator(minDistance=2, maxDistance=4),
                       generator)

  def test_types(self):
    generator = rdFingerprintGeneratorV2.GetAtomPairGenerator()
    self.assertIsInstance(generator, rdFingerprintGeneratorV2.FingerprintGenerator64)
    invariants = rdFingerprintGeneratorV1.GetAtomPairAtomInvGen()
    self.assertMatches(
      rdFingerprintGeneratorV1.GetAtomPairGenerator(atomInvariantsGenerator=invariants),
      rdFingerprintGeneratorV2.GetAtomPairGenerator(atomInvariantsGenerator=invariants))
    with self.assertRaisesRegex(RuntimeError, "bad distances provided"):
      rdFingerprintGeneratorV2.GetAtomPairGenerator(minDistance=3, maxDistance=2)

  def test_chirality(self):
    for options in ({"includeChirality": True}, {"includeChirality": True, "maxDistance": 4}):
      with self.subTest(**options):
        self.assertChiralityMatches(rdFingerprintGeneratorV1.GetAtomPairGenerator(**options),
                                    rdFingerprintGeneratorV2.GetAtomPairGenerator(**options))
    with self.subTest("atom invariants"):
      self.assertChiralityMatches(
        rdFingerprintGeneratorV1.GetAtomPairGenerator(
          atomInvariantsGenerator=rdFingerprintGeneratorV1.GetAtomPairAtomInvGen(True)),
        rdFingerprintGeneratorV2.GetAtomPairGenerator(
          atomInvariantsGenerator=rdFingerprintGeneratorV2.GetAtomPairAtomInvGen(True)))


class TestTopologicalTorsion(GeneratorTestCase):

  def test_options(self):
    for options in TORSION_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator(**options),
                           rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator(**options))

  def test_atom_invariants_generator(self):
    self.assertMatches(
      rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV1.GetMorganAtomInvGen(True)),
      rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator(
        atomInvariantsGenerator=rdFingerprintGeneratorV2.GetMorganAtomInvGen(True)))

  def test_call_arguments(self):
    calls = [{"fromAtoms": [0, 1]}, {"ignoreAtoms": [1]}, {"fromAtoms": [0, 2], "ignoreAtoms": [1]}]
    for kwargs in calls:
      with self.subTest(**kwargs):
        self.assertMatches(rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator(),
                           rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator(), **kwargs)
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=ChemV1.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
        }
        self.assertEqual(
          fingerprints(rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator(), v1_mol, **kwargs))

  def test_options_object(self):
    generator = rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator()
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGeneratorV1.TopologicalTorsionFingerprintOptions)
    options.onlyShortestPaths = True
    v1_generator = rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator()
    v1_generator.GetOptions().onlyShortestPaths = True
    self.assertMatches(v1_generator, generator)

  def test_types(self):
    generator = rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator()
    self.assertIsInstance(generator, rdFingerprintGeneratorV2.FingerprintGenerator64)
    invariants = rdFingerprintGeneratorV1.GetAtomPairAtomInvGen()
    self.assertMatches(
      rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator(atomInvariantsGenerator=invariants),
      rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator(atomInvariantsGenerator=invariants))

  def test_chirality(self):
    self.assertChiralityMatches(
      rdFingerprintGeneratorV1.GetTopologicalTorsionGenerator(includeChirality=True),
      rdFingerprintGeneratorV2.GetTopologicalTorsionGenerator(includeChirality=True))


class TestJSON(GeneratorTestCase):

  def test_read_generators_match_v1(self):
    json = rdFingerprintGeneratorV1.GetMorganGenerator(radius=3, countSimulation=True,
                                                       fpSize=1024).ToJSON()
    generator = rdFingerprintGeneratorV2.FingerprintGeneratorFromJSON(json)
    self.assertIsInstance(generator, rdFingerprintGeneratorV2.FingerprintGenerator64)
    self.assertMatches(rdFingerprintGeneratorV1.FingerprintGeneratorFromJSON(json), generator)

  def test_errors_match_v1(self):
    json = rdFingerprintGeneratorV1.GetMorganGenerator(radius=2).ToJSON()
    for bad in (json.replace('"MorganEnvGenerator"', '"NoSuchGenerator"'),
                json.replace('"type":"MorganBondInvGenerator",', ""), "{"):
      with self.subTest(json=bad):
        with self.assertRaises(Exception) as v1_error:
          rdFingerprintGeneratorV1.FingerprintGeneratorFromJSON(bad)
        with self.assertRaisesRegex(type(v1_error.exception), re.escape(str(v1_error.exception))):
          rdFingerprintGeneratorV2.FingerprintGeneratorFromJSON(bad)

  def test_unsupported_parts(self):
    features = rdFingerprintGeneratorV1.GetMorganFeatureAtomInvGen()
    json = rdFingerprintGeneratorV1.GetMorganGenerator(radius=2,
                                                       atomInvariantsGenerator=features).ToJSON()
    generator = rdFingerprintGeneratorV2.FingerprintGeneratorFromJSON(json)
    with self.assertRaisesRegex(ValueError, "feature invariants need substructure matching"):
      generator.GetFingerprint(ChemV2.MolFromSmiles("CCO"))
    with self.assertRaisesRegex(ValueError, "no atomEnvironmentGenerator"):
      rdFingerprintGeneratorV2.FingerprintGeneratorFromJSON(
        '{"fingerprintArguments": {"type": "MorganArguments"}}')


class TestDefaultFingerprints(unittest.TestCase):

  def test_matches_v1(self):
    pairs = molecules()
    v1_mols = [v1_mol for v1_mol, _ in pairs]
    v2_mols = [v2_mol for _, v2_mol in pairs]
    for fp_type in FP_TYPES:
      with self.subTest(fpType=fp_type):
        self.assertEqual(
          [fp.ToBitString() for fp in rdFingerprintGeneratorV2.GetFPs(v2_mols, fp_type)],
          [fp.ToBitString() for fp in rdFingerprintGeneratorV1.GetFPs(v1_mols, fp_type)])
        self.assertEqual(
          [list(fp.GetOnBits()) for fp in rdFingerprintGeneratorV2.GetSparseFPs(v2_mols, fp_type)],
          [list(fp.GetOnBits()) for fp in rdFingerprintGeneratorV1.GetSparseFPs(v1_mols, fp_type)])
        self.assertEqual([
          fp.GetNonzeroElements() for fp in rdFingerprintGeneratorV2.GetCountFPs(v2_mols, fp_type)
        ], [
          fp.GetNonzeroElements() for fp in rdFingerprintGeneratorV1.GetCountFPs(v1_mols, fp_type)
        ])
        self.assertEqual([
          fp.GetNonzeroElements()
          for fp in rdFingerprintGeneratorV2.GetSparseCountFPs(v2_mols, fp_type)
        ], [
          fp.GetNonzeroElements()
          for fp in rdFingerprintGeneratorV1.GetSparseCountFPs(v1_mols, fp_type)
        ])
    self.assertEqual(rdFingerprintGeneratorV2.GetFPs(v2_mols),
                     rdFingerprintGeneratorV1.GetFPs(v1_mols))

  def test_inputs(self):
    mol = ChemV2.MolFromSmiles("CCO")
    self.assertEqual(rdFingerprintGeneratorV2.GetFPs(), [])
    generator = rdFingerprintGeneratorV2.GetMorganGenerator(radius=2)
    fingerprints = rdFingerprintGeneratorV2.GetFPs(
      ChemV2.MolFromSmiles(smi) for smi in ("CCO", "CCN"))
    self.assertIsInstance(fingerprints, list)
    self.assertEqual(
      fingerprints, [generator.GetFingerprint(ChemV2.MolFromSmiles(smi)) for smi in ("CCO", "CCN")])
    self.assertEqual(rdFingerprintGeneratorV2.GetSparseCountFPs([mol, None])[1:], [None])
    with self.assertRaisesRegex(TypeError, "molecules must hold v2 Mols or None"):
      rdFingerprintGeneratorV2.GetFPs([ChemV1.MolFromSmiles("CCO")])


class TestMany(unittest.TestCase):

  def test_matches_single_calls(self):
    generator = rdFingerprintGeneratorV2.GetMorganGenerator()
    mols = [v2_mol for _, v2_mol in molecules()]
    # A molecule may appear twice, and None gets None.
    batch = mols + [mols[0], None]
    for num_threads in (1, 4):
      with self.subTest(numThreads=num_threads):
        for many, one in (
          (generator.GetFingerprints, generator.GetFingerprint),
          (generator.GetSparseFingerprints, generator.GetSparseFingerprint),
          (generator.GetCountFingerprints, generator.GetCountFingerprint),
          (generator.GetSparseCountFingerprints, generator.GetSparseCountFingerprint),
        ):
          results = many(batch, numThreads=num_threads)
          self.assertIsInstance(results, tuple)
          self.assertEqual(len(results), len(batch))
          self.assertIsNone(results[-1])
          for mol, result in zip(batch[:-1], results):
            self.assertEqual(result, one(mol))

  def test_generator_of_molecules(self):
    generator = rdFingerprintGeneratorV2.GetMorganGenerator()
    results = generator.GetFingerprints(ChemV2.MolFromSmiles(smi) for smi in SMILES)
    expected = tuple(generator.GetFingerprint(ChemV2.MolFromSmiles(smi)) for smi in SMILES)
    self.assertEqual(results, expected)


class TestThreads(unittest.TestCase):

  def run_threads(self, *workers):
    """Runs each worker on its own thread and fails if any takes over a minute."""
    with ThreadPoolExecutor(len(workers)) as pool:
      futures = [pool.submit(worker) for worker in workers]
      return [future.result(timeout=60) for future in futures]

  def test_fingerprints_during_writes(self):
    generator = rdFingerprintGeneratorV2.GetMorganGenerator()
    mols = [ChemV2.MolFromSmiles("c1ccc2ccccc2c1"), ChemV2.MolFromSmiles("c1ccccc1O")]

    def states(mol):
      kekule = ChemV2.Mol(mol)
      ChemV2.Kekulize(kekule, clearAromaticFlags=True)
      return {generator.GetFingerprint(mol).ToBitString(),
              generator.GetFingerprint(kekule).ToBitString()}

    # A read sees each molecule either aromatic or Kekulized, never between.
    expected = [states(mol) for mol in mols]

    def write():
      for _ in range(200):
        for mol in mols:
          ChemV2.Kekulize(mol, clearAromaticFlags=True)
          ChemV2.SetAromaticity(mol)

    def read_one():
      seen = set()
      for i in range(200):
        fp = generator.GetFingerprint(mols[i % 2], additionalOutput=full_output())
        seen.add(fp.ToBitString() in expected[i % 2])
      return seen

    def read_many():
      # The molecules in both orders, so that two calls that took their locks
      # in list order could deadlock against each other and the writer.
      seen = set()
      for i in range(100):
        order = [0, 1] if i % 2 else [1, 0]
        results = generator.GetFingerprints([mols[j] for j in order], numThreads=2)
        seen.update(fp.ToBitString() in expected[j] for j, fp in zip(order, results))
      return seen

    results = self.run_threads(write, read_one, read_one, read_many, read_many)
    self.assertEqual(set().union(*results[1:]), {True})

  def test_many_molecules_during_writes(self):
    # GetFingerprints holds a read lock on every molecule in its list at once.
    # A call that took one molecule's lock twice, or took the locks in list
    # order, could wait on a lock that a waiting writer keeps from it.
    generator = rdFingerprintGeneratorV2.GetMorganGenerator()
    mols = [ChemV2.MolFromSmiles(smi) for smi in SMILES[:4]]
    batch = mols * 5

    def write(order):

      def worker():
        for _ in range(300):
          for i in order:
            ChemV2.Kekulize(mols[i], clearAromaticFlags=True)
            ChemV2.SetAromaticity(mols[i])

      return worker

    def read(mols):

      def worker():
        for _ in range(300):
          generator.GetFingerprints(mols)

      return worker

    self.run_threads(write([0, 1, 2, 3]), write([3, 2, 1, 0]), read(batch), read(batch[::-1]))


if __name__ == "__main__":
  unittest.main()
