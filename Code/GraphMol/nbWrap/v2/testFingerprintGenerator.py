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

from rdkit import Chem, DataStructs
from rdkit.Chem import rdCIPLabeler, rdFingerprintGenerator
from rdkit.v2 import Chem as v2
from rdkit.v2.Chem import rdCIPLabeler as v2CIPLabeler
from rdkit.v2.Chem import rdFingerprintGenerator as v2FingerprintGenerator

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
  rdFingerprintGenerator.FPType.AtomPairFP,
  rdFingerprintGenerator.FPType.MorganFP,
  rdFingerprintGenerator.FPType.RDKitFP,
  rdFingerprintGenerator.FPType.TopologicalTorsionFP,
]


@contextlib.contextmanager
def legacy_stereo(value):
  """Sets whether v1 uses legacy stereo perception, restoring the setting on exit."""
  previous = Chem.GetUseLegacyStereoPerception()
  Chem.SetUseLegacyStereoPerception(value)
  try:
    yield
  finally:
    Chem.SetUseLegacyStereoPerception(previous)


def molecules(labeled=False):
  """Returns pairs of each test molecule in v1 and v2, some with hydrogens.

  Args:
    labeled: whether to assign each molecule's stereochemistry and CIP labels, as v1's
      chirality options do without legacy stereo perception.
  """
  pairs = []
  for i, smi in enumerate(SMILES):
    mol = Chem.MolFromSmiles(smi)
    if i % 3 == 0:
      mol = Chem.AddHs(mol)
    if labeled:
      with legacy_stereo(False):
        Chem.AssignStereochemistry(mol)
        rdCIPLabeler.AssignCIPLabels(mol)
    pairs.append((mol, v2.Mol(mol)))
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
    mol = Chem.Mol(v1_mol)
    mol.ClearProp("_StereochemDone")
    if not keep_bond_stereo:
      for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE:
          bond.SetStereo(Chem.BondStereo.STEREONONE)
    result.append((mol, v2.Mol(mol)))
  return result


def with_conformers(mol):
  """Returns a copy of a v1 molecule with two conformers, the second with ID 7."""
  mol = Chem.Mol(mol)
  for conf_id in (0, 7):
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.SetId(conf_id)
    for i in range(mol.GetNumAtoms()):
      conf.SetAtomPosition(i, (1.1 * i, 0.4 * ((i * 7) % 5), 0.3 * (conf_id + 1) * (i % 4)))
    mol.AddConformer(conf, assignId=False)
  return mol


def has_stereo(mol):
  """Returns whether any atom of mol has a chiral tag or any bond has stereo."""
  return (any(atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in mol.GetAtoms())
          or any(bond.GetStereo() != Chem.BondStereo.STEREONONE for bond in mol.GetBonds()))


def full_output():
  output = rdFingerprintGenerator.AdditionalOutput()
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
    self.assertEqual(v2FingerprintGenerator.FingerprintGeneratorFromJSON(json).ToJSON(), json)
    self.assertEqual(
      rdFingerprintGenerator.FingerprintGeneratorFromJSON(v2_generator.ToJSON()).ToJSON(), json)

  def assertMatches(self, v1_generator, v2_generator, pairs=None, **kwargs):
    self.assertEqual(v2_generator.GetInfoString(), v1_generator.GetInfoString())
    self.assertJSONMatches(v1_generator, v2_generator)
    for v1_mol, v2_mol in molecules() if pairs is None else pairs:
      with self.subTest(smiles=Chem.MolToSmiles(v1_mol)):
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
      with self.subTest(unlabeled=Chem.MolToCXSmiles(v1_mol), assigned=assigned):
        copy = Chem.Mol(v1_mol)
        with legacy_stereo(False):
          v1_counts = v1_generator.GetSparseCountFingerprint(copy).GetNonzeroElements()
        before = Chem.MolToCXSmiles(v2_mol.ToV1())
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
        self.assertEqual(Chem.MolToCXSmiles(after), before)
        self.assertEqual(after.HasProp("_StereochemDone"), assigned)
        self.assertFalse(after.HasProp("_CIPComputed"))


class TestMorgan(GeneratorTestCase):

  def test_options(self):
    for options in MORGAN_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGenerator.GetMorganGenerator(**options),
                           v2FingerprintGenerator.GetMorganGenerator(**options))

  def test_invariants_generators(self):
    self.assertMatches(
      rdFingerprintGenerator.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(False),
        bondInvariantsGenerator=rdFingerprintGenerator.GetMorganBondInvGen(False)),
      v2FingerprintGenerator.GetMorganGenerator(
        atomInvariantsGenerator=v2FingerprintGenerator.GetMorganAtomInvGen(False),
        bondInvariantsGenerator=v2FingerprintGenerator.GetMorganBondInvGen(False)))

  def test_include_ring_membership(self):
    # v1 ignores includeRingMembership, so its generator takes the atom
    # invariants generator that v2 builds from it.
    self.assertMatches(
      rdFingerprintGenerator.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(False)),
      v2FingerprintGenerator.GetMorganGenerator(includeRingMembership=False))
    mol = v2.MolFromSmiles("C1CCC1CC")
    self.assertNotEqual(
      fingerprints(v2FingerprintGenerator.GetMorganGenerator(), mol),
      fingerprints(v2FingerprintGenerator.GetMorganGenerator(includeRingMembership=False),
                   mol))

  def test_call_arguments(self):
    self.assertMatches(rdFingerprintGenerator.GetMorganGenerator(),
                       v2FingerprintGenerator.GetMorganGenerator(), fromAtoms=[0, 1])
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=Chem.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
          "customBondInvariants": [i % 2 for i in range(v1_mol.GetNumBonds())],
        }
        self.assertEqual(
          fingerprints(v2FingerprintGenerator.GetMorganGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGenerator.GetMorganGenerator(), v1_mol, **kwargs))

  def test_options_object(self):
    generator = v2FingerprintGenerator.GetMorganGenerator(radius=2)
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGenerator.MorganFingerprintOptions)
    options.radius = 1
    options.numBitsPerFeature = 2
    v1_generator = rdFingerprintGenerator.GetMorganGenerator(radius=1)
    v1_generator.GetOptions().numBitsPerFeature = 2
    self.assertMatches(v1_generator, generator)

  def test_types(self):
    generator = v2FingerprintGenerator.GetMorganGenerator()
    self.assertIsInstance(generator, v2FingerprintGenerator.FingerprintGenerator64)
    mol = v2.MolFromSmiles("CCO")
    self.assertIsInstance(generator.GetFingerprint(mol), DataStructs.ExplicitBitVect)
    self.assertIsInstance(generator.GetSparseFingerprint(mol), DataStructs.SparseBitVect)
    self.assertIsInstance(generator.GetCountFingerprint(mol), DataStructs.UIntSparseIntVect)
    self.assertIsInstance(generator.GetSparseCountFingerprint(mol),
                          DataStructs.ULongSparseIntVect)
    self.assertEqual(generator.GetFingerprintAsNumPy(mol).dtype, np.uint8)
    self.assertEqual(generator.GetCountFingerprintAsNumPy(mol).dtype, np.uint32)
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      generator.GetFingerprint(Chem.MolFromSmiles("CCO"))
    with self.assertRaisesRegex(TypeError, "mols must hold v2 Mols or None"):
      generator.GetFingerprints([mol, Chem.MolFromSmiles("CCO")])
    for name in ("fromAtoms", "ignoreAtoms", "customAtomInvariants", "customBondInvariants"):
      with self.subTest(argument=name):
        with self.assertRaisesRegex(TypeError, f"{name} must hold non-negative integers"):
          generator.GetFingerprint(mol, **{name: [0, -1]})
    self.assertMatches(
      rdFingerprintGenerator.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(False)),
      v2FingerprintGenerator.GetMorganGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(False)))

  def test_chirality(self):
    for options in ({"includeChirality": True}, {"includeChirality": True, "radius": 3}):
      with self.subTest(**options):
        self.assertChiralityMatches(rdFingerprintGenerator.GetMorganGenerator(**options),
                                    v2FingerprintGenerator.GetMorganGenerator(**options),
                                    reads_every_label=False)
    with self.subTest("bond invariants"):
      self.assertChiralityMatches(
        rdFingerprintGenerator.GetMorganGenerator(
          bondInvariantsGenerator=rdFingerprintGenerator.GetMorganBondInvGen(useChirality=True)),
        v2FingerprintGenerator.GetMorganGenerator(
          bondInvariantsGenerator=v2FingerprintGenerator.GetMorganBondInvGen(useChirality=True)),
        reads_every_label=False)
    with self.subTest("options object"):
      v1_generator = rdFingerprintGenerator.GetMorganGenerator()
      v1_generator.GetOptions().includeChirality = True
      generator = v2FingerprintGenerator.GetMorganGenerator()
      generator.GetOptions().includeChirality = True
      self.assertChiralityMatches(v1_generator, generator, reads_every_label=False)

  def test_chirality_raises_only_where_labels_are_read(self):
    v1_generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True)
    generator = v2FingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True)
    for smiles in ("CCO", "CC(F)Cl", "c1ccccc1O"):
      with self.subTest(smiles=smiles):
        v1_mol = Chem.MolFromSmiles(smiles)
        with legacy_stereo(False):
          expected = v1_generator.GetSparseCountFingerprint(v1_mol).GetNonzeroElements()
        self.assertEqual(
          generator.GetSparseCountFingerprint(v2.MolFromSmiles(smiles)).GetNonzeroElements(),
          expected)
    for smiles in ("C[C@H](F)Cl", "F/C=C/Cl"):
      with self.subTest(smiles=smiles):
        with self.assertRaisesRegex(ValueError, "CIPLabeler's labels"):
          generator.GetFingerprint(v2.MolFromSmiles(smiles))

  def test_chirality_after_assigning_in_each_version(self):
    """A molecule whose stereochemistry and labels each version assigns gives v1's fingerprint."""
    v1_generator = rdFingerprintGenerator.GetMorganGenerator(
      includeChirality=True,
      bondInvariantsGenerator=rdFingerprintGenerator.GetMorganBondInvGen(useChirality=True))
    v2_generator = v2FingerprintGenerator.GetMorganGenerator(
      includeChirality=True,
      bondInvariantsGenerator=v2FingerprintGenerator.GetMorganBondInvGen(useChirality=True))
    for v1_mol, v2_mol in unassigned(molecules()):
      with self.subTest(smiles=Chem.MolToCXSmiles(v1_mol)):
        with legacy_stereo(False):
          Chem.AssignStereochemistry(v1_mol)
          rdCIPLabeler.AssignCIPLabels(v1_mol)
          expected = fingerprints(v1_generator, v1_mol)
        v2.AssignStereochemistry(v2_mol)
        v2CIPLabeler.AssignCIPLabels(v2_mol)
        self.assertEqual(fingerprints(v2_generator, v2_mol), expected)

  def test_unsupported_options(self):
    with self.assertRaisesRegex(ValueError, "substructure matching"):
      v2FingerprintGenerator.GetMorganFeatureAtomInvGen()
    generator = v2FingerprintGenerator.GetMorganGenerator(
      atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen())
    with self.assertRaisesRegex(ValueError, "substructure matching"):
      generator.GetFingerprint(v2.MolFromSmiles("CCO"))


class TestRDKitFP(GeneratorTestCase):

  def test_options(self):
    for options in RDKIT_FP_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGenerator.GetRDKitFPGenerator(**options),
                           v2FingerprintGenerator.GetRDKitFPGenerator(**options))

  def test_atom_invariants_generator(self):
    self.assertMatches(
      rdFingerprintGenerator.GetRDKitFPGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(True)),
      v2FingerprintGenerator.GetRDKitFPGenerator(
        atomInvariantsGenerator=v2FingerprintGenerator.GetMorganAtomInvGen(True)))
    self.assertMatches(
      rdFingerprintGenerator.GetRDKitFPGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetRDKitAtomInvGen()),
      v2FingerprintGenerator.GetRDKitFPGenerator(
        atomInvariantsGenerator=v2FingerprintGenerator.GetRDKitAtomInvGen()))

  def test_call_arguments(self):
    calls = [{"fromAtoms": [0, 1]}, {"ignoreAtoms": [1]}, {"fromAtoms": [0, 2], "ignoreAtoms": [1]}]
    for kwargs in calls:
      with self.subTest(**kwargs):
        self.assertMatches(rdFingerprintGenerator.GetRDKitFPGenerator(maxPath=5),
                           v2FingerprintGenerator.GetRDKitFPGenerator(maxPath=5), **kwargs)
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=Chem.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
        }
        self.assertEqual(
          fingerprints(v2FingerprintGenerator.GetRDKitFPGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGenerator.GetRDKitFPGenerator(), v1_mol, **kwargs))

  def test_options_object(self):
    generator = v2FingerprintGenerator.GetRDKitFPGenerator()
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGenerator.RDKitFingerprintOptions)
    options.maxPath = 4
    options.branchedPaths = False
    self.assertMatches(
      rdFingerprintGenerator.GetRDKitFPGenerator(maxPath=4, branchedPaths=False), generator)

  def test_types(self):
    generator = v2FingerprintGenerator.GetRDKitFPGenerator()
    self.assertIsInstance(generator, v2FingerprintGenerator.FingerprintGenerator64)
    self.assertIsInstance(generator.GetSparseCountFingerprint(v2.MolFromSmiles("CCO")),
                          DataStructs.ULongSparseIntVect)
    with self.assertRaisesRegex(RuntimeError, "minPath==0"):
      v2FingerprintGenerator.GetRDKitFPGenerator(minPath=0)


class TestAtomPair(GeneratorTestCase):

  def test_options(self):
    for options in ATOM_PAIR_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGenerator.GetAtomPairGenerator(**options),
                           v2FingerprintGenerator.GetAtomPairGenerator(**options))

  def test_atom_invariants_generator(self):
    self.assertMatches(
      rdFingerprintGenerator.GetAtomPairGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(True)),
      v2FingerprintGenerator.GetAtomPairGenerator(
        atomInvariantsGenerator=v2FingerprintGenerator.GetMorganAtomInvGen(True)))
    self.assertMatches(
      rdFingerprintGenerator.GetAtomPairGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetAtomPairAtomInvGen()),
      v2FingerprintGenerator.GetAtomPairGenerator(
        atomInvariantsGenerator=v2FingerprintGenerator.GetAtomPairAtomInvGen()))

  def test_call_arguments(self):
    calls = [{"fromAtoms": [0, 1]}, {"ignoreAtoms": [1]}, {"fromAtoms": [0, 2], "ignoreAtoms": [1]}]
    for kwargs in calls:
      with self.subTest(**kwargs):
        self.assertMatches(rdFingerprintGenerator.GetAtomPairGenerator(),
                           v2FingerprintGenerator.GetAtomPairGenerator(), **kwargs)
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=Chem.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
        }
        self.assertEqual(
          fingerprints(v2FingerprintGenerator.GetAtomPairGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGenerator.GetAtomPairGenerator(), v1_mol, **kwargs))

  def test_3d_distances(self):
    v1_generator = rdFingerprintGenerator.GetAtomPairGenerator(use2D=False)
    v2_generator = v2FingerprintGenerator.GetAtomPairGenerator(use2D=False)
    for v1_mol, _ in molecules():
      v1_mol = with_conformers(v1_mol)
      v2_mol = v2.Mol(v1_mol)
      for conf_id in (-1, 7):
        with self.subTest(smiles=Chem.MolToSmiles(v1_mol), confId=conf_id):
          self.assertEqual(fingerprints(v2_generator, v2_mol, confId=conf_id),
                           fingerprints(v1_generator, v1_mol, confId=conf_id))
    with self.assertRaisesRegex(ValueError, "No conformations available on the molecule"):
      v2_generator.GetFingerprint(v2.MolFromSmiles("CCO"))

  def test_options_object(self):
    generator = v2FingerprintGenerator.GetAtomPairGenerator()
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGenerator.AtomPairFingerprintOptions)
    options.minDistance = 2
    options.maxDistance = 4
    self.assertMatches(rdFingerprintGenerator.GetAtomPairGenerator(minDistance=2, maxDistance=4),
                       generator)

  def test_types(self):
    generator = v2FingerprintGenerator.GetAtomPairGenerator()
    self.assertIsInstance(generator, v2FingerprintGenerator.FingerprintGenerator64)
    invariants = rdFingerprintGenerator.GetAtomPairAtomInvGen()
    self.assertMatches(
      rdFingerprintGenerator.GetAtomPairGenerator(atomInvariantsGenerator=invariants),
      v2FingerprintGenerator.GetAtomPairGenerator(atomInvariantsGenerator=invariants))
    with self.assertRaisesRegex(RuntimeError, "bad distances provided"):
      v2FingerprintGenerator.GetAtomPairGenerator(minDistance=3, maxDistance=2)

  def test_chirality(self):
    for options in ({"includeChirality": True}, {"includeChirality": True, "maxDistance": 4}):
      with self.subTest(**options):
        self.assertChiralityMatches(rdFingerprintGenerator.GetAtomPairGenerator(**options),
                                    v2FingerprintGenerator.GetAtomPairGenerator(**options))
    with self.subTest("atom invariants"):
      self.assertChiralityMatches(
        rdFingerprintGenerator.GetAtomPairGenerator(
          atomInvariantsGenerator=rdFingerprintGenerator.GetAtomPairAtomInvGen(True)),
        v2FingerprintGenerator.GetAtomPairGenerator(
          atomInvariantsGenerator=v2FingerprintGenerator.GetAtomPairAtomInvGen(True)))


class TestTopologicalTorsion(GeneratorTestCase):

  def test_options(self):
    for options in TORSION_OPTIONS:
      with self.subTest(**options):
        self.assertMatches(rdFingerprintGenerator.GetTopologicalTorsionGenerator(**options),
                           v2FingerprintGenerator.GetTopologicalTorsionGenerator(**options))

  def test_atom_invariants_generator(self):
    self.assertMatches(
      rdFingerprintGenerator.GetTopologicalTorsionGenerator(
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganAtomInvGen(True)),
      v2FingerprintGenerator.GetTopologicalTorsionGenerator(
        atomInvariantsGenerator=v2FingerprintGenerator.GetMorganAtomInvGen(True)))

  def test_call_arguments(self):
    calls = [{"fromAtoms": [0, 1]}, {"ignoreAtoms": [1]}, {"fromAtoms": [0, 2], "ignoreAtoms": [1]}]
    for kwargs in calls:
      with self.subTest(**kwargs):
        self.assertMatches(rdFingerprintGenerator.GetTopologicalTorsionGenerator(),
                           v2FingerprintGenerator.GetTopologicalTorsionGenerator(), **kwargs)
    for v1_mol, v2_mol in molecules():
      with self.subTest(smiles=Chem.MolToSmiles(v1_mol)):
        kwargs = {
          "customAtomInvariants": [atom.GetAtomicNum() % 5 for atom in v1_mol.GetAtoms()],
        }
        self.assertEqual(
          fingerprints(v2FingerprintGenerator.GetTopologicalTorsionGenerator(), v2_mol, **kwargs),
          fingerprints(rdFingerprintGenerator.GetTopologicalTorsionGenerator(), v1_mol, **kwargs))

  def test_options_object(self):
    generator = v2FingerprintGenerator.GetTopologicalTorsionGenerator()
    options = generator.GetOptions()
    self.assertIsInstance(options, rdFingerprintGenerator.TopologicalTorsionFingerprintOptions)
    options.onlyShortestPaths = True
    v1_generator = rdFingerprintGenerator.GetTopologicalTorsionGenerator()
    v1_generator.GetOptions().onlyShortestPaths = True
    self.assertMatches(v1_generator, generator)

  def test_types(self):
    generator = v2FingerprintGenerator.GetTopologicalTorsionGenerator()
    self.assertIsInstance(generator, v2FingerprintGenerator.FingerprintGenerator64)
    invariants = rdFingerprintGenerator.GetAtomPairAtomInvGen()
    self.assertMatches(
      rdFingerprintGenerator.GetTopologicalTorsionGenerator(atomInvariantsGenerator=invariants),
      v2FingerprintGenerator.GetTopologicalTorsionGenerator(atomInvariantsGenerator=invariants))

  def test_chirality(self):
    self.assertChiralityMatches(
      rdFingerprintGenerator.GetTopologicalTorsionGenerator(includeChirality=True),
      v2FingerprintGenerator.GetTopologicalTorsionGenerator(includeChirality=True))


class TestJSON(GeneratorTestCase):

  def test_read_generators_match_v1(self):
    json = rdFingerprintGenerator.GetMorganGenerator(radius=3, countSimulation=True,
                                                     fpSize=1024).ToJSON()
    generator = v2FingerprintGenerator.FingerprintGeneratorFromJSON(json)
    self.assertIsInstance(generator, v2FingerprintGenerator.FingerprintGenerator64)
    self.assertMatches(rdFingerprintGenerator.FingerprintGeneratorFromJSON(json), generator)

  def test_errors_match_v1(self):
    json = rdFingerprintGenerator.GetMorganGenerator(radius=2).ToJSON()
    for bad in (json.replace('"MorganEnvGenerator"', '"NoSuchGenerator"'),
                json.replace('"type":"MorganBondInvGenerator",', ""), "{"):
      with self.subTest(json=bad):
        with self.assertRaises(Exception) as v1_error:
          rdFingerprintGenerator.FingerprintGeneratorFromJSON(bad)
        with self.assertRaisesRegex(type(v1_error.exception), re.escape(str(v1_error.exception))):
          v2FingerprintGenerator.FingerprintGeneratorFromJSON(bad)

  def test_unsupported_parts(self):
    json = rdFingerprintGenerator.GetMorganGenerator(
      radius=2, atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()).ToJSON()
    generator = v2FingerprintGenerator.FingerprintGeneratorFromJSON(json)
    with self.assertRaisesRegex(ValueError, "feature invariants need substructure matching"):
      generator.GetFingerprint(v2.MolFromSmiles("CCO"))
    with self.assertRaisesRegex(ValueError, "no atomEnvironmentGenerator"):
      v2FingerprintGenerator.FingerprintGeneratorFromJSON(
        '{"fingerprintArguments": {"type": "MorganArguments"}}')


class TestDefaultFingerprints(unittest.TestCase):

  def test_matches_v1(self):
    pairs = molecules()
    v1_mols = [v1_mol for v1_mol, _ in pairs]
    v2_mols = [v2_mol for _, v2_mol in pairs]
    for fp_type in FP_TYPES:
      with self.subTest(fpType=fp_type):
        self.assertEqual(
          [fp.ToBitString() for fp in v2FingerprintGenerator.GetFPs(v2_mols, fp_type)],
          [fp.ToBitString() for fp in rdFingerprintGenerator.GetFPs(v1_mols, fp_type)])
        self.assertEqual(
          [list(fp.GetOnBits()) for fp in v2FingerprintGenerator.GetSparseFPs(v2_mols, fp_type)],
          [list(fp.GetOnBits()) for fp in rdFingerprintGenerator.GetSparseFPs(v1_mols, fp_type)])
        self.assertEqual(
          [fp.GetNonzeroElements() for fp in v2FingerprintGenerator.GetCountFPs(v2_mols, fp_type)],
          [fp.GetNonzeroElements() for fp in rdFingerprintGenerator.GetCountFPs(v1_mols, fp_type)])
        self.assertEqual(
          [fp.GetNonzeroElements()
           for fp in v2FingerprintGenerator.GetSparseCountFPs(v2_mols, fp_type)],
          [fp.GetNonzeroElements()
           for fp in rdFingerprintGenerator.GetSparseCountFPs(v1_mols, fp_type)])
    self.assertEqual(v2FingerprintGenerator.GetFPs(v2_mols), rdFingerprintGenerator.GetFPs(v1_mols))

  def test_inputs(self):
    mol = v2.MolFromSmiles("CCO")
    self.assertEqual(v2FingerprintGenerator.GetFPs(), [])
    fingerprints = v2FingerprintGenerator.GetFPs(v2.MolFromSmiles(smi) for smi in ("CCO", "CCN"))
    self.assertIsInstance(fingerprints, list)
    self.assertEqual(fingerprints, [
      v2FingerprintGenerator.GetMorganGenerator(radius=2).GetFingerprint(v2.MolFromSmiles(smi))
      for smi in ("CCO", "CCN")
    ])
    self.assertEqual(v2FingerprintGenerator.GetSparseCountFPs([mol, None])[1:], [None])
    with self.assertRaisesRegex(TypeError, "molecules must hold v2 Mols or None"):
      v2FingerprintGenerator.GetFPs([Chem.MolFromSmiles("CCO")])


class TestMany(unittest.TestCase):

  def test_matches_single_calls(self):
    generator = v2FingerprintGenerator.GetMorganGenerator()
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
    generator = v2FingerprintGenerator.GetMorganGenerator()
    results = generator.GetFingerprints(v2.MolFromSmiles(smi) for smi in SMILES)
    expected = tuple(generator.GetFingerprint(v2.MolFromSmiles(smi)) for smi in SMILES)
    self.assertEqual(results, expected)


class TestThreads(unittest.TestCase):

  def run_threads(self, *workers):
    """Runs each worker on its own thread and fails if any takes over a minute."""
    with ThreadPoolExecutor(len(workers)) as pool:
      futures = [pool.submit(worker) for worker in workers]
      return [future.result(timeout=60) for future in futures]

  def test_fingerprints_during_writes(self):
    generator = v2FingerprintGenerator.GetMorganGenerator()
    mols = [v2.MolFromSmiles("c1ccc2ccccc2c1"), v2.MolFromSmiles("c1ccccc1O")]

    def states(mol):
      kekule = v2.Mol(mol)
      v2.Kekulize(kekule, clearAromaticFlags=True)
      return {generator.GetFingerprint(mol).ToBitString(),
              generator.GetFingerprint(kekule).ToBitString()}

    # A read sees each molecule either aromatic or Kekulized, never between.
    expected = [states(mol) for mol in mols]

    def write():
      for _ in range(200):
        for mol in mols:
          v2.Kekulize(mol, clearAromaticFlags=True)
          v2.SetAromaticity(mol)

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
    generator = v2FingerprintGenerator.GetMorganGenerator()
    mols = [v2.MolFromSmiles(smi) for smi in SMILES[:4]]
    batch = mols * 5

    def write(order):

      def worker():
        for _ in range(300):
          for i in order:
            v2.Kekulize(mols[i], clearAromaticFlags=True)
            v2.SetAromaticity(mols[i])

      return worker

    def read(mols):

      def worker():
        for _ in range(300):
          generator.GetFingerprints(mols)

      return worker

    self.run_threads(write([0, 1, 2, 3]), write([3, 2, 1, 0]), read(batch), read(batch[::-1]))


if __name__ == "__main__":
  unittest.main()
