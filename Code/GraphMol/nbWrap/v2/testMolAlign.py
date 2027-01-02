#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Checks that v2 aligns molecules as v1 does in Python."""

import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdMolAlign as rdMolAlignV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdMolAlign as rdMolAlignV2

CONFORMER_IDS = (7, 2, 4)
# Probes that are, or are part of, their references.
PAIRS = [
  ("CCO", "OCC"),
  ("CC(=O)[O-]", "[O-]C(=O)CCC"),
  ("c1ccccc1[N+](=O)[O-]", "[O-][N+](=O)c1ccccc1C"),
  ("FC(F)(F)c1ccccc1", "c1cccc(Cl)c1C(F)(F)F"),
]


def make_molecule(smiles, add_hs=False):
  """Returns a v1 molecule with conformers."""
  mol = ChemV1.MolFromSmiles(smiles)
  if add_hs:
    mol = ChemV1.AddHs(mol)
  generator = np.random.default_rng(mol.GetNumAtoms())
  for conf_id in CONFORMER_IDS:
    conf = ChemV1.Conformer(mol.GetNumAtoms())
    conf.SetPositions(generator.uniform(-3.0, 3.0, (mol.GetNumAtoms(), 3)))
    conf.SetId(conf_id)
    mol.AddConformer(conf)
  return mol


def positions(mol):
  """Returns the positions of a molecule's conformers."""
  return [conf.GetPositions().tolist() for conf in mol.GetConformers()]


def make_params(module, **kwargs):
  """Returns a BestAlignmentParams with the attributes."""
  params = module.BestAlignmentParams()
  for name, value in kwargs.items():
    setattr(params, name, value)
  return params


class TestMolAlign(unittest.TestCase):

  def check_same_result(self, actual, expected):
    self.assertIs(type(actual), type(expected))
    if not isinstance(expected, tuple):
      self.assertAlmostEqual(actual, expected, places=8)
      return
    self.assertEqual(len(actual), len(expected))
    for actual_item, expected_item in zip(actual, expected):
      self.assertIs(type(actual_item), type(expected_item))
      if isinstance(expected_item, list):
        self.assertEqual(actual_item, expected_item)
      else:
        np.testing.assert_allclose(actual_item, expected_item, rtol=0, atol=1e-8)

  def check(self, align, pairs=None, moves=False):
    """Checks that align(rdMolAlign, probe, reference) does the same to v1 and v2 molecules."""
    for probe_smiles, reference_smiles in pairs or PAIRS:
      with self.subTest(probe=probe_smiles, reference=reference_smiles):
        probe = make_molecule(probe_smiles)
        reference = make_molecule(reference_smiles)
        probe_v2, reference_v2 = ChemV2.Mol(probe), ChemV2.Mol(reference)
        before = positions(reference_v2), positions(probe_v2)
        expected = align(rdMolAlignV1, probe, reference)
        self.check_same_result(align(rdMolAlignV2, probe_v2, reference_v2), expected)
        np.testing.assert_allclose(positions(probe_v2), positions(probe), rtol=0, atol=1e-8)
        self.assertEqual(positions(reference_v2), before[0])
        self.assertEqual(positions(probe_v2) != before[1], moves)

  def test_alignments_match_v1(self):
    atom_map = [(0, 2), (1, 1), (2, 0)]
    for kwargs in (
      {},
      {
        "prbCid": 2,
        "refCid": 4
      },
      {
        "atomMap": atom_map
      },
      {
        "atomMap": atom_map,
        "weights": [1.0, 2.0, 3.0],
        "reflect": True,
        "maxIters": 3
      },
    ):
      with self.subTest(kwargs=kwargs):
        self.check(lambda module, *mols: module.GetAlignmentTransform(*mols, **kwargs))
        self.check(lambda module, *mols: module.AlignMol(*mols, **kwargs), moves=True)

  def test_best_alignments_match_v1(self):
    atom_maps = [[(0, 2), (1, 1), (2, 0)], [(0, 0), (1, 1), (2, 2)]]
    for kwargs in (
      {},
      {
        "maxMatches": 1
      },
      {
        "symmetrizeConjugatedTerminalGroups": False
      },
      {
        "numThreads": 2
      },
      {
        "map": atom_maps,
        "weights": [1.0, 2.0, 3.0]
      },
    ):
      with self.subTest(kwargs=kwargs):
        self.check(lambda module, *mols: module.GetBestAlignmentTransform(
          *mols, prbCid=2, refCid=4, reflect=True, maxIters=3, **kwargs))
        self.check(lambda module, *mols: module.GetBestAlignmentTransform(*mols, **kwargs))
        self.check(lambda module, *mols: module.GetBestRMS(*mols, prbId=2, refId=4, **kwargs),
                   moves=True)
        self.check(lambda module, *mols: module.GetBestRMS(*mols, **kwargs), moves=True)
        self.check(lambda module, mol, _: module.GetAllConformerBestRMS(mol, **kwargs))
        if "numThreads" not in kwargs:
          self.check(lambda module, *mols: module.CalcRMS(*mols, prbId=2, refId=4, **kwargs))
          self.check(lambda module, *mols: module.CalcRMS(*mols, **kwargs))

  def test_parameter_objects(self):
    self.assertIs(rdMolAlignV2.BestAlignmentParams, rdMolAlignV1.BestAlignmentParams)
    atom_maps = [[(0, 2), (1, 1), (2, 0)], [(0, 0), (1, 1), (2, 2)]]
    for kwargs in (
      {},
      {
        "maxMatches": 1,
        "ignoreHs": False
      },
      {
        "symmetrizeConjugatedTerminalGroups": False,
        "numThreads": 2
      },
      {
        "map": atom_maps,
        "weights": [1.0, 2.0, 3.0]
      },
    ):
      with self.subTest(kwargs=kwargs):
        params = make_params(rdMolAlignV2, **kwargs)
        self.check(lambda module, *mols: module.GetBestAlignmentTransform(
          *mols, params, prbCid=2, refCid=4, reflect=True, maxIters=3))
        self.check(lambda module, *mols: module.GetBestRMS(*mols, params, prbId=2, refId=4),
                   moves=True)
        self.check(lambda module, mol, _: module.GetAllConformerBestRMS(mol, params))
        self.check(lambda module, *mols: module.GetAllConformerBestRMSToRef(*mols, params=params))
    self.check(lambda module, *mols: module.GetAllConformerBestRMSToRef(*mols))

  def test_hydrogens(self):
    """GetBestRMS counts hydrogens, and GetAllConformerBestRMS does not."""
    v1 = make_molecule("CO", add_hs=True)
    mol = ChemV2.Mol(v1)
    for kwargs in ({}, {"ignoreHs": True}, {"ignoreHs": False}):
      with self.subTest(kwargs=kwargs):
        args = [make_params(rdMolAlignV2, **kwargs)] if kwargs else []
        self.check_same_result(rdMolAlignV2.GetAllConformerBestRMS(mol, *args),
                               rdMolAlignV1.GetAllConformerBestRMS(v1, *args))
        self.check_same_result(rdMolAlignV2.GetAllConformerBestRMSToRef(mol, mol, *args),
                               rdMolAlignV1.GetAllConformerBestRMSToRef(v1, v1, *args))
        self.check_same_result(rdMolAlignV2.GetBestAlignmentTransform(mol, mol, *args, prbCid=2),
                               rdMolAlignV1.GetBestAlignmentTransform(v1, v1, *args, prbCid=2))

  def test_conformers_match_v1(self):
    for kwargs in (
      {},
      {
        "atomIds": [1, 2, 3]
      },
      {
        "confIds": [4, 7]
      },
      {
        "atomIds": [0, 2, 3],
        "weights": [1.0, 2.0, 3.0],
        "reflect": True,
        "maxIters": 3
      },
    ):
      with self.subTest(kwargs=kwargs):
        v1 = make_molecule("CC(=O)CC")
        mol = ChemV2.Mol(v1)
        before = positions(mol)
        expected, actual = [0.5], [0.5]
        self.assertIsNone(rdMolAlignV2.AlignMolConformers(mol, RMSlist=actual, **kwargs))
        rdMolAlignV1.AlignMolConformers(v1, RMSlist=expected, **kwargs)
        self.assertEqual(len(actual), 2 if "confIds" in kwargs else 3)
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-8)
        np.testing.assert_allclose(positions(mol), positions(v1), rtol=0, atol=1e-8)
        self.assertNotEqual(positions(mol), before)
        other = ChemV2.Mol(make_molecule("CC(=O)CC"))
        rdMolAlignV2.AlignMolConformers(other, **kwargs)
        self.assertEqual(positions(other), positions(mol))

  def test_a_molecule_is_aligned_with_itself(self):
    v1 = make_molecule("CC(=O)[O-]")
    mol = ChemV2.Mol(v1)
    for name, kwargs in (("AlignMol", {
        "prbCid": 2,
        "refCid": 4
    }), ("GetBestRMS", {
        "prbId": 7,
        "refId": 4
    }), ("CalcRMS", {
        "prbId": 7,
        "refId": 2
    })):
      with self.subTest(name=name):
        self.assertAlmostEqual(
          getattr(rdMolAlignV2, name)(mol, mol, **kwargs),
          getattr(rdMolAlignV1, name)(v1, v1, **kwargs))
        np.testing.assert_allclose(positions(mol), positions(v1), rtol=0, atol=1e-8)

  def test_conformers_that_share_an_id(self):
    v1 = make_molecule("CC(=O)CC")
    expected = rdMolAlignV1.GetAllConformerBestRMS(v1)
    self.assertGreater(min(expected), 0.1)
    for conf in v1.GetConformers():
      conf.SetId(0)
    self.check_same_result(rdMolAlignV1.GetAllConformerBestRMS(v1), expected)
    self.check_same_result(rdMolAlignV2.GetAllConformerBestRMS(ChemV2.Mol(v1)), expected)

  def test_errors(self):
    probe = ChemV2.Mol(make_molecule("CCO"))
    reference = ChemV2.Mol(make_molecule("CCN"))
    before = positions(probe)
    for name in ("GetAlignmentTransform", "AlignMol", "GetBestAlignmentTransform", "GetBestRMS",
                 "CalcRMS", "GetAllConformerBestRMSToRef"):
      with self.subTest(name=name):
        with self.assertRaisesRegex(RuntimeError, "^No sub-structure match found"):
          getattr(rdMolAlignV2, name)(probe, reference)
    for name in ("GetAlignmentTransform", "AlignMol"):
      with self.subTest(name=name):
        function = getattr(rdMolAlignV2, name)
        for kwargs in ({}, {"atomMap": [(0, 0), (1, 1)]}):
          with self.assertRaisesRegex(ValueError, "^Incorrect number of weights specified$"):
            function(probe, probe, weights=[1.0], **kwargs)
        with self.assertRaisesRegex(ValueError, "^Incorrect format for an atomMap$"):
          function(probe, probe, atomMap=[(0, 1, 2)])
        with self.assertRaisesRegex(RuntimeError, "Range Error"):
          function(probe, probe, atomMap=[(0, 0), (1, 3)])
        with self.assertRaisesRegex(ChemV2.ConformerException,
                                    "^Can't find conformation with ID: 3$"):
          function(probe, probe, prbCid=3)
    self.assertEqual(positions(probe), before)

  def test_v1_molecules_are_rejected(self):
    v1 = make_molecule("CCO")
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdMolAlignV2.AlignMol(ChemV2.Mol(v1), v1)
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdMolAlignV2.AlignMol(v1, ChemV2.Mol(v1))

  def test_open3dalign_is_not_offered(self):
    for name in ("O3A", "GetO3A", "GetCrippenO3A", "RandomTransform"):
      with self.subTest(name=name):
        self.assertTrue(hasattr(rdMolAlignV1, name))
        self.assertFalse(hasattr(rdMolAlignV2, name))

  def test_threads_align_with_each_other(self):
    """Threads that align two molecules with each other in both directions finish."""
    first = ChemV2.Mol(make_molecule("CC(=O)[O-]"))
    second = ChemV2.Mol(make_molecule("[O-]C(=O)C"))

    def work(i):
      probe, reference = (first, second) if i % 2 else (second, first)
      if i % 3 == 0:
        return rdMolAlignV2.GetBestRMS(probe, reference, prbId=2, refId=2, numThreads=1 + i % 2)
      if i % 3 == 1:
        rdMolAlignV2.GetAllConformerBestRMSToRef(probe, reference)
      return rdMolAlignV2.GetBestAlignmentTransform(probe, reference, prbCid=2, refCid=2)[0]

    expected = work(0)
    with ThreadPoolExecutor(4) as pool:
      for rmsd in pool.map(work, range(200)):
        self.assertAlmostEqual(rmsd, expected, places=6)


if __name__ == "__main__":
  unittest.main()
