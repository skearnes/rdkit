#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Checks that v2's 2D coordinates match v1's in Python."""

import pathlib
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from rdkit.Geometry import Point2D
from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdDepictor as rdDepictorV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdDepictor as rdDepictorV2

SMILES = [
  "CCO",
  "C[C@H](N)C(=O)O",
  "F/C=C/Cl",
  "c1ccc2c(c1)CC(N)C2",
  "C1CC2CCC1C2",
  "CC(C)(C)c1ccc(cc1)C(C)(C)CC(C)(C)C",
  "CC(=O)[O-].[Na+]",
  "Cl[Pt@SP1](Cl)(<-N)<-N",
  "Cc1ccc(cc1)S(=O)(=O)N(CCOCCO)Cc1ccccc1C(=O)NC1CCCCC1",
]
TEMPLATE = "*1~*~*2~*~*~*~1~*~2 |(0,0,;2,0,;4,0,;4,2,;2,2,;0,2,;2,1,)|\n"


def coordinates(mol, conf_id=-1):
  """Returns a conformer's coordinates as a list."""
  return mol.GetConformer(conf_id).GetPositions().tolist()


def first_bond_length(mol):
  """Returns the length of the bond between the first two atoms."""
  positions = mol.GetConformer().GetPositions()
  return float(np.linalg.norm(positions[0] - positions[1]))


class TestDepictor(unittest.TestCase):

  def setUp(self):
    # v2 perceives stereochemistry as v1 does without its legacy code.
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)

  def check(self, smiles, compute):
    """Checks that compute(rdDepictor, mol) gives v1 and v2 molecules the same coordinates."""
    v1 = ChemV1.MolFromSmiles(smiles)
    mol = ChemV2.Mol(v1)
    conf_id = compute(rdDepictorV1, v1)
    self.assertEqual(compute(rdDepictorV2, mol), conf_id)
    self.assertEqual(coordinates(mol, conf_id), coordinates(v1, conf_id))
    self.assertFalse(mol.GetConformer(conf_id).Is3D())
    return coordinates(mol, conf_id)

  def test_arguments_match_v1(self):
    results = {}
    for kwargs in (
      {},
      {
        "canonOrient": False
      },
      {
        "nFlipsPerSample": 3,
        "nSample": 10,
        "sampleSeed": 7
      },
      {
        "nFlipsPerSample": 3,
        "nSample": 10,
        "sampleSeed": 7,
        "permuteDeg4Nodes": True
      },
      {
        "useRingTemplates": True
      },
      {
        "usePathAngleExpansion": False
      },
      {
        "forceRDKit": True
      },
    ):
      for smiles in SMILES:
        with self.subTest(smiles=smiles, kwargs=kwargs):
          results.setdefault(smiles, []).append(
            self.check(smiles, lambda module, mol: module.Compute2DCoords(mol, **kwargs)))
    # Every argument but the last changes some molecule's coordinates.
    for i, name in enumerate(("canonOrient", "sampling", "permuteDeg4Nodes", "useRingTemplates"),
                             1):
      previous = 2 if name == "permuteDeg4Nodes" else 0
      with self.subTest(name=name):
        self.assertTrue(any(result[i] != result[previous] for result in results.values()))

  def test_positional_arguments_match_v1(self):
    args = (False, True, {0: Point2D(1.0, 2.0)}, 3, 5, 11, True, -1.0, False, True, False)
    self.check(SMILES[-1], lambda module, mol: module.Compute2DCoords(mol, *args))

  def test_fixed_coordinates(self):
    points = {0: Point2D(0.0, 0.0), 1: Point2D(1.5, 0.0), 2: Point2D(1.5, 1.5)}
    drawn = self.check(
      "CCCCO", lambda module, mol: module.Compute2DCoords(mol, canonOrient=False, coordMap=points))
    self.assertEqual(drawn[:3], [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [1.5, 1.5, 0.0]])

    mol = ChemV2.MolFromSmiles("CCO")
    for index in (3, -1):
      with self.assertRaisesRegex(ValueError, "^atom index out of range$"):
        rdDepictorV2.Compute2DCoords(mol, coordMap={index: Point2D(0.0, 0.0)})
    for points in ({"a": Point2D(0.0, 0.0)}, {0: (0.0, 0.0)}):
      with self.assertRaisesRegex(TypeError, "^coordMap must map atom indices to Point2Ds$"):
        rdDepictorV2.Compute2DCoords(mol, coordMap=points)
    self.assertEqual(mol.GetNumConformers(), 0)

  def test_conformers(self):
    mol = ChemV2.MolFromSmiles("CCO")
    self.assertEqual(rdDepictorV2.Compute2DCoords(mol), 0)
    first = mol.GetConformer()
    self.assertEqual(rdDepictorV2.Compute2DCoords(mol, clearConfs=False), 1)
    self.assertEqual(mol.GetNumConformers(), 2)
    first.GetPositions()
    self.assertEqual(rdDepictorV2.Compute2DCoords(mol), 0)
    self.assertEqual(mol.GetNumConformers(), 1)
    with self.assertRaisesRegex(RuntimeError, "conformer"):
      first.GetPositions()

    # replacing the only conformer leaves as many
    replaced = mol.GetConformer()
    rdDepictorV2.Compute2DCoords(mol)
    with self.assertRaisesRegex(RuntimeError, "conformer"):
      replaced.GetPositions()
    replaced = mol.GetConformer()
    rdDepictorV2.Compute2DCoordsMimicDistmat(mol, np.array([1.5, 2.6, 1.5]))
    with self.assertRaisesRegex(RuntimeError, "conformer"):
      replaced.GetPositions()

  def test_bond_length(self):
    for smiles in SMILES[:5]:
      with self.subTest(smiles=smiles):
        self.check(smiles, lambda module, mol: module.Compute2DCoords(mol, bondLength=3.0))
    for smiles in ("CCO", "Cl[Pt@SP1](Cl)(<-N)<-N"):
      with self.subTest(smiles=smiles):
        mol = ChemV2.MolFromSmiles(smiles)
        for length in (3.0, 1.0):
          rdDepictorV2.Compute2DCoords(mol, bondLength=length)
          self.assertAlmostEqual(first_bond_length(mol), length, places=5)
          rdDepictorV2.Compute2DCoords(mol)
          self.assertAlmostEqual(first_bond_length(mol), 1.5, places=5)
    with self.assertRaisesRegex(ValueError, "atom index out of range"):
      rdDepictorV2.Compute2DCoords(mol, bondLength=3.0, coordMap={99: Point2D(0.0, 0.0)})
    rdDepictorV2.Compute2DCoords(mol)
    self.assertAlmostEqual(first_bond_length(mol), 1.5, places=5)

  def test_mimicking_distances(self):
    for smiles in SMILES:
      for kwargs in ({}, {"canonOrient": True, "weightDistMat": 0.9, "nSample": 20}):
        with self.subTest(smiles=smiles, kwargs=kwargs):
          num_atoms = ChemV1.MolFromSmiles(smiles).GetNumAtoms()
          distances = np.linspace(1.0, 8.0, num_atoms * (num_atoms - 1) // 2)
          self.check(
            smiles,
            lambda module, mol: module.Compute2DCoordsMimicDistmat(mol, distances, **kwargs))
    mol = ChemV2.MolFromSmiles("CCO")
    for distances in (np.ones(2), np.ones(4), np.ones(0)):
      with self.assertRaisesRegex(ValueError, "^The array size does not match"):
        rdDepictorV2.Compute2DCoordsMimicDistmat(mol, distances)
    self.assertEqual(mol.GetNumConformers(), 0)

  def test_distances_that_are_not_contiguous(self):
    mol = ChemV2.MolFromSmiles(SMILES[5])
    num_pairs = mol.GetNumAtoms() * (mol.GetNumAtoms() - 1) // 2
    spread = np.linspace(1.0, 8.0, 2 * num_pairs)
    rdDepictorV2.Compute2DCoordsMimicDistmat(mol, spread[::2])
    expected = ChemV2.Mol(mol)
    rdDepictorV2.Compute2DCoordsMimicDistmat(expected, spread[::2].copy())
    self.assertEqual(coordinates(mol), coordinates(expected))

  def test_samples_without_a_seed_differ(self):
    mol = ChemV2.MolFromSmiles(SMILES[-1])
    drawings = set()
    for _ in range(10):
      rdDepictorV2.Compute2DCoords(mol, nFlipsPerSample=3, nSample=2)
      drawings.add(str(coordinates(mol)))
    self.assertGreater(len(drawings), 1)

  def test_ring_templates_are_shared_with_v1(self):
    self.addCleanup(rdDepictorV2.LoadDefaultRingSystemTemplates)

    def compute(module, mol):
      return module.Compute2DCoords(mol, useRingTemplates=True)

    original = self.check("C1CC2CCC1C2", compute)
    with tempfile.TemporaryDirectory() as directory:
      path = pathlib.Path(directory, "templates.smi")
      path.write_text(TEMPLATE, encoding="utf-8")
      rdDepictorV2.SetRingSystemTemplates(str(path))
      self.assertNotEqual(self.check("C1CC2CCC1C2", compute), original)
      path.write_text("*1~*~*~*~1\n", encoding="utf-8")
      with self.assertRaisesRegex(rdDepictorV2.DepictException, "missing coordinates"):
        rdDepictorV2.AddRingSystemTemplates(str(path))
    rdDepictorV2.LoadDefaultRingSystemTemplates()
    self.assertEqual(self.check("C1CC2CCC1C2", compute), original)

  def test_coordgen_is_not_offered(self):
    for name in ("SetPreferCoordGen", "GetPreferCoordGen", "UsingCoordGen",
                 "IsCoordGenSupportAvailable"):
      with self.subTest(name=name):
        self.assertTrue(hasattr(rdDepictorV1, name))
        self.assertFalse(hasattr(rdDepictorV2, name))

  def test_v1_molecules_are_rejected(self):
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdDepictorV2.Compute2DCoords(ChemV1.MolFromSmiles("CCO"))

  def test_threads(self):
    """Threads that draw with different bond lengths and seeds do not affect each other."""
    jobs = [(smiles, length, seed) for smiles in SMILES for length in (1.0, 1.5, 3.0)
            for seed in (1, 2)]

    def draw(job):
      smiles, length, seed = job
      mol = ChemV2.MolFromSmiles(smiles)
      rdDepictorV2.Compute2DCoords(mol, bondLength=length, sampleSeed=seed, nFlipsPerSample=3,
                                   nSample=5, permuteDeg4Nodes=True)
      return coordinates(mol)

    expected = [draw(job) for job in jobs]
    with ThreadPoolExecutor(4) as pool:
      for _ in range(5):
        self.assertEqual(list(pool.map(draw, jobs)), expected)

  def test_threads_share_a_molecule(self):
    mol = ChemV2.MolFromSmiles(SMILES[-1])
    rdDepictorV2.Compute2DCoords(mol)
    expected = ChemV2.MolToMolBlock(mol)

    def work(i):
      if i % 2:
        rdDepictorV2.Compute2DCoords(mol)
      return ChemV2.MolToMolBlock(mol)

    with ThreadPoolExecutor(4) as pool:
      self.assertEqual(set(pool.map(work, range(100))), {expected})


if __name__ == "__main__":
  unittest.main()
