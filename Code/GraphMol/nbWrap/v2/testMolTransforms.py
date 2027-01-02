#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Checks that v2 measures and moves conformers as v1 does in Python."""

import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from rdkit.Geometry import Point3D
from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdMolTransforms as rdMolTransformsV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdMolTransforms as rdMolTransformsV2

# The first four atoms of each are a chain.
SMILES = ["CCCO", "CCCC(=O)[O-]", "OCCc1ccccc1", "CC(C)CN"]
CONFORMER_IDS = (3, 1)


def make_molecules(smiles):
  """Returns a v1 molecule with hydrogens and conformers, and a v2 copy."""
  v1 = ChemV1.AddHs(ChemV1.MolFromSmiles(smiles))
  generator = np.random.default_rng(42)
  for conf_id in CONFORMER_IDS:
    conf = ChemV1.Conformer(v1.GetNumAtoms())
    conf.SetPositions(generator.uniform(-5.0, 5.0, (v1.GetNumAtoms(), 3)))
    conf.SetId(conf_id)
    v1.AddConformer(conf)
  return v1, ChemV2.Mol(v1)


def positions(mol):
  """Returns the positions of a molecule's conformers."""
  return [conf.GetPositions().tolist() for conf in mol.GetConformers()]


def flatten(result):
  """Returns the numbers in a result as a list."""
  if isinstance(result, Point3D):
    return [result.x, result.y, result.z]
  if isinstance(result, tuple):
    return [value for item in result for value in flatten(item)]
  return np.ravel(result).tolist()


class TestMolTransforms(unittest.TestCase):

  def check_same_measurement(self, name, *args, **kwargs):
    for smiles in SMILES:
      v1, mol = make_molecules(smiles)
      before = positions(mol)
      for conf_id in CONFORMER_IDS:
        with self.subTest(name=name, smiles=smiles, conf_id=conf_id, args=args, kwargs=kwargs):
          expected = getattr(rdMolTransformsV1, name)(v1.GetConformer(conf_id), *args, **kwargs)
          actual = getattr(rdMolTransformsV2, name)(mol.GetConformer(conf_id), *args, **kwargs)
          self.assertIs(type(actual), type(expected))
          np.testing.assert_allclose(flatten(actual), flatten(expected), rtol=0, atol=1e-8)
      self.assertEqual(positions(mol), before)

  def check_same_change(self, name, *args, **kwargs):
    for smiles in SMILES:
      for conf_id in CONFORMER_IDS:
        with self.subTest(name=name, smiles=smiles, conf_id=conf_id, args=args, kwargs=kwargs):
          v1, mol = make_molecules(smiles)
          before = positions(mol)
          getattr(rdMolTransformsV1, name)(v1.GetConformer(conf_id), *args, **kwargs)
          getattr(rdMolTransformsV2, name)(mol.GetConformer(conf_id), *args, **kwargs)
          np.testing.assert_allclose(positions(mol), positions(v1), rtol=0, atol=1e-8)
          changed = [x != y for x, y in zip(before, positions(mol))]
          self.assertEqual(changed, [conf_id == other for other in CONFORMER_IDS])

  def test_measurements_match_v1(self):
    num_atoms = 30
    weights = [1.0 + i % 3 for i in range(num_atoms)]
    for ignore_hs in (True, False):
      self.check_same_measurement("ComputeCentroid", ignoreHs=ignore_hs)
      self.check_same_measurement("ComputeCentroid", ignoreHs=ignore_hs, weights=weights)
      for name in ("ComputePrincipalAxesAndMoments",
                   "ComputePrincipalAxesAndMomentsFromGyrationMatrix"):
        self.check_same_measurement(name, ignoreHs=ignore_hs)
      self.check_same_measurement("ComputeCanonicalTransform", ignoreHs=ignore_hs)
      self.check_same_measurement("ComputeCanonicalTransform", center=Point3D(1.0, 2.0, 3.0),
                                  normalizeCovar=True, ignoreHs=ignore_hs)
    self.check_same_measurement("ComputeCentroid")
    self.check_same_measurement("ComputeCanonicalTransform")
    self.check_same_measurement("ComputePrincipalAxesAndMoments")
    self.check_same_measurement("GetBondLength", 0, 3)
    for unit in ("Rad", "Deg"):
      self.check_same_measurement(f"GetAngle{unit}", 0, 1, 2)
      self.check_same_measurement(f"GetDihedral{unit}", 0, 1, 2, 3)

  def test_axes_take_weights(self):
    v1, mol = make_molecules("CCCO")
    weights = [1.0 + i % 3 for i in range(mol.GetNumAtoms())]
    for name in ("ComputePrincipalAxesAndMoments",
                 "ComputePrincipalAxesAndMomentsFromGyrationMatrix"):
      with self.subTest(name=name):
        expected = getattr(rdMolTransformsV1, name)(v1.GetConformer(), weights=weights)
        axes, moments = getattr(rdMolTransformsV2, name)(mol.GetConformer(), weights=weights)
        np.testing.assert_allclose(axes, expected[0], rtol=0, atol=1e-8)
        np.testing.assert_allclose(moments, expected[1], rtol=0, atol=1e-8)
        self.assertEqual((axes.shape, moments.shape), ((3, 3), (3, )))
        with self.assertRaisesRegex(ValueError, "must have length equal to"):
          getattr(rdMolTransformsV2, name)(mol.GetConformer(), weights=weights[:-1])

  def test_changes_match_v1(self):
    transform = np.array([[0.0, -1.0, 0.0, 1.0], [1.0, 0.0, 0.0, -2.0], [0.0, 0.0, 1.0, 3.0],
                          [0.0, 0.0, 0.0, 1.0]])
    self.check_same_change("TransformConformer", transform)
    self.check_same_change("CanonicalizeConformer")
    self.check_same_change("CanonicalizeConformer", center=Point3D(1.0, 2.0, 3.0),
                           normalizeCovar=True, ignoreHs=False)
    self.check_same_change("SetBondLength", 1, 2, 1.7)
    self.check_same_change("SetAngleRad", 0, 1, 2, 1.9)
    self.check_same_change("SetAngleDeg", 0, 1, 2, 100.0)
    self.check_same_change("SetDihedralRad", 0, 1, 2, 3, -2.5)
    self.check_same_change("SetDihedralDeg", 0, 1, 2, 3, 60.0)

  def test_set_values_are_read_back(self):
    _, mol = make_molecules("CCCO")
    conf = mol.GetConformer(1)
    rdMolTransformsV2.SetBondLength(conf, 1, 2, 1.7)
    self.assertAlmostEqual(rdMolTransformsV2.GetBondLength(conf, 1, 2), 1.7)
    rdMolTransformsV2.SetAngleDeg(conf, 0, 1, 2, 100.0)
    self.assertAlmostEqual(rdMolTransformsV2.GetAngleDeg(conf, 0, 1, 2), 100.0)
    rdMolTransformsV2.SetDihedralDeg(conf, 0, 1, 2, 3, 60.0)
    self.assertAlmostEqual(rdMolTransformsV2.GetDihedralDeg(conf, 0, 1, 2, 3), 60.0)

  def test_every_kind_of_transform_array(self):
    """Applies the values of any 4x4 array, and rejects other shapes."""
    transform = np.arange(16).reshape(4, 4)
    transform[3] = [0, 0, 0, 1]
    expected = None
    for array in (transform.astype(float), transform, transform.astype(np.float32),
                  np.asfortranarray(transform.astype(float)), np.repeat(transform, 2,
                                                                        axis=1)[:, ::2]):
      _, mol = make_molecules("CCCO")
      start = np.array(mol.GetConformer().GetPositions())
      rdMolTransformsV2.TransformConformer(mol.GetConformer(), array)
      if expected is None:
        expected = start @ transform[:3, :3].T + transform[:3, 3]
      np.testing.assert_allclose(mol.GetConformer().GetPositions(), expected)
    for array in (np.eye(3), np.eye(5), np.eye(4)[:3], np.eye(4).ravel()):
      with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
        rdMolTransformsV2.TransformConformer(mol.GetConformer(), array)

  def test_canonicalizing_a_molecule_reaches_every_conformer(self):
    for kwargs in ({}, {"normalizeCovar": True, "ignoreHs": False}):
      for smiles in SMILES:
        with self.subTest(smiles=smiles, kwargs=kwargs):
          v1, _ = make_molecules(smiles)
          for conf in v1.GetConformers():
            conf.SetId(5)
          mol = ChemV2.Mol(v1)
          rdMolTransformsV1.CanonicalizeMol(v1, **kwargs)
          rdMolTransformsV2.CanonicalizeMol(mol, **kwargs)
          np.testing.assert_allclose(positions(mol), positions(v1), rtol=0, atol=1e-8)

  def test_errors(self):
    _, mol = make_molecules("CC1CC1CCO")
    conf = mol.GetConformer()
    for name, args, message in (
      ("SetBondLength", (0, 6, 1.0), r"^atoms i and j must be bonded$"),
      ("SetBondLength", (1, 2, 1.0), r"^bond \(i,j\) must not belong to a ring$"),
      ("SetAngleDeg", (1, 2, 3, 1.0), r"^bonds \(i,j\) and \(j,k\) must not both belong"),
      ("SetDihedralDeg", (0, 1, 2, 3, 1.0), r"^bond \(j,k\) must not belong to a ring$"),
    ):
      with self.subTest(name=name, args=args):
        before = positions(mol)
        with self.assertRaisesRegex(ValueError, message):
          getattr(rdMolTransformsV2, name)(conf, *args)
        self.assertEqual(positions(mol), before)
    conf.SetAtomPosition(5, conf.GetAtomPosition(4))
    with self.assertRaisesRegex(ValueError, "^atoms i and j have identical 3D coordinates$"):
      rdMolTransformsV2.GetAngleRad(conf, 4, 5, 6)
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      rdMolTransformsV2.GetBondLength(conf, 0, mol.GetNumAtoms())
    with self.assertRaisesRegex(RuntimeError, "bad weights vector"):
      rdMolTransformsV2.ComputeCentroid(conf, weights=[1.0])

  def test_conformers_without_a_molecule(self):
    """Measures conformers that were made on their own."""
    conf = ChemV2.Conformer(3)
    conf.SetAtomPosition(1, [1.5, 0.0, 0.0])
    conf.SetAtomPosition(2, [1.5, 2.0, 0.0])
    self.assertAlmostEqual(rdMolTransformsV2.GetBondLength(conf, 0, 1), 1.5)
    self.assertAlmostEqual(rdMolTransformsV2.GetAngleDeg(conf, 0, 1, 2), 90.0)
    transform = np.eye(4)
    transform[0, 3] = 2.0
    rdMolTransformsV2.TransformConformer(conf, transform)
    self.assertEqual(conf.GetPositions().tolist(), [[2, 0, 0], [3.5, 0, 0], [3.5, 2, 0]])

  def test_removed_conformers_are_rejected(self):
    _, mol = make_molecules("CCCO")
    conf = mol.GetConformer(1)
    mol.RemoveConformer(3)
    with self.assertRaisesRegex(RuntimeError, "Conformers have been removed"):
      rdMolTransformsV2.GetBondLength(conf, 0, 1)
    with self.assertRaisesRegex(RuntimeError, "Conformers have been removed"):
      rdMolTransformsV2.SetBondLength(conf, 0, 1, 1.5)
    rdMolTransformsV2.SetBondLength(mol.GetConformer(1), 0, 1, 1.5)

  def test_v1_conformers_are_rejected(self):
    v1, mol = make_molecules("CCCO")
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdMolTransformsV2.GetBondLength(v1.GetConformer(), 0, 1)
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdMolTransformsV2.CanonicalizeMol(mol.GetConformer())

  def test_threads_share_a_molecule(self):
    """Threads that set a bond length leave one of theirs for others to read."""
    _, mol = make_molecules("CCCO")
    lengths = [1.0, 1.5, 2.0, 2.5]

    def work(i):
      conf = mol.GetConformer(1)
      if i % 2:
        rdMolTransformsV2.SetBondLength(conf, 1, 2, lengths[i // 2 % 4])
      else:
        rdMolTransformsV2.CanonicalizeMol(mol)
      return rdMolTransformsV2.GetBondLength(conf, 1, 2)

    rdMolTransformsV2.SetBondLength(mol.GetConformer(1), 1, 2, lengths[0])
    with ThreadPoolExecutor(4) as pool:
      for length in pool.map(work, range(400)):
        self.assertAlmostEqual(min(abs(length - other) for other in lengths), 0.0)


if __name__ == "__main__":
  unittest.main()
