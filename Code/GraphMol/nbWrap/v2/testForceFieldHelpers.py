#
#  Copyright (C) 2027 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Checks that v2's force fields give what v1's give in Python."""

import gc
import itertools
import math
import subprocess
import sys
import unittest
import weakref
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdDistGeom
from rdkit.V1.Chem import rdForceFieldHelpers as helpersV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdForceFieldHelpers as helpersV2

CONFORMER_IDS = (7, 2, 4)
SMILES = ["CCO", "CC(=O)[O-].[NH4+]", "CNC(=O)c1ccccc1", "CP(C)C", "*CC"]
# without the dummy atom, which MMFF has no type for
MMFF_SMILES = SMILES[:-1]


def make_molecule(smiles):
  """Returns a v1 molecule with hydrogens and conformers."""
  mol = ChemV1.AddHs(ChemV1.MolFromSmiles(smiles))
  params = rdDistGeom.ETKDGv3()
  params.randomSeed = 42
  rdDistGeom.EmbedMultipleConfs(mol, len(CONFORMER_IDS), params)
  for conf, conf_id in zip(list(mol.GetConformers()), CONFORMER_IDS):
    conf.SetId(conf_id)
  return mol


def positions(mol):
  """Returns the positions of a molecule's conformers."""
  return np.array([conf.GetPositions() for conf in mol.GetConformers()])


def conformer_positions(mol, conf_id):
  """Returns a flat list with the positions of a conformer."""
  return mol.GetConformer(conf_id).GetPositions().ravel().tolist()


def distance(mol, conf_id, first, second):
  """Returns the distance of two atoms."""
  points = mol.GetConformer(conf_id).GetPositions()
  return float(np.linalg.norm(points[first] - points[second]))


class TestForceFieldHelpers(unittest.TestCase):

  def assert_close(self, actual, expected, tolerance=1e-8):
    np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

  def check_optimization(self, optimize, tolerance=1e-4, all_smiles=SMILES):
    """Checks that optimize(rdForceFieldHelpers, mol) does the same to v1 and v2 molecules."""
    for smiles in all_smiles:
      with self.subTest(smiles=smiles):
        mol = make_molecule(smiles)
        mol_v2 = ChemV2.Mol(mol)
        before = positions(mol_v2)
        expected = optimize(helpersV1, mol)
        actual = optimize(helpersV2, mol_v2)
        self.assertIs(type(actual), type(expected))
        self.assert_close(actual, expected, tolerance)
        self.assert_close(positions(mol_v2), positions(mol), tolerance)
        self.assertFalse(np.array_equal(positions(mol_v2), before))

  def test_uff_optimization_matches_v1(self):
    for kwargs in (
      {},
      {
        "maxIters": 3
      },
      {
        "confId": 2,
        "vdwThresh": 2.0
      },
      {
        "ignoreInterfragInteractions": False
      },
    ):
      with self.subTest(kwargs=kwargs):
        self.check_optimization(lambda module, mol: module.UFFOptimizeMolecule(mol, **kwargs))

  def test_uff_optimization_of_conformers_matches_v1(self):
    for kwargs in (
      {},
      {
        "maxIters": 3
      },
      {
        "numThreads": 2,
        "vdwThresh": 2.0,
        "ignoreInterfragInteractions": False
      },
    ):
      with self.subTest(kwargs=kwargs):
        self.check_optimization(lambda module, mol: module.UFFOptimizeMoleculeConfs(mol, **kwargs))
    mol = ChemV2.Mol(make_molecule("CCO"))
    results = helpersV2.UFFOptimizeMoleculeConfs(mol)
    self.assertEqual([type(result) for result in results], [tuple] * 3)

  def test_force_field_matches_v1(self):
    for smiles in SMILES:
      for kwargs in ({}, {"confId": 4, "vdwThresh": 2.0, "ignoreInterfragInteractions": False}):
        with self.subTest(smiles=smiles, kwargs=kwargs):
          mol = make_molecule(smiles)
          mol_v2 = ChemV2.Mol(mol)
          expected = helpersV1.UFFGetMoleculeForceField(mol, **kwargs)
          actual = helpersV2.UFFGetMoleculeForceField(mol_v2, **kwargs)
          self.assertEqual(actual.Dimension(), 3)
          self.assertEqual(actual.NumPoints(), mol.GetNumAtoms())
          self.assertEqual(actual.Positions(), expected.Positions())
          self.assertEqual(actual.Positions(),
                           tuple(conformer_positions(mol, kwargs.get("confId", 7))))
          self.assert_close(actual.CalcEnergy(), expected.CalcEnergy())
          self.assertIsInstance(actual.CalcGrad(), tuple)
          self.assert_close(actual.CalcGrad(), expected.CalcGrad())

          # at other coordinates, which the conformer does not get
          other = conformer_positions(mol, 2)
          self.assert_close(actual.CalcEnergy(other), expected.CalcEnergy(other))
          actual.CalcEnergy()
          # v1 uses the distances of the last call without this
          expected.Initialize()
          self.assert_close(actual.CalcGrad(other), expected.CalcGrad(other))
          self.assertEqual(actual.Positions(), expected.Positions())
          expected.Initialize()
          for wrong in ([], other[:-1], other + [0.0]):
            with self.assertRaisesRegex(ValueError, "must have length equal to Dimension"):
              actual.CalcEnergy(wrong)
            with self.assertRaisesRegex(ValueError, "must have length equal to Dimension"):
              actual.CalcGrad(wrong)

          self.assertEqual(actual.Minimize(maxIts=5), expected.Minimize(maxIts=5))
          self.assert_close(positions(mol_v2), positions(mol))
          self.assertEqual(actual.Minimize(maxIts=1000), 0)
          self.assertEqual(expected.Minimize(maxIts=1000), 0)
          self.assert_close(positions(mol_v2), positions(mol), 1e-3)
          expected.Initialize()
          self.assert_close(actual.CalcEnergy(), expected.CalcEnergy(), 1e-4)

  def test_minimize_trajectory_matches_v1(self):
    mol = make_molecule("CCO")
    mol_v2 = ChemV2.Mol(mol)
    expected = helpersV1.UFFGetMoleculeForceField(mol).MinimizeTrajectory(2, maxIts=10)
    actual = helpersV2.UFFGetMoleculeForceField(mol_v2).MinimizeTrajectory(2, maxIts=10)
    self.assertEqual(actual[0], expected[0])
    self.assertGreater(len(actual[1]), 2)
    self.assertEqual([type(item) for item in actual[1]], [type(item) for item in expected[1]])
    self.assert_close([item.GetEnergy() for item in actual[1]],
                      [item.GetEnergy() for item in expected[1]])
    self.assert_close(positions(mol_v2), positions(mol))

  def test_force_field_follows_its_conformer(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    field = helpersV2.UFFGetMoleculeForceField(mol)
    other = helpersV2.UFFGetMoleculeForceField(mol, confId=4)
    before = field.CalcEnergy()
    other_positions = other.Positions()
    self.assertNotAlmostEqual(before, other.CalcEnergy())

    # the two fields read the positions that the molecule has when they are called
    mol.GetConformer(7).SetPositions(mol.GetConformer(4).GetPositions())
    self.assertEqual(field.Positions(), other_positions)
    self.assertAlmostEqual(field.CalcEnergy(), other.CalcEnergy(), places=8)

    field.Minimize()
    self.assertEqual(list(field.Positions()), conformer_positions(mol, 7))
    self.assertEqual(other.Positions(), other_positions)
    self.assertEqual(list(other_positions), conformer_positions(mol, 4))
    self.assertEqual(helpersV2.OptimizeMolecule(other, maxIters=1000), 0)
    self.assertNotEqual(other.Positions(), other_positions)
    self.assertAlmostEqual(other.CalcEnergy(), field.CalcEnergy(), places=3)

  def test_force_field_keeps_its_molecule_alive(self):
    field = helpersV2.UFFGetMoleculeForceField(ChemV2.Mol(make_molecule("CCO")))
    before = field.CalcEnergy()
    gc.collect()
    for _ in range(10):
      make_molecule("CCO")
    self.assertEqual(field.CalcEnergy(), before)
    self.assertEqual(field.Minimize(), 0)
    self.assertLess(field.CalcEnergy(), before)

  def test_force_field_of_a_changed_molecule(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    field = helpersV2.UFFGetMoleculeForceField(mol, confId=2)
    mol.RemoveConformer(7)
    for call in (field.CalcEnergy, field.Minimize, field.Positions):
      with self.assertRaisesRegex(RuntimeError, "Conformers have been removed"):
        call()

    field = helpersV2.UFFGetMoleculeForceField(mol, confId=2)
    energy = field.CalcEnergy()
    # changes that leave the atoms and the conformer alone
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.AddConformer(ChemV2.Conformer(mol.GetNumAtoms()), assignId=True)
    self.assertEqual(field.CalcEnergy(), energy)
    index = mol.AddAtom(ChemV2.Atom(6))
    with self.assertRaisesRegex(RuntimeError, "Atoms have been added to or removed"):
      field.CalcEnergy()
    # as many atoms as before, but one has been removed
    mol.RemoveAtom(index)
    with self.assertRaisesRegex(RuntimeError, "Atoms have been added to or removed"):
      field.Minimize()

  def test_constraints_match_v1(self):

    def minimize(module, mol, constrain):
      field = module.UFFGetMoleculeForceField(mol)
      constrain(field)
      field.Initialize()
      energy = field.CalcEnergy()
      self.assertEqual(field.Minimize(maxIts=2000), 0)
      return [energy, field.CalcEnergy()] + list(field.Positions())

    constraints = [
      lambda field: field.AddDistanceConstraint(0, 3, 2.5, 2.6, 1000.0),
      lambda field: field.UFFAddDistanceConstraint(0, 3, False, 2.5, 2.6, 1000.0),
      lambda field: field.MMFFAddDistanceConstraint(0, 3, True, -0.5, -0.4, 1000.0),
      lambda field: field.UFFAddAngleConstraint(0, 1, 2, False, 90.0, 95.0, 100.0),
      lambda field: field.MMFFAddAngleConstraint(0, 1, 2, True, 5.0, 10.0, 100.0),
      lambda field: field.UFFAddTorsionConstraint(0, 1, 2, 3, False, 50.0, 60.0, 100.0),
      lambda field: field.MMFFAddTorsionConstraint(0, 1, 2, 3, True, 10.0, 20.0, 100.0),
      lambda field: field.UFFAddPositionConstraint(0, 0.1, 100.0),
      lambda field: field.MMFFAddPositionConstraint(1, 0.0, 100.0),
      lambda field: field.AddFixedPoint(2),
    ]
    for idx, constrain in enumerate(constraints):
      with self.subTest(constraint=idx):
        mol = make_molecule("CCCO")
        mol_v2 = ChemV2.Mol(mol)
        start = positions(mol)[0]
        expected = minimize(helpersV1, mol, constrain)
        self.assert_close(minimize(helpersV2, mol_v2, constrain), expected, 1e-3)
        self.assert_close(positions(mol_v2), positions(mol), 1e-3)
        if idx == len(constraints) - 1:
          np.testing.assert_array_equal(positions(mol_v2)[0][2], start[2])

  def test_bad_constraints(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    field = helpersV2.UFFGetMoleculeForceField(mol)
    energy = field.CalcEnergy()
    bad = mol.GetNumAtoms()
    for add in (
        lambda: field.AddDistanceConstraint(0, bad, 1.0, 2.0, 1.0),
        lambda: field.UFFAddDistanceConstraint(0, 1, False, 2.0, 1.0, 1.0),
        lambda: field.UFFAddAngleConstraint(0, 1, bad, False, 1.0, 2.0, 1.0),
        lambda: field.UFFAddTorsionConstraint(0, 1, 2, bad, False, 1.0, 2.0, 1.0),
        lambda: field.UFFAddPositionConstraint(bad, 1.0, 1.0),
        lambda: field.AddFixedPoint(bad),
    ):
      with self.assertRaisesRegex(RuntimeError, "Pre-condition Violation|Range Error"):
        add()
    self.assertEqual(field.CalcEnergy(), energy)

  def test_extra_points_match_v1(self):

    def minimize(module, mol):
      field = module.UFFGetMoleculeForceField(mol)
      num_points = [field.AddExtraPoint(1.0, 2.0, 3.0)]
      num_points.append(field.AddExtraPoint(4.0, 2.0, 3.0, fixed=False))
      field.Initialize()
      field.UFFAddDistanceConstraint(0, num_points[0] - 1, False, 0.0, 0.1, 1000.0)
      field.UFFAddDistanceConstraint(1, num_points[1] - 1, False, 0.0, 0.1, 1000.0)
      energy = field.CalcEnergy()
      self.assertEqual(field.Minimize(maxIts=2000), 0)
      self.assertEqual(field.GetExtraPointPos(0), (1.0, 2.0, 3.0))
      self.assertNotEqual(field.GetExtraPointPos(1), (4.0, 2.0, 3.0))
      self.assertEqual(field.Positions()[-3:], field.GetExtraPointPos(1))
      with self.assertRaises(IndexError):
        field.GetExtraPointPos(2)
      return num_points + [field.NumPoints(), energy, field.CalcEnergy()]

    mol = make_molecule("CCO")
    mol_v2 = ChemV2.Mol(mol)
    expected = minimize(helpersV1, mol)
    self.assert_close(minimize(helpersV2, mol_v2), expected, 1e-3)
    self.assert_close(mol_v2.GetConformer(7).GetPositions()[0], (1.0, 2.0, 3.0), 0.2)

  def test_extra_points_need_no_initialize(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    field = helpersV2.UFFGetMoleculeForceField(mol)
    index = field.AddExtraPoint(1.0, 2.0, 3.0) - 1
    self.assertEqual(index, mol.GetNumAtoms())
    self.assertEqual(field.NumPoints(), index + 1)
    field.UFFAddDistanceConstraint(0, index, False, 0.0, 0.1, 1000.0)
    self.assertEqual(len(field.CalcGrad()), 3 * (index + 1))
    self.assertEqual(field.Minimize(maxIts=2000), 0)
    self.assert_close(mol.GetConformer(7).GetPositions()[0], (1.0, 2.0, 3.0), 0.2)

  def test_optimizing_conformers_with_a_force_field_matches_v1(self):

    def optimize(module, mol, num_threads):
      field = module.UFFGetMoleculeForceField(mol)
      field.UFFAddDistanceConstraint(0, 2, False, 2.0, 2.1, 1000.0)
      return module.OptimizeMoleculeConfs(mol, field, numThreads=num_threads, maxIters=2000)

    for num_threads in (1, 2):
      self.check_optimization(lambda module, mol: optimize(module, mol, num_threads), 1e-3)

  def test_extra_points_with_threads(self):
    results = []
    for num_threads in (1, 2, 4):
      mol = ChemV2.Mol(make_molecule("CCO"))
      field = helpersV2.UFFGetMoleculeForceField(mol)
      index = field.AddExtraPoint(1.0, 2.0, 3.0) - 1
      field.UFFAddDistanceConstraint(0, index, False, 0.0, 0.1, 1000.0)
      results.append(
        helpersV2.OptimizeMoleculeConfs(mol, field, numThreads=num_threads, maxIters=2000))
      for conf in mol.GetConformers():
        self.assert_close(conf.GetPositions()[0], (1.0, 2.0, 3.0), 0.2)
      # the field is still that of its own conformer
      self.assertEqual(list(field.Positions()[:-3]), conformer_positions(mol, 7))
      self.assertAlmostEqual(field.CalcEnergy(), results[-1][0][1], places=8)
    self.assertEqual(results[0], results[1])
    self.assertEqual(results[0], results[2])

  def test_optimizing_another_molecule(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    other = ChemV2.Mol(mol)
    field = helpersV2.UFFGetMoleculeForceField(mol)
    before = positions(mol)
    results = helpersV2.OptimizeMoleculeConfs(other, field)
    self.assertEqual([needs_more for needs_more, _ in results], [0, 0, 0])
    np.testing.assert_array_equal(positions(mol), before)
    self.assertFalse(np.array_equal(positions(other), before))
    larger = ChemV2.Mol(make_molecule("CCCO"))
    for num_threads in (1, 2):
      with self.assertRaisesRegex(ValueError, "another number of atoms"):
        helpersV2.OptimizeMoleculeConfs(larger, field, numThreads=num_threads)

  def test_empty_force_field_matches_v1(self):
    mol = make_molecule("CCO")
    mol_v2 = ChemV2.Mol(mol)
    for kwargs in ({}, {"confId": 2}):
      expected = helpersV1.CreateEmptyForceFieldForMol(mol, **kwargs)
      actual = helpersV2.CreateEmptyForceFieldForMol(mol_v2, **kwargs)
      self.assertEqual(actual.Positions(), expected.Positions())
      self.assertEqual(actual.CalcEnergy(), 0.0)
      for field in (expected, actual):
        field.UFFAddDistanceConstraint(0, 2, False, 1.0, 1.1, 1000.0)
      self.assert_close(actual.CalcEnergy(), expected.CalcEnergy())
      self.assertEqual(actual.Minimize(), expected.Minimize())
      self.assert_close(positions(mol_v2), positions(mol))
      self.assertLess(distance(mol_v2, kwargs.get("confId", 7), 0, 2), 1.2)

  def test_uff_parameters_match_v1(self):
    found = set()
    for smiles in ("CC(=O)NO", "OOSC", "*CO", "C[As](C)O"):
      mol = ChemV1.MolFromSmiles(smiles)
      mol_v2 = ChemV2.MolFromSmiles(smiles)
      self.assertEqual(helpersV2.UFFHasAllMoleculeParams(mol_v2),
                       helpersV1.UFFHasAllMoleculeParams(mol))
      for name, num_atoms in (
        ("GetUFFBondStretchParams", 2),
        ("GetUFFVdWParams", 2),
        ("GetUFFAngleBendParams", 3),
        ("GetUFFTorsionParams", 4),
        ("GetUFFInversionParams", 4),
      ):
        for indices in itertools.permutations(range(mol.GetNumAtoms()), num_atoms):
          with self.subTest(smiles=smiles, name=name, indices=indices):
            expected = getattr(helpersV1, name)(mol, *indices)
            actual = getattr(helpersV2, name)(mol_v2, *indices)
            self.assertEqual(actual, expected)
            self.assertIs(type(actual), type(expected))
            if actual is not None:
              found.add(name)
        with self.assertRaisesRegex(RuntimeError, "Range Error"):
          getattr(helpersV2, name)(mol_v2, *([mol.GetNumAtoms()] * num_atoms))
    self.assertEqual(len(found), 5)

  def test_mmff_optimization_matches_v1(self):
    for kwargs in (
      {},
      {
        "maxIters": 3
      },
      {
        "mmffVariant": "MMFF94s",
        "confId": 2,
        "nonBondedThresh": 3.0
      },
      {
        "ignoreInterfragInteractions": False
      },
    ):
      with self.subTest(kwargs=kwargs):
        self.check_optimization(lambda module, mol: module.MMFFOptimizeMolecule(mol, **kwargs),
                                all_smiles=MMFF_SMILES)

  def test_mmff_optimization_of_conformers_matches_v1(self):
    for kwargs in (
      {},
      {
        "maxIters": 3,
        "mmffVariant": "MMFF94s"
      },
      {
        "numThreads": 2,
        "nonBondedThresh": 3.0,
        "ignoreInterfragInteractions": False
      },
    ):
      with self.subTest(kwargs=kwargs):
        self.check_optimization(lambda module, mol: module.MMFFOptimizeMoleculeConfs(mol, **kwargs),
                                all_smiles=MMFF_SMILES)

  def test_mmff_force_field_matches_v1(self):
    settings = (
      ("SetMMFFVariant", "MMFF94s"),
      ("SetMMFFDielectricModel", 2),
      ("SetMMFFDielectricConstant", 4.0),
      ("SetMMFFBondTerm", False),
      ("SetMMFFAngleTerm", False),
      ("SetMMFFStretchBendTerm", False),
      ("SetMMFFOopTerm", False),
      ("SetMMFFTorsionTerm", False),
      ("SetMMFFVdWTerm", False),
      ("SetMMFFEleTerm", False),
    )
    for smiles in MMFF_SMILES:
      mol = make_molecule(smiles)
      mol_v2 = ChemV2.Mol(mol)
      energies = set()
      for setting in (None, ) + settings:
        for kwargs in ({}, {
            "confId": 4,
            "nonBondedThresh": 3.0,
            "ignoreInterfragInteractions": False
        }):
          with self.subTest(smiles=smiles, setting=setting, kwargs=kwargs):
            expected_props = helpersV1.MMFFGetMoleculeProperties(mol)
            actual_props = helpersV2.MMFFGetMoleculeProperties(mol_v2)
            if setting:
              name, value = setting
              getter = name.replace("Set", "Get")
              self.assertNotEqual(getattr(actual_props, getter)(), value)
              # each setting's default is what it is at first
              getattr(actual_props, name)()
              self.assertEqual(getattr(actual_props, getter)(), getattr(expected_props, getter)())
              getattr(actual_props, name)(value)
              getattr(expected_props, name)(value)
              self.assertEqual(getattr(actual_props, getter)(), value)
            expected = helpersV1.MMFFGetMoleculeForceField(mol, expected_props, **kwargs)
            actual = helpersV2.MMFFGetMoleculeForceField(mol_v2, actual_props, **kwargs)
            self.assert_close(actual.CalcEnergy(), expected.CalcEnergy())
            self.assert_close(actual.CalcGrad(), expected.CalcGrad())
            if not kwargs:
              energies.add(round(actual.CalcEnergy(), 6))
      self.assertGreater(len(energies), 5)

  def test_mmff_force_field_keeps_its_settings(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    props = helpersV2.MMFFGetMoleculeProperties(mol)
    field = helpersV2.MMFFGetMoleculeForceField(mol, props)
    energy = field.CalcEnergy()
    props.SetMMFFEleTerm(False)
    del props
    gc.collect()
    self.assertEqual(field.CalcEnergy(), energy)
    self.assertEqual(field.Minimize(maxIts=1000), 0)
    self.assertLess(field.CalcEnergy(), energy)

  def test_mmff_properties_match_v1(self):
    found = set()
    # MMFF scales the van der Waals parameters of the last one's deuterium and O
    for smiles in ("CC(=O)NO", "OOSC", "C=CC=O", "[2H]OCC=O"):
      mol = ChemV1.MolFromSmiles(smiles)
      mol_v2 = ChemV2.MolFromSmiles(smiles)
      for variant in ("MMFF94", "MMFF94s"):
        props = helpersV1.MMFFGetMoleculeProperties(mol, mmffVariant=variant)
        props_v2 = helpersV2.MMFFGetMoleculeProperties(mol_v2, mmffVariant=variant)
        self.assertEqual(props_v2.GetMMFFVariant(), variant)
        for name, num_atoms, needs_mol in (
          ("GetMMFFAtomType", 1, False),
          ("GetMMFFFormalCharge", 1, False),
          ("GetMMFFPartialCharge", 1, False),
          ("GetMMFFVdWParams", 2, False),
          ("GetMMFFBondStretchParams", 2, True),
          ("GetMMFFAngleBendParams", 3, True),
          ("GetMMFFStretchBendParams", 3, True),
          ("GetMMFFTorsionParams", 4, True),
          ("GetMMFFOopBendParams", 4, True),
        ):
          for indices in itertools.permutations(range(mol.GetNumAtoms()), num_atoms):
            with self.subTest(smiles=smiles, name=name, indices=indices):
              expected = getattr(props, name)(*([mol] * needs_mol), *indices)
              actual = getattr(props_v2, name)(*([mol_v2] * needs_mol), *indices)
              self.assertIs(type(actual), type(expected))
              if actual is not None:
                found.add(name)
                self.assert_close(actual, expected)
          with self.assertRaisesRegex(RuntimeError, "Range Error"):
            getattr(props_v2, name)(*([mol_v2] * needs_mol), *([mol.GetNumAtoms()] * num_atoms))
    self.assertEqual(len(found), 9)

  def test_mmff_changes_molecules_as_v1(self):
    for smiles in ("c1ccccc1C", "O=c1cc[nH]cc1", "CCO"):
      with self.subTest(smiles=smiles):
        mol = make_molecule(smiles)
        mol_v2 = ChemV2.Mol(mol)
        self.assertTrue(helpersV2.MMFFHasAllMoleculeParams(mol_v2))
        # a question leaves the molecule as it is
        self.assertEqual([atom.GetIsAromatic() for atom in mol_v2.GetAtoms()],
                         [atom.GetIsAromatic() for atom in mol.GetAtoms()])
        helpersV1.MMFFGetMoleculeProperties(mol)
        helpersV2.MMFFGetMoleculeProperties(mol_v2)
        self.assertEqual([bond.GetBondType() for bond in mol_v2.GetBonds()],
                         [bond.GetBondType() for bond in ChemV2.Mol(mol).GetBonds()])
        self.assertEqual([atom.GetIsAromatic() for atom in mol_v2.GetAtoms()],
                         [atom.GetIsAromatic() for atom in mol.GetAtoms()])

  def test_mmff_sanitization_matches_v1(self):
    for smiles, succeeds in (("C1=CC=CC=C1", True), ("CN(=O)=O", True), ("CC(C)(C)(C)C", False)):
      with self.subTest(smiles=smiles):
        mol = ChemV1.MolFromSmiles(smiles, sanitize=False)
        mol_v2 = ChemV2.MolFromSmiles(smiles, sanitize=False)
        result = helpersV2.MMFFSanitizeMolecule(mol_v2)
        self.assertEqual(result, helpersV1.MMFFSanitizeMolecule(mol))
        self.assertEqual(result == 0, succeeds)
        if succeeds:
          self.assertEqual(ChemV2.MolToSmiles(mol_v2), ChemV1.MolToSmiles(mol))

  def test_molecules_without_mmff_types(self):
    mol = ChemV2.Mol(make_molecule("*CC"))
    before = positions(mol)
    self.assertFalse(helpersV2.MMFFHasAllMoleculeParams(mol))
    self.assertIsNone(helpersV2.MMFFGetMoleculeProperties(mol))
    self.assertIsNone(helpersV2.MMFFGetMoleculeForceField(mol, None))
    self.assertEqual(helpersV2.MMFFOptimizeMolecule(mol), -1)
    self.assertEqual(helpersV2.MMFFOptimizeMoleculeConfs(mol), [(-1, -1.0)] * 3)
    np.testing.assert_array_equal(positions(mol), before)

  def test_mmff_properties_of_another_molecule(self):
    mol = ChemV2.Mol(make_molecule("CCO"))
    small = helpersV2.MMFFGetMoleculeProperties(ChemV2.MolFromSmiles("C"))
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      helpersV2.MMFFGetMoleculeForceField(mol, small)
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      small.GetMMFFBondStretchParams(mol, 1, 2)

  def test_mmff_verbosity(self):
    script = """
import sys
from rdkit.V2 import Chem
from rdkit.V2.Chem import rdForceFieldHelpers as helpers
mol = Chem.MolFromMolBlock(sys.stdin.read(), removeHs=False)
props = helpers.MMFFGetMoleculeProperties(mol, mmffVerbosity=int(sys.argv[1]))
helpers.MMFFGetMoleculeForceField(mol, props)
"""
    block = ChemV1.MolToMolBlock(make_molecule("CCO"))
    outputs = [
      subprocess.run([sys.executable, "-c", script, str(verbosity)], input=block,
                     capture_output=True, text=True, check=True).stdout for verbosity in range(3)
    ]
    self.assertEqual(outputs[0], "")
    self.assertIn("TOTAL BOND STRETCH ENERGY", outputs[1])
    self.assertNotIn("A T O M   T Y P E S", outputs[1])
    self.assertIn("A T O M   T Y P E S", outputs[2])

  def test_missing_conformers(self):
    mol = ChemV2.MolFromSmiles("CCO")
    with_conformers = ChemV2.Mol(make_molecule("CCO"))

    def mmff_force_field(mol, **kwargs):
      return helpersV2.MMFFGetMoleculeForceField(mol, helpersV2.MMFFGetMoleculeProperties(mol),
                                                 **kwargs)

    for call in (helpersV2.UFFOptimizeMolecule, helpersV2.UFFGetMoleculeForceField,
                 helpersV2.CreateEmptyForceFieldForMol, helpersV2.MMFFOptimizeMolecule,
                 mmff_force_field):
      with self.assertRaisesRegex(ValueError, "No conformations available"):
        call(mol)
      with self.assertRaisesRegex(ValueError, "Can't find conformation with ID: 3"):
        call(with_conformers, confId=3)
    with self.assertRaisesRegex(ValueError, "No conformations available"):
      helpersV2.UFFOptimizeMoleculeConfs(mol)
    with self.assertRaisesRegex(ValueError, "No conformations available"):
      helpersV2.MMFFOptimizeMoleculeConfs(mol)

  def test_threads(self):
    mol = ChemV2.Mol(make_molecule("CNC(=O)c1ccccc1"))
    fields = [helpersV2.UFFGetMoleculeForceField(mol, confId=conf_id) for conf_id in CONFORMER_IDS]

    def work(idx):
      # one field and one molecule in several threads
      field = fields[idx % len(fields)]
      match idx % 4:
        case 0:
          field.Minimize(maxIts=5)
        case 1:
          self.assertEqual(len(field.Positions()), 3 * field.NumPoints())
        case 2:
          self.assertTrue(math.isfinite(field.CalcEnergy()))
        case 3:
          self.assertEqual(len(helpersV2.UFFOptimizeMoleculeConfs(mol, maxIters=2)), 3)

    with ThreadPoolExecutor(8) as executor:
      list(executor.map(work, range(200)))
    for field in fields:
      self.assertEqual(field.Minimize(maxIts=1000), 0)

  def test_mmff_threads(self):
    mol = ChemV2.Mol(make_molecule("CNC(=O)c1ccccc1"))
    props = helpersV2.MMFFGetMoleculeProperties(mol)

    def work(idx):
      # one molecule and its properties in several threads
      match idx % 5:
        case 0:
          field = helpersV2.MMFFGetMoleculeForceField(mol, props, confId=CONFORMER_IDS[idx % 3])
          self.assertTrue(math.isfinite(field.CalcEnergy()))
        case 1:
          props.SetMMFFEleTerm(idx % 2 == 0)
          props.SetMMFFVariant("MMFF94s" if idx % 2 else "MMFF94")
        case 2:
          self.assertEqual(
            helpersV2.MMFFGetMoleculeProperties(mol).GetMMFFAtomType(0), props.GetMMFFAtomType(0))
        case 3:
          self.assertEqual(len(helpersV2.MMFFOptimizeMoleculeConfs(mol, maxIters=2)), 3)
        case 4:
          self.assertIsNotNone(props.GetMMFFBondStretchParams(mol, 0, 1))

    with ThreadPoolExecutor(8) as executor:
      list(executor.map(work, range(200)))


if __name__ == "__main__":
  unittest.main()
