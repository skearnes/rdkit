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

import itertools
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


def wedges(mol):
  """Returns the wedging that each bond had in the mol block it was read from."""
  names = ("_MolFileBondStereo", "_MolFileBondCfg")
  return [[bond.GetProp(name, autoConvert=True) if bond.HasProp(name) else 0 for name in names]
          for bond in mol.GetBonds()]


class TestMatchingAReference(unittest.TestCase):
  """Compares the functions that place a drawing with v1's."""

  MOLECULES = ("C[C@@H](O)c1ccnc(Br)c1", "Oc1ccccc1[C@](C)(F)Cl", "CCO")

  def setUp(self):
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)

  def drawn(self, smiles, angle=0.0, flip=False):
    """Returns v1 and v2 Mols, read from a mol block, with a turned drawing."""
    mol = ChemV1.MolFromSmiles(smiles)
    rdDepictorV1.Compute2DCoords(mol)
    conformer = mol.GetConformer()
    x, y, _ = np.array(conformer.GetPositions()).T
    if flip:
      x = -x
      for atom in mol.GetAtoms():
        atom.InvertChirality()
    turned = np.array([
      np.cos(angle) * x - np.sin(angle) * y,
      np.sin(angle) * x + np.cos(angle) * y,
      np.zeros(len(x)),
    ])
    conformer.SetPositions(turned.T.copy())
    v1 = ChemV1.MolFromMolBlock(ChemV1.MolToMolBlock(mol))
    return v1, ChemV2.Mol(v1)

  def reference(self, smiles, dummies_match=False):
    """Returns v1 and v2 Mols with 2D coordinates to match."""
    v1 = ChemV1.MolFromSmiles(smiles)
    if dummies_match:
      params = ChemV1.AdjustQueryParameters.NoAdjustments()
      params.makeDummiesQueries = True
      v1 = ChemV1.AdjustQueryProperties(v1, params)
    rdDepictorV1.Compute2DCoords(v1)
    return v1, ChemV2.Mol(v1)

  def check(self, mols, function):
    """Checks that function(index, rdDepictor, mol) does the same to v1's and v2's Mol."""
    results = []
    for index, (module, mol) in enumerate(zip((rdDepictorV1, rdDepictorV2), mols)):
      try:
        results.append(("returned", function(index, module, mol)))
      except ValueError as error:
        results.append((type(error), str(error)))
    self.assertEqual(results[1], results[0])
    v1, mol = mols
    self.assertEqual(mol.GetNumConformers(), v1.GetNumConformers())
    if v1.GetNumConformers():
      self.assertEqual(coordinates(mol), coordinates(v1))
    self.assertEqual(wedges(mol), wedges(v1))
    return results[1]

  def parameters(self):
    """Yields ConstrainedDepictionParams with each switch that v2 has on and off."""
    for switches in itertools.product((False, True), repeat=4):
      params = rdDepictorV2.ConstrainedDepictionParams()
      (params.acceptFailure, params.allowRGroups, params.alignOnly,
       params.adjustMolBlockWedging) = switches
      yield switches, params

  def test_matching_2d_matches_v1(self):
    references = (
      self.reference("c1ccncc1"),
      self.reference("*c1ccncc1", dummies_match=True),
      self.reference("Oc1ccccc1*", dummies_match=True),
    )
    patterns = (None, "a1aaaaa1", "[Pb]")
    done = set()
    for smiles in self.MOLECULES:
      for start in (lambda: self.drawn(smiles, 0.7), lambda: self.drawn(smiles, flip=True),
                    lambda: self.reference(smiles)):
        for reference, pattern in itertools.product(references, patterns):
          queries = [pattern and module.MolFromSmarts(pattern) for module in (ChemV1, ChemV2)]
          for switches, params in self.parameters():
            with self.subTest(smiles=smiles, pattern=pattern, switches=switches):
              kind, _ = self.check(
                start(), lambda i, module, mol: module.GenerateDepictionMatching2DStructure(
                  mol, reference[i], refPatt=queries[i], params=params))
              done.add(kind)
    self.assertEqual(done, {"returned", rdDepictorV2.DepictException})

  def test_matched_atoms_are_placed(self):
    reference = ChemV2.MolFromSmiles("c1ccncc1")
    rdDepictorV2.Compute2DCoords(reference)
    for align_only in (False, True):
      with self.subTest(align_only=align_only):
        mol = ChemV2.MolFromSmiles("Cc1ccncc1")
        params = rdDepictorV2.ConstrainedDepictionParams()
        params.alignOnly = align_only
        match = rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, params=params)
        self.assertIsInstance(match, tuple)
        self.assertEqual(len(match), 6)
        for reference_atom, atom in match:
          self.assertEqual(
            reference.GetAtomWithIdx(reference_atom).GetSymbol(),
            mol.GetAtomWithIdx(atom).GetSymbol())
          np.testing.assert_allclose(mol.GetConformer().GetPositions()[atom],
                                     reference.GetConformer().GetPositions()[reference_atom],
                                     atol=1e-3)

  def test_arguments_in_place_of_params(self):
    reference = self.reference("*c1ccncc1", dummies_match=True)
    for accept_failure, allow_r_groups in itertools.product((False, True), repeat=2):
      for smiles in self.MOLECULES + ("Cc1ccncc1", "c1ccncc1"):
        with self.subTest(smiles=smiles, accept_failure=accept_failure,
                          allow_r_groups=allow_r_groups):
          self.check(
            self.reference(smiles),
            lambda i, module, mol: module.GenerateDepictionMatching2DStructure(
              mol, reference[i], -1, None, acceptFailure=accept_failure, forceRDKit=True,
              allowRGroups=allow_r_groups))

  def test_arguments_by_position(self):
    """v1's nanobind wrapper takes the flags only by keyword (skearnes/rdkit#258)."""
    _, reference = self.reference("c1ccncc1")
    for args, expected in (((-1, None, True), ()), (([(0, 0), (1, 1)], -1, True), None)):
      with self.subTest(args=args):
        mol = ChemV2.MolFromSmiles("CCO")
        self.assertEqual(rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, *args),
                         expected)
        self.assertEqual(mol.GetNumConformers(), 1)

  def test_atom_maps_match_v1(self):
    reference = self.reference("Cc1ccncc1F")
    atom_maps = ([(1, 3), (2, 4), (3, 5), (4, 6), (5, 7), (6, 9)], ((1, 3), (2, 4)), [[1, 3]])
    for atom_map in atom_maps:
      for align_only in (False, True):
        params = rdDepictorV2.ConstrainedDepictionParams()
        params.alignOnly = align_only
        with self.subTest(atom_map=atom_map, align_only=align_only):
          result = self.check(
            self.drawn(self.MOLECULES[0], 0.7),
            lambda i, module, mol: module.GenerateDepictionMatching2DStructure(
              mol, reference[i], atom_map, params=params))
          self.assertEqual(result, ("returned", None))
      self.check(
        self.drawn(self.MOLECULES[0], 0.7),
        lambda i, module, mol: module.GenerateDepictionMatching2DStructure(
          mol, reference[i], atom_map, confId=-1, forceRDKit=True))

  def test_atom_maps_that_do_not_fit(self):
    reference = ChemV2.MolFromSmiles("c1ccncc1")
    rdDepictorV2.Compute2DCoords(reference)
    mol = ChemV2.MolFromSmiles("Cc1ccncc1")
    for atom_map in ([(6, 0)], [(0, 7)], [(-1, 0)], [(0, -1)], [(0, 1), (99, 2)]):
      with self.subTest(atom_map=atom_map):
        with self.assertRaisesRegex(ValueError, "^atom index out of range$"):
          rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, atom_map)
    with self.assertRaisesRegex(ValueError, "^Incorrect format for an atomMap$"):
      rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, [(0, 1, 2)])
    params = rdDepictorV2.ConstrainedDepictionParams()
    params.alignOnly = True
    with self.assertRaisesRegex(ValueError, "^alignOnly needs an atomMap with some atoms$"):
      rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, [], params=params)
    self.assertEqual(mol.GetNumConformers(), 0)
    # without a map, nothing is constrained
    rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, [])
    self.assertEqual(mol.GetNumConformers(), 1)

  def test_handles_of_replaced_conformers(self):
    reference = ChemV2.MolFromSmiles("c1ccncc1")
    rdDepictorV2.Compute2DCoords(reference)
    mol = ChemV2.MolFromSmiles("Cc1ccncc1")
    rdDepictorV2.Compute2DCoords(mol)
    align = rdDepictorV2.ConstrainedDepictionParams()
    align.alignOnly = True
    align.acceptFailure = True
    atom_map = [(0, 1), (1, 2), (2, 3)]
    # a conformer that is only moved is the same one
    conformer = mol.GetConformer()
    for args in ({"params": align}, {"atomMap": atom_map, "params": align}):
      rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, **args)
      self.assertEqual(conformer.GetPositions().tolist(), coordinates(mol))
    unmatched = ChemV2.MolFromSmarts("[Pb]")
    for replace in (
        lambda: rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference),
        lambda: rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, atom_map),
        lambda: rdDepictorV2.GenerateDepictionMatching2DStructure(mol, pyrrole, params=align),
        lambda: rdDepictorV2.GenerateDepictionMatching3DStructure(mol, mol),
    ):
      pyrrole = ChemV2.MolFromSmiles("c1cc[nH]c1")
      rdDepictorV2.Compute2DCoords(pyrrole)
      conformer = mol.GetConformer()
      replace()
      self.assertEqual(mol.GetNumConformers(), 1)
      with self.assertRaisesRegex(RuntimeError, "conformer"):
        conformer.GetPositions()
    conformer = mol.GetConformer()
    with self.assertRaisesRegex(rdDepictorV2.DepictException, "does not map to reference"):
      rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, refPatt=unmatched)
    conformer.GetPositions()

  def test_a_molecule_can_be_its_own_reference(self):
    _, mol = self.drawn(self.MOLECULES[0], 0.7)
    before = mol.GetConformer().GetPositions()
    match = rdDepictorV2.GenerateDepictionMatching2DStructure(mol, mol, refPatt=mol)
    self.assertEqual(match, tuple((i, i) for i in range(mol.GetNumAtoms())))
    np.testing.assert_allclose(mol.GetConformer().GetPositions(), before, atol=1e-6)

  def test_matching_3d_matches_v1(self):
    v1 = ChemV1.MolFromSmiles("OCC(C)CCN")
    rdDepictorV1.Compute2DCoords(v1)
    positions = v1.GetConformer().GetPositions()
    positions[:, 2] = np.sin(positions[:, 0])
    v1.GetConformer().SetPositions(positions)
    reference = v1, ChemV2.Mol(v1)
    for smiles in ("OCC(C)CCN", "OCCCC", "CCS"):
      for pattern in (None, "OCC"):
        queries = [pattern and module.MolFromSmarts(pattern) for module in (ChemV1, ChemV2)]
        for accept_failure in (False, True):
          for conf_id in (-1, 3):
            with self.subTest(smiles=smiles, pattern=pattern, accept_failure=accept_failure,
                              conf_id=conf_id):
              mol = ChemV1.MolFromSmiles(smiles)
              self.check((mol, ChemV2.Mol(mol)),
                         lambda i, module, mol: module.GenerateDepictionMatching3DStructure(
                           mol, reference[i], conf_id, queries[i], accept_failure, True))

  def test_straightening_and_normalizing_match_v1(self):
    for smiles in self.MOLECULES:
      for conf_id in (-1, 0, 5):
        for minimize in (False, True):
          with self.subTest(smiles=smiles, conf_id=conf_id, minimize=minimize):
            self.check(self.drawn(smiles, 0.3),
                       lambda _, module, mol: module.StraightenDepiction(mol, conf_id, minimize))
        for canonicalize, scale in itertools.product((-1, 0, 1), (-1.0, 2.0)):
          with self.subTest(smiles=smiles, conf_id=conf_id, canonicalize=canonicalize, scale=scale):
            self.check(
              self.drawn(smiles, 0.3),
              lambda _, module, mol: module.NormalizeDepiction(mol, conf_id, canonicalize, scale))
    mol = ChemV2.MolFromSmiles("CCO")
    rdDepictorV2.Compute2DCoords(mol, bondLength=3.0)
    conformer = mol.GetConformer()
    self.assertAlmostEqual(rdDepictorV2.NormalizeDepiction(mol), 0.5)
    self.assertAlmostEqual(first_bond_length(mol), 1.5, places=5)
    self.assertEqual(conformer.GetPositions().tolist(), coordinates(mol))

  def test_threads_share_a_reference(self):
    """Threads that draw each other's references finish, and do not affect each other."""
    _, first = self.reference("Cc1ccncc1")
    _, second = self.reference("Cc1ccncc1")

    def draw(i):
      mol, reference = (first, second) if i % 2 else (second, first)
      return rdDepictorV2.GenerateDepictionMatching2DStructure(mol, reference, refPatt=reference)

    with ThreadPoolExecutor(4) as pool:
      self.assertEqual(set(pool.map(draw, range(200))), {tuple((i, i) for i in range(7))})


if __name__ == "__main__":
  unittest.main()
