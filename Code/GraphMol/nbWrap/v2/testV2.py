#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Tests for the rdkit.Chem.v2 bindings to RDMol and the ported MolOps."""

import gc
import logging
import unittest
from concurrent.futures import ThreadPoolExecutor

from rdkit import Chem, rdBase
from rdkit.Chem import v2

SMILES = [
  "c1ccccc1O",
  "c1ccc2ccccc2c1",
  "c1cc[nH]c1",
  "c1ccncc1",
  "o1cccc1",
  "C[N+](C)(C)C",
  "[O-]C(=O)CC",
  "[CH2]C",
  "[13CH3]C",
  "[2H]C([2H])([2H])O",
  "[CH3]C",
  "C[C@H](N)C(=O)O",
  "F/C=C/F",
  "C1CC2CCC1CC2",
  "c1ccc2c(c1)ccc1ccccc12",
  "C[Fe]C",
  "N->[Pt]",
  "O=S(=O)(O)O",
  "CC(=O)Oc1ccccc1C(=O)O",
  "Cc1ccccc1-c1ccccc1C",
]


class TestMol(unittest.TestCase):

  def test_round_trip(self):
    for smi in SMILES:
      with self.subTest(smiles=smi):
        v1 = Chem.MolFromSmiles(smi)
        self.assertEqual(Chem.MolToSmiles(v2.Mol(v1).ToV1()), Chem.MolToSmiles(v1))

  def test_copy(self):
    mol = v2.Mol(Chem.MolFromSmiles("c1ccccc1O"))
    self.assertEqual(Chem.MolToSmiles(v2.Mol(mol).ToV1()), "Oc1ccccc1")
    self.assertIsInstance(mol.ToV1(), Chem.Mol)

  def test_counts(self):
    mol = v2.Mol(Chem.MolFromSmiles("CCO"))
    self.assertEqual((mol.GetNumAtoms(), mol.GetNumAtoms(onlyExplicit=False)), (3, 9))
    self.assertEqual((mol.GetNumBonds(), mol.GetNumBonds(onlyHeavy=False)), (2, 8))
    self.assertEqual(mol.GetNumConformers(), 0)


class TestAtomsAndBonds(unittest.TestCase):

  def test_atoms_match_v1(self):

    def describe(atom):
      return (
        atom.GetIdx(),
        atom.GetAtomicNum(),
        atom.GetFormalCharge(),
        atom.GetIsAromatic(),
        atom.GetIsotope(),
        atom.GetNumRadicalElectrons(),
        atom.GetDegree(),
        atom.GetTotalDegree(),
        atom.GetTotalNumHs(),
        atom.GetTotalNumHs(includeNeighbors=True),
        atom.GetHybridization(),
        atom.GetChiralTag(),
        sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors()),
        sorted(bond.GetIdx() for bond in atom.GetBonds()),
      )

    molecules = [Chem.MolFromSmiles(smi) for smi in SMILES]
    molecules.append(Chem.AddHs(Chem.MolFromSmiles("CO")))
    for v1 in molecules:
      with self.subTest(smiles=Chem.MolToSmiles(v1)):
        mol = v2.Mol(v1)
        self.assertEqual([describe(a) for a in mol.GetAtoms()],
                         [describe(a) for a in v1.GetAtoms()])

  def test_bonds_match_v1(self):

    def describe(bond):
      return (
        bond.GetIdx(),
        bond.GetBeginAtomIdx(),
        bond.GetEndAtomIdx(),
        bond.GetBondType(),
        bond.GetBondDir(),
        bond.GetStereo(),
        bond.GetIsAromatic(),
        bond.GetIsConjugated(),
      )

    for smi in SMILES:
      with self.subTest(smiles=smi):
        v1 = Chem.MolFromSmiles(smi)
        mol = v2.Mol(v1)
        self.assertEqual([describe(b) for b in mol.GetBonds()],
                         [describe(b) for b in v1.GetBonds()])
        n = v1.GetNumAtoms()
        for i in range(n):
          for j in range(n):
            expected = v1.GetBondBetweenAtoms(i, j)
            actual = mol.GetBondBetweenAtoms(i, j)
            self.assertEqual(actual is None, expected is None)
            if expected is not None:
              self.assertEqual(actual.GetIdx(), expected.GetIdx())

  def test_enums_are_v1s(self):
    mol = v2.Mol(Chem.MolFromSmiles("C[C@H](F)/C=C/Cl"))
    atom, bond = mol.GetAtomWithIdx(1), mol.GetBondWithIdx(3)
    self.assertIs(atom.GetHybridization(), Chem.HybridizationType.SP3)
    self.assertIs(atom.GetChiralTag(), Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    self.assertIs(bond.GetBondType(), Chem.BondType.DOUBLE)
    self.assertIs(bond.GetBondDir(), Chem.BondDir.NONE)
    self.assertIs(bond.GetStereo(), Chem.BondStereo.STEREOE)
    for name in ("HybridizationType", "ChiralType", "BondType", "BondDir", "BondStereo"):
      self.assertFalse(hasattr(v2, name), name)

  def test_hydrogen_model(self):
    mol = v2.Mol(Chem.MolFromSmiles("[CH3]C"))
    fixed, computed = mol.GetAtomWithIdx(0), mol.GetAtomWithIdx(1)
    self.assertEqual((fixed.GetImplicitHsFixed(), fixed.GetNumImplicitHs()), (True, 3))
    self.assertEqual((computed.GetImplicitHsFixed(), computed.GetNumImplicitHs()), (False, 3))
    computed.SetNumImplicitHs(2)
    self.assertEqual((computed.GetImplicitHsFixed(), computed.GetNumImplicitHs()), (True, 2))
    computed.SetImplicitHsFixed(False)
    self.assertFalse(computed.GetImplicitHsFixed())
    for name in ("GetNoImplicit", "SetNoImplicit", "GetNumExplicitHs", "SetNumExplicitHs"):
      self.assertFalse(hasattr(fixed, name))

  def test_uncomputed_hydrogens_raise(self):
    atom = v2.Mol(Chem.MolFromSmiles("CC", sanitize=False)).GetAtomWithIdx(0)
    with self.assertRaisesRegex(RuntimeError, "without preceding call"):
      atom.GetNumImplicitHs()

  def test_handle_keeps_mol_alive(self):
    atom = v2.Mol(Chem.MolFromSmiles("CO")).GetAtomWithIdx(1)
    bond = v2.Mol(Chem.MolFromSmiles("CO")).GetBondWithIdx(0)
    gc.collect()
    self.assertEqual(atom.GetAtomicNum(), 8)
    self.assertEqual(bond.GetEndAtomIdx(), 1)

  def test_index_errors(self):
    mol = v2.Mol(Chem.MolFromSmiles("CO"))
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.GetAtomWithIdx(2)
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.GetBondWithIdx(1)
    self.assertIsNone(mol.GetBondBetweenAtoms(0, 0))

  def test_ring_info_is_a_copy(self):
    mol = v2.Mol(Chem.MolFromSmiles("c1ccccc1C1CC1"))
    rings = mol.GetRingInfo()
    self.assertIsInstance(rings, Chem.RingInfo)
    self.assertEqual(rings.NumRings(), 2)


def describe(mol):
  """Returns the atom, bond, and ring facts the MolOps functions set, for a v1 or v2 molecule."""
  atoms = [(atom.GetAtomicNum(), atom.GetFormalCharge(), atom.GetIsAromatic(),
            atom.GetHybridization(), atom.GetNumRadicalElectrons(),
            atom.GetChiralTag(), atom.GetTotalNumHs()) for atom in mol.GetAtoms()]
  bonds = [(bond.GetBondType(), bond.GetIsAromatic(), bond.GetIsConjugated(),
            bond.GetStereo()) for bond in mol.GetBonds()]
  try:
    ring_atoms = sorted(sorted(ring) for ring in mol.GetRingInfo().AtomRings())
  except RuntimeError:  # ring information not initialized
    ring_atoms = None
  return atoms, bonds, ring_atoms


def unsanitized(smi, skipped=Chem.SanitizeFlags.SANITIZE_ALL):
  """Returns a v1 molecule sanitized with every step except those in skipped."""
  mol = Chem.RWMol(Chem.MolFromSmiles(smi, sanitize=False))
  if skipped != Chem.SanitizeFlags.SANITIZE_ALL:
    Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ skipped)
  return mol


# Each row names a function, its keyword arguments, and how to make its input:
# the sanitization steps to skip, or None for a fully sanitized molecule.
FUNCTIONS = [
  ("SanitizeMol", {}, Chem.SanitizeFlags.SANITIZE_ALL),
  ("Kekulize", {}, None),
  ("Kekulize", {"clearAromaticFlags": True}, None),
  ("KekulizeIfPossible", {}, None),
  ("KekulizeIfPossible", {"clearAromaticFlags": True, "canonical": False}, None),
  ("SetAromaticity", {}, Chem.SanitizeFlags.SANITIZE_SETAROMATICITY),
  ("SetAromaticity", {"model": Chem.AromaticityModel.AROMATICITY_MDL},
   Chem.SanitizeFlags.SANITIZE_SETAROMATICITY),
  ("Cleanup", {}, Chem.SanitizeFlags.SANITIZE_CLEANUP),
  ("CleanupOrganometallics", {}, Chem.SanitizeFlags.SANITIZE_CLEANUP_ORGANOMETALLICS),
  ("AssignRadicals", {}, Chem.SanitizeFlags.SANITIZE_FINDRADICALS),
  ("SetConjugation", {}, Chem.SanitizeFlags.SANITIZE_SETCONJUGATION),
  ("SetHybridization", {}, Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION),
  ("CleanupChirality", {}, Chem.SanitizeFlags.SANITIZE_CLEANUPCHIRALITY),
  ("CleanupAtropisomers", {}, Chem.SanitizeFlags.SANITIZE_CLEANUPATROPISOMERS),
  ("FastFindRings", {}, Chem.SanitizeFlags.SANITIZE_SYMMRINGS),
]


class TestMolOps(unittest.TestCase):

  def test_functions_match_v1(self):
    for name, kwargs, skipped in FUNCTIONS:
      for smi in SMILES:
        with self.subTest(function=name, kwargs=kwargs, smiles=smi):
          if skipped is None:
            expected = Chem.RWMol(Chem.MolFromSmiles(smi))
          else:
            expected = unsanitized(smi, skipped)
          mol = v2.Mol(expected)
          getattr(Chem, name)(expected, **kwargs)
          getattr(v2, name)(mol, **kwargs)
          self.assertEqual(describe(mol), describe(expected))

  def test_ring_functions_match_v1(self):
    for smi in SMILES:
      with self.subTest(smiles=smi):
        v1 = Chem.MolFromSmiles(smi)
        mol = v2.Mol(v1)
        for name in ("GetSSSR", "GetSymmSSSR"):
          self.assertEqual(sorted(sorted(ring) for ring in getattr(v2, name)(mol)),
                           sorted(sorted(ring) for ring in getattr(Chem, name)(v1)))
        expected = unsanitized(smi, Chem.SanitizeFlags.SANITIZE_SYMMRINGS)
        mol = v2.Mol(expected)
        Chem.FindRingFamilies(expected)
        v2.FindRingFamilies(mol)
        self.assertEqual(mol.GetRingInfo().NumRingFamilies(),
                         expected.GetRingInfo().NumRingFamilies())

  def test_remove_hs_matches_v1(self):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    # AddHs marks the hydrogens it adds as implicit; the SMILES hydrogens are not.
    molecules = (Chem.AddHs(Chem.MolFromSmiles("CO")),
                 Chem.MolFromSmiles("[H]C([H])([H])O", params))
    for v1 in molecules:
      options = ({}, {"implicitOnly": True}, {"updateExplicitCount": True}, {"sanitize": False})
      for kwargs in options:
        with self.subTest(smiles=Chem.MolToSmiles(v1), kwargs=kwargs):
          self.assertEqual(Chem.MolToSmiles(v2.RemoveHs(v2.Mol(v1), **kwargs).ToV1()),
                           Chem.MolToSmiles(Chem.RemoveHs(v1, **kwargs)))
      self.assertEqual(Chem.MolToSmiles(v2.RemoveAllHs(v2.Mol(v1)).ToV1()),
                       Chem.MolToSmiles(Chem.RemoveAllHs(v1)))

  def test_remove_hs_returns_new_mol(self):
    mol = v2.Mol(Chem.AddHs(Chem.MolFromSmiles("CO")))
    stripped = v2.RemoveHs(mol)
    self.assertEqual((mol.GetNumAtoms(), stripped.GetNumAtoms()), (6, 2))
    self.assertEqual(v2.RemoveHs(mol, Chem.RemoveHsParameters()).GetNumAtoms(), 2)

  def test_failures_raise_v1_exceptions(self):
    bad_ring = v2.Mol(Chem.MolFromSmiles("c1cccc1", sanitize=False))
    with self.assertRaisesRegex(Chem.KekulizeException, "Can't kekulize mol"):
      v2.SanitizeMol(bad_ring)
    bad_valence = v2.Mol(Chem.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False))
    with self.assertRaisesRegex(Chem.AtomValenceException,
                                "Explicit valence for atom # 0 C, 5, is greater than permitted"):
      v2.SanitizeMol(bad_valence)

  def test_sanitize_catch_errors(self):
    mol = v2.Mol(Chem.MolFromSmiles("c1cccc1", sanitize=False))
    self.assertEqual(v2.SanitizeMol(mol, catchErrors=True), Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    good = v2.Mol(Chem.MolFromSmiles("c1ccccc1", sanitize=False))
    self.assertEqual(v2.SanitizeMol(good), Chem.SanitizeFlags.SANITIZE_NONE)

  def test_sanitize_computes_hydrogens(self):
    mol = v2.Mol(Chem.MolFromSmiles("[CH3]C"))
    mol.GetAtomWithIdx(1).SetNumImplicitHs(1)
    mol.GetAtomWithIdx(1).SetImplicitHsFixed(False)
    v2.SanitizeMol(mol)
    self.assertEqual(mol.GetAtomWithIdx(1).GetNumImplicitHs(), 3)

  def test_ring_info_survives_ring_finding(self):
    mol = v2.Mol(Chem.MolFromSmiles("c1ccccc1C1CC1"))
    rings = mol.GetRingInfo()
    v2.FastFindRings(mol)
    self.assertEqual(rings.NumRings(), 2)


class TestThreads(unittest.TestCase):

  def run_threads(self, *workers):
    """Runs each worker on its own thread and fails if any takes over a minute."""
    with ThreadPoolExecutor(len(workers)) as pool:
      futures = [pool.submit(worker) for worker in workers]
      return [future.result(timeout=60) for future in futures]

  def test_concurrent_reads(self):
    mol = v2.Mol(Chem.MolFromSmiles("c1ccc2ccccc2c1"))

    def copy_and_convert():
      return {Chem.MolToSmiles(v2.Mol(mol).ToV1()) for _ in range(100)}

    results = self.run_threads(*[copy_and_convert] * 8)
    self.assertEqual(set().union(*results), {"c1ccc2ccccc2c1"})

  def test_reads_during_writes(self):
    mol = v2.Mol(Chem.MolFromSmiles("c1ccc2ccccc2c1"))

    def write():
      for _ in range(200):
        v2.Kekulize(mol, clearAromaticFlags=True)
        v2.SetAromaticity(mol)

    def read():
      seen = set()
      for _ in range(200):
        seen.add(Chem.MolToSmiles(v2.Mol(mol).ToV1()))
        mol.GetAtomWithIdx(0).GetIsAromatic()
      return seen

    results = self.run_threads(write, read, read, read, read)
    self.assertLessEqual(set().union(*results[1:]), {"c1ccc2ccccc2c1", "C1=CC=C2C=CC=CC2=C1"})

  def test_logging_writer_does_not_deadlock(self):
    # A failed Kekulization logs while SanitizeMol holds the exclusive lock.
    # Logging to Python takes the GIL, so a reader that waited on the lock
    # while holding the GIL would deadlock against it.
    logger = logging.getLogger("rdkit")
    handler = logging.NullHandler()
    logger.addHandler(handler)
    propagate, logger.propagate = logger.propagate, False
    rdBase.LogToPythonLogger()
    try:
      mol = v2.Mol(Chem.MolFromSmiles("c1cccc1", sanitize=False))

      def write():
        for _ in range(100):
          v2.SanitizeMol(mol, catchErrors=True)

      def read():
        for _ in range(2000):
          mol.GetAtomWithIdx(0).GetAtomicNum()

      self.run_threads(write, read, read, read)
    finally:
      rdBase.LogToCppStreams()
      logger.propagate = propagate
      logger.removeHandler(handler)


if __name__ == "__main__":
  unittest.main()
