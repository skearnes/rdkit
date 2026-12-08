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
import unittest

from rdkit import Chem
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
        atom.GetHybridization().name,
        atom.GetChiralTag().name,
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
        bond.GetBondType().name,
        bond.GetBondDir().name,
        bond.GetStereo().name,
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


if __name__ == "__main__":
  unittest.main()
