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


if __name__ == "__main__":
  unittest.main()
