"""Checks that v2's partial charges match v1's in Python."""

import unittest
from concurrent.futures import ThreadPoolExecutor

from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdPartialCharges as rdPartialChargesV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdPartialCharges as rdPartialChargesV2

SMILES = ("", "CCO", "CC(=O)Oc1ccccc1C(=O)O", "C[N+](C)(C)CC(=O)[O-]", "NC(=[NH2+])c1ccccc1",
          "C[Pt]C")


def charges(mol):
  # as text, since the charges of atoms without parameters are NaN
  return [(atom.GetProp("_GasteigerCharge"), atom.GetProp("_GasteigerHCharge"))
          for atom in mol.GetAtoms()]


class TestPartialCharges(unittest.TestCase):

  def test_matches_v1(self):
    for smi in SMILES:
      for args, kwargs in (((), {}), ((3, ), {}), ((3, False), {}), ((), dict(nIter=5)),
                           ((), dict(nIter=5, throwOnParamFailure=False))):
        with self.subTest(smiles=smi, args=args, kwargs=kwargs):
          v1 = ChemV1.MolFromSmiles(smi)
          mol = ChemV2.Mol(v1)
          rdPartialChargesV1.ComputeGasteigerCharges(v1, *args, **kwargs)
          self.assertIsNone(rdPartialChargesV2.ComputeGasteigerCharges(mol, *args, **kwargs))
          self.assertEqual(charges(mol), charges(v1))

  def test_charges_are_computed_properties(self):
    mol = ChemV2.MolFromSmiles("CCO")
    rdPartialChargesV2.ComputeGasteigerCharges(mol)
    atom = mol.GetAtomWithIdx(0)
    self.assertNotIn("_GasteigerCharge", atom.GetPropsAsDict(True, False))
    self.assertIn("_GasteigerCharge", atom.GetPropsAsDict(True, True))

  def test_atoms_without_parameters_raise(self):
    mol = ChemV2.MolFromSmiles("C[Pt]C")
    with self.assertRaisesRegex(ValueError, "Pt"):
      rdPartialChargesV2.ComputeGasteigerCharges(mol, throwOnParamFailure=True)
    self.assertFalse(mol.GetAtomWithIdx(0).HasProp("_GasteigerCharge"))

  def test_rejects_v1_molecules(self):
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdPartialChargesV2.ComputeGasteigerCharges(ChemV1.MolFromSmiles("CCO"))

  def test_threads(self):
    mol = ChemV2.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    rdPartialChargesV2.ComputeGasteigerCharges(mol)
    expected = charges(mol)

    def compute(_):
      rdPartialChargesV2.ComputeGasteigerCharges(mol)
      return charges(mol)

    with ThreadPoolExecutor(4) as pool:
      for result in pool.map(compute, range(16)):
        self.assertEqual(result, expected)


if __name__ == "__main__":
  unittest.main()
