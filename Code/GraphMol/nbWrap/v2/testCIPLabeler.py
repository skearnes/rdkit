"""Checks that v2's CIP labeler matches v1's in Python."""

import unittest
from concurrent.futures import ThreadPoolExecutor

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdFingerprintGenerator
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdCIPLabeler as rdCIPLabelerV2
from rdkit.V2.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV2

SMILES = [
  "C[C@H](N)C(=O)O",
  "F/C=C/Cl",
  "C[C@H](Cl)CC[C@H](Cl)C",
  "C\\C=C/[C@@H](\\C=C\\C)[C@H](C)[C@H](\\C=C/C)\\C=C\\C",
  "OC(=O)[C@H]1CC[C@@H](CC1)O[C@@H](F)Cl",
  "C[P@](C1CCCC1)C1=CC=CC=C1",
  "C1CC[C@H]2C/C(=C3\\C[C@H]4CCCC[C@H]4C3)C[C@H]2C1",
  "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
  "CCO",
]


def labels(mol):
  """Returns the CIP labels on a v1 molecule's atoms and bonds, and _CIPComputed."""
  atoms = [atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else "" for atom in mol.GetAtoms()]
  bonds = [bond.GetProp("_CIPCode") if bond.HasProp("_CIPCode") else "" for bond in mol.GetBonds()]
  return atoms, bonds, mol.HasProp("_CIPComputed")


class TestCIPLabeler(unittest.TestCase):

  def test_matches_v1(self):
    labeled = 0
    for smi in SMILES:
      with self.subTest(smiles=smi):
        mol = Chem.MolFromSmiles(smi)
        v2_mol = ChemV2.Mol(mol)
        self.assertIsNone(rdCIPLabelerV2.AssignCIPLabels(v2_mol))
        rdCIPLabeler.AssignCIPLabels(mol)
        atoms, bonds, computed = labels(v2_mol.ToV1())
        self.assertEqual((atoms, bonds, computed), labels(mol))
        self.assertTrue(computed)
        labeled += sum(1 for code in atoms + bonds if code)
    # The comparison covers labels, including pseudoasymmetric centers and
    # double bonds, not only their absence.
    self.assertGreaterEqual(labeled, 20)

  def test_selection(self):
    smi = "C[C@H](F)[C@@H](Cl)/C=C/C"
    for atoms, bonds in (([3], None), (None, [5]), ([1, 3], [5]), ([], [])):
      with self.subTest(atomsToLabel=atoms, bondsToLabel=bonds):
        mol = Chem.MolFromSmiles(smi)
        v2_mol = ChemV2.Mol(mol)
        rdCIPLabelerV2.AssignCIPLabels(v2_mol, atomsToLabel=atoms, bondsToLabel=bonds)
        rdCIPLabeler.AssignCIPLabels(mol, atomsToLabel=atoms, bondsToLabel=bonds)
        v2_labels = labels(v2_mol.ToV1())
        self.assertEqual(v2_labels, labels(mol))
        self.assertFalse(v2_labels[2])
    v2_mol = ChemV2.Mol(Chem.MolFromSmiles(smi))
    rdCIPLabelerV2.AssignCIPLabels(v2_mol, atomsToLabel=(i for i in [3]), bondsToLabel=None)
    self.assertEqual(labels(v2_mol.ToV1())[0][3], "S")

  def test_errors(self):
    self.assertIs(rdCIPLabelerV2.MaxIterationsExceeded, rdCIPLabeler.MaxIterationsExceeded)
    v2_mol = ChemV2.Mol(Chem.MolFromSmiles("C[C@H](F)Cl"))
    with self.assertRaisesRegex(rdCIPLabeler.MaxIterationsExceeded, "Max Iterations Exceeded"):
      rdCIPLabelerV2.AssignCIPLabels(v2_mol, maxRecursiveIterations=1)
    self.assertFalse(v2_mol.ToV1().HasProp("_CIPComputed"))
    with self.assertRaisesRegex(IndexError, "atomsToLabel holds 4, but the molecule has 4 atoms"):
      rdCIPLabelerV2.AssignCIPLabels(v2_mol, atomsToLabel=[4])
    with self.assertRaisesRegex(IndexError, "bondsToLabel holds 9, but the molecule has 3 bonds"):
      rdCIPLabelerV2.AssignCIPLabels(v2_mol, bondsToLabel=[9])
    with self.assertRaisesRegex(TypeError, "atomsToLabel must hold non-negative integers"):
      rdCIPLabelerV2.AssignCIPLabels(v2_mol, atomsToLabel=[-1])
    with self.assertRaisesRegex(TypeError, "bondsToLabel must hold non-negative integers"):
      rdCIPLabelerV2.AssignCIPLabels(v2_mol, bondsToLabel=["0"])
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdCIPLabelerV2.AssignCIPLabels(Chem.MolFromSmiles("C[C@H](F)Cl"))
    rdCIPLabelerV2.AssignCIPLabels(v2_mol)
    self.assertEqual(labels(v2_mol.ToV1())[0][1], "R")

  def test_fingerprints(self):
    """v2's chirality options need the labels of a molecule with stereo, and then match v1."""
    legacy = Chem.GetUseLegacyStereoPerception()
    Chem.SetUseLegacyStereoPerception(False)
    try:
      for smi in SMILES:
        with self.subTest(smiles=smi):
          mol = Chem.MolFromSmiles(smi)
          v2_mol = ChemV2.Mol(mol)
          generator = rdFingerprintGeneratorV2.GetMorganGenerator(includeChirality=True)
          v1_generator = rdFingerprintGenerator.GetMorganGenerator(includeChirality=True)
          expected = v1_generator.GetSparseCountFingerprint(Chem.Mol(mol)).GetNonzeroElements()
          has_stereo = (any(atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
                            for atom in mol.GetAtoms())
                        or any(bond.GetStereo() != Chem.BondStereo.STEREONONE
                               for bond in mol.GetBonds()))
          if has_stereo:
            with self.assertRaisesRegex(ValueError, "CIPLabeler's labels"):
              generator.GetSparseCountFingerprint(v2_mol)
          else:
            self.assertEqual(generator.GetSparseCountFingerprint(v2_mol).GetNonzeroElements(),
                             expected)
          rdCIPLabelerV2.AssignCIPLabels(v2_mol)
          self.assertEqual(generator.GetSparseCountFingerprint(v2_mol).GetNonzeroElements(),
                           expected)
    finally:
      Chem.SetUseLegacyStereoPerception(legacy)

  def test_threads(self):
    """Threads label their own molecules and one shared molecule at once."""
    expected = {}
    for smi in SMILES:
      mol = Chem.MolFromSmiles(smi)
      rdCIPLabeler.AssignCIPLabels(mol)
      expected[smi] = labels(mol)
    shared = ChemV2.Mol(Chem.MolFromSmiles(SMILES[3]))

    def label(i):
      smi = SMILES[i % len(SMILES)]
      v2_mol = ChemV2.Mol(Chem.MolFromSmiles(smi))
      rdCIPLabelerV2.AssignCIPLabels(v2_mol)
      rdCIPLabelerV2.AssignCIPLabels(shared)
      return smi, labels(v2_mol.ToV1())

    with ThreadPoolExecutor(max_workers=8) as executor:
      for smi, result in executor.map(label, range(200)):
        self.assertEqual(result, expected[smi])
    self.assertEqual(labels(shared.ToV1()), expected[SMILES[3]])


if __name__ == "__main__":
  unittest.main()
