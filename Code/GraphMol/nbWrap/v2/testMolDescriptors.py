"""Checks that v2's molecular descriptors match v1's in Python."""

import re
import unittest
from concurrent.futures import ThreadPoolExecutor

from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdMolDescriptors as rdMolDescriptorsV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdMolDescriptors as rdMolDescriptorsV2

SMILES = [
  "",
  "CCO",
  "CC(=O)Oc1ccccc1C(=O)O",
  "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
  "C[C@H](N)C(=O)NC(F)C",
  "CC(F)C(Cl)Br",
  "C1CCC2(CC1)CCCC2",
  "C1CC2CCC1CC2",
  "O=C1NCCC12CCNCC2",
  "Cc1cccc(C)c1-c1c(C)cccc1",
  "[2H]C([3H])O[13CH3]",
  "CP(=O)(O)OCCS(=O)(=O)c1ccsc1",
  "[Na+].[Cl-]",
  "*c1ccncc1",
]

# Each function that takes the molecule and keyword arguments alone, with the
# arguments to call it with.
FLAGS = (False, True)
CALLS = {
  "_CalcMolWt": [dict(onlyHeavy=flag) for flag in FLAGS],
  "CalcExactMolWt": [dict(onlyHeavy=flag) for flag in FLAGS],
  "CalcMolFormula": [
    dict(separateIsotopes=isotopes, abbreviateHIsotopes=abbreviate) for isotopes in FLAGS
    for abbreviate in FLAGS
  ],
  "CalcNumRotatableBonds": [dict(strict=flag) for flag in FLAGS] +
  [dict(strict=option) for option in rdMolDescriptorsV1.NumRotatableBondsOptions],
  "CalcLabuteASA": [dict(includeHs=flag, force=True) for flag in FLAGS],
  "_CalcLabuteASAContribs": [dict(includeHs=flag, force=True) for flag in FLAGS],
  "CalcTPSA": [dict(includeSandP=flag, force=True) for flag in FLAGS],
  "_CalcTPSAContribs": [dict(includeSandP=flag, force=True) for flag in FLAGS],
  "CalcCrippenDescriptors": [dict(includeHs=flag, force=True) for flag in FLAGS],
  "_CalcCrippenContribs": [dict(force=True)],
  "CalcNumSpiroAtoms": [dict(atoms=None)],
  "CalcNumBridgeheadAtoms": [dict(atoms=None)],
} | {
  name: []
  for name in ("CalcNumAtoms", "CalcNumHeavyAtoms", "CalcNumHeteroatoms", "CalcNumLipinskiHBD",
               "CalcNumLipinskiHBA", "CalcNumHBD", "CalcNumHBA", "CalcNumAmideBonds",
               "CalcFractionCSP3", "CalcNumAtomStereoCenters",
               "CalcNumUnspecifiedAtomStereoCenters", "CalcNumRings", "CalcNumAromaticRings",
               "CalcNumSaturatedRings", "CalcNumHeterocycles", "CalcNumAromaticHeterocycles",
               "CalcNumAromaticCarbocycles", "CalcNumSaturatedHeterocycles",
               "CalcNumSaturatedCarbocycles", "CalcNumAliphaticRings",
               "CalcNumAliphaticHeterocycles", "CalcNumAliphaticCarbocycles")
}


class TestMolDescriptors(unittest.TestCase):

  def setUp(self):
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)
    self.mols = []
    for smi in SMILES:
      v1 = ChemV1.MolFromSmiles(smi)
      self.mols.append((smi, v1, ChemV2.Mol(v1)))

  def test_calls_cover_the_module(self):
    functions = {
      name
      for name, value in vars(rdMolDescriptorsV2).items()
      if callable(value) and not isinstance(value, type)
    }
    self.assertEqual(functions, set(CALLS))

  def test_matches_v1(self):
    for smi, v1, mol in self.mols:
      for name, calls in CALLS.items():
        for kwargs in [{}] + calls:
          with self.subTest(smiles=smi, name=name, kwargs=kwargs):
            # v1 returns what it has stored on the molecule unless it is a new one
            expected = getattr(rdMolDescriptorsV1, name)(ChemV1.Mol(v1), **kwargs)
            self.assertEqual(getattr(rdMolDescriptorsV2, name)(mol, **kwargs), expected)

  def test_positional_arguments_match_v1(self):
    for name, args in (("_CalcMolWt", (True, )), ("CalcExactMolWt", (True, )),
                       ("CalcMolFormula", (True, False)), ("CalcNumRotatableBonds", (False, )),
                       ("CalcLabuteASA", (False, True)), ("_CalcLabuteASAContribs", (False, True)),
                       ("CalcTPSA", (True, True)), ("_CalcTPSAContribs", (True, True)),
                       ("CalcCrippenDescriptors", (False, True)), ("_CalcCrippenContribs",
                                                                   (True, None, None))):
      for smi, v1, mol in self.mols:
        with self.subTest(smiles=smi, name=name):
          self.assertEqual(
            getattr(rdMolDescriptorsV2, name)(mol, *args),
            getattr(rdMolDescriptorsV1, name)(ChemV1.Mol(v1), *args))

  def test_versions_match_v1(self):
    for name in CALLS:
      attribute = f"_{name}_version"
      if hasattr(rdMolDescriptorsV1, attribute):
        with self.subTest(name=attribute):
          self.assertEqual(getattr(rdMolDescriptorsV2, attribute),
                           getattr(rdMolDescriptorsV1, attribute))

  def test_atom_lists_match_v1(self):
    for name, smi in (("CalcNumSpiroAtoms", "C1CCC2(CC1)CCCC2"), ("CalcNumBridgeheadAtoms",
                                                                  "C1CC2CCC1CC2")):
      with self.subTest(name=name):
        v1 = ChemV1.MolFromSmiles(smi)
        expected, atoms = [99], [99]
        count = getattr(rdMolDescriptorsV1, name)(v1, expected)
        self.assertEqual(getattr(rdMolDescriptorsV2, name)(ChemV2.Mol(v1), atoms), count)
        self.assertEqual(atoms, expected)
        self.assertEqual(len(atoms), count + 1)
        self.assertGreater(count, 0)

  def test_crippen_types_match_v1(self):
    for smi, v1, mol in self.mols:
      with self.subTest(smiles=smi):
        size = v1.GetNumAtoms()
        expected_types, expected_labels = [0] * size, [""] * size
        types, labels = [0] * size, [""] * size
        contribs = rdMolDescriptorsV1._CalcCrippenContribs(ChemV1.Mol(v1), True, expected_types,
                                                           expected_labels)
        self.assertEqual(
          rdMolDescriptorsV2._CalcCrippenContribs(mol, atomTypes=types, atomTypeLabels=labels),
          contribs)
        self.assertEqual(types, expected_types)
        self.assertEqual(labels, expected_labels)
    mol = ChemV2.MolFromSmiles("CCO")
    for name in ("atomTypes", "atomTypeLabels"):
      with self.subTest(name=name):
        empty = []
        rdMolDescriptorsV2._CalcCrippenContribs(mol, **{name: empty})
        self.assertEqual(empty, [])
        message = f"if {name} vector is provided, it must be as long as the number of atoms"
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          rdMolDescriptorsV2._CalcCrippenContribs(mol, **{name: [0, 0]})

  def test_molecules_stay_unchanged(self):
    for smi, _, mol in self.mols:
      with self.subTest(smiles=smi):
        before = mol.ToBinary(int(ChemV1.PropertyPickleOptions.AllProps))
        for name in CALLS:
          getattr(rdMolDescriptorsV2, name)(mol)
        self.assertEqual(mol.ToBinary(int(ChemV1.PropertyPickleOptions.AllProps)), before)

  def test_values_follow_edits(self):
    mol = ChemV2.MolFromSmiles("CCO")
    before = rdMolDescriptorsV2.CalcTPSA(mol), rdMolDescriptorsV2.CalcLabuteASA(mol)
    mol.GetAtomWithIdx(2).SetAtomicNum(6)
    after = rdMolDescriptorsV2.CalcTPSA(mol), rdMolDescriptorsV2.CalcLabuteASA(mol)
    self.assertEqual(after[0], 0.0)
    self.assertNotEqual(after, before)

  def test_shares_v1_types(self):
    self.assertIs(rdMolDescriptorsV2.NumRotatableBondsOptions,
                  rdMolDescriptorsV1.NumRotatableBondsOptions)

  def test_rejects_v1_molecules(self):
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdMolDescriptorsV2.CalcNumAtoms(ChemV1.MolFromSmiles("CCO"))

  def test_threads(self):
    mol = ChemV2.MolFromSmiles("CC(C)C[C@H](NC(=O)c1ccc2[nH]ccc2c1)C(=O)N1CCC2(CC1)OCCO2")

    def compute(_):
      return [getattr(rdMolDescriptorsV2, name)(mol) for name in CALLS]

    expected = compute(0)
    with ThreadPoolExecutor(4) as pool:
      for result in pool.map(compute, range(16)):
        self.assertEqual(result, expected)


if __name__ == "__main__":
  unittest.main()
