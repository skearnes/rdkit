"""Checks that v2's molecular descriptors match v1's in Python."""

import re
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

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

# The arguments that functions need after the molecule.
ARGUMENTS = {
  "CalcChiNv": (1, ),
  "CalcChiNn": (1, ),
  "CalcFpDensityMorgan": (2, ),
  "CustomProp_VSA_": ("weight", [0.5, 1.5]),
}

# Each function that leaves the molecule as it is, with the optional arguments
# to call it with.
FLAGS = (False, True)
BINS = [0.5, 1.5, 5.0]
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
  "CalcHallKierAlpha": [dict(atomContribs=None)],
  "CalcBalabanJ": [dict(dMat=None)],
  "CalcBertzCT": [dict(cutoff=2), dict(dMat=None)],
  "CalcIpc": [dict(avg=True, dMat=None)],
  "CalcAvgIpc": [dict(dMat=None)],
  "MQNs_": [dict(force=True)],
} | {
  name: [dict(bins=BINS), dict(bins=[])]
  for name in ("CalcEState_VSA", "CalcVSA_EState")
} | {
  name: [dict(bins=BINS, force=True), dict(bins=[], force=True)]
  for name in ("SlogP_VSA_", "SMR_VSA_", "PEOE_VSA_")
} | {
  name: [dict(force=True)]
  for name in ("CustomProp_VSA_", "CalcChi0v", "CalcChi1v", "CalcChi2v", "CalcChi3v", "CalcChi4v",
               "CalcChiNv", "CalcChi0n", "CalcChi1n", "CalcChi2n", "CalcChi3n", "CalcChi4n",
               "CalcChiNn")
} | {
  name: []
  for name in
  ("CalcNumAtoms", "CalcNumHeavyAtoms", "CalcNumHeteroatoms", "CalcNumLipinskiHBD",
   "CalcNumLipinskiHBA", "CalcNumHBD", "CalcNumHBA", "CalcNumAmideBonds", "CalcFractionCSP3",
   "CalcNumAtomStereoCenters", "CalcNumUnspecifiedAtomStereoCenters", "CalcNumRings",
   "CalcNumAromaticRings", "CalcNumSaturatedRings", "CalcNumHeterocycles",
   "CalcNumAromaticHeterocycles", "CalcNumAromaticCarbocycles", "CalcNumSaturatedHeterocycles",
   "CalcNumSaturatedCarbocycles", "CalcNumAliphaticRings", "CalcNumAliphaticHeterocycles",
   "CalcNumAliphaticCarbocycles", "CalcHeavyAtomMolWt", "CalcChi0", "CalcChi1", "CalcKappa1",
   "CalcKappa2", "CalcKappa3", "CalcPhi", "CalcFpDensityMorgan", "CalcEStateIndices", "CalcEStates",
   "CalcMaxEStateIndex", "CalcMinEStateIndex", "CalcMaxAbsEStateIndex", "CalcMinAbsEStateIndex",
   "CalcNumValenceElectrons", "CalcNumRadicalElectrons", "CalcPartialCharges",
   "CalcMaxPartialCharge", "CalcMinPartialCharge", "CalcMaxAbsPartialCharge",
   "CalcMinAbsPartialCharge")
}


def comparable(value):
  """Returns a result in a form where equal results are equal, NaNs included."""
  if isinstance(value, rdMolDescriptorsV1.EStates):
    value = (value.maxEState, value.minEState, value.maxAbsEState, value.minAbsEState)
  elif isinstance(value, rdMolDescriptorsV1.PartialCharges):
    value = (value.maxPartialCharge, value.minPartialCharge, value.maxAbsPartialCharge,
             value.minAbsPartialCharge)
  return repr(value)


class TestMolDescriptors(unittest.TestCase):

  def setUp(self):
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)
    self.mols = []
    for smi in SMILES:
      v1 = ChemV1.MolFromSmiles(smi)
      self.mols.append((smi, v1, ChemV2.Mol(v1)))

  def check_same(self, name, actual, expected):
    """Checks that results are equal, or close for a sum over the bonds.

    The two types visit the bonds in different orders.
    """
    if name in ("CalcChi1v", "CalcChi1n"):
      self.assertAlmostEqual(actual, expected, places=12)
    else:
      self.assertEqual(comparable(actual), comparable(expected))

  def test_calls_cover_the_module(self):
    functions = {
      name
      for name, value in vars(rdMolDescriptorsV2).items()
      if callable(value) and not isinstance(value, type)
    }
    self.assertEqual(functions, set(CALLS) | {"CalcOxidationNumbers"})

  def test_matches_v1(self):
    for smi, v1, mol in self.mols:
      for name, calls in CALLS.items():
        for kwargs in [{}] + calls:
          with self.subTest(smiles=smi, name=name, kwargs=kwargs):
            # v1 returns what it has stored on the molecule unless it is a new one
            args = ARGUMENTS.get(name, ())
            expected = getattr(rdMolDescriptorsV1, name)(ChemV1.Mol(v1), *args, **kwargs)
            actual = getattr(rdMolDescriptorsV2, name)(mol, *args, **kwargs)
            self.check_same(name, actual, expected)

  def test_positional_arguments_match_v1(self):
    for name, args in (("_CalcMolWt", (True, )), ("CalcExactMolWt", (True, )),
                       ("CalcMolFormula", (True, False)), ("CalcNumRotatableBonds", (False, )),
                       ("CalcLabuteASA", (False, True)), ("_CalcLabuteASAContribs", (False, True)),
                       ("CalcTPSA", (True, True)), ("_CalcTPSAContribs", (True, True)),
                       ("CalcCrippenDescriptors", (False, True)), ("_CalcCrippenContribs",
                                                                   (True, None, None)),
                       ("SlogP_VSA_", (BINS, True)), ("SMR_VSA_", (BINS, True)),
                       ("PEOE_VSA_", (BINS, True)), ("CustomProp_VSA_", ("weight", BINS, True)),
                       ("MQNs_", (True, )), ("CalcChi0v", (True, )), ("CalcChiNv", (2, True)),
                       ("CalcChiNn", (2, True)), ("CalcBertzCT", (2, None)),
                       ("CalcIpc", (True, None)), ("CalcEState_VSA", (BINS, )), ("CalcVSA_EState",
                                                                                 (BINS, ))):
      for smi, v1, mol in self.mols:
        with self.subTest(smiles=smi, name=name):
          self.assertEqual(comparable(getattr(rdMolDescriptorsV2, name)(mol, *args)),
                           comparable(getattr(rdMolDescriptorsV1, name)(ChemV1.Mol(v1), *args)))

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

  def test_hall_kier_contributions_match_v1(self):
    for smi, v1, mol in self.mols:
      with self.subTest(smiles=smi):
        expected, contribs = [0.0] * v1.GetNumAtoms(), [0.0] * v1.GetNumAtoms()
        alpha = rdMolDescriptorsV1.CalcHallKierAlpha(v1, expected)
        self.assertEqual(rdMolDescriptorsV2.CalcHallKierAlpha(mol, contribs), alpha)
        self.assertEqual(contribs, expected)
    with self.assertRaisesRegex(ValueError, "length of atomContribs list != number of atoms"):
      rdMolDescriptorsV2.CalcHallKierAlpha(ChemV2.MolFromSmiles("CCO"), [0.0])

  def test_distance_matrices_match_v1(self):
    for smi, v1, mol in self.mols:
      size = v1.GetNumAtoms()
      distances = np.fromfunction(lambda i, j: np.where(i == j, 0.0, 1.0 + (i + j) % 3),
                                  (size, size))
      for name in ("CalcBalabanJ", "CalcBertzCT", "CalcIpc", "CalcAvgIpc"):
        with self.subTest(smiles=smi, name=name):
          self.assertEqual(comparable(getattr(rdMolDescriptorsV2, name)(mol, dMat=distances)),
                           comparable(getattr(rdMolDescriptorsV1, name)(v1, dMat=distances)))
          with self.assertRaisesRegex(ValueError, "must have shape \\(nAtoms, nAtoms\\)"):
            getattr(rdMolDescriptorsV2, name)(mol, dMat=np.zeros((size, size + 1)))

  def test_custom_properties_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    v1.GetAtomWithIdx(1).SetDoubleProp("weight", 0.25)
    v1.GetAtomWithIdx(4).SetDoubleProp("weight", 7.5)
    areas = rdMolDescriptorsV2.CustomProp_VSA_(ChemV2.Mol(v1), "weight", [0.5, 1.5])
    self.assertEqual(areas, rdMolDescriptorsV1.CustomProp_VSA_(v1, "weight", [0.5, 1.5]))
    self.assertEqual(len(areas), 3)
    self.assertGreater(min(areas), 0.0)

  def test_oxidation_numbers_match_v1(self):
    for smi, v1, mol in self.mols:
      with self.subTest(smiles=smi):
        rdMolDescriptorsV1.CalcOxidationNumbers(v1)
        self.assertIsNone(rdMolDescriptorsV2.CalcOxidationNumbers(mol))
        self.assertEqual([atom.GetIntProp("OxidationNumber") for atom in mol.GetAtoms()],
                         [atom.GetIntProp("OxidationNumber") for atom in v1.GetAtoms()])

  def test_molecules_stay_unchanged(self):
    for smi, _, mol in self.mols:
      with self.subTest(smiles=smi):
        before = mol.ToBinary(int(ChemV1.PropertyPickleOptions.AllProps))
        for name in CALLS:
          getattr(rdMolDescriptorsV2, name)(mol, *ARGUMENTS.get(name, ()))
        self.assertEqual(mol.ToBinary(int(ChemV1.PropertyPickleOptions.AllProps)), before)

  def test_values_follow_edits(self):
    mol = ChemV2.MolFromSmiles("CCO")
    before = rdMolDescriptorsV2.CalcTPSA(mol), rdMolDescriptorsV2.CalcLabuteASA(mol)
    mol.GetAtomWithIdx(2).SetAtomicNum(6)
    after = rdMolDescriptorsV2.CalcTPSA(mol), rdMolDescriptorsV2.CalcLabuteASA(mol)
    self.assertEqual(after[0], 0.0)
    self.assertNotEqual(after, before)

  def test_shares_v1_types(self):
    for name in ("NumRotatableBondsOptions", "EStates", "PartialCharges"):
      with self.subTest(name=name):
        self.assertIs(getattr(rdMolDescriptorsV2, name), getattr(rdMolDescriptorsV1, name))

  def test_rejects_v1_molecules(self):
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      rdMolDescriptorsV2.CalcNumAtoms(ChemV1.MolFromSmiles("CCO"))

  def test_threads(self):
    mol = ChemV2.MolFromSmiles("CC(C)C[C@H](NC(=O)c1ccc2[nH]ccc2c1)C(=O)N1CCC2(CC1)OCCO2")

    def compute(_):
      return [
        comparable(getattr(rdMolDescriptorsV2, name)(mol, *ARGUMENTS.get(name, ())))
        for name in CALLS
      ]

    expected = compute(0)
    with ThreadPoolExecutor(4) as pool:
      for result in pool.map(compute, range(16)):
        self.assertEqual(result, expected)


if __name__ == "__main__":
  unittest.main()
