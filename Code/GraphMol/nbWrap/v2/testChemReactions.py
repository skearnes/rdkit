"""Checks that v2's chemical reactions match v1's in Python."""

import copy
import gc
import math
import os
import sys
import unittest
from concurrent.futures import ThreadPoolExecutor

from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdChemReactions as rdChemReactionsV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdChemReactions as rdChemReactionsV2

AMIDE = "[C:1](=[O:2])[OX2;H1].[N;H2,H1:3]>>[C:1](=[O:2])[N:3]"
AGENTS = "[C:1](=[O:2])O.[N:3]>CCO.[Na+]>[C:1](=[O:2])[N:3]"

# Reactions and the reactants to run them on.
REACTIONS = [
  (AMIDE, ["OC(=O)CC(=O)O", "NCCNC"]),
  (AGENTS, ["CC(=O)O", "CN"]),
  ("[C:1][O:2]>>[C:1].[O:2]", ["CCOC"]),
  ("[C@:1]([F:2])([Cl:3])[Br:4]>>[C@@:1]([F:2])([Cl:3])[Br:4]", ["C[C@](F)(Cl)Br"]),
  ("[c:1]Cl>>[c:1]F", ["Cc1ccc(Cl)cc1Cl"]),
  ("[C:1]=[C:2].[C:3]=[C:4][C:5]=[C:6]>>[C:1]1[C:2][C:3][C:4]=[C:5][C:6]1", ["C=CC#N", "C=CC=CC"]),
  ("[O:1]>>[O:1][13CH3]", ["OCCO"]),
]

# What v1's module has that v2's does not.
NOT_BOUND = {
  "AddRecursiveQueriesToReaction", "CartesianProductStrategy",
  "CreateDifferenceFingerprintForReaction", "CreateStructuralFingerprintForReaction",
  "EnumerateLibrary", "EnumerateLibraryBase", "EnumerateLibraryCanSerialize", "EnumerationParams",
  "EnumerationStrategyBase", "EvenSamplePairsStrategy", "FingerprintType",
  "GetChemDrawRxnAdjustParams", "GetDefaultAdjustParams", "MOL_SPTR_VECT",
  "MatchOnlyAtRgroupsAdjustParams", "MrvBlockIsReaction", "MrvFileIsReaction", "PreprocessReaction",
  "RandomSampleAllBBsStrategy", "RandomSampleStrategy", "ReactionFingerprintParams",
  "ReactionFromMrvBlock", "ReactionFromMrvFile", "ReactionFromPNGFile", "ReactionFromPNGString",
  "ReactionMetadataToPNGFile", "ReactionMetadataToPNGString", "ReactionToMrvBlock",
  "ReactionToMrvFile", "ReactionsFromCDXMLBlock", "ReactionsFromCDXMLFile", "SanitizeFlags",
  "SanitizeRxn", "SanitizeRxnAsMols", "VectMolVect", "VectSizeT", "VectorOfStringVectors"
}


def toSmiles(mols):
  """Returns the SMILES of each v1 or v2 Mol."""
  return [(ChemV2 if isinstance(mol, ChemV2.Mol) else ChemV1).MolToSmiles(mol) for mol in mols]


def productSmiles(products):
  """Returns the sanitized products' SMILES, in order."""
  for mols in products:
    for mol in mols:
      (ChemV2 if isinstance(mol, ChemV2.Mol) else ChemV1).SanitizeMol(mol)
  return [toSmiles(mols) for mols in products]


class ReactionTestCase(unittest.TestCase):

  def setUp(self):
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)


class TestRunning(ReactionTestCase):

  def test_run_reactants_matches_v1(self):
    for smarts, smiles in REACTIONS:
      v1 = rdChemReactionsV1.ReactionFromSmarts(smarts)
      rxn = rdChemReactionsV2.ReactionFromSmarts(smarts)
      v1Mols = [ChemV1.MolFromSmiles(smi) for smi in smiles]
      mols = [ChemV2.MolFromSmiles(smi) for smi in smiles]
      for maxProducts in (1000, 1, 0):
        with self.subTest(smarts=smarts, maxProducts=maxProducts):
          products = rxn.RunReactants(mols, maxProducts)
          self.assertIsInstance(products, tuple)
          self.assertTrue(all(isinstance(mols, tuple) for mols in products))
          self.assertEqual(productSmiles(products),
                           productSmiles(v1.RunReactants(v1Mols, maxProducts)))
      self.assertEqual(toSmiles(mols), toSmiles(v1Mols))

  def test_run_reactant_matches_v1(self):
    for smarts, smiles in REACTIONS:
      v1 = rdChemReactionsV1.ReactionFromSmarts(smarts)
      rxn = rdChemReactionsV2.ReactionFromSmarts(smarts)
      for i, smi in enumerate(smiles):
        with self.subTest(smarts=smarts, reactant=i):
          products = rxn.RunReactant(ChemV2.MolFromSmiles(smi), i)
          expected = v1.RunReactant(ChemV1.MolFromSmiles(smi), i)
          self.assertTrue(products)
          self.assertEqual(productSmiles(products), productSmiles(expected))

  def test_run_in_place_matches_v1(self):
    for smarts, smi in (("[C:1]Cl>>[C:1]", "CCCl.O"), ("[C:1][O:2]>>[C:1]=[O:2]", "CO.CO"),
                        ("[C:1]Cl>>[C:1]", "CC")):
      for kwargs in ({}, dict(removeUnmatchedAtoms=False)):
        with self.subTest(smarts=smarts, smiles=smi, kwargs=kwargs):
          v1 = rdChemReactionsV1.ReactionFromSmarts(smarts)
          v1Mol = ChemV1.MolFromSmiles(smi)
          rxn = rdChemReactionsV2.ReactionFromSmarts(smarts)
          mol = ChemV2.MolFromSmiles(smi)
          self.assertEqual(rxn.RunReactantInPlace(mol, **kwargs),
                           v1.RunReactantInPlace(v1Mol, **kwargs))
          self.assertEqual(productSmiles([[mol]]), productSmiles([[v1Mol]]))

  def test_run_in_place_invalidates_handles(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts("[C:1]Cl>>[C:1]")
    mol = ChemV2.MolFromSmiles("CCCl")
    atom = mol.GetAtomWithIdx(0)
    self.assertTrue(rxn.RunReactantInPlace(mol))
    with self.assertRaisesRegex(Exception, "removed"):
      atom.GetAtomicNum()

  def test_run_in_place_replacing_a_bond_invalidates_handles(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts("([C:1][O:2].[N:3][C:4])>>([C:1].[O:2][N:3][C:4])")
    mol = ChemV2.MolFromSmiles("COCCCNC")
    numBonds = mol.GetNumBonds()
    bond = mol.GetBondWithIdx(0)
    self.assertTrue(rxn.RunReactantInPlace(mol))
    self.assertEqual(mol.GetNumBonds(), numBonds)
    with self.assertRaisesRegex(Exception, "removed"):
      bond.GetBondType()

  def test_run_in_place_keeps_handles_of_kept_atoms(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts("[C:1][O:2]>>[C:1]=[O:2]")
    mol = ChemV2.MolFromSmiles("CO")
    atom, bond = mol.GetAtomWithIdx(1), mol.GetBondWithIdx(0)
    self.assertTrue(rxn.RunReactantInPlace(mol))
    self.assertEqual(atom.GetSymbol(), "O")
    self.assertEqual(bond.GetBondType(), ChemV2.BondType.DOUBLE)

  def test_errors_match_v1(self):
    for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
      with self.subTest(module=module.__name__):
        rxn = module.ReactionFromSmarts(AMIDE)
        acid, amine = chem.MolFromSmiles("CC(=O)O"), chem.MolFromSmiles("CN")
        with self.assertRaisesRegex(ValueError, "None reactants"):
          rxn.RunReactants((acid, None))
        with self.assertRaisesRegex(ValueError, "does not match number of reactant templates"):
          rxn.RunReactants((acid, ))
        with self.assertRaisesRegex(module.ChemicalReactionException,
                                    "Only single reactant - single product reactions"):
          rxn.RunReactantInPlace(acid)
        rxn = module.ReactionFromSmarts(AMIDE)
        for matches in (rxn.IsMoleculeReactant, rxn.IsMoleculeProduct, rxn.IsMoleculeAgent):
          with self.assertRaisesRegex(module.ChemicalReactionException,
                                      "initReactantMatchers.. must be called first"):
            matches(acid)
        for getter in (rxn.GetReactantTemplate, rxn.GetProductTemplate, rxn.GetAgentTemplate):
          with self.assertRaisesRegex(ValueError, "requested template index too high"):
            getter(2)
        with self.assertRaisesRegex(module.ChemicalReactionParserException, "reaction"):
          module.ReactionFromSmarts("CC")
        with self.assertRaisesRegex(module.ChemicalReactionParserException, "premature EOF"):
          module.ReactionFromRxnBlock("nothing")
        self.assertIsNone(module.ReactionFromRxnFile("missing.rxn"))

  def test_reactants_of_the_wrong_type(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)
    with self.assertRaisesRegex(TypeError, "not a Mol"):
      rxn.RunReactants((ChemV2.MolFromSmiles("CC(=O)O"), ChemV1.MolFromSmiles("CN")))

  def test_a_bad_reaction_does_not_run(self):
    for module in (rdChemReactionsV1, rdChemReactionsV2):
      with self.subTest(module=module.__name__):
        rxn = module.ChemicalReaction()
        self.assertEqual(rxn.Validate(silent=True), (0, 2))
        rxn.Initialize(silent=True)
        self.assertFalse(rxn.IsInitialized())
        with self.assertRaisesRegex(module.ChemicalReactionException, "must be called before"):
          rxn.RunReactants(())

  def test_matching(self):
    for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
      rxn = module.ReactionFromSmarts(AGENTS)
      rxn.Initialize()
      with self.subTest(module=module.__name__):
        results = {}
        for smi in ("CC(=O)O", "CC(=O)NC", "CCO", "[Na+]"):
          mol = chem.MolFromSmiles(smi)
          results[smi] = (rxn.IsMoleculeReactant(mol), rxn.IsMoleculeProduct(mol),
                          rxn.IsMoleculeAgent(mol))
        self.assertEqual(
          results, {
            "CC(=O)O": (True, False, False),
            "CC(=O)NC": (True, True, False),
            "CCO": (False, False, False),
            "[Na+]": (False, False, True),
          })

  def test_substruct_params(self):
    smarts = "[C@:1]([F:2])([Cl:3])[Br:4]>>[C:1][F:2]"
    for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
      with self.subTest(module=module.__name__):
        rxn = module.ReactionFromSmarts(smarts)
        rxn.Initialize()
        mols = [chem.MolFromSmiles(smi) for smi in ("C[C@](F)(Cl)Br", "C[C@@](F)(Cl)Br")]
        params = rxn.GetSubstructParams()
        self.assertFalse(params.useChirality)
        self.assertEqual([rxn.IsMoleculeReactant(mol) for mol in mols], [True, True])
        params.useChirality = True
        self.assertTrue(rxn.GetSubstructParams().useChirality)
        self.assertEqual(sorted(rxn.IsMoleculeReactant(mol) for mol in mols), [False, True])
        self.assertEqual(sorted(len(rxn.RunReactants((mol, ))) for mol in mols), [0, 1])
        self.assertEqual(sorted(len(rxn.RunReactant(mol, 0)) for mol in mols), [0, 1])
        self.assertEqual(sorted(rxn.RunReactantInPlace(mol) for mol in mols), [False, True])
    self.assertTrue(rdChemReactionsV2.ChemicalReaction(rxn).GetSubstructParams().useChirality)

  def test_substruct_params_with_a_function(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts("[C:1]>>[C:1]O")
    mol = ChemV2.MolFromSmiles("CC")
    rxn.GetSubstructParams().setExtraFinalCheck(lambda mol, match: True)
    for call in (lambda: rxn.RunReactants((mol, )), lambda: rxn.RunReactant(mol, 0),
                 lambda: rxn.RunReactantInPlace(mol), lambda: rxn.IsMoleculeReactant(mol),
                 lambda: rdChemReactionsV2.HasReactionSubstructMatch(rxn, rxn)):
      with self.assertRaisesRegex(ValueError, "setExtraFinalCheck"):
        call()
    self.assertEqual(ChemV2.MolToSmiles(mol), "CC")


class TestTemplates(ReactionTestCase):

  def test_build_a_reaction(self):
    for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
      with self.subTest(module=module.__name__):
        rxn = module.ChemicalReaction()
        self.assertEqual(rxn.AddReactantTemplate(chem.MolFromSmarts("[C:1](=[O:2])O")), 1)
        self.assertEqual(rxn.AddReactantTemplate(chem.MolFromSmarts("[N:3]")), 2)
        self.assertEqual(rxn.AddProductTemplate(chem.MolFromSmarts("[C:1](=[O:2])[N:3]")), 1)
        self.assertEqual(rxn.AddAgentTemplate(chem.MolFromSmiles("CCO")), 1)
        self.assertEqual(
          (rxn.GetNumReactantTemplates(), rxn.GetNumProductTemplates(), rxn.GetNumAgentTemplates()),
          (2, 1, 1))
        self.assertFalse(rxn.IsInitialized())
        self.assertEqual(rxn.Validate(), (0, 0))
        rxn.Initialize()
        self.assertTrue(rxn.IsInitialized())
        products = rxn.RunReactants((chem.MolFromSmiles("CC(=O)O"), chem.MolFromSmiles("CN")))
        self.assertEqual(productSmiles(products), [["CNC(C)=O"]])

  def test_running_initializes(self):
    for run in (lambda rxn, mol: rxn.RunReactants(
      (mol, )), lambda rxn, mol: rxn.RunReactant(mol, 0),
                lambda rxn, mol: rxn.RunReactantInPlace(mol)):
      rxn = rdChemReactionsV2.ChemicalReaction()
      rxn.AddReactantTemplate(ChemV2.MolFromSmarts("[C:1]Cl"))
      rxn.AddProductTemplate(ChemV2.MolFromSmarts("[C:1]"))
      self.assertTrue(run(rxn, ChemV2.MolFromSmiles("CCl")))
      self.assertTrue(rxn.IsInitialized())

  def test_changing_the_reaction_as_its_reactants_are_read(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts("[C:1]Cl>>[C:1]")
    rxn.Initialize()

    class Reactants:

      def __len__(self):
        return 1

      def __getitem__(self, i):
        rxn.AddProductTemplate(ChemV2.MolFromSmarts("[Cl]"))
        return ChemV2.MolFromSmiles("CCl")

    self.assertEqual(productSmiles(rxn.RunReactants(Reactants())), [["C", "Cl"]])

  def test_templates_are_shared(self):
    rxn = rdChemReactionsV2.ChemicalReaction()
    mols = [ChemV2.MolFromSmarts(smarts) for smarts in ("[C:1]Cl", "[C:1]F", "CCO")]
    rxn.AddReactantTemplate(mols[0])
    rxn.AddProductTemplate(mols[1])
    rxn.AddAgentTemplate(mols[2])
    for getter, getAll, mol in zip(
      (rxn.GetReactantTemplate, rxn.GetProductTemplate, rxn.GetAgentTemplate),
      (rxn.GetReactants, rxn.GetProducts, rxn.GetAgents), mols):
      self.assertIs(getter(0), mol)
      self.assertEqual(len(getAll()), 1)
      self.assertIs(getAll()[0], mol)
    mols[1].GetAtomWithIdx(1).SetAtomicNum(53)
    product = rxn.RunReactants((ChemV2.MolFromSmiles("CCl"), ))[0][0]
    self.assertEqual(ChemV2.MolToSmiles(product), "CI")

  def test_templates_outlive_the_reaction(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AGENTS)
    mols = rxn.GetReactants() + rxn.GetProducts() + rxn.GetAgents()
    del rxn
    gc.collect()
    self.assertEqual([ChemV2.MolToSmarts(mol) for mol in mols],
                     ["[C:1](=[O:2])O", "[N:3]", "[C:1](=[O:2])[N:3]", "CCO", "[#11&+]"])

  def test_reaction_lets_go_of_its_templates(self):
    rxn = rdChemReactionsV2.ChemicalReaction()
    mol = ChemV2.MolFromSmarts("[C:1]Cl")
    numReferences = sys.getrefcount(mol)
    rxn.AddReactantTemplate(mol)
    rxn.AddAgentTemplate(mol)
    self.assertEqual(sys.getrefcount(mol), numReferences + 2)
    rxn.RemoveAgentTemplates()
    self.assertEqual(sys.getrefcount(mol), numReferences + 1)
    del rxn
    self.assertEqual(sys.getrefcount(mol), numReferences)

  def test_copy(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AGENTS)
    rxn.SetProp("name", "amide")
    rxn.Initialize()
    duplicate = rdChemReactionsV2.ChemicalReaction(rxn)
    self.assertTrue(duplicate.IsInitialized())
    self.assertEqual(duplicate.GetProp("name"), "amide")
    self.assertEqual(rdChemReactionsV2.ReactionToSmarts(duplicate),
                     rdChemReactionsV2.ReactionToSmarts(rxn))
    self.assertIsNot(duplicate.GetReactantTemplate(0), rxn.GetReactantTemplate(0))
    duplicate.GetReactantTemplate(0).GetAtomWithIdx(0).SetAtomMapNum(7)
    self.assertEqual(rxn.GetReactantTemplate(0).GetAtomWithIdx(0).GetAtomMapNum(), 1)

  def test_convert_a_v1_reaction(self):
    v1 = rdChemReactionsV1.ReactionFromSmarts(AGENTS)
    v1.SetProp("name", "amide")
    v1.Initialize()
    v1.GetSubstructParams().useChirality = True
    rxn = rdChemReactionsV2.ChemicalReaction(v1)
    self.assertEqual(rdChemReactionsV2.ReactionToSmarts(rxn),
                     rdChemReactionsV1.ReactionToSmarts(v1))
    self.assertTrue(rxn.IsInitialized())
    self.assertEqual(rxn.GetProp("name"), "amide")
    self.assertTrue(rxn.GetSubstructParams().useChirality)
    self.assertIsInstance(rxn.GetReactantTemplate(0), ChemV2.Mol)

  def test_reactions_do_not_pickle(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AGENTS)
    with self.assertRaisesRegex(TypeError, "pickle"):
      copy.copy(rxn)

  def test_remove_templates_matches_v1(self):
    smarts = "[C:1](=[O:2])[OH].[N:3].CCCCCCO>CN>[C:1](=[O:2])[N:3].CCO"
    calls = [(name, kwargs)
             for name in ("RemoveUnmappedReactantTemplates", "RemoveUnmappedProductTemplates")
             for kwargs in ({}, dict(thresholdUnmappedAtoms=0.8), dict(moveToAgentTemplates=False),
                            dict(thresholdUnmappedAtoms=0.0))]
    for name, kwargs in calls + [("RemoveAgentTemplates", {})]:
      for hasList in (False, True):
        with self.subTest(name=name, kwargs=kwargs, hasList=hasList):
          results = []
          for module in (rdChemReactionsV1, rdChemReactionsV2):
            rxn = module.ReactionFromSmarts(smarts)
            rxn.Initialize()
            removed = ["already there"] if hasList else None
            getattr(rxn, name)(targetList=removed, **kwargs)
            results.append(([
              toSmiles(mols) for mols in (rxn.GetReactants(), rxn.GetProducts(), rxn.GetAgents())
            ], removed and toSmiles(removed[1:]), rxn.IsInitialized()))
          self.assertEqual(*results)

  def test_removed_templates_are_the_reactions(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AGENTS)
    agents = rxn.GetAgents()
    removed = []
    rxn.RemoveAgentTemplates(removed)
    self.assertEqual(len(removed), 2)
    for mol, agent in zip(removed, agents):
      self.assertIs(mol, agent)

  def test_reacting_atoms(self):
    for module in (rdChemReactionsV1, rdChemReactionsV2):
      with self.subTest(module=module.__name__):
        rxn = module.ReactionFromSmarts("[O:1][C:2].[N:3]>>[N:1][C:2].[N:3]")
        rxn.Initialize()
        self.assertEqual(rxn.GetReactingAtoms(), ((0, ), ()))
        rxn = module.ReactionFromSmarts("[C:1]Cl.[N:3]>>[C:1][N:3]")
        rxn.Initialize()
        self.assertEqual(rxn.GetReactingAtoms(), ((0, 1), (0, )))
        self.assertEqual(rxn.GetReactingAtoms(mappedAtomsOnly=True), ((0, ), (0, )))

  def test_implicit_properties_flag(self):
    rxn = rdChemReactionsV2.ChemicalReaction()
    self.assertFalse(rxn._getImplicitPropertiesFlag())
    rxn._setImplicitPropertiesFlag(True)
    self.assertTrue(rxn._getImplicitPropertiesFlag())

  def test_properties_match_v1(self):
    results = []
    for module in (rdChemReactionsV1, rdChemReactionsV2):
      rxn = module.ReactionFromSmarts(AMIDE)
      rxn.SetProp("text", "3")
      rxn.SetIntProp("integer", -3)
      rxn.SetUnsignedProp("unsigned", 3)
      rxn.SetDoubleProp("double", 1.5)
      rxn.SetBoolProp("bool", True)
      rxn.SetProp("_private", "x")
      rxn.SetProp("computed", "y", computed=True)
      self.assertEqual(
        (rxn.GetProp("text"), rxn.GetIntProp("integer"), rxn.GetUnsignedProp("unsigned"),
         rxn.GetDoubleProp("double"), rxn.GetBoolProp("bool")), ("3", -3, 3, 1.5, True))
      with self.assertRaisesRegex(KeyError, "missing"):
        rxn.GetProp("missing")
      with self.assertRaisesRegex(ValueError, "_private"):
        rxn.GetIntProp("_private")
      result = [sorted(rxn.GetPropNames()), sorted(rxn.GetPropNames(True, True))]
      result += [
        rxn.GetPropsAsDict(),
        rxn.GetPropsAsDict(includePrivate=True, includeComputed=True),
        rxn.GetPropsAsDict(autoConvertStrings=False)
      ]
      rxn.ClearComputedProps()
      result.append((bool(rxn.HasProp("computed")), bool(rxn.HasProp("text"))))
      rxn.ClearProp("text")
      rxn.ClearProp("missing")
      result.append(bool(rxn.HasProp("text")))
      results.append(result)
    self.assertEqual(results[0], results[1])


class TestReadersAndWriters(ReactionTestCase):

  def test_module_has_v1s_names(self):
    names = {
      name
      for name, value in vars(rdChemReactionsV1).items()
      if callable(value) and not name.startswith("_")
    }
    bound = {name for name in vars(rdChemReactionsV2) if not name.startswith("_")}
    self.assertEqual(names - bound, NOT_BOUND & names)
    self.assertEqual(bound - names, set())

  def writeAll(self, module, chem, rxn):
    params = chem.SmilesWriteParams()
    params.doIsomericSmiles = False
    flags = chem.CXSmilesFields.CX_ATOM_LABELS
    return [
      module.ReactionToSmarts(rxn),
      module.ReactionToSmarts(rxn, params),
      module.ReactionToSmiles(rxn),
      module.ReactionToSmiles(rxn, canonical=False),
      module.ReactionToSmiles(rxn, params),
      module.ReactionToCXSmarts(rxn),
      module.ReactionToCXSmarts(rxn, params),
      module.ReactionToCXSmarts(rxn, params, flags=flags),
      module.ReactionToCXSmiles(rxn),
      module.ReactionToCXSmiles(rxn, canonical=False),
      module.ReactionToCXSmiles(rxn, params),
      module.ReactionToCXSmiles(rxn, params, flags=flags),
      module.ReactionToV3KRxnBlock(rxn),
      module.ReactionToV3KRxnBlock(rxn, separateAgents=True),
      module.ReactionToRxnBlock(rxn, forceV3000=True),
      module.ReactionToRxnBlock(rxn, separateAgents=True, forceV3000=True),
    ]

  def test_text_matches_v1(self):
    cxSmiles = ("[CH3:1][CH:2]([CH3:3])[*:4].[OH:5][CH2:6][*:7]>>[CH3:1][CH:2]([CH3:3])[CH2:6]"
                "[OH:5] |$;;;_AP1;;;_AP1;;;;;$|")
    for reader, args in [("ReactionFromSmarts", (smarts, )) for smarts, _ in REACTIONS] + [
      ("ReactionFromSmiles", ("CC(=O)O.NC>CCO>CC(=O)NC", )),
      ("ReactionFromSmiles", (cxSmiles, )),
      ("ReactionFromSmarts", ("CC(=O)O.NC>CCO>CC(=O)NC", {}, True)),
      ("ReactionFromSmarts", ("{amine}>>[N:1]C", {
        "{amine}": "[N;H2:1]"
      })),
      ("ReactionFromSmiles", ("{amine}>>CNC", {
        "{amine}": "CN"
      })),
    ]:
      with self.subTest(reader=reader, args=args):
        v1 = getattr(rdChemReactionsV1, reader)(*args)
        rxn = getattr(rdChemReactionsV2, reader)(*args)
        before = [mol.GetPropNames(True, True) for mol in rxn.GetReactants()]
        # v1 gives the templates coordinates when it writes them
        text = self.writeAll(rdChemReactionsV2, ChemV2, rxn)
        self.assertEqual(text[:12], self.writeAll(rdChemReactionsV1, ChemV1, v1)[:12])
        for block in text[12:]:
          self.assertIn("V3000", block)
        self.assertEqual([mol.GetPropNames(True, True) for mol in rxn.GetReactants()], before)

  def test_rxn_files_match_v1(self):
    directory = os.path.join(os.environ["RDBASE"], "Code", "GraphMol", "ChemReactions", "testData")
    for name in ("AmideBond.rxn", "cyclization1.rxn", "testRXNChirality.rxn", "v3k.AmideBond.rxn"):
      path = os.path.join(directory, name)
      with open(path) as f:
        block = f.read()
      for kwargs in ({}, dict(sanitize=True, removeHs=True), dict(strictParsing=False)):
        with self.subTest(name=name, kwargs=kwargs):
          v1 = rdChemReactionsV1.ReactionFromRxnFile(path, **kwargs)
          expected = self.writeAll(rdChemReactionsV1, ChemV1, v1) + [
            rdChemReactionsV1.ReactionToRxnBlock(v1, separateAgents=flag) for flag in (False, True)
          ]
          for rxn in (rdChemReactionsV2.ReactionFromRxnFile(path, **kwargs),
                      rdChemReactionsV2.ReactionFromRxnBlock(block, **kwargs)):
            written = self.writeAll(rdChemReactionsV2, ChemV2, rxn) + [
              rdChemReactionsV2.ReactionToRxnBlock(rxn, separateAgents=flag)
              for flag in (False, True)
            ]
            self.assertEqual(written, expected)

  def test_templates_without_conformers(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)
    self.assertEqual(
      rdChemReactionsV2.ReactionToRxnBlock(rxn),
      rdChemReactionsV1.ReactionToRxnBlock(rdChemReactionsV1.ReactionFromSmarts(AMIDE)))
    self.assertEqual(rxn.GetReactantTemplate(0).GetNumConformers(), 0)

  def test_random_smiles(self):
    rxn = rdChemReactionsV2.ReactionFromSmiles("CC(=O)OCCN>>CC(=O)O.OCCN")
    params = ChemV2.SmilesWriteParams()
    params.doRandom = True
    params.canonical = False
    expected = rdChemReactionsV2.ReactionToSmiles(rxn)
    for write in (rdChemReactionsV2.ReactionToSmiles, rdChemReactionsV2.ReactionToCXSmiles):
      smiles = {write(rxn, params) for _ in range(50)}
      self.assertGreater(len(smiles), 1)
      for smi in smiles:
        self.assertEqual(
          rdChemReactionsV2.ReactionToSmiles(rdChemReactionsV2.ReactionFromSmiles(smi)), expected)

  def test_molecule_round_trip(self):
    v1 = rdChemReactionsV1.ReactionFromSmarts(AGENTS)
    rxn = rdChemReactionsV2.ReactionFromSmarts(AGENTS)
    mol = rdChemReactionsV2.ReactionToMolecule(rxn)
    self.assertIsInstance(mol, ChemV2.Mol)
    v1Mol = rdChemReactionsV1.ReactionToMolecule(v1)
    self.assertEqual(ChemV2.MolToSmarts(mol), ChemV1.MolToSmarts(v1Mol))
    self.assertEqual(
      rdChemReactionsV2.ReactionToSmarts(rdChemReactionsV2.ReactionFromMolecule(mol)),
      rdChemReactionsV1.ReactionToSmarts(rdChemReactionsV1.ReactionFromMolecule(v1Mol)))


class TestDrawing(ReactionTestCase):

  @staticmethod
  def coordinates(rxn):
    """Returns the coordinates of a reaction's reactants and products."""
    return [
      mol.GetConformer().GetPositions().tolist()
      for mol in (*rxn.GetReactants(), *rxn.GetProducts())
    ]

  def test_matches_v1(self):
    sampling = {"nFlipsPerSample": 3, "nSample": 5, "sampleSeed": 3, "permuteDeg4Nodes": True}
    for smarts in (AMIDE, AGENTS, "CC(C)(C)OC(=O)NCc1ccccc1>>NCc1ccccc1"):
      for kwargs in ({}, {"spacing": 4.0}, {"updateProps": False, "canonOrient": False}, sampling):
        with self.subTest(smarts=smarts, kwargs=kwargs):
          v1 = rdChemReactionsV1.ReactionFromSmarts(smarts)
          rxn = rdChemReactionsV2.ReactionFromSmarts(smarts)
          rdChemReactionsV1.Compute2DCoordsForReaction(v1, **kwargs)
          self.assertIsNone(rdChemReactionsV2.Compute2DCoordsForReaction(rxn, **kwargs))
          self.assertEqual(self.coordinates(rxn), self.coordinates(v1))
          self.assertEqual([mol.GetNumConformers() for mol in rxn.GetAgents()],
                           [0] * rxn.GetNumAgentTemplates())

  def test_bond_length(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)
    for bond_length, expected in ((3.0, 3.0), (-1.0, 1.5)):
      rdChemReactionsV2.Compute2DCoordsForReaction(rxn, bondLength=bond_length)
      for positions in self.coordinates(rxn):
        if len(positions) > 1:
          self.assertAlmostEqual(math.dist(positions[0], positions[1]), expected)

  def test_replaced_conformers(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)
    rdChemReactionsV2.Compute2DCoordsForReaction(rxn)
    conformers = [mol.GetConformer() for mol in (*rxn.GetReactants(), *rxn.GetProducts())]
    rdChemReactionsV2.Compute2DCoordsForReaction(rxn)
    for conformer in conformers:
      with self.assertRaisesRegex(RuntimeError, "conformer"):
        conformer.GetPositions()


class TestFunctions(ReactionTestCase):

  def test_reaction_substructures_match_v1(self):
    smiles = [
      "CC(=O)O.NC>CCO>CC(=O)NC", "CC(=O)O.NCC>CCO>CC(=O)NCC", "CC(=O)O>>CC(=O)NC",
      "CC(=O)O.NC>CCN>CC(=O)NC", "CO.NC>>CNC"
    ]
    v1 = [rdChemReactionsV1.ReactionFromSmiles(smi) for smi in smiles]
    v2 = [rdChemReactionsV2.ReactionFromSmiles(smi) for smi in smiles]
    functions = [("HasReactionSubstructMatch", {}),
                 ("HasReactionSubstructMatch", dict(includeAgents=True)),
                 ("HasReactantTemplateSubstructMatch", {}),
                 ("HasProductTemplateSubstructMatch", {}), ("HasAgentTemplateSubstructMatch", {})]
    for name, kwargs in functions:
      results = []
      for module, rxns in ((rdChemReactionsV1, v1), (rdChemReactionsV2, v2)):
        function = getattr(module, name)
        results.append([function(rxn, query, **kwargs) for rxn in rxns for query in rxns])
      with self.subTest(name=name, kwargs=kwargs):
        self.assertEqual(*results)
        self.assertEqual(set(results[0]), {False, True})

  def test_atom_mapping(self):
    for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
      with self.subTest(module=module.__name__):
        rxn = module.ReactionFromSmarts(AMIDE)
        self.assertTrue(module.HasReactionAtomMapping(rxn))
        module.RemoveMappingNumbersFromReactions(rxn)
        self.assertFalse(module.HasReactionAtomMapping(rxn))
        mol = chem.MolFromSmarts("[C:1]CC")
        self.assertFalse(module.IsReactionTemplateMoleculeAgent(mol, 0.2))
        self.assertTrue(module.IsReactionTemplateMoleculeAgent(mol, 0.5))

  def test_update_products_stereochemistry(self):
    results = []
    for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
      rxn = module.ChemicalReaction()
      rxn.AddReactantTemplate(chem.MolFromSmarts("[C@:1]([F:2])([Cl:3])[Br:4]"))
      rxn.AddProductTemplate(chem.MolFromSmarts("[C@@:1]([F:2])([Cl:3])[Br:4]"))
      atom = rxn.GetProductTemplate(0).GetAtomWithIdx(0)
      self.assertFalse(atom.HasProp("molInversionFlag"))
      module.UpdateProductsStereochemistry(rxn)
      results.append(rxn.GetProductTemplate(0).GetAtomWithIdx(0).GetIntProp("molInversionFlag"))
    self.assertEqual(results, [1, 1])

  def test_reduce_product_to_side_chains(self):
    for kwargs in ({}, dict(addDummyAtoms=False)):
      results = []
      for module, chem in ((rdChemReactionsV1, ChemV1), (rdChemReactionsV2, ChemV2)):
        rxn = module.ReactionFromSmarts(AMIDE)
        product = rxn.RunReactants(
          (chem.MolFromSmiles("CCC(=O)O"), chem.MolFromSmiles("NCCC")))[0][0]
        results.append(chem.MolToSmiles(module.ReduceProductToSideChains(product, **kwargs)))
      with self.subTest(kwargs=kwargs):
        self.assertEqual(*results)


class TestThreads(ReactionTestCase):

  def test_threads_share_a_reaction(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)
    mols = (ChemV2.MolFromSmiles("OC(=O)CC(=O)O"), ChemV2.MolFromSmiles("NCCNC"))
    expected = productSmiles(rxn.RunReactants(mols))
    smarts = rdChemReactionsV2.ReactionToSmarts(rxn)

    def work(i):
      for _ in range(20):
        if i % 4 == 0:
          rxn.Initialize(silent=True)
        elif i % 4 == 1:
          self.assertEqual(rdChemReactionsV2.ReactionToSmarts(rxn), smarts)
        elif i % 4 == 2:
          rxn.SetIntProp("count", i)
          rdChemReactionsV2.ChemicalReaction(rxn).Initialize()
        self.assertEqual(productSmiles(rxn.RunReactants(mols)), expected)
      return True

    with ThreadPoolExecutor(8) as pool:
      self.assertTrue(all(pool.map(work, range(16))))

  def test_threads_change_a_reaction(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)
    mols = (ChemV2.MolFromSmiles("CC(=O)O"), ChemV2.MolFromSmiles("CN"))
    numThreads, numAgents = 8, 50

    def work(_):
      for _ in range(numAgents):
        rxn.AddAgentTemplate(ChemV2.MolFromSmiles("CCO"))
        rxn.Initialize(silent=True)
        self.assertEqual(productSmiles(rxn.RunReactants(mols)), [["CNC(C)=O"]])
      return True

    with ThreadPoolExecutor(numThreads) as pool:
      self.assertTrue(all(pool.map(work, range(numThreads))))
    # None is lost to another thread's Initialize.
    self.assertEqual(rxn.GetNumAgentTemplates(), numThreads * numAgents)

  def test_threads_remove_templates(self):
    numThreads, numAgents = 8, 1000
    for keep in (True, False):
      with self.subTest(keep=keep):
        rxn = rdChemReactionsV2.ReactionFromSmarts(AMIDE)

        def work(i):
          removed = []
          for _ in range(numAgents):
            if i % 2:
              rxn.AddAgentTemplate(ChemV2.MolFromSmiles("CCO"))
            else:
              rxn.RemoveAgentTemplates(removed if keep else None)
          return removed

        with ThreadPoolExecutor(numThreads) as pool:
          removed = [mol for mols in pool.map(work, range(numThreads)) for mol in mols]
        rxn.RemoveAgentTemplates(removed)
        self.assertEqual(rxn.GetNumAgentTemplates(), 0)
        if keep:
          # Each agent is removed once.
          self.assertEqual(len(removed), numThreads // 2 * numAgents)
          self.assertEqual(len(set(map(id, removed))), len(removed))

  def test_a_template_as_a_reactant(self):
    rxn = rdChemReactionsV2.ReactionFromSmarts("[C:1]Cl>>[C:1]")
    template = rxn.GetReactantTemplate(0)
    self.assertEqual(toSmiles(rxn.RunReactants((template, ))[0]), ["C"])


if __name__ == "__main__":
  unittest.main()
