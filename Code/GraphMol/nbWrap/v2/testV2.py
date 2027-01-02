#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Tests for the rdkit.V2.Chem bindings to RDMol and the ported MolOps."""

import contextlib
import copy
import enum
import gc
import gzip
import importlib
import io
import itertools
import logging
import multiprocessing
import os
import pathlib
import pickle
import random
import re
import tempfile
import unittest
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

from rdkit import DataStructs, RDConfig, rdBase
from rdkit.Geometry import Point3D
from rdkit.V1 import Chem as ChemV1
from rdkit.V1.Chem import rdDepictor
from rdkit.V1.Chem import rdCIPLabeler as rdCIPLabelerV1
from rdkit.V1.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV1
from rdkit.V2 import Chem as ChemV2
from rdkit.V2.Chem import rdCIPLabeler as rdCIPLabelerV2
from rdkit.V2.Chem import rdDepictor as rdDepictorV2
from rdkit.V2.Chem import rdFingerprintGenerator as rdFingerprintGeneratorV2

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
        v1 = ChemV1.MolFromSmiles(smi)
        self.assertEqual(ChemV1.MolToSmiles(ChemV2.Mol(v1).ToV1()), ChemV1.MolToSmiles(v1))

  def test_copy(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccccc1O"))
    self.assertEqual(ChemV1.MolToSmiles(ChemV2.Mol(mol).ToV1()), "Oc1ccccc1")
    self.assertIsInstance(mol.ToV1(), ChemV1.Mol)

  def test_copy_module(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CO"))
    for copied in (copy.copy(mol), copy.deepcopy(mol)):
      self.assertIsInstance(copied, ChemV2.Mol)
      self.assertIsNot(copied, mol)
      copied.GetAtomWithIdx(1).SetNumImplicitHs(0)
      self.assertEqual(copied.GetAtomWithIdx(1).GetNumImplicitHs(), 0)
      self.assertEqual(mol.GetAtomWithIdx(1).GetNumImplicitHs(), 1)
    first, second = copy.deepcopy([mol, mol])
    self.assertIs(first, second)
    self.assertIsNot(first, mol)

  def test_counts(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CCO"))
    self.assertEqual((mol.GetNumAtoms(), mol.GetNumAtoms(onlyExplicit=False)), (3, 9))
    self.assertEqual((mol.GetNumBonds(), mol.GetNumBonds(onlyHeavy=False)), (2, 8))
    self.assertEqual(mol.GetNumConformers(), 0)
    for v1 in (ChemV1.MolFromSmiles("CCO"), ChemV1.AddHs(ChemV1.MolFromSmiles("CCO")),
               ChemV1.MolFromSmiles("[2H]C*")):
      with self.subTest(smiles=ChemV1.MolToSmiles(v1)):
        self.assertEqual(ChemV2.Mol(v1).GetNumHeavyAtoms(), v1.GetNumHeavyAtoms())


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
        atom.GetSymbol(),
        atom.GetAtomMapNum(),
        atom.GetTotalValence(),
        atom.GetMass(),
        atom.HasValenceViolation(),
        atom.GetMonomerInfo(),
        atom.IsInRing(),
        [atom.IsInRingSize(size) for size in range(3, 8)],
        sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors()),
        sorted(bond.GetIdx() for bond in atom.GetBonds()),
      )

    molecules = [ChemV1.MolFromSmiles(smi) for smi in SMILES]
    molecules.append(ChemV1.AddHs(ChemV1.MolFromSmiles("CO")))
    molecules.append(ChemV1.MolFromSmiles("[CH3:1][OH:12]"))
    labeled = ChemV1.MolFromSmiles("*C*")
    labeled.GetAtomWithIdx(0).SetProp("dummyLabel", "R1")
    molecules.append(labeled)
    for v1 in molecules:
      with self.subTest(smiles=ChemV1.MolToSmiles(v1)):
        mol = ChemV2.Mol(v1)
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
        bond.GetBondTypeAsDouble(),
        bond.IsInRing(),
        [bond.IsInRingSize(size) for size in range(3, 8)],
      )

    for smi in SMILES:
      with self.subTest(smiles=smi):
        v1 = ChemV1.MolFromSmiles(smi)
        mol = ChemV2.Mol(v1)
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

  def test_bond_ends_match_v1(self):
    mols = [ChemV1.MolFromSmiles(smi) for smi in ("CC", "C=O", "c1ccccc1", "N->[Pt]", "CC |H:0.0|")]
    mols += [ChemV1.MolFromSmarts(smarts) for smarts in ("C-C", "CC", "[#6]-,=[#7]")]
    for v1 in mols:
      mol = ChemV2.Mol(v1)
      for bond, expected in zip(mol.GetBonds(), v1.GetBonds()):
        for atom, v1_atom in zip(mol.GetAtoms(), v1.GetAtoms()):
          with self.subTest(smiles=ChemV1.MolToCXSmiles(v1), bond=bond.GetIdx(),
                            atom=atom.GetIdx()):
            self.assertEqual(bond.GetValenceContrib(atom), expected.GetValenceContrib(v1_atom))
            if atom.GetIdx() in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()):
              other = expected.GetOtherAtomIdx(atom.GetIdx())
              self.assertEqual(bond.GetOtherAtomIdx(atom.GetIdx()), other)
              self.assertEqual(bond.GetOtherAtom(atom), mol.GetAtomWithIdx(other))
            else:
              with self.assertRaisesRegex(RuntimeError, "bad index"):
                bond.GetOtherAtomIdx(atom.GetIdx())
              with self.assertRaisesRegex(RuntimeError, "bad index"):
                bond.GetOtherAtom(atom)

  def test_bond_ends_with_another_molecules_atom(self):
    bond, other = (ChemV2.MolFromSmiles("CO").GetBondWithIdx(0) for _ in range(2))
    atom = other.GetBeginAtom()
    self.assertEqual(bond.GetValenceContrib(atom), 0.0)
    # as in v1, which goes by the atom's index
    self.assertEqual(bond.GetOtherAtom(atom), bond.GetEndAtom())
    other.GetOwningMol().RemoveAtom(1)
    for method in (bond.GetValenceContrib, bond.GetOtherAtom):
      with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
        method(atom)

  def test_invert_bond_chirality_matches_v1(self):
    v1 = ChemV1.MolFromSmiles("Cc1cccc(O)c1-c1c(C)cccc1O")
    for stereo in ("STEREOATROPCW", "STEREOATROPCCW", "STEREONONE", "STEREOANY"):
      with self.subTest(stereo=stereo):
        expected = v1.GetBondWithIdx(7)
        expected.SetStereo(getattr(ChemV1.BondStereo, stereo))
        bond = ChemV2.Mol(v1).GetBondWithIdx(7)
        self.assertIs(bond.InvertChirality(), expected.InvertChirality())
        self.assertIs(bond.GetStereo(), expected.GetStereo())

  def test_valence_violations_match_v1(self):
    for smi in ("C(C)(C)(C)(C)C", "[NH5]", "[H+2]", "[C+7]", "O=O=O", "*(C)(C)(C)C", "CO"):
      with self.subTest(smiles=smi):
        v1 = ChemV1.MolFromSmiles(smi, sanitize=False)
        mol = ChemV2.Mol(v1)
        self.assertEqual([atom.HasValenceViolation() for atom in mol.GetAtoms()],
                         [atom.HasValenceViolation() for atom in v1.GetAtoms()])

  def test_aromatic_atoms_match_v1(self):
    for smi in SMILES:
      with self.subTest(smiles=smi):
        v1 = ChemV1.MolFromSmiles(smi)
        mol = ChemV2.Mol(v1)
        atoms = mol.GetAromaticAtoms()
        self.assertEqual([atom.GetIdx() for atom in atoms],
                         [atom.GetIdx() for atom in v1.GetAromaticAtoms()])
        self.assertEqual(atoms, [atom for atom in mol.GetAtoms() if atom.GetIsAromatic()])

  def test_monomer_info_is_a_copy(self):
    mol = ChemV2.Mol(ChemV1.MolFromSequence("AG"))
    atom = mol.GetAtomWithIdx(0)
    for info in (atom.GetMonomerInfo(), atom.GetPDBResidueInfo()):
      self.assertIsInstance(info, ChemV1.AtomPDBResidueInfo)
      self.assertEqual((info.GetName(), info.GetResidueName()), (" N  ", "ALA"))
    info.SetResidueName("GLY")
    self.assertEqual(atom.GetPDBResidueInfo().GetResidueName(), "ALA")
    atom.SetPDBResidueInfo(info)
    info.SetResidueName("SER")
    self.assertEqual(atom.GetPDBResidueInfo().GetResidueName(), "GLY")
    self.assertEqual(mol.GetAtomWithIdx(1).GetPDBResidueInfo().GetResidueName(), "ALA")
    mol.RemoveAtom(0)
    self.assertEqual(info.GetResidueName(), "SER")

  def test_set_monomer_info(self):
    atom = ChemV2.MolFromSmiles("CO").GetAtomWithIdx(1)
    self.assertIsNone(atom.GetMonomerInfo())
    self.assertIsNone(atom.GetPDBResidueInfo())
    info = ChemV1.AtomMonomerInfo(ChemV1.AtomMonomerType.OTHER, "name")
    with self.assertRaisesRegex(ValueError, "not a PDB Residue"):
      atom.SetPDBResidueInfo(info)
    self.assertIsNone(atom.GetMonomerInfo())
    atom.SetMonomerInfo(info)
    self.assertIs(type(atom.GetMonomerInfo()), ChemV1.AtomMonomerInfo)
    self.assertEqual(atom.GetMonomerInfo().GetName(), "name")
    with self.assertRaisesRegex(ValueError, "not a PDB Residue"):
      atom.GetPDBResidueInfo()
    for clear in (atom.SetMonomerInfo, atom.SetPDBResidueInfo):
      atom.SetMonomerInfo(info)
      clear(None)
      self.assertIsNone(atom.GetMonomerInfo())

  def test_enums_are_v1s(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C[C@H](F)/C=C/Cl"))
    atom, bond = mol.GetAtomWithIdx(1), mol.GetBondWithIdx(3)
    self.assertIs(atom.GetHybridization(), ChemV1.HybridizationType.SP3)
    self.assertIs(atom.GetChiralTag(), ChemV1.ChiralType.CHI_TETRAHEDRAL_CCW)
    self.assertIs(bond.GetBondType(), ChemV1.BondType.DOUBLE)
    self.assertIs(bond.GetBondDir(), ChemV1.BondDir.NONE)
    self.assertIs(bond.GetStereo(), ChemV1.BondStereo.STEREOE)

  def test_hydrogen_model(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("[CH3]C"))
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
    atom = ChemV2.Mol(ChemV1.MolFromSmiles("CC", sanitize=False)).GetAtomWithIdx(0)
    with self.assertRaisesRegex(RuntimeError, "without preceding call"):
      atom.GetNumImplicitHs()

  def test_handle_keeps_mol_alive(self):
    atom = ChemV2.Mol(ChemV1.MolFromSmiles("CO")).GetAtomWithIdx(1)
    bond = ChemV2.Mol(ChemV1.MolFromSmiles("CO")).GetBondWithIdx(0)
    gc.collect()
    self.assertEqual(atom.GetAtomicNum(), 8)
    self.assertEqual(bond.GetEndAtomIdx(), 1)

  def test_index_errors(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CO"))
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.GetAtomWithIdx(2)
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.GetBondWithIdx(1)
    self.assertIsNone(mol.GetBondBetweenAtoms(0, 0))

  def test_handles_compare_by_mol_and_index(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C1CC1O"))
    atom, bond = mol.GetAtomWithIdx(0), mol.GetBondWithIdx(0)
    self.assertEqual(atom, mol.GetAtomWithIdx(0))
    self.assertFalse(atom != mol.GetAtomWithIdx(0))
    self.assertNotEqual(atom, mol.GetAtomWithIdx(1))
    self.assertNotEqual(atom, ChemV2.Mol(mol).GetAtomWithIdx(0))
    self.assertEqual(bond, mol.GetBondWithIdx(0))
    self.assertNotEqual(bond, mol.GetBondWithIdx(1))
    self.assertNotEqual(atom, bond)
    self.assertNotEqual(atom, 0)
    self.assertIn(atom, mol.GetAtomWithIdx(1).GetNeighbors())
    self.assertNotIn(atom, mol.GetAtomWithIdx(3).GetNeighbors())
    self.assertIn(bond, atom.GetBonds())
    self.assertIn(bond, mol.GetAtomWithIdx(1).GetBonds())
    self.assertEqual({atom: "a", bond: "b"}[mol.GetAtomWithIdx(0)], "a")
    self.assertEqual({atom: "a", bond: "b"}[mol.GetBondWithIdx(0)], "b")
    self.assertEqual(len(set(mol.GetAtoms()) | set(mol.GetAtoms())), 4)

  def test_owning_mol(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CO"))
    self.assertIs(mol.GetAtomWithIdx(1).GetOwningMol(), mol)
    self.assertIs(mol.GetBondWithIdx(0).GetOwningMol(), mol)

  def test_is_in_ring_reads_found_rings(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C1CC1C", sanitize=False))
    for handle in (mol.GetAtomWithIdx(0), mol.GetBondWithIdx(0)):
      with self.assertRaisesRegex(RuntimeError, "RingInfo not initialized"):
        handle.IsInRing()
    ChemV2.FastFindRings(mol)
    v1 = ChemV1.MolFromSmiles("C1CC1C")
    self.assertEqual([atom.IsInRing() for atom in mol.GetAtoms()],
                     [atom.IsInRing() for atom in v1.GetAtoms()])
    self.assertEqual([bond.IsInRing() for bond in mol.GetBonds()],
                     [bond.IsInRing() for bond in v1.GetBonds()])

  def test_is_in_ring_size_needs_the_smallest_rings(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C1CC1C", sanitize=False))
    handles = mol.GetAtomWithIdx(0), mol.GetBondWithIdx(0)
    for find_rings in (lambda _: None, ChemV2.FastFindRings):
      find_rings(mol)
      for handle in handles:
        with self.assertRaisesRegex(RuntimeError, "GetSSSR"):
          handle.IsInRingSize(3)
    for find_rings in (ChemV2.GetSSSR, ChemV2.GetSymmSSSR):
      find_rings(mol)
      for handle in handles:
        self.assertTrue(handle.IsInRingSize(3))
        self.assertFalse(handle.IsInRingSize(4))

  def test_ring_info_is_a_copy(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccccc1C1CC1"))
    rings = mol.GetRingInfo()
    self.assertIsInstance(rings, ChemV1.RingInfo)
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


def unsanitized(smi, skipped=ChemV1.SanitizeFlags.SANITIZE_ALL):
  """Returns a v1 molecule sanitized with every step except those in skipped."""
  mol = ChemV1.RWMol(ChemV1.MolFromSmiles(smi, sanitize=False))
  if skipped != ChemV1.SanitizeFlags.SANITIZE_ALL:
    ChemV1.SanitizeMol(mol, ChemV1.SanitizeFlags.SANITIZE_ALL ^ skipped)
  return mol


# Each row names a function, its keyword arguments, and how to make its input:
# the sanitization steps to skip, or None for a fully sanitized molecule.
FUNCTIONS = [
  ("SanitizeMol", {}, ChemV1.SanitizeFlags.SANITIZE_ALL),
  ("Kekulize", {}, None),
  ("Kekulize", {
    "clearAromaticFlags": True
  }, None),
  ("Kekulize", {
    "canonical": False
  }, None),
  ("KekulizeIfPossible", {}, None),
  ("KekulizeIfPossible", {
    "clearAromaticFlags": True,
    "canonical": False
  }, None),
  ("SetAromaticity", {}, ChemV1.SanitizeFlags.SANITIZE_SETAROMATICITY),
  ("SetAromaticity", {
    "model": ChemV1.AromaticityModel.AROMATICITY_MDL
  }, ChemV1.SanitizeFlags.SANITIZE_SETAROMATICITY),
  ("Cleanup", {}, ChemV1.SanitizeFlags.SANITIZE_CLEANUP),
  ("CleanupOrganometallics", {}, ChemV1.SanitizeFlags.SANITIZE_CLEANUP_ORGANOMETALLICS),
  ("AssignRadicals", {}, ChemV1.SanitizeFlags.SANITIZE_FINDRADICALS),
  ("SetConjugation", {}, ChemV1.SanitizeFlags.SANITIZE_SETCONJUGATION),
  ("SetHybridization", {}, ChemV1.SanitizeFlags.SANITIZE_SETHYBRIDIZATION),
  ("CleanupChirality", {}, ChemV1.SanitizeFlags.SANITIZE_CLEANUPCHIRALITY),
  ("CleanupAtropisomers", {}, ChemV1.SanitizeFlags.SANITIZE_CLEANUPATROPISOMERS),
  ("FastFindRings", {}, ChemV1.SanitizeFlags.SANITIZE_SYMMRINGS),
]


class TestMolOps(unittest.TestCase):

  def test_functions_match_v1(self):
    for name, kwargs, skipped in FUNCTIONS:
      for smi in SMILES:
        with self.subTest(function=name, kwargs=kwargs, smiles=smi):
          if skipped is None:
            expected = ChemV1.RWMol(ChemV1.MolFromSmiles(smi))
          else:
            expected = unsanitized(smi, skipped)
          mol = ChemV2.Mol(expected)
          getattr(ChemV1, name)(expected, **kwargs)
          getattr(ChemV2, name)(mol, **kwargs)
          self.assertEqual(describe(mol), describe(expected))

  def test_ring_functions_match_v1(self):
    for smi in SMILES:
      with self.subTest(smiles=smi):
        v1 = ChemV1.MolFromSmiles(smi)
        mol = ChemV2.Mol(v1)
        for name in ("GetSSSR", "GetSymmSSSR"):
          self.assertEqual(sorted(sorted(ring) for ring in getattr(ChemV2, name)(mol)),
                           sorted(sorted(ring) for ring in getattr(ChemV1, name)(v1)))
        expected = unsanitized(smi, ChemV1.SanitizeFlags.SANITIZE_SYMMRINGS)
        mol = ChemV2.Mol(expected)
        ChemV1.FindRingFamilies(expected)
        ChemV2.FindRingFamilies(mol)
        self.assertEqual(mol.GetRingInfo().NumRingFamilies(),
                         expected.GetRingInfo().NumRingFamilies())

  def test_mol_from_smiles_ignores_legacy_ring_finding(self):

    def rings(chem):
      # Hexaprismane, where legacy ring finding and RDL find different rings.
      mol = chem.MolFromSmiles("C12C3C4C5C6C1C1C2C3C4C5C61")
      return [tuple(ring) for ring in mol.GetRingInfo().AtomRings()]

    legacy = ChemV1.GetUseLegacyRingFinding()
    try:
      ChemV1.SetUseLegacyRingFinding(False)
      expected = rings(ChemV1)
      self.assertEqual(rings(ChemV2), expected)
      ChemV1.SetUseLegacyRingFinding(True)
      self.assertNotEqual(rings(ChemV1), expected)
      self.assertEqual(rings(ChemV2), expected)
    finally:
      ChemV1.SetUseLegacyRingFinding(legacy)

  def test_symm_sssr_has_no_legacy_mode(self):
    # Hexaprismane, where legacy ring finding and RDL find different rings.
    v1 = ChemV1.MolFromSmiles("C12C3C4C5C6C1C1C2C3C4C5C61")
    legacy = ChemV1.GetUseLegacyRingFinding()
    try:
      ChemV1.SetUseLegacyRingFinding(False)
      expected = sorted(sorted(ring) for ring in ChemV1.GetSymmSSSR(ChemV1.Mol(v1)))
      ChemV1.SetUseLegacyRingFinding(True)
      self.assertNotEqual(sorted(sorted(ring) for ring in ChemV1.GetSymmSSSR(ChemV1.Mol(v1))),
                          expected)
      self.assertEqual(sorted(sorted(ring) for ring in ChemV2.GetSymmSSSR(ChemV2.Mol(v1))),
                       expected)
    finally:
      ChemV1.SetUseLegacyRingFinding(legacy)
    with self.assertRaisesRegex(ValueError, "no legacy ring finding"):
      ChemV2.GetSymmSSSR(ChemV2.Mol(v1), algorithm=ChemV1.SymmetrizeSSSRAlgorithm.LEGACY)

  RANKING_SMILES = SMILES + [
    "C12C3C4C1C5C2C3C45",
    "C[C@H]1CC[C@@H](C)CC1",
    "[*:1]CC[*:2]",
    "[CH3:2]C[CH3:1]",
    "C/C(F)=C/Cl",
    "C[C@H](F)CC(F)C",
  ]
  RANKING_FLAGS = ("breakTies", "includeChirality", "includeIsotopes", "includeAtomMaps",
                   "includeChiralPresence")

  def test_canonical_rank_atoms_matches_v1(self):
    for smi in self.RANKING_SMILES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      for values in itertools.product((False, True), repeat=len(self.RANKING_FLAGS)):
        kwargs = dict(zip(self.RANKING_FLAGS, values))
        with self.subTest(smiles=smi, kwargs=kwargs):
          self.assertEqual(list(ChemV2.CanonicalRankAtoms(mol, **kwargs)),
                           list(ChemV1.CanonicalRankAtoms(v1, **kwargs)))

  def test_canonical_rank_atoms_in_fragment_matches_v1(self):
    for smi in self.RANKING_SMILES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      even = range(0, v1.GetNumAtoms(), 2)
      between = [
        bond.GetIdx() for bond in v1.GetBonds()
        if bond.GetBeginAtomIdx() % 2 == 0 and bond.GetEndAtomIdx() % 2 == 0
      ]
      fragments = [
        dict(atomsToUse=range(v1.GetNumAtoms())),
        dict(atomsToUse=range(v1.GetNumAtoms()), bondsToUse=range(v1.GetNumBonds())),
        dict(atomsToUse=even, bondsToUse=between),
        dict(atomsToUse=range(v1.GetNumAtoms()), bondsToUse=range(v1.GetNumBonds()),
             atomSymbols=[atom.GetSymbol() for atom in v1.GetAtoms()]),
      ]
      for fragment in fragments:
        for values in itertools.product((False, True), repeat=len(self.RANKING_FLAGS)):
          kwargs = dict(fragment, **dict(zip(self.RANKING_FLAGS, values)))
          with self.subTest(smiles=smi, kwargs=kwargs):
            self.assertEqual(list(ChemV2.CanonicalRankAtomsInFragment(mol, **kwargs)),
                             list(ChemV1.CanonicalRankAtomsInFragment(v1, **kwargs)))

  def test_canonical_rank_atoms_in_fragment_errors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CCO")
    mol = ChemV2.Mol(v1)
    cases = [
      (dict(atomsToUse=[]), "atomsToUse must not be empty"),
      (dict(atomsToUse=[0, 3]), "list element larger than allowed value"),
      (dict(atomsToUse=[0, 1], bondsToUse=[2]), "list element larger than allowed value"),
      (dict(atomsToUse=[0, 1], atomSymbols=["C"]), "length of atom symbol list != number of atoms"),
    ]
    for kwargs, message in cases:
      with self.subTest(kwargs=kwargs):
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          ChemV1.CanonicalRankAtomsInFragment(v1, **kwargs)
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          ChemV2.CanonicalRankAtomsInFragment(mol, **kwargs)

  def test_canonical_rank_atoms_in_fragment_rejects_negative_indices(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CCO"))
    with self.assertRaisesRegex(ValueError, "list element is negative"):
      ChemV2.CanonicalRankAtomsInFragment(mol, atomsToUse=[0, -1])
    with self.assertRaisesRegex(ValueError, "list element is negative"):
      ChemV2.CanonicalRankAtomsInFragment(mol, atomsToUse=[0, 1], bondsToUse=[-1])

  def test_remove_hs_matches_v1(self):
    params = ChemV1.SmilesParserParams()
    params.removeHs = False
    # AddHs marks the hydrogens it adds as implicit; the SMILES hydrogens are not.
    molecules = (ChemV1.AddHs(ChemV1.MolFromSmiles("CO")),
                 ChemV1.MolFromSmiles("[H]C([H])([H])O", params))
    implicit_only = ChemV1.RemoveHsParameters()
    implicit_only.removeNonimplicit = False
    update_count = ChemV1.RemoveHsParameters()
    update_count.updateExplicitCount = True
    options = [
      ((), {}),
      ((), {
        "implicitOnly": True
      }),
      ((), {
        "updateExplicitCount": True
      }),
      ((), {
        "sanitize": False
      }),
      ((True, True, False), {}),
      ((ChemV1.RemoveHsParameters(), ), {}),
      ((implicit_only, ), {}),
      ((update_count, False), {}),
    ]
    for v1 in molecules:
      for args, kwargs in options:
        with self.subTest(smiles=ChemV1.MolToSmiles(v1), args=args, kwargs=kwargs):
          actual = ChemV2.RemoveHs(ChemV2.Mol(v1), *args, **kwargs).ToV1()
          self.assertEqual(ChemV1.MolToSmiles(actual),
                           ChemV1.MolToSmiles(ChemV1.RemoveHs(v1, *args, **kwargs)))
      self.assertEqual(ChemV1.MolToSmiles(ChemV2.RemoveAllHs(ChemV2.Mol(v1)).ToV1()),
                       ChemV1.MolToSmiles(ChemV1.RemoveAllHs(v1)))

  def test_remove_hs_returns_new_mol(self):
    mol = ChemV2.Mol(ChemV1.AddHs(ChemV1.MolFromSmiles("CO")))
    stripped = ChemV2.RemoveHs(mol)
    self.assertEqual((mol.GetNumAtoms(), stripped.GetNumAtoms()), (6, 2))
    self.assertEqual(ChemV2.RemoveHs(mol, ChemV1.RemoveHsParameters()).GetNumAtoms(), 2)

  def test_add_hs_matches_v1(self):
    molecules = [ChemV1.MolFromSmiles(smiles) for smiles in ("CO", "[CH3]C", "c1cc[nH]c1")]
    molecules.append(ChemV1.MolFromSequence("AG"))
    molecules.append(ChemV1.MolFromSmarts("C[#6]C"))
    molecules[-1].UpdatePropertyCache()
    for is_3d in (False, True):
      molecules.append(ChemV1.MolFromSmiles("C[C@H](F)OC=C"))
      for conformer_id in range(2):
        conformer = ChemV1.Conformer(6)
        conformer.Set3D(is_3d)
        conformer.SetId(conformer_id)
        for index in range(6):
          conformer.SetAtomPosition(index, (index, index % 2, conformer_id * index // 3))
        molecules[-1].AddConformer(conformer)
    parameters = []
    for name in ("explicitOnly", "addCoords", "addResidueInfo", "skipQueries"):
      parameters.append(ChemV2.AddHsParameters())
      setattr(parameters[-1], name, True)
    options = [
      ((), {}),
      ((True, ), {}),
      ((False, True, [0], True), {}),
      ((), {
        "explicitOnly": True
      }),
      ((), {
        "addCoords": True
      }),
      ((), {
        "addResidueInfo": True
      }),
      ((), {
        "onlyOnAtoms": []
      }),
      ((), {
        "onlyOnAtoms": np.array([1, 0])
      }),
      ((ChemV2.AddHsParameters(), (1, )), {}),
      *(((), {
        "params": params
      }) for params in parameters),
    ]

    def state(mol):
      atoms = [(atom.GetAtomicNum(), atom.GetTotalNumHs()) for atom in mol.GetAtoms()]
      residues = []
      for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        residues.append(info and (info.GetName(), info.GetSerialNumber(), info.GetResidueName(),
                                  info.GetResidueNumber(), info.GetChainId()))
      bonds = [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondType())
               for bond in mol.GetBonds()]
      positions = [(conformer.GetId(), conformer.Is3D(), conformer.GetPositions().round(4).tolist())
                   for conformer in mol.GetConformers()]
      return atoms, atom_props(mol), residues, bonds, positions

    for v1 in molecules:
      mol = ChemV2.Mol(v1)
      self.assertEqual(ChemV2.NeedsHs(mol=mol), ChemV1.NeedsHs(v1))
      for args, kwargs in options:
        with self.subTest(smiles=ChemV1.MolToSmiles(v1), args=args, kwargs=kwargs):
          actual = ChemV2.AddHs(mol, *args, **kwargs)
          self.assertEqual(state(actual.ToV1()), state(ChemV1.AddHs(v1, *args, **kwargs)))
          self.assertEqual(ChemV2.RemoveHs(actual).GetNumAtoms(), mol.GetNumAtoms())
      self.assertFalse(ChemV2.NeedsHs(ChemV2.AddHs(mol)))

  def test_add_hs_returns_new_mol(self):
    mol = ChemV2.MolFromSmiles("CO")
    atom = mol.GetAtomWithIdx(0)
    with_hs = ChemV2.AddHs(mol)
    self.assertEqual((mol.GetNumAtoms(), with_hs.GetNumAtoms()), (2, 6))
    self.assertEqual((atom.GetNumImplicitHs(), with_hs.GetAtomWithIdx(0).GetNumImplicitHs()),
                     (3, 0))

  def test_add_hs_errors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CO")
    mol = ChemV2.Mol(v1)
    for atoms in ([2], [-1], ["text"], 1):
      with self.subTest(atoms=atoms):
        for args in ((ChemV2.AddHsParameters(), atoms), (False, False, atoms)):
          expected = outcome(ChemV1.AddHs, v1, *args)
          self.assertIsInstance(expected, tuple)
          self.assertEqual(outcome(ChemV2.AddHs, mol, *args), expected)

  def test_set_terminal_atom_coords(self):
    v1 = ChemV1.AddHs(ChemV1.MolFromSmiles("CO"))
    conformer = ChemV1.Conformer(6)
    conformer.SetAtomPosition(1, (1.4, 0, 0))
    v1.AddConformer(conformer)
    mol = ChemV2.Mol(v1)
    for chem, molecule in ((ChemV1, v1), (ChemV2, mol)):
      self.assertIsNone(chem.SetTerminalAtomCoords(mol=molecule, idx=5, otherIdx=1))
    expected = v1.GetConformer().GetPositions()
    self.assertTrue(expected[5].any())
    np.testing.assert_allclose(mol.GetConformer().GetPositions(), expected)
    for args, message in (((9, 0), "Range Error"), ((5, 9), "Range Error"), ((0, 1),
                                                                             "bad atom degree"),
                          ((5, 0), "no bond between atoms"), ((5, 5), "degenerate atoms")):
      with self.subTest(args=args):
        with self.assertRaisesRegex(RuntimeError, message):
          ChemV2.SetTerminalAtomCoords(mol, *args)

  def test_failures_raise_v1_exceptions(self):
    bad_ring = ChemV2.Mol(ChemV1.MolFromSmiles("c1cccc1", sanitize=False))
    with self.assertRaisesRegex(ChemV1.KekulizeException, "Can't kekulize mol"):
      ChemV2.SanitizeMol(bad_ring)
    bad_valence = ChemV2.Mol(ChemV1.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False))
    with self.assertRaisesRegex(ChemV1.AtomValenceException,
                                "Explicit valence for atom # 0 C, 5, is greater than permitted"):
      ChemV2.SanitizeMol(bad_valence)

  def test_sanitize_catch_errors(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1cccc1", sanitize=False))
    self.assertEqual(ChemV2.SanitizeMol(mol, catchErrors=True),
                     ChemV1.SanitizeFlags.SANITIZE_KEKULIZE)
    good = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccccc1", sanitize=False))
    self.assertEqual(ChemV2.SanitizeMol(good), ChemV1.SanitizeFlags.SANITIZE_NONE)

  def test_sanitize_computes_hydrogens(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("[CH3]C"))
    mol.GetAtomWithIdx(1).SetNumImplicitHs(1)
    mol.GetAtomWithIdx(1).SetImplicitHsFixed(False)
    ChemV2.SanitizeMol(mol)
    self.assertEqual(mol.GetAtomWithIdx(1).GetNumImplicitHs(), 3)

  def test_ring_info_survives_ring_finding(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccccc1C1CC1"))
    rings = mol.GetRingInfo()
    ChemV2.FastFindRings(mol)
    self.assertEqual(rings.NumRings(), 2)

  def test_distance_matrix_matches_v1(self):
    for smi in SMILES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      for useBO in (False, True):
        for useAtomWts in (False, True):
          with self.subTest(smiles=smi, useBO=useBO, useAtomWts=useAtomWts):
            actual = ChemV2.GetDistanceMatrix(mol, useBO=useBO, useAtomWts=useAtomWts)
            expected = ChemV1.GetDistanceMatrix(v1, useBO=useBO, useAtomWts=useAtomWts, force=True)
            self.assertEqual(actual.dtype, np.float64)
            np.testing.assert_array_equal(actual, expected)

  def test_distance_matrix_takes_v1s_caching_arguments(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CCO"))
    np.testing.assert_array_equal(
      ChemV2.GetDistanceMatrix(mol, useBO=True, force=True, prefix="v1"),
      ChemV2.GetDistanceMatrix(mol, useBO=True))

  def test_distance_matrix_is_a_new_array(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CCO"))
    distances = ChemV2.GetDistanceMatrix(mol)
    self.assertTrue(distances.flags.writeable)
    distances[0, 2] = 0
    self.assertEqual(ChemV2.GetDistanceMatrix(mol)[0, 2], 2)
    self.assertEqual(ChemV2.GetDistanceMatrix(ChemV2.Mol(ChemV1.Mol())).shape, (0, 0))


def describe_problems(problems):
  """Returns each chemistry problem's type, message, and atoms."""
  return [(type(problem), problem.GetType(), problem.Message(),
           problem.GetAtomIdx() if hasattr(problem, "GetAtomIdx") else problem.GetAtomIndices())
          for problem in problems]


def describe_bridgeheads(bridgeheads):
  return [(bridgehead.atom1, bridgehead.atom2, list(bridgehead.ring1), list(bridgehead.ring2))
          for bridgehead in bridgeheads]


class TestMoleculeQueries(unittest.TestCase):

  def test_match_v1(self):
    for smi in SMILES + ["[Na+].[O-]C", "C1C2CC3CC1CC(C2)C3", "N#CC=C"]:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      with self.subTest(smiles=smi):
        self.assertEqual(ChemV2.GetFormalCharge(mol), ChemV1.GetFormalCharge(v1))
        self.assertEqual(ChemV2.FindBridgeheadAtoms(mol), ChemV1.FindBridgeheadAtoms(v1))
        self.assertEqual(describe_bridgeheads(ChemV2.FindBridgeheads(mol)),
                         describe_bridgeheads(ChemV1.FindBridgeheads(v1)))
        for end in range(1, v1.GetNumAtoms()):
          self.assertEqual(ChemV2.GetShortestPath(mol, 0, end), ChemV1.GetShortestPath(v1, 0, end))
        for name in ("CountAtomElec", "AtomHasConjugatedBond", "GetNumPiElectrons"):
          self.assertEqual([getattr(ChemV2, name)(atom) for atom in mol.GetAtoms()],
                           [getattr(ChemV1, name)(atom) for atom in v1.GetAtoms()], name)

  def test_bridgeheads_with_atoms(self):
    v1 = ChemV1.MolFromSmiles("C1CC2CCC1CC2")
    mol = ChemV2.Mol(v1)
    self.assertEqual(len(ChemV2.FindBridgeheadAtoms(mol)), 2)
    for atom in range(mol.GetNumAtoms()):
      with self.subTest(atom=atom):
        self.assertEqual(ChemV2.FindBridgeheadAtoms(mol, [atom]),
                         ChemV1.FindBridgeheadAtoms(v1, [atom]))
        self.assertEqual(describe_bridgeheads(ChemV2.FindBridgeheads(mol, [atom])),
                         describe_bridgeheads(ChemV1.FindBridgeheads(v1, [atom])))

  def test_shortest_path_edges(self):
    v1 = ChemV1.MolFromSmiles("CCO.N")
    mol = ChemV2.Mol(v1)
    self.assertEqual(ChemV2.GetShortestPath(mol, 2, 0), (2, 1, 0))
    self.assertEqual(ChemV2.GetShortestPath(mol, 0, 3), ())
    for args in ((0, 4), (4, 0), (-1, 0), (0, -1), (1, 1)):
      with self.subTest(args=args):
        actual = outcome(ChemV2.GetShortestPath, mol, *args)
        expected = outcome(ChemV1.GetShortestPath, v1, *args)
        self.assertIs(actual[0], expected[0])
        self.assertTrue(issubclass(actual[0], Exception))

  def test_adjacency_matrix_matches_v1(self):
    for smi in SMILES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      for kwargs in ({}, {"useBO": True}, {"emptyVal": -3}, {"useBO": True, "emptyVal": 2}):
        with self.subTest(smiles=smi, **kwargs):
          actual = ChemV2.GetAdjacencyMatrix(mol, force=True, prefix="v2", **kwargs)
          expected = ChemV1.GetAdjacencyMatrix(v1, force=True, **kwargs)
          self.assertEqual(actual.dtype, expected.dtype)
          np.testing.assert_array_equal(actual, expected)
    self.assertEqual(ChemV2.GetAdjacencyMatrix(ChemV2.Mol()).shape, (0, 0))

  def test_3d_distance_matrix_matches_v1(self):
    v1 = with_conformers("CC(N)O", ids=(0, 7))
    mol = ChemV2.Mol(v1)
    for kwargs in ({}, {"confId": 7}, {"useAtomWts": True}):
      with self.subTest(**kwargs):
        np.testing.assert_array_equal(
          ChemV2.Get3DDistanceMatrix(mol, force=True, prefix="v2", **kwargs),
          ChemV1.Get3DDistanceMatrix(v1, force=True, **kwargs))
    with self.assertRaisesRegex(ValueError, "Can't find conformation with ID: 3"):
      ChemV2.Get3DDistanceMatrix(mol, confId=3)

  def test_chemistry_problems_match_v1(self):
    types = set()
    for smi in ("CFC", "c1cccc1", "c1cccc1.CFC.C[n]1cccc1", "cC", "CN(=O)=O", "CCO"):
      v1 = ChemV1.MolFromSmiles(smi, sanitize=False)
      mol = ChemV2.Mol(v1)
      for args in ((), (ChemV1.SANITIZE_PROPERTIES, ), (ChemV1.SANITIZE_KEKULIZE, )):
        with self.subTest(smiles=smi, args=args):
          actual = ChemV2.DetectChemistryProblems(mol, *args)
          self.assertIsInstance(actual, tuple)
          expected = ChemV1.DetectChemistryProblems(v1, *args)
          self.assertEqual(describe_problems(actual), describe_problems(expected))
          types.update(problem.GetType() for problem in actual)
    self.assertEqual(types, {"AtomValenceException", "KekulizeException", "AtomKekulizeException"})

  def test_meso_centers_match_v1(self):
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, ChemV1.GetUseLegacyStereoPerception())
    ChemV1.SetUseLegacyStereoPerception(False)
    variants = ({}, {"includeIsotopes": False}, {"includeAtomMaps": True})
    # Each molecule's number of pairs for each variant.
    for smi, counts in (
      ("OC(=O)[C@H](O)[C@H](O)C(=O)O", [1, 1, 1]),
      ("OC(=O)[C@H](O)[C@@H](O)C(=O)O", [0, 0, 0]),
      ("C[C@H](F)[13CH2]C[C@H](F)C", [0, 1, 0]),
      ("C[C@H](F)[CH2:1]C[C@H](F)C", [1, 1, 0]),
      ("N[C@H]1CC[C@@H](O)CC1", [1, 1, 1]),
      ("C[C@H](N)C(=O)O", [0, 0, 0]),
    ):
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      with self.subTest(smiles=smi):
        actual = [ChemV2.FindMesoCenters(mol, **kwargs) for kwargs in variants]
        self.assertEqual(actual, [ChemV1.FindMesoCenters(v1, **kwargs) for kwargs in variants])
        self.assertEqual([len(pairs) for pairs in actual], counts)

  def test_leave_the_molecule_unchanged(self):
    mol = ChemV2.MolFromSmiles("OC(=O)[C@H](O)[C@@H](O)C(=O)O.C1CC2CCC1CC2", sanitize=False)
    mol.UpdatePropertyCache()
    before = mol.ToBinary()
    for name in ("GetFormalCharge", "FindBridgeheadAtoms", "FindBridgeheads", "GetAdjacencyMatrix",
                 "DetectChemistryProblems", "FindMesoCenters"):
      with self.subTest(function=name):
        getattr(ChemV2, name)(mol)
        self.assertEqual(mol.ToBinary(), before)


class TestFragments(unittest.TestCase):
  """Splitting, renumbering, and combining molecules."""

  MIXTURES = ("CC(=O)[O-].[NH3+]C", "O.[Na+].C.[Cl-].c1ccccc1O.C[C@H](F)Cl", "CCO", "F/C=C/F.N.N")

  def test_fragment_indices_match_v1(self):
    for smi in self.MIXTURES:
      v1 = ChemV1.MolFromSmiles(smi)
      with self.subTest(smiles=smi):
        self.assertEqual(ChemV2.GetMolFrags(ChemV2.Mol(v1)), ChemV1.GetMolFrags(v1))
    self.assertEqual(ChemV2.GetMolFrags(ChemV2.Mol()), ())
    self.assertEqual(ChemV2.GetMolFrags(ChemV2.Mol(), asMols=True), ())

  def test_fragment_molecules_match_v1(self):
    for smi in self.MIXTURES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      for sanitize in (True, False):
        with self.subTest(smiles=smi, sanitize=sanitize):
          lists = [], []
          v1_lists = [], []
          actual = ChemV2.GetMolFrags(mol, True, sanitize, *lists)
          expected = ChemV1.GetMolFrags(v1, True, sanitize, *v1_lists)
          self.assertIsInstance(actual, tuple)
          self.assertTrue(all(isinstance(fragment, ChemV2.Mol) for fragment in actual))
          self.assertEqual([ChemV2.MolToSmiles(fragment) for fragment in actual],
                           [ChemV1.MolToSmiles(fragment) for fragment in expected])
          self.assertEqual(lists, v1_lists)

  def test_fragments_sanitize(self):
    mol = ChemV2.MolFromSmiles("C.C1=CC=CC=C1", sanitize=False)
    for sanitize in (False, True):
      with self.subTest(sanitize=sanitize):
        benzene = ChemV2.GetMolFrags(mol, asMols=True, sanitizeFrags=sanitize)[1]
        self.assertEqual(benzene.GetBondWithIdx(0).GetIsAromatic(), sanitize)

  def test_fragments_keep_properties_and_conformers(self):
    v1 = with_conformers("CO.N", ids=(0, 7))
    v1.SetProp("_Name", "mixture")
    for fragment in ChemV2.GetMolFrags(ChemV2.Mol(v1), asMols=True):
      self.assertEqual(fragment.GetProp("_Name"), "mixture")
      self.assertEqual([conformer.GetId() for conformer in fragment.GetConformers()], [0, 7])

  def test_fragment_lists_must_be_lists(self):
    mol = ChemV2.MolFromSmiles("C.C")
    for kwargs in ({"frags": ()}, {"fragsMolAtomMapping": 3}):
      with self.subTest(**kwargs):
        actual = outcome(ChemV2.GetMolFrags, mol, asMols=True, **kwargs)
        self.assertTrue(issubclass(actual[0], Exception))

  def test_renumber_atoms_matches_v1(self):
    for smi in SMILES + list(self.MIXTURES):
      v1 = ChemV1.MolFromSmiles(smi)
      order = list(range(v1.GetNumAtoms()))[::-1]
      with self.subTest(smiles=smi):
        mol = ChemV2.RenumberAtoms(ChemV2.Mol(v1), order)
        expected = ChemV1.RenumberAtoms(v1, order)
        for canonical in (True, False):
          self.assertEqual(ChemV2.MolToSmiles(mol, canonical=canonical),
                           ChemV1.MolToSmiles(expected, canonical=canonical))

  def test_renumber_atoms_keeps_properties(self):
    mol = ChemV2.MolFromSmiles("CCO")
    mol.SetProp("_Name", "ethanol")
    mol.GetAtomWithIdx(2).SetProp("label", "oxygen")
    renumbered = ChemV2.RenumberAtoms(mol, (2, 0, 1))
    self.assertEqual(renumbered.GetProp("_Name"), "ethanol")
    self.assertEqual(renumbered.GetAtomWithIdx(0).GetProp("label"), "oxygen")
    self.assertEqual([atom.GetSymbol() for atom in mol.GetAtoms()], ["C", "C", "O"])

  def test_renumber_atoms_rejects_other_orders(self):
    mol = ChemV2.MolFromSmiles("CCO")
    for order, message in (
      ([0, 1], "one entry for each"),
      ([0, 1, 2, 3], "one entry for each"),
      ([], "one entry for each"),
      ([0, 1, 3], "exceeds numAtoms"),
      ([0, 1, 1], "duplicate indices"),
    ):
      with self.subTest(order=order):
        with self.assertRaisesRegex(ValueError, message):
          ChemV2.RenumberAtoms(mol, order)

  def test_combine_mols_matches_v1(self):
    first = with_conformers("CO", ids=(0, 7))
    second = with_conformers("CCN", ids=(7, 0))
    first.SetProp("_Name", "first")
    second.SetProp("_Name", "second")
    for args in ((), (None, ), (Point3D(10, -2, 0.5), )):
      with self.subTest(args=args):
        actual = ChemV2.CombineMols(ChemV2.Mol(first), ChemV2.Mol(second), *args)
        expected = ChemV1.CombineMols(first, second, *args)
        self.assertEqual(ChemV2.MolToSmiles(actual, canonical=False),
                         ChemV1.MolToSmiles(expected, canonical=False))
        self.assertEqual(actual.GetProp("_Name"), "first")
        for conf_id in (0, 7):
          np.testing.assert_array_equal(
            actual.GetConformer(conf_id).GetPositions(),
            expected.GetConformer(conf_id).GetPositions())

  def test_combine_a_molecule_with_itself(self):
    mol = ChemV2.MolFromSmiles("CO")
    self.assertEqual(ChemV2.MolToSmiles(ChemV2.CombineMols(mol, mol)), "CO.CO")
    self.assertEqual(mol.GetNumAtoms(), 2)


# Stereo inputs that the molecules in SMILES lack: ring stereo, a center whose
# label comes from its double bonds' stereo, unspecified centers and double
# bonds, a sulfoxide, and an atropisomer.
STEREO_SMILES = [
  "C[C@H]1CC[C@@H](C)CC1",
  "C[C@H]1CC[C@H](C)CC1",
  "C[C@H]1CC[C@H]2CC[C@@H](C)C[C@H]2C1",
  "C/C=C/[C@H](Cl)/C=C\\C",
  "CC(F)Cl",
  "CC=CC",
  "C[S@](=O)c1ccccc1",
  "Cc1cccc(Cl)c1-c1c(C)cccc1Br",
]

# The atom and bond properties that stereo perception sets.
STEREO_PROPS = ("_CIPCode", "_ChiralityPossible", "_ChiralAtomRank", "_ringStereochemCand",
                "_ringStereoAtoms", "_ringStereoOtherAtom", "_UnknownStereo")


@contextlib.contextmanager
def legacy_stereo(value):
  """Sets whether v1 uses legacy stereo perception, restoring the setting on exit."""
  previous = ChemV1.GetUseLegacyStereoPerception()
  ChemV1.SetUseLegacyStereoPerception(value)
  try:
    yield
  finally:
    ChemV1.SetUseLegacyStereoPerception(previous)


def parsed(smi):
  """Returns a v1 molecule parsed from smi, with its stereochemistry assigned."""
  return ChemV1.RWMol(ChemV1.MolFromSmiles(smi))


def stereo_unassigned(smi):
  """Returns a v1 molecule parsed from smi, with its stereochemistry unassigned.

  It has no _StereochemDone, and its double bonds no stereo, while their neighbors keep their
  directions.
  """
  mol = parsed(smi)
  mol.ClearProp("_StereochemDone")
  for bond in mol.GetBonds():
    if bond.GetBondType() == ChemV1.BondType.DOUBLE:
      bond.SetStereo(ChemV1.BondStereo.STEREONONE)
  return mol


def add_random_conformer(mol, generator, conf_id, is_3d):
  """Adds a conformer with random positions, which are flat unless is_3d, to a v1 molecule."""
  conf = ChemV1.Conformer(mol.GetNumAtoms())
  conf.SetId(conf_id)
  conf.Set3D(is_3d)
  for idx in range(mol.GetNumAtoms()):
    x, y, z = (generator.uniform(0, 4) for _ in range(3))
    conf.SetAtomPosition(idx, Point3D(x, y, z if is_3d else 0.0))
  mol.AddConformer(conf)


def describe_stereo(mol):
  """Returns the stereo facts that stereo perception sets, for a v1 molecule."""

  def props(item):
    return sorted((name, str(item.GetProp(name))) for name in STEREO_PROPS if item.HasProp(name))

  atoms = [(atom.GetChiralTag(), props(atom)) for atom in mol.GetAtoms()]
  bonds = [(bond.GetStereo(), list(bond.GetStereoAtoms()), bond.GetBondDir(), props(bond))
           for bond in mol.GetBonds()]
  return atoms, bonds, mol.HasProp("_StereochemDone")


def atom_props(mol):
  """Returns each atom's properties, private and computed, and the set of computed names."""
  result = []
  for atom in mol.GetAtoms():
    props = atom.GetPropsAsDict(True, True)
    result.append((props, set(props.pop("__computedProps", []))))
  return result


def describe_stereo_info(infos):
  """Returns the fields of each StereoInfo that FindPotentialStereo returns."""
  return [(info.type, info.specified, info.centeredOn, info.descriptor, info.permutation,
           list(info.controllingAtoms)) for info in infos]


class TestTransformations(unittest.TestCase):
  """Removing and replacing substructures, and breaking bonds."""

  MOLECULES = ("CC(=O)Nc1ccc(OCC2CCN(C)CC2)cc1", "C[C@H](F)CC.[Na+].[Cl-]", "F/C=C/c1ccco1",
               "C1CC1CC1CCC1", "CCO", "OC1CC2C1CCC2")
  QUERIES = ("[#6]", "CO", "c1ccccc1", "*c1ccccc1", "C1CC1", "C1CCC1", "[Na+]", "C[C@H](F)C",
             "[Pb]", "[#6]~[#7]")

  def pairs(self):
    """Yields each molecule and query of v1's, with their v2 copies, after a label."""
    for smi in self.MOLECULES:
      v1 = ChemV1.MolFromSmiles(smi)
      for smarts in self.QUERIES:
        v1_query = ChemV1.MolFromSmarts(smarts)
        yield f"{smi} {smarts}", v1, v1_query, ChemV2.Mol(v1), ChemV2.Mol(v1_query)

  def assert_same(self, actual, expected):
    """Asserts that two results are the same molecule, or are both None."""
    if expected is None:
      self.assertIsNone(actual)
      return
    self.assertIsInstance(actual, ChemV2.Mol)
    for canonical in (True, False):
      self.assertEqual(ChemV2.MolToSmiles(actual, canonical=canonical),
                       ChemV1.MolToSmiles(expected, canonical=canonical))

  def test_delete_substructs_matches_v1(self):
    for label, v1, v1_query, mol, query in self.pairs():
      with self.subTest(label):
        for args in ((), (True, ), (False, True)):
          self.assert_same(ChemV2.DeleteSubstructs(mol, query, *args),
                           ChemV1.DeleteSubstructs(v1, v1_query, *args))

  def test_most_substituted_core_matches(self):
    """The matches with the most heavy atoms at the R groups come first, as in v1."""
    v1_core = ChemV1.MolFromSmarts("[*:1]c1cc([*:2])ccc1[*:3]")
    core = ChemV2.Mol(v1_core)
    for smi, num_hydrogens in (
      ("c1ccc(-c2ccc(-c3ccccc3)c(-c3ccccc3)c2)cc1", 0),
      ("c1ccc(-c2ccccc2-c2ccccc2)cc1", 1),
      ("c1ccccc1-c1ccccc1", 2),
      ("c1ccccc1", 3),
    ):
      with self.subTest(smi):
        v1 = ChemV1.AddHs(ChemV1.MolFromSmiles(smi))
        mol = ChemV2.Mol(v1)
        matches = mol.GetSubstructMatches(core)
        best = ChemV2.GetMostSubstitutedCoreMatch(mol, core, matches)
        self.assertEqual(
          sum(
            mol.GetAtomWithIdx(best[i]).GetAtomicNum() == 1 for i in range(len(best))
            if core.GetAtomWithIdx(i).GetAtomicNum() == 0), num_hydrogens)
        self.assertEqual(best, tuple(ChemV1.GetMostSubstitutedCoreMatch(v1, v1_core, matches)))
        ordered = ChemV2.SortMatchesByDegreeOfCoreSubstitution(mol, core, matches[::-1])
        self.assertEqual(ordered[0], best)
        self.assertEqual(
          ordered,
          tuple(
            tuple(match)
            for match in ChemV1.SortMatchesByDegreeOfCoreSubstitution(v1, v1_core, matches[::-1])))

  def test_core_matches_that_do_not_fit(self):
    mol = ChemV2.MolFromSmiles("CCO")
    core = ChemV2.MolFromSmarts("*C")
    for function in (ChemV2.GetMostSubstitutedCoreMatch,
                     ChemV2.SortMatchesByDegreeOfCoreSubstitution):
      for matches, message in (
        ([], "^matches must not be empty$"),
        ([()], "^tuples in matches must not be empty$"),
        ([(0, 1), (0, )], "one molecule atom for each of the core's atoms$"),
        ([(0, 1, 2)], "one molecule atom for each of the core's atoms$"),
        ([(0, 3)], "^matches has an atom the molecule lacks$"),
        ([(0, -1)], "^matches has an atom the molecule lacks$"),
      ):
        with self.subTest(function=function.__name__, matches=matches):
          with self.assertRaisesRegex(ValueError, message):
            function(mol, core, matches)

  def test_delete_substructs_keeps_fixed_hydrogens(self):
    """v1 gives the nitrogen computed hydrogens as well as its stored one."""
    v1 = ChemV1.MolFromSmiles("F/C=C/c1ccc[nH]1")
    v1_query = ChemV1.MolFromSmarts("[#6]")
    self.assertEqual(ChemV1.MolToSmiles(ChemV1.DeleteSubstructs(v1, v1_query)), "F.[nH3]")
    actual = ChemV2.DeleteSubstructs(ChemV2.Mol(v1), ChemV2.Mol(v1_query))
    self.assertEqual(ChemV2.MolToSmiles(actual), "F.[nH]")

  def test_replaced_stereo_atom(self):
    """A double bond loses its stereo with a stereo atom, for E and Z as for cis and trans."""
    query = ChemV2.MolFromSmarts("Cl")
    replacement = ChemV2.MolFromSmiles("O")
    for mol in (ChemV2.Mol(ChemV1.MolFromSmiles("F/C(C)=C(/Cl)C")),
                ChemV2.MolFromSmiles("F/C(C)=C(/Cl)C")):
      (actual, ) = ChemV2.ReplaceSubstructs(mol, query, replacement)
      self.assertEqual(ChemV2.MolToSmiles(actual), "CC(O)=C(C)F")

  def test_replace_substructs_matches_v1(self):
    v1_replacement = ChemV1.MolFromSmiles("NO")
    replacement = ChemV2.Mol(v1_replacement)
    for label, v1, v1_query, mol, query in self.pairs():
      with self.subTest(label):
        for kwargs in ({}, {"replaceAll": True}, {"replacementConnectionPoint": 1}):
          actual = ChemV2.ReplaceSubstructs(mol, query, replacement, **kwargs)
          expected = ChemV1.ReplaceSubstructs(v1, v1_query, v1_replacement, **kwargs)
          self.assertIsInstance(actual, tuple)
          self.assertEqual(len(actual), len(expected))
          for pair in zip(actual, expected):
            self.assert_same(*pair)

  def test_replace_sidechains_matches_v1(self):
    for label, v1, v1_query, mol, query in self.pairs():
      with self.subTest(label):
        for args in ((), (True, )):
          self.assert_same(ChemV2.ReplaceSidechains(mol, query, *args),
                           ChemV1.ReplaceSidechains(v1, v1_query, *args))

  def test_replace_core_matches_v1(self):
    for label, v1, v1_query, mol, query in self.pairs():
      with self.subTest(label):
        for kwargs in ({
            "replaceDummies": True
        }, {
            "replaceDummies": False
        }, {
            "requireDummyMatch": True
        }):
          self.assert_same(ChemV2.ReplaceCore(mol, query, labelByIndex=True, **kwargs),
                           ChemV1.ReplaceCore(v1, v1_query, labelByIndex=True, **kwargs))

  def test_replace_core_takes_a_match(self):
    v1 = ChemV1.MolFromSmiles("C1ONNCC1")
    v1_core = ChemV1.MolFromSmiles("NN")
    mol, core = ChemV2.Mol(v1), ChemV2.Mol(v1_core)
    matches = mol.GetSubstructMatches(core, uniquify=False)
    self.assertEqual(len(matches), 2)
    for match in [*matches, ((1, 2), (0, 3)), [[0, 2], [1, 3]]]:
      with self.subTest(match=match):
        self.assert_same(ChemV2.ReplaceCore(mol, core, match),
                         ChemV1.ReplaceCore(v1, v1_core, match))

  def test_replace_core_takes_positional_flags(self):
    mol = ChemV2.MolFromSmiles("C1CNCC1")
    core = ChemV2.MolFromSmarts("[*]N[*]")
    self.assertEqual(ChemV2.MolToSmiles(ChemV2.ReplaceCore(mol, core, True)), "[1*]CC[2*]")
    self.assertEqual(ChemV2.MolToSmiles(ChemV2.ReplaceCore(mol, core, False)), "[1*]CCCC[2*]")

  def test_replace_core_rejects_other_matches(self):
    mol = ChemV2.MolFromSmiles("CCN")
    core = ChemV2.MolFromSmiles("CC")
    for match, message in (
      ((0, ), "one molecule atom for each"),
      ((0, 1, 2), "one molecule atom for each"),
      ((0, 9), "out of bounds of the target molecule"),
      ((-1, 0), "out of bounds of the target molecule"),
      (((5, 0), ), "out of bounds of the core molecule"),
    ):
      with self.subTest(match=match):
        with self.assertRaisesRegex(ValueError, message):
          ChemV2.ReplaceCore(mol, core, match)

  def test_murcko_and_brics_match_v1(self):
    for smi in self.MOLECULES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      with self.subTest(smiles=smi):
        self.assert_same(ChemV2.MurckoDecompose(mol), ChemV1.MurckoDecompose(v1))
        self.assert_same(ChemV2.FragmentOnBRICSBonds(mol), ChemV1.FragmentOnBRICSBonds(v1))

  def test_fragment_on_bonds_matches_v1(self):
    options = ({}, {
      "addDummies": False
    }, {
      "dummyLabels": ((1, 2), [3, 4])
    }, {
      "bondTypes": [ChemV1.BondType.DOUBLE, ChemV1.BondType.SINGLE]
    })
    for smi in self.MOLECULES:
      v1 = ChemV1.MolFromSmiles(smi)
      mol = ChemV2.Mol(v1)
      for bonds in ((0, 1), [1, 0]):
        for kwargs in options:
          with self.subTest(smiles=smi, bonds=bonds, **kwargs):
            cuts = [7] * mol.GetNumAtoms()
            v1_cuts = [7] * mol.GetNumAtoms()
            actual = ChemV2.FragmentOnBonds(mol, bonds, cutsPerAtom=cuts, **kwargs)
            expected = ChemV1.FragmentOnBonds(v1, bonds, cutsPerAtom=v1_cuts, **kwargs)
            self.assert_same(actual, expected)
            self.assertEqual(cuts, v1_cuts)
            self.assertEqual(sum(cuts), 4)
            self.assert_same(ChemV2.FragmentOnBonds(mol, bonds, **kwargs), expected)

  def test_fragment_on_some_bonds_matches_v1(self):
    v1 = ChemV1.MolFromSmiles("CC(=O)Nc1ccccc1")
    mol = ChemV2.Mol(v1)
    for args in ((), (2, ), (2, False), (3, True, [(1, 2), (3, 4), (5, 6)])):
      with self.subTest(args=args):
        expected, v1_cuts = ChemV1.FragmentOnSomeBonds(v1, (0, 2, 3), *args, returnCutsPerAtom=True)
        actual, cuts = ChemV2.FragmentOnSomeBonds(mol, (0, 2, 3), *args, returnCutsPerAtom=True)
        self.assertEqual(cuts, v1_cuts)
        without_cuts = ChemV2.FragmentOnSomeBonds(mol, (0, 2, 3), *args)
        for copies in (actual, without_cuts):
          self.assertIsInstance(copies, tuple)
          self.assertEqual(len(copies), len(expected))
          for pair in zip(copies, expected):
            self.assert_same(*pair)

  def test_fragment_functions_reject_bad_arguments(self):
    mol = ChemV2.MolFromSmiles("CCO")
    single = ChemV1.BondType.SINGLE
    for function in (ChemV2.FragmentOnBonds, ChemV2.FragmentOnSomeBonds):
      for args, kwargs, message in (
        (((), ), {}, "empty bond indices"),
        (((0, 2), ), {}, "a bond the molecule lacks"),
        (((1, 1), ), {}, "duplicates"),
        (((0, 1), ), {
          "bondTypes": [single]
        }, "one entry for each"),
      ):
        with self.subTest(function=function.__name__, args=args, **kwargs):
          with self.assertRaisesRegex(ValueError, message):
            function(mol, *args, **kwargs)
    with self.assertRaisesRegex(ValueError, "shorter than the number of atoms"):
      ChemV2.FragmentOnBonds(mol, (0, ), cutsPerAtom=[0, 0])

  def test_input_is_unchanged(self):
    mol = ChemV2.MolFromSmiles("C[C@H](F)CC1CC1")
    query = ChemV2.MolFromSmarts("C1CC1")
    before = mol.ToBinary(), query.ToBinary()
    ChemV2.DeleteSubstructs(mol, query)
    ChemV2.ReplaceSubstructs(mol, query, mol)
    ChemV2.ReplaceSidechains(mol, query)
    ChemV2.ReplaceCore(mol, query)
    ChemV2.ReplaceCore(mol, query, mol.GetSubstructMatch(query))
    ChemV2.MurckoDecompose(mol)
    ChemV2.FragmentOnBonds(mol, [0])
    ChemV2.FragmentOnSomeBonds(mol, [0, 1])
    ChemV2.FragmentOnBRICSBonds(mol)
    self.assertEqual((mol.ToBinary(), query.ToBinary()), before)


class TestQueryAdjustments(unittest.TestCase):
  """Compares the functions that loosen or tighten a query with v1's."""

  SWITCHES = [
    name for name in dir(ChemV1.AdjustQueryParameters) if name[:2] in ("ad", "ar", "ma", "se", "us")
  ]

  def parameters(self):
    """Yields each adjustment alone, with each flag that it takes."""
    for name in self.SWITCHES:
      if name.endswith("Flags"):
        continue
      flags = [None]
      if name + "Flags" in self.SWITCHES:
        flags += [ChemV1.ADJUST_IGNORENONE, ChemV1.ADJUST_IGNORERINGS, ChemV1.ADJUST_IGNOREMAPPED]
      for flag in flags:
        params = ChemV1.AdjustQueryParameters.NoAdjustments()
        setattr(params, name, True)
        if flag is not None:
          setattr(params, name + "Flags", flag)
        yield (name, flag), params

  def assert_same(self, actual, expected):
    res = actual.ToV1()
    self.assertEqual(ChemV1.MolToCXSmarts(res), ChemV1.MolToCXSmarts(expected))
    self.assertEqual(atom_props(res), atom_props(expected))

  def test_adjust_query_properties_matches_v1(self):
    self.assertEqual(len(self.SWITCHES), 19)
    for smi in ("*c1ccccc1", "[CH3:1]C1=CC=CC1-c1cccn1C", "C/C=C/C1CC1", "[1*]CC*", "C1CC(F)C1"):
      v1 = ChemV1.MolFromSmiles(smi, sanitize=False)
      ChemV1.SanitizeMol(v1)
      mol = ChemV2.Mol(v1)
      before = mol.ToBinary()
      self.assert_same(ChemV2.AdjustQueryProperties(mol), ChemV1.AdjustQueryProperties(v1))
      for label, params in self.parameters():
        with self.subTest(smiles=smi, label=label):
          self.assert_same(ChemV2.AdjustQueryProperties(mol, params),
                           ChemV1.AdjustQueryProperties(v1, params))
      self.assertEqual(mol.ToBinary(), before)

  def test_adjusted_query_searches(self):
    query = ChemV2.AdjustQueryProperties(ChemV2.MolFromSmiles("*c1ccccc1"))
    matches = [
      ChemV2.MolFromSmiles(smi).HasSubstructMatch(query)
      for smi in ("Cc1ccccc1", "Cc1ccccc1C", "c1ccccc1")
    ]
    self.assertEqual(matches, [True, False, False])

  def test_errors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("C1CC1", sanitize=False)
    params = ChemV1.AdjustQueryParameters.NoAdjustments()
    params.adjustHeavyDegree = True
    for function, mol in ((ChemV1.AdjustQueryProperties, v1), (ChemV2.AdjustQueryProperties,
                                                               ChemV2.Mol(v1))):
      with self.assertRaisesRegex(RuntimeError, "without preceding call to calcImplicitValence"):
        function(mol, params)

  def test_generic_groups_match_v1(self):
    v1 = ChemV1.MolFromSmiles("*C1CCC1* |$ARY_p;;;;;Foo_p$|")
    mol = ChemV2.Mol(v1)
    self.assert_same(ChemV2.AdjustQueryPropertiesWithGenericGroups(mol),
                     ChemV1.AdjustQueryPropertiesWithGenericGroups(v1))
    for label, params in self.parameters():
      with self.subTest(label=label):
        actual = ChemV2.AdjustQueryPropertiesWithGenericGroups(mol, params)
        expected = ChemV1.AdjustQueryPropertiesWithGenericGroups(v1, params)
        self.assert_same(actual, expected)
        ChemV1.ConvertGenericQueriesToSubstanceGroups(expected)
        ChemV2.ConvertGenericQueriesToSubstanceGroups(actual)
        self.assert_same(actual, expected)
        self.assertEqual([(group.GetProp("LABEL"), list(group.GetAtoms()))
                          for group in ChemV1.GetMolSubstanceGroups(actual.ToV1())], [("ARY", [0])])


class TestStereo(unittest.TestCase):

  def test_reapply_mol_block_wedging_matches_v1(self):
    """The bonds get the mol block's wedging, also where there is no stereo center."""
    drawn = ChemV1.MolFromSmiles("C[C@H](O)F")
    rdDepictor.Compute2DCoords(drawn)
    lines = ChemV1.MolToMolBlock(drawn).splitlines()
    # a double bond that can be either, and a wedge at an atom without stereo
    either = ChemV1.MolFromSmiles("CC=CC")
    rdDepictor.Compute2DCoords(either)
    either_block = ChemV1.MolToMolBlock(either).replace("  2  3  2  0", "  2  3  2  3")
    plain = ChemV1.MolFromSmiles("CC(C)O")
    rdDepictor.Compute2DCoords(plain)
    plain_block = ChemV1.MolToMolBlock(plain).replace("  2  4  1  0", "  2  4  1  1")
    # a wedged double bond, which allBondTypes matters for
    ketone = ChemV1.MolFromSmiles("CC(C)=O")
    rdDepictor.Compute2DCoords(ketone)
    ketone_block = ChemV1.MolToMolBlock(ketone).replace("  2  4  2  0", "  2  4  2  1")
    changed = 0
    for block in ("\n".join(lines), either_block, plain_block, ketone_block):
      v1 = ChemV1.MolFromMolBlock(block)
      for args in ((), (False, ), (True, True), (False, True)):
        with self.subTest(block=block, args=args):
          expected = ChemV1.Mol(v1)
          mol = ChemV2.Mol(v1)
          before = [bond.GetBondDir() for bond in mol.GetBonds()]
          ChemV1.ReapplyMolBlockWedging(expected, *args)
          ChemV2.ReapplyMolBlockWedging(mol, *args)
          after = [bond.GetBondDir() for bond in mol.GetBonds()]
          self.assertEqual(after, [bond.GetBondDir() for bond in expected.GetBonds()])
          changed += after != before
    self.assertGreaterEqual(changed, 6)

    mol = ChemV2.MolFromMolBlock(ketone_block)
    for all_bond_types, direction in ((False, ChemV1.BondDir.NONE), (True,
                                                                     ChemV1.BondDir.BEGINWEDGE)):
      ChemV2.ReapplyMolBlockWedging(mol, all_bond_types)
      self.assertEqual(mol.GetBondWithIdx(2).GetBondDir(), direction)

  def test_assign_stereochemistry_matches_v1(self):
    for smi, prepare in itertools.product(STEREO_SMILES + SMILES, (parsed, stereo_unassigned)):
      for clean_it, force, flag in itertools.product((False, True), repeat=3):
        kwargs = {"cleanIt": clean_it, "force": force, "flagPossibleStereoCenters": flag}
        with self.subTest(smiles=smi, input=prepare.__name__, **kwargs):
          expected = prepare(smi)
          mol = ChemV2.Mol(expected)
          with legacy_stereo(False):
            ChemV1.AssignStereochemistry(expected, **kwargs)
          ChemV2.AssignStereochemistry(mol, **kwargs)
          self.assertEqual(describe_stereo(mol.ToV1()), describe_stereo(expected))

  def test_assign_stereochemistry_ignores_legacy_switch(self):
    differs = False
    for smi in STEREO_SMILES:
      with self.subTest(smiles=smi):
        results = []
        for legacy in (False, True):
          expected = stereo_unassigned(smi)
          mol = ChemV2.Mol(expected)
          with legacy_stereo(legacy):
            ChemV1.AssignStereochemistry(expected, cleanIt=True, force=True)
            ChemV2.AssignStereochemistry(mol, cleanIt=True, force=True)
          results.append((describe_stereo(mol.ToV1()), describe_stereo(expected)))
        self.assertEqual(results[1][0], results[0][0])
        self.assertEqual(results[0][0], results[0][1])
        differs |= results[1][1] != results[0][1]
    # Legacy perception changes v1's result for some molecule, so the checks
    # above tell which perception v2 ran.
    self.assertTrue(differs)

  def test_set_bond_stereo_from_directions_matches_v1(self):
    for smi in STEREO_SMILES + SMILES:
      with self.subTest(smiles=smi):
        expected = stereo_unassigned(smi)
        mol = ChemV2.Mol(expected)
        ChemV1.SetBondStereoFromDirections(expected)
        ChemV2.SetBondStereoFromDirections(mol)
        self.assertEqual(describe_stereo(mol.ToV1()), describe_stereo(expected))

  def test_find_potential_stereo_matches_v1(self):
    for smi, prepare in itertools.product(STEREO_SMILES + SMILES, (parsed, stereo_unassigned)):
      for clean_it, flag_possible in itertools.product((False, True), repeat=2):
        kwargs = {"cleanIt": clean_it, "flagPossible": flag_possible}
        with self.subTest(smiles=smi, input=prepare.__name__, **kwargs):
          expected = prepare(smi)
          mol = ChemV2.Mol(expected)
          infos = ChemV2.FindPotentialStereo(mol, **kwargs)
          self.assertTrue(all(isinstance(info, ChemV1.StereoInfo) for info in infos))
          self.assertEqual(describe_stereo_info(infos),
                           describe_stereo_info(ChemV1.FindPotentialStereo(expected, **kwargs)))
          if clean_it:
            self.assertEqual(describe_stereo(mol.ToV1()), describe_stereo(expected))

  def test_find_potential_stereo_leaves_mol_unchanged(self):
    for smi, flag_possible in itertools.product(STEREO_SMILES, (False, True)):
      with self.subTest(smiles=smi, flagPossible=flag_possible):
        mol = ChemV2.Mol(stereo_unassigned(smi))
        before = describe_stereo(mol.ToV1())
        expected = describe_stereo_info(ChemV2.FindPotentialStereo(mol, flagPossible=flag_possible))
        with ThreadPoolExecutor(4) as pool:
          results = list(
            pool.map(lambda _: ChemV2.FindPotentialStereo(mol, flagPossible=flag_possible),
                     range(8)))
        self.assertEqual([describe_stereo_info(r) for r in results], [expected] * 8)
        self.assertEqual(describe_stereo(mol.ToV1()), before)


  def assert_same_change(self, function, mol, **kwargs):
    """Checks that the function changes a v2 molecule as it does a v1 one, and returns the change."""
    expected = ChemV1.Mol(mol)
    actual = ChemV2.Mol(mol)
    with legacy_stereo(False):
      getattr(ChemV1, function)(expected, **kwargs)
    self.assertIsNone(getattr(ChemV2, function)(actual, **kwargs))
    self.assertEqual(describe_stereo(actual.ToV1()), describe_stereo(expected))
    return actual

  def test_stereo_from_3d_matches_v1(self):
    generator = random.Random(0xF00D)
    tags = set()
    for smi, function in itertools.product(
        STEREO_SMILES + SMILES,
      ("AssignStereochemistryFrom3D", "AssignAtomChiralTagsFromStructure")):
      mol = ChemV1.AddHs(ChemV1.MolFromSmiles(smi))
      for conf_id in (3, 7):
        add_random_conformer(mol, generator, conf_id, is_3d=True)
      for kwargs in ({}, {"confId": 7}, {"confId": 7, "replaceExistingTags": False}):
        with self.subTest(smiles=smi, function=function, **kwargs):
          result = self.assert_same_change(function, mol, **kwargs)
          tags.update(atom.GetChiralTag() for atom in result.GetAtoms())
    self.assertLessEqual(
      {ChemV1.ChiralType.CHI_TETRAHEDRAL_CW, ChemV1.ChiralType.CHI_TETRAHEDRAL_CCW}, tags)

  def test_stereo_from_3d_needs_3d(self):
    mol = ChemV1.MolFromSmiles("C[C@H](F)Cl")
    for add_conformer in (False, True):
      with self.subTest(add_conformer=add_conformer):
        if add_conformer:
          add_random_conformer(mol, random.Random(0xF00D), 0, is_3d=False)
        for function in ("AssignStereochemistryFrom3D", "AssignAtomChiralTagsFromStructure"):
          result = self.assert_same_change(function, mol)
          self.assertEqual(
            result.GetAtomWithIdx(1).GetChiralTag(),
            mol.GetAtomWithIdx(1).GetChiralTag())

  def test_stereo_from_coordinates_needs_the_conformer(self):
    mol = ChemV1.MolFromSmiles("C[C@H](F)Cl")
    add_random_conformer(mol, random.Random(0xF00D), 3, is_3d=True)
    mol = ChemV2.Mol(mol)
    for function in ("AssignStereochemistryFrom3D", "AssignAtomChiralTagsFromStructure",
                     "AssignChiralTypesFromBondDirs"):
      with self.subTest(function=function):
        with self.assertRaisesRegex(ChemV1.ConformerException,
                                    "Can't find conformation with ID: 5"):
          getattr(ChemV2, function)(mol, confId=5)

  def test_assign_chiral_types_from_bond_dirs_matches_v1(self):
    restored = 0
    for smi in STEREO_SMILES + SMILES:
      mol = ChemV1.MolFromSmiles(smi)
      rdDepictor.Compute2DCoords(mol)
      ChemV1.WedgeMolBonds(mol, mol.GetConformer())
      unassigned = ChemV1.Mol(mol)
      for atom in unassigned.GetAtoms():
        atom.SetChiralTag(ChemV1.ChiralType.CHI_UNSPECIFIED)
      for start, replace in itertools.product((mol, unassigned), (False, True)):
        with self.subTest(smiles=smi, replaceExistingTags=replace):
          result = self.assert_same_change("AssignChiralTypesFromBondDirs", start,
                                           replaceExistingTags=replace)
          restored += sum(atom.GetChiralTag() == ChemV1.ChiralType.CHI_TETRAHEDRAL_CW
                          for atom in result.GetAtoms())
    self.assertGreater(restored, 0)

  def test_assign_atom_chiral_tags_from_mol_parity_matches_v1(self):
    generator = random.Random(0xF00D)
    for smi in STEREO_SMILES + SMILES:
      mol = ChemV1.MolFromSmiles(smi)
      for atom in mol.GetAtoms():
        atom.SetIntProp("molParity", generator.randrange(4))
      for replace in (False, True):
        with self.subTest(smiles=smi, replaceExistingTags=replace):
          self.assert_same_change("AssignAtomChiralTagsFromMolParity", mol,
                                  replaceExistingTags=replace)

  def test_remove_stereochemistry_matches_v1(self):
    for smi in STEREO_SMILES + SMILES + ["C[C@H](F)[C@@H](C)Cl |o1:1,&2:3|"]:
      with self.subTest(smiles=smi):
        result = self.assert_same_change("RemoveStereochemistry", ChemV1.MolFromSmiles(smi))
        self.assertEqual(len(result.GetStereoGroups()), 0)
        self.assertEqual({atom.GetChiralTag()
                          for atom in result.GetAtoms()}, {ChemV1.ChiralType.CHI_UNSPECIFIED})

  def test_set_double_bond_neighbor_directions_matches_v1(self):
    generator = random.Random(0xF00D)
    directed = 0
    for smi in STEREO_SMILES + SMILES:
      mol = stereo_unassigned(smi)
      for conf_id in (3, 7):
        add_random_conformer(mol, generator, conf_id, is_3d=False)
      with self.subTest(smiles=smi, conformer=None):
        self.assert_same_change("SetDoubleBondNeighborDirections", ChemV1.MolFromSmiles(smi))
      expected = ChemV1.Mol(mol)
      ChemV1.SetDoubleBondNeighborDirections(expected, expected.GetConformer(7))
      actual = ChemV2.Mol(mol)
      standalone = ChemV2.Conformer(mol.GetNumAtoms())
      standalone.SetPositions(mol.GetConformer(7).GetPositions())
      for name, conf in (("its own", actual.GetConformer(7)),
                         ("another molecule's", ChemV2.Mol(mol).GetConformer(7)), ("standalone",
                                                                                   standalone)):
        with self.subTest(smiles=smi, conformer=name):
          if name != "its own":
            actual = ChemV2.Mol(mol)
          ChemV2.SetDoubleBondNeighborDirections(actual, conf)
          self.assertEqual(describe_stereo(actual.ToV1()), describe_stereo(expected))
          directed += sum(bond.GetBondDir() != ChemV1.BondDir.NONE for bond in actual.GetBonds())
    self.assertGreater(directed, 0)

  def test_set_double_bond_neighbor_directions_needs_every_position(self):
    mol = ChemV2.MolFromSmiles("CC=CC")
    with self.assertRaisesRegex(ValueError, "the conformer has fewer atoms than the molecule"):
      ChemV2.SetDoubleBondNeighborDirections(mol, ChemV2.Conformer(3))


def with_conformers(smi, ids, add_hs=False, sanitize=True):
  """Returns a v1 molecule with one conformer per ID, each with distinct positions."""
  mol = ChemV1.MolFromSmiles(smi, sanitize=sanitize)
  if add_hs:
    mol = ChemV1.AddHs(mol)
  n = mol.GetNumAtoms()
  for k, conf_id in enumerate(ids):
    conf = ChemV1.Conformer(n)
    conf.SetId(conf_id)
    conf.SetPositions(np.arange(3 * n, dtype=np.float64).reshape(n, 3) + 100.0 * k)
    mol.AddConformer(conf, assignId=False)
  return mol


class TestArrays(unittest.TestCase):

  def test_adjacency(self):
    for smi in SMILES + [""]:
      with self.subTest(smiles=smi):
        mol = ChemV2.Mol(ChemV1.MolFromSmiles(smi))
        starts, neighbors, bonds = mol.GetAdjacency()
        self.assertEqual((starts.dtype, neighbors.dtype, bonds.dtype), (np.uint32,) * 3)
        self.assertEqual(starts.shape, (mol.GetNumAtoms() + 1,))
        self.assertEqual(neighbors.shape, (2 * mol.GetNumBonds(),))
        self.assertEqual(bonds.shape, neighbors.shape)
        self.assertEqual(np.diff(starts).tolist(), [a.GetDegree() for a in mol.GetAtoms()])
        for atom in mol.GetAtoms():
          span = slice(starts[atom.GetIdx()], starts[atom.GetIdx() + 1])
          self.assertEqual(neighbors[span].tolist(), [a.GetIdx() for a in atom.GetNeighbors()])
          self.assertEqual(bonds[span].tolist(), [b.GetIdx() for b in atom.GetBonds()])

  def test_arrays_keep_their_values_through_edits(self):
    mol = ChemV2.Mol(with_conformers("CCO", [0, 1]))
    arrays = [*mol.GetAdjacency(), mol.GetConformerPositions(1), mol.GetAllConformerPositions()]
    before = [array.tolist() for array in arrays]
    mol.AddBond(2, mol.AddAtom(ChemV2.Atom(6)), ChemV1.BondType.SINGLE)
    mol.RemoveAtom(0)
    self.assertEqual([array.tolist() for array in arrays], before)
    arrays[-1][:] = 0.0
    self.assertNotEqual(mol.GetAllConformerPositions().tolist(), np.zeros((2, 3, 3)).tolist())
    del mol
    gc.collect()
    self.assertEqual(arrays[0].tolist(), before[0])

  def test_positions(self):
    v1 = with_conformers("CCO", [3, 7])
    mol = ChemV2.Mol(v1)
    self.assertEqual([mol.GetConformerId(k) for k in range(2)], [3, 7])
    every = mol.GetAllConformerPositions()
    self.assertEqual((every.dtype, every.shape), (np.float64, (2, 3, 3)))
    for k, conf_id in enumerate([3, 7]):
      expected = v1.GetConformer(conf_id).GetPositions()
      np.testing.assert_array_equal(mol.GetConformerPositions(conf_id), expected)
      np.testing.assert_array_equal(every[k], expected)
    np.testing.assert_array_equal(mol.GetConformerPositions(), v1.GetConformer().GetPositions())
    with self.assertRaisesRegex(ChemV1.ConformerException, "Can't find conformation with ID: 5"):
      mol.GetConformerPositions(5)

  def test_positions_after_remove_hs(self):
    v1 = with_conformers("CCO", [0, 1], add_hs=True)
    mol = ChemV2.RemoveHs(ChemV2.Mol(v1))
    expected = ChemV1.RemoveHs(v1)
    every = mol.GetAllConformerPositions()
    self.assertEqual(every.shape, (2, 3, 3))
    for k in range(2):
      np.testing.assert_array_equal(every[k], expected.GetConformer(k).GetPositions())
      np.testing.assert_array_equal(mol.GetConformerPositions(k), every[k])

  def test_no_conformers(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CO"))
    for method in (mol.GetConformerPositions, mol.GetAllConformerPositions):
      with self.subTest(method=method.__name__):
        with self.assertRaisesRegex(ChemV1.ConformerException, "No conformations available"):
          method()
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.GetConformerId(0)

  def test_copied_arrays(self):
    for smi in SMILES:
      with self.subTest(smiles=smi):
        mol = ChemV2.Mol(ChemV1.MolFromSmiles(smi))
        atoms, bonds = mol.GetAtoms(), mol.GetBonds()
        arrays = {
          "GetAtomicNums": (np.uint8, [a.GetAtomicNum() for a in atoms]),
          "GetFormalCharges": (np.int8, [a.GetFormalCharge() for a in atoms]),
          "GetBondAtomIndices":
          (np.uint32, [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in bonds]),
          "GetBondTypes": (np.uint8, [b.GetBondType().value for b in bonds]),
        }
        for name, (dtype, expected) in arrays.items():
          array = getattr(mol, name)()
          self.assertEqual(array.dtype, dtype, name)
          self.assertEqual(array.tolist(), expected, name)
          self.assertTrue(array.flags.writeable, name)
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CO"))
    self.assertEqual(mol.GetBondAtomIndices().shape, (1, 2))
    atomic_nums = mol.GetAtomicNums()
    atomic_nums[0] = 7
    self.assertEqual(mol.GetAtomWithIdx(0).GetAtomicNum(), 6)


def conformer_state(conf):
  """Returns everything that v2 keeps of a v1 or v2 conformer."""
  atoms = range(conf.GetNumAtoms())
  return (conf.GetId(), conf.Is3D(), conf.GetPositions().tolist(),
          [list(conf.GetAtomPosition(i)) for i in atoms])


class TestConformers(unittest.TestCase):

  def assert_same_conformers(self, v1, mol):
    self.assertEqual([conformer_state(conf) for conf in mol.GetConformers()],
                     [conformer_state(conf) for conf in v1.GetConformers()])

  def test_conformers_match_v1(self):
    v1 = with_conformers("CCO", [3, 7, 3])
    v1.GetConformers()[2].Set3D(False)
    mol = ChemV2.Mol(v1)
    self.assert_same_conformers(v1, mol)
    self.assert_same_conformers(mol.ToV1(), mol)
    for args in ((), (-1, ), (3, ), (7, )):
      self.assertEqual(conformer_state(mol.GetConformer(*args)),
                       conformer_state(v1.GetConformer(*args)))
    self.assertEqual(conformer_state(mol.GetConformer(id=7)), conformer_state(v1.GetConformer(7)))
    for v1, conf_id in ((v1, 5), (ChemV1.MolFromSmiles("CO"), -1), (ChemV1.MolFromSmiles("CO"), 0)):
      expected = outcome(v1.GetConformer, conf_id)
      self.assertEqual(expected[0], ChemV1.ConformerException)
      self.assertEqual(outcome(ChemV2.Mol(v1).GetConformer, conf_id), expected)
    self.assertEqual(ChemV2.Mol(ChemV1.MolFromSmiles("CO")).GetConformers(), [])

  def test_edits_match_v1(self):
    edits = (
      ("SetAtomPosition", 1, [1.0, 2.0, 3.0]),
      ("SetAtomPosition", 2, (4, 5, 6)),
      ("SetAtomPosition", 0, Point3D(7.0, 8.0, 9.0)),
      ("SetAtomPosition", 0, np.array([0.5, 1.5, 2.5])),
      ("SetAtomPosition", 0, [1.0, 2.0]),
      ("SetAtomPosition", 0, ["a", 2.0, 3.0]),
      ("SetPositions", np.full((3, 3), 2.0)),
      ("SetPositions", np.arange(6.0).reshape(3, 2)),
      ("SetPositions", np.arange(9).reshape(3, 3)),
      ("SetPositions", np.arange(9.0).reshape(3, 3).T),
      ("SetPositions", np.zeros((2, 3))),
      ("SetPositions", np.zeros((3, 4))),
      ("Set3D", False),
      ("Set3D", True),
      ("SetId", 9),
      ("SetId", 0),
    )
    for sizes in ([0, 1], [5, 6], [0, 0]):
      v1 = with_conformers("CCO", sizes)
      mol = ChemV2.Mol(v1)
      for name, *args in edits:
        with self.subTest(ids=sizes, edit=name, args=args):
          expected = outcome(getattr(v1.GetConformers()[1], name), *args)
          self.assertEqual(outcome(getattr(mol.GetConformers()[1], name), *args), expected)
          self.assert_same_conformers(v1, mol)
      with self.assertRaisesRegex(ValueError, "does not fit"):
        mol.GetConformer().SetId(3000000000)
      self.assert_same_conformers(v1, mol)

  def test_index_errors(self):
    conf = ChemV2.Mol(with_conformers("CO", [0])).GetConformer()
    for call in (lambda: conf.GetAtomPosition(2), lambda: conf.SetAtomPosition(2, [0, 0, 0])):
      with self.assertRaisesRegex(RuntimeError, "Range Error"):
        call()
    self.assertEqual(conf.GetNumAtoms(), 2)

  def test_new_conformers_match_v1(self):
    for args in ((), (0, ), (3, )):
      with self.subTest(args=args):
        v1, conf = ChemV1.Conformer(*args), ChemV2.Conformer(*args)
        self.assertEqual(conformer_state(conf), conformer_state(v1))
        # it gains the atoms it is given positions for
        for index in (4, 1):
          v1.SetAtomPosition(index, [1.0, 2.0, index])
          conf.SetAtomPosition(index, [1.0, 2.0, index])
          self.assertEqual(conformer_state(conf), conformer_state(v1))
        v1.SetId(4)
        conf.SetId(4)
        v1.Set3D(False)
        conf.Set3D(False)
        copied = ChemV2.Conformer(conf)
        self.assertEqual(conformer_state(copied), conformer_state(v1))
        copied.SetId(5)
        copied.SetAtomPosition(0, [9.0, 9.0, 9.0])
        self.assertEqual(conformer_state(conf), conformer_state(v1))

  def test_copied_conformer_is_its_own(self):
    mol = ChemV2.Mol(with_conformers("CCO", [3, 7]))
    conf = mol.GetConformer(7)
    copied = ChemV2.Conformer(conf)
    self.assertEqual(conformer_state(copied), conformer_state(conf))
    self.assertIsNot(copied.GetOwningMol(), mol)
    mol.RemoveAllConformers()
    self.assertEqual(copied.GetId(), 7)

  def test_add_conformer_matches_v1(self):
    for ids in ([], [0], [0, 1], [5, 2]):
      for assign in (False, True):
        for conf_id in (0, 4):
          with self.subTest(ids=ids, assign=assign, conf_id=conf_id):
            v1 = with_conformers("CO", ids)
            mol = ChemV2.Mol(v1)
            positions = np.full((2, 3), 0.5)
            added = []
            for chem, target in ((ChemV1, v1), (ChemV2, mol)):
              conf = chem.Conformer(2)
              conf.SetId(conf_id)
              conf.Set3D(False)
              conf.SetPositions(positions)
              added.append(target.AddConformer(conf, assignId=assign))
              # what is added is a copy
              conf.SetPositions(-positions)
            self.assertEqual(added[1], added[0])
            self.assert_same_conformers(v1, mol)

  def test_add_a_molecules_own_conformer(self):
    v1 = with_conformers("CCO", [0, 1, 2])
    mol = ChemV2.Mol(v1)
    for index in range(3):
      for molecule in (v1, mol):
        molecule.AddConformer(molecule.GetConformer(index), True)
      self.assert_same_conformers(v1, mol)

  def test_add_conformer_of_another_size(self):
    mol = ChemV2.MolFromSmiles("CO")
    with self.assertRaisesRegex(RuntimeError, "Number of atom mismatch"):
      mol.AddConformer(ChemV2.Conformer(3))
    self.assertEqual(mol.GetNumConformers(), 0)

  def test_removals_match_v1(self):
    for removed in (0, 1, 4, 50):
      with self.subTest(removed=removed):
        v1 = with_conformers("CCO", [0, 1, 4, 1])
        mol = ChemV2.Mol(v1)
        v1.RemoveConformer(removed)
        mol.RemoveConformer(removed)
        self.assert_same_conformers(v1, mol)
        mol.RemoveAllConformers()
        self.assertEqual(mol.GetNumConformers(), 0)

  def test_removals_make_conformers_stale(self):
    mol = ChemV2.Mol(with_conformers("CCO", [0, 1, 2]))
    conf, atom = mol.GetConformer(2), mol.GetAtomWithIdx(2)
    mol.RemoveConformer(50)
    mol.AddConformer(conf, assignId=True)
    self.assertEqual(conf.GetId(), 2)
    # Removing an atom keeps the conformer, without the atom's position.
    positions = conf.GetPositions()
    mol.RemoveAtom(0)
    self.assertEqual(conf.GetPositions().tolist(), positions[1:].tolist())
    self.assertEqual(conf.GetNumAtoms(), 2)
    atom = mol.GetAtomWithIdx(1)
    mol.RemoveConformer(0)
    self.assertEqual(atom.GetIdx(), 1)
    for use in (conf.GetId, conf.GetNumAtoms, conf.GetPositions, conf.Is3D,
                lambda: conf.GetAtomPosition(0), lambda: conf.SetId(3), lambda: conf.Set3D(True),
                lambda: conf.SetAtomPosition(0, [0, 0, 0]),
                lambda: conf.SetPositions(np.zeros(
                  (2, 3))), lambda: mol.AddConformer(conf), lambda: ChemV2.Conformer(conf)):
      with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
        use()
    self.assertNotEqual(conf, mol.GetConformers()[2])
    conf = mol.GetConformer(2)
    self.assertEqual(conf.GetId(), 2)
    mol.RemoveAllConformers()
    with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
      conf.GetId()
    self.assertIs(conf.GetOwningMol(), mol)

  def test_conformers_compare_by_mol_and_index(self):
    mol = ChemV2.Mol(with_conformers("CO", [0, 0]))
    first, second = mol.GetConformers()
    self.assertEqual(first, mol.GetConformer())
    self.assertNotEqual(first, second)
    self.assertNotEqual(first, ChemV2.Mol(mol).GetConformer())
    self.assertNotEqual(first, mol.GetAtomWithIdx(0))
    self.assertEqual(len({first, second, mol.GetConformer()}), 2)

  def test_conformer_keeps_mol_alive(self):
    conf = ChemV2.Mol(with_conformers("CO", [6])).GetConformer()
    new = ChemV2.Conformer(2)
    gc.collect()
    self.assertEqual((conf.GetId(), new.GetId()), (6, 0))
    self.assertEqual(conf.GetOwningMol().GetNumAtoms(), 2)


# Molecules with stereo groups of each type, of atoms and of bonds, and without any.
STEREO_GROUP_SMILES = [
  "C[C@H](F)[C@H](Cl)[C@@H](Br)O |o1:1,&2:3,a:5|",
  "C[C@H](F)[C@H](Cl)[C@@H](Br)O |a:1,&3:3,5|",
  "C[C@H](F)[C@H](Cl)[C@@H](Br)O |o7:1,o2:3,&2:5|",
  "Cc1cccc(O)c1-c1c(C)cccc1F |wU:7.7,&1:7|",
  "C[C@H](F)[C@H](Cl)[C@@H](Br)O",
]


def group_state(group):
  """Returns everything that a v1 or v2 stereo group holds."""
  return (group.GetGroupType(), tuple(atom.GetIdx() for atom in group.GetAtoms()),
          tuple(bond.GetIdx() for bond in group.GetBonds()), group.GetReadId(), group.GetWriteId())


class TestStereoGroups(unittest.TestCase):

  def assert_same_groups(self, v1, mol):
    self.assertEqual([group_state(group) for group in mol.GetStereoGroups()],
                     [group_state(group) for group in v1.GetStereoGroups()])

  def both(self, smi):
    v1 = ChemV1.RWMol(ChemV1.MolFromSmiles(smi))
    return v1, ChemV2.Mol(v1)

  def assert_stale(self, group, mol):
    atoms = ChemV2.StereoGroup.GetAtoms, ChemV2.StereoGroup.GetBonds
    ids = ChemV2.StereoGroup.GetReadId, ChemV2.StereoGroup.GetWriteId
    for use in (*atoms, *ids, ChemV2.StereoGroup.GetGroupType, lambda group: group.SetWriteId(1),
                lambda group: mol.SetStereoGroups([group])):
      with self.assertRaisesRegex(RuntimeError, "Get it from the molecule or create it again"):
        use(group)

  def test_groups_match_v1(self):
    for smi in STEREO_GROUP_SMILES:
      with self.subTest(smiles=smi):
        v1, mol = self.both(smi)
        self.assert_same_groups(v1, mol)
        self.assert_same_groups(mol.ToV1(), mol)
        for group in mol.GetStereoGroups():
          self.assertIsInstance(group.GetAtoms(), tuple)
          self.assertIsInstance(group.GetBonds(), tuple)
          for atom in group.GetAtoms():
            self.assertEqual(atom, mol.GetAtomWithIdx(atom.GetIdx()))
          for bond in group.GetBonds():
            self.assertEqual(bond, mol.GetBondWithIdx(bond.GetIdx()))
    self.assertEqual(ChemV2.MolFromSmiles("CO").GetStereoGroups(), [])

  def test_write_ids_match_v1(self):
    for smi in STEREO_GROUP_SMILES:
      with self.subTest(smiles=smi):
        v1, mol = self.both(smi)
        for molecule in (v1, mol):
          for write_id, group in enumerate(molecule.GetStereoGroups(), 5):
            group.SetWriteId(write_id)
            self.assertEqual(group.GetWriteId(), write_id)
        self.assert_same_groups(v1, mol)
        self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))
        ChemV1.ForwardStereoGroupIds(v1)
        ChemV2.ForwardStereoGroupIds(mol)
        self.assert_same_groups(v1, mol)
        self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))

  def test_created_groups_match_v1(self):
    for args in (([1], ), ([3, 1], ), ((1, 3), ), ([], [2]), ([5], (4, 3)), ([1], [], 6),
                 (np.array([1, 3]), ), ({1}, )):
      with self.subTest(args=args):
        states = []
        for chem, mol in zip((ChemV1, ChemV2), self.both(STEREO_GROUP_SMILES[0])):
          group = chem.CreateStereoGroup(ChemV1.StereoGroupType.STEREO_AND, mol, *args)
          states.append([group_state(group)])
          group.SetWriteId(4)
          states[-1].append(group_state(group))
        self.assertEqual(states[1], states[0])
    v1, mol = self.both("CC")
    group = ChemV2.CreateStereoGroup(stereoGroupType=ChemV2.StereoGroupType.STEREO_OR, mol=mol,
                                     atomIds=iter([0, 1]), bondIds=iter([0]), readId=2)
    self.assertEqual(group_state(group), (ChemV1.StereoGroupType.STEREO_OR, (0, 1), (0, ), 2, 0))

  def test_create_errors_match_v1(self):
    for args in ((), ([], []), ([8], ), ([], [7]), ([1, 1], ), ([1], [2, 3, 2]), ([-1], ),
                 ([1, "text"], ), ([99, "text"], ), ([1.5], )):
      with self.subTest(args=args):
        expected, actual = (outcome(
          chem.CreateStereoGroup, ChemV1.StereoGroupType.STEREO_OR, mol,
          *args) for chem, mol in zip((ChemV1, ChemV2), self.both(STEREO_GROUP_SMILES[0])))
        self.assertIsInstance(expected, tuple)
        self.assertEqual(actual, expected)
    with self.assertRaisesRegex(TypeError, "CreateStereoGroup"):
      ChemV2.CreateStereoGroup(ChemV2.StereoGroupType.STEREO_OR, None, [1])

  def test_set_groups_matches_v1(self):

    def create(chem, mol):
      groups = [
        chem.CreateStereoGroup(ChemV1.StereoGroupType.STEREO_OR, mol, [5, 1], [], 3),
        chem.CreateStereoGroup(ChemV1.StereoGroupType.STEREO_ABSOLUTE, mol, [], [2]),
      ]
      groups[0].SetWriteId(8)
      return groups

    for smi in STEREO_GROUP_SMILES:
      for make_groups in (create, lambda _, mol: mol.GetStereoGroups()[::-1],
                          lambda chem, mol: create(chem, mol) + mol.GetStereoGroups(),
                          lambda _, mol: mol.GetStereoGroups()[:1] * 2, lambda *_: []):
        with self.subTest(smiles=smi):
          v1, mol = self.both(smi)
          expected = outcome(v1.SetStereoGroups, make_groups(ChemV1, v1))
          self.assertEqual(outcome(mol.SetStereoGroups, make_groups(ChemV2, mol)), expected)
          self.assert_same_groups(v1, mol)

  def test_set_copies_a_created_group(self):
    mol = ChemV2.MolFromSmiles("C[C@H](F)Cl")
    group = ChemV2.CreateStereoGroup(ChemV2.StereoGroupType.STEREO_OR, mol, [1])
    mol.SetStereoGroups([group])
    group.SetWriteId(4)
    self.assertEqual((group.GetWriteId(), mol.GetStereoGroups()[0].GetWriteId()), (4, 0))
    mol.SetStereoGroups([group])
    self.assertEqual(mol.GetStereoGroups()[0].GetWriteId(), 4)

  def test_set_errors(self):
    smi = STEREO_GROUP_SMILES[0]
    mol, other = ChemV2.MolFromSmiles(smi), ChemV2.MolFromSmiles(smi)
    expected = [group_state(group) for group in mol.GetStereoGroups()]
    kind = ChemV2.StereoGroupType.STEREO_OR
    for group in (other.GetStereoGroups()[0], ChemV2.CreateStereoGroup(kind, other, [1]),
                  ChemV2.CreateStereoGroup(kind, other, [], [1])):
      with self.assertRaisesRegex(ValueError, "does not belong to this molecule"):
        mol.SetStereoGroups([ChemV2.CreateStereoGroup(kind, mol, [1]), group])
    for groups in (None, [None], ["text"], 5, mol.ToV1().GetStereoGroups()):
      with self.assertRaisesRegex(TypeError, "SetStereoGroups"):
        mol.SetStereoGroups(groups)
    self.assertEqual([group_state(group) for group in mol.GetStereoGroups()], expected)

  def test_replacing_groups_makes_them_stale(self):
    for smi in STEREO_GROUP_SMILES[:4]:
      with self.subTest(smiles=smi):
        mol = ChemV2.MolFromSmiles(smi)
        group = mol.GetStereoGroups()[0]
        created = ChemV2.CreateStereoGroup(ChemV2.StereoGroupType.STEREO_OR, mol, [1])
        mol.InsertMol(ChemV2.MolFromSmiles("CO"))
        expected = group_state(group)
        mol.InsertMol(ChemV2.MolFromSmiles("C[C@H](F)Cl |o1:1|"))
        self.assert_stale(group, mol)
        group = mol.GetStereoGroups()[-1]
        mol.SetStereoGroups(mol.GetStereoGroups()[::-1])
        self.assert_stale(group, mol)
        self.assertNotEqual(group, mol.GetStereoGroups()[-1])
        self.assertEqual(created.GetAtoms(), (mol.GetAtomWithIdx(1), ))
        self.assertIn(expected, [group_state(group) for group in mol.GetStereoGroups()])

  def test_removals(self):
    v1, mol = self.both("C[C@H](F)[C@H](Cl)[C@@H](Br)O |&1:1,o1:3,5|")
    first, second = mol.GetStereoGroups()
    kind = ChemV2.StereoGroupType.STEREO_OR
    atom_group, bond_group = (ChemV2.CreateStereoGroup(kind, mol, *args)
                              for args in (([3], ), ([], [0])))
    for molecule in (v1, mol):
      molecule.RemoveAtom(3)
    self.assertEqual([group_state(group) for group in (first, second)],
                     [group_state(group) for group in v1.GetStereoGroups()])
    self.assertEqual(second.GetAtoms(), (mol.GetAtomWithIdx(4), ))
    for group in (atom_group, bond_group):
      self.assert_stale(group, mol)
    bond_group = ChemV2.CreateStereoGroup(kind, mol, [], [0])
    atoms = mol.GetAtomWithIdx(0), mol.GetAtomWithIdx(1)
    mol.RemoveBond(0, 1)
    self.assert_stale(bond_group, mol)
    self.assertEqual(first.GetAtoms(), atoms[1:])
    mol.RemoveAtom(1)
    for group in (first, second):
      self.assert_stale(group, mol)
    self.assertEqual(len(mol.GetStereoGroups()), 1)

  def test_cleanup_matches_v1(self):
    for smi in STEREO_GROUP_SMILES:
      with self.subTest(smiles=smi):
        v1, mol = self.both(smi)
        for molecule in (v1, mol):
          molecule.GetAtomWithIdx(1).SetChiralTag(ChemV1.ChiralType.CHI_UNSPECIFIED)
          molecule.GetBondWithIdx(7 if molecule.GetNumBonds() > 7 else 0).SetStereo(
            ChemV1.BondStereo.STEREONONE)
        groups = mol.GetStereoGroups()
        ChemV1.CleanupStereoGroups(v1)
        ChemV2.CleanupStereoGroups(mol)
        self.assert_same_groups(v1, mol)
        if len(groups) > len(mol.GetStereoGroups()):
          self.assert_stale(groups[0], mol)

  def test_canonicalize_matches_v1(self):
    for smi in STEREO_GROUP_SMILES:
      with self.subTest(smiles=smi):
        v1, mol = self.both(smi)
        ChemV1.CanonicalizeEnhancedStereo(v1)
        ChemV2.CanonicalizeEnhancedStereo(mol)
        self.assert_same_groups(v1, mol)
        self.assertEqual([atom.GetChiralTag() for atom in mol.GetAtoms()],
                         [atom.GetChiralTag() for atom in v1.GetAtoms()])
        self.assertEqual([bond.GetStereo() for bond in mol.GetBonds()],
                         [bond.GetStereo() for bond in v1.GetBonds()])

  def test_groups_compare_by_mol_and_index(self):
    mol = ChemV2.MolFromSmiles(STEREO_GROUP_SMILES[0])
    first, second, _ = mol.GetStereoGroups()
    self.assertEqual(first, mol.GetStereoGroups()[0])
    self.assertNotEqual(first, second)
    self.assertNotEqual(first, ChemV2.Mol(mol).GetStereoGroups()[0])
    self.assertEqual(len({first, second, mol.GetStereoGroups()[0]}), 2)
    # as in v1, a created group equals only itself
    created, other = (ChemV2.CreateStereoGroup(first.GetGroupType(), mol, [1]) for _ in range(2))
    self.assertEqual(created, created)
    self.assertNotEqual(created, other)
    self.assertNotEqual(created, first)
    self.assertNotEqual(first, created)
    self.assertEqual(len({created, other, first}), 3)

  def test_group_keeps_mol_alive(self):
    groups = ChemV2.MolFromSmiles(STEREO_GROUP_SMILES[0]).GetStereoGroups()
    created = ChemV2.CreateStereoGroup(ChemV2.StereoGroupType.STEREO_OR, ChemV2.MolFromSmiles("CO"),
                                       [1])
    gc.collect()
    self.assertEqual(groups[1].GetAtoms()[0].GetOwningMol().GetNumAtoms(), 8)
    self.assertEqual(created.GetAtoms()[0].GetSymbol(), "O")


# A mol block whose substance groups together have each field.
SUBSTANCE_GROUP_MOL_BLOCK = """
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 6 5 3 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.000000 0.000000 0.000000 0
M  V30 2 C 1.299038 0.750000 0.000000 0
M  V30 3 C 2.598076 -0.000000 0.000000 0
M  V30 4 C 3.897114 0.750000 0.000000 0
M  V30 5 C 5.196152 -0.000000 0.000000 0
M  V30 6 C 6.495191 0.750000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 3 4
M  V30 4 1 4 5
M  V30 5 1 5 6
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 MUL 0 ATOMS=(3 1 2 3) XBONDS=(1 3) CBONDS=(2 1 2) PATOMS=(3 1 2 3) -
M  V30 SUBTYPE=BLO MULT=n CONNECT=HH COMPNO=7 -
M  V30 BRKXYZ=(9 1.0000 3.0000 0 5.0000 7.0000 0 0 0 0) BRKXYZ=(9 2.0000 4.000-
M  V30 0 0 6.0000 8.0000 0 0 0 0) ESTATE=E CSTATE=(1 3) CLASS=DNA -
M  V30 SAP=(3 1 aidx XX) BRKTYP=PAREN
M  V30 2 SUP 0 ATOMS=(3 4 5 6) XBONDS=(1 3) CBONDS=(2 4 5) PATOMS=(3 4 5 6) -
M  V30 PARENT=1 LABEL="TEST LABEL" CSTATE=(4 3 3.0000 4.0000 0) -
M  V30 SAP=(3 4 0 YY)
M  V30 3 DAT 0 FIELDNAME="SAMPLE FIELD NAME" FIELDINFO="SAMPLE FIELD INFO" -
M  V30 FIELDDISP="SAMPLE FIELD DISP" QUERYTYPE=PQ QUERYOP="SAMPLE QUERY OP" -
M  V30 FIELDDATA="SAMPLE DATA FIELD 1" FIELDDATA="SAMPLE DATA FIELD 2" FIELDDA-
M  V30 TA="SAMPLE DATA FIELD 3"
M  V30 END SGROUP
M  V30 END CTAB
M  END
"""

# Mol files in Code/GraphMol/test_data with copolymer, repeating unit, and superatom groups.
SUBSTANCE_GROUP_MOL_FILES = ["sgroups_copolymer.mol", "sgroups_and_remove_atoms_3.mol"]


def substance_group_state(group):
  """Returns everything that a v1 or v2 substance group holds."""
  return {
    "atoms": group.GetAtoms(),
    "parent atoms": group.GetParentAtoms(),
    "bonds": group.GetBonds(),
    "brackets": [[tuple(point) for point in bracket] for bracket in group.GetBrackets()],
    "cstates": [(state.bondIdx, tuple(state.vector)) for state in group.GetCStates()],
    "attach points": [(point.aIdx, point.lvIdx, point.id) for point in group.GetAttachPoints()],
    "properties": group.GetPropsAsDict(),
  }


class TestSubstanceGroups(unittest.TestCase):

  def read(self, file_name=None):
    """Returns a v1 molecule from the file, or from SUBSTANCE_GROUP_MOL_BLOCK, and a v2 copy."""
    if file_name is None:
      v1 = ChemV1.MolFromMolBlock(SUBSTANCE_GROUP_MOL_BLOCK)
    else:
      v1 = ChemV1.MolFromMolFile(
        os.path.join(RDConfig.RDBaseDir, "Code", "GraphMol", "test_data", file_name))
    return ChemV1.RWMol(v1), ChemV2.Mol(v1)

  def assert_same_groups(self, v1, mol):
    self.assertEqual([substance_group_state(group) for group in ChemV2.GetMolSubstanceGroups(mol)],
                     [substance_group_state(group) for group in ChemV1.GetMolSubstanceGroups(v1)])

  def assert_stale(self, group):
    other = ChemV2.MolFromSmiles("CCCCCCCCCC")
    for use in (substance_group_state, ChemV2.SubstanceGroup.GetIndexInMol,
                ChemV2.SubstanceGroup.ClearBrackets, lambda group: group.SetAtoms([0]),
                lambda group: group.HasProp("TYPE"), lambda group: group.SetProp("TYPE", "GEN"),
                lambda group: group.ClearProp("TYPE"), lambda group: group.GetPropNames(),
                lambda group: ChemV2.AddMolSubstanceGroup(other, group)):
      with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
        use(group)
    self.assertEqual(ChemV2.GetMolSubstanceGroups(other), [])

  def test_groups_match_v1(self):
    for file_name in (None, *SUBSTANCE_GROUP_MOL_FILES):
      with self.subTest(file=file_name):
        v1, mol = self.read(file_name)
        self.assert_same_groups(v1, mol)
        self.assert_same_groups(mol.ToV1(), mol)
        for index, copied in enumerate(ChemV2.GetMolSubstanceGroups(mol)):
          group = ChemV2.GetMolSubstanceGroupWithIdx(mol, index)
          self.assertEqual(substance_group_state(group), substance_group_state(copied))
          self.assertEqual(group.GetIndexInMol(), index)
          for value in (group, copied):
            self.assertIs(value.GetOwningMol(), mol)
            self.assertIsInstance(value.GetAtoms(), list)
            self.assertIsInstance(value.GetBrackets(), tuple)
            self.assertIsInstance(value.GetCStates(), tuple)
            self.assertIsInstance(value.GetAttachPoints(), tuple)
    self.assertEqual(ChemV2.GetMolSubstanceGroups(ChemV2.MolFromSmiles("CO")), [])

  def test_sample_has_each_field(self):
    states = [
      substance_group_state(group) for group in ChemV2.GetMolSubstanceGroups(self.read()[1])
    ]
    for field in states[0]:
      self.assertTrue(any(state[field] for state in states), field)

  def test_copies_do_not_change_the_mol(self):
    _, mol = self.read()
    expected = [substance_group_state(group) for group in ChemV2.GetMolSubstanceGroups(mol)]
    for group in ChemV2.GetMolSubstanceGroups(mol):
      group.SetAtoms([0])
      group.SetProp("TYPE", "GEN")
      group.ClearBrackets()
      self.assertEqual((group.GetAtoms(), group.GetProp("TYPE"), group.GetBrackets()),
                       ([0], "GEN", ()))
    self.assertEqual([substance_group_state(group) for group in ChemV2.GetMolSubstanceGroups(mol)],
                     expected)

  def test_create_and_edit_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CCOC")
    mol = ChemV2.Mol(v1)
    for chem, molecule in ((ChemV1, v1), (ChemV2, mol)):
      group = chem.CreateMolSubstanceGroup(mol=molecule, type="SRU")
      self.assertEqual((group.GetProp("TYPE"), group.GetIndexInMol()), ("SRU", 0))
      group.AddAtomWithIdx(idx=1)
      group.AddAtomWithIdx(2)
      group.AddParentAtomWithIdx(idx=2)
      group.AddBondWithIdx(idx=0)
      group.AddBondWithIdx(2)
      group.AddBracket(pts=(Point3D(1, 2, 3), Point3D(4, 5, 6)))
      group.AddBracket([Point3D(1, 2, 3), Point3D(4, 5, 6), Point3D(7, 8, 9)])
      group.AddCState(bondIdx=2, vector=Point3D(1, 2, 3))
      group.AddAttachPoint(aIdx=1, lvIdx=0, idStr="1")
      group.AddAttachPoint(2, -1, "")
      data = chem.CreateMolDataSubstanceGroup(mol=molecule, fieldName="pKa", value="4.5")
      data.SetAtoms(iterable=(3, 1))
      data.SetParentAtoms(iterable=iter([0, 2]))
      data.SetBonds(iterable=np.array([1, 0]))
      self.assertEqual(data.GetIndexInMol(), 1)
    self.assert_same_groups(v1, mol)
    self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))
    for chem, molecule in ((ChemV1, v1), (ChemV2, mol)):
      group = chem.GetMolSubstanceGroupWithIdx(mol=molecule, idx=0)
      group.ClearBrackets()
      group.ClearCStates()
      group.ClearAttachPoints()
    self.assert_same_groups(v1, mol)
    state = substance_group_state(ChemV2.GetMolSubstanceGroupWithIdx(mol, 0))
    self.assertFalse(state["brackets"] or state["cstates"] or state["attach points"])

  def test_bookmarks_match_v1(self):
    v1 = ChemV1.RWMol(ChemV1.MolFromSmiles("CCOC"))
    mol = ChemV2.Mol(v1)
    for chem, molecule in ((ChemV1, v1), (ChemV2, mol)):
      group = chem.CreateMolSubstanceGroup(molecule, "GEN")
      for name in ("AddAtomWithBookmark", "AddParentAtomWithBookmark", "AddBondWithBookmark"):
        with self.assertRaisesRegex(RuntimeError, "bookmark not found"):
          getattr(group, name)(mark=3)

  def test_errors_match_v1(self):
    calls = [
      ("AddAtomWithIdx", 9),
      ("AddBondWithIdx", 9),
      ("AddParentAtomWithIdx", 0),
      ("AddParentAtomWithIdx", 9),
      ("AddCState", 1, Point3D()),
      ("AddBracket", []),
      ("AddBracket", [Point3D()] * 4),
      ("AddBracket", [1, 2]),
      ("AddBracket", 5),
      ("SetAtoms", [0, 9]),
      ("SetAtoms", [-1]),
      ("SetAtoms", ["text"]),
      ("SetAtoms", 3),
      ("SetParentAtoms", [9]),
      ("SetBonds", [9]),
      ("GetProp", "missing"),
    ]
    v1 = ChemV1.MolFromSmiles("CCOC")
    mol = ChemV2.Mol(v1)
    groups = []
    for chem, molecule in ((ChemV1, v1), (ChemV2, mol)):
      groups.append(chem.CreateMolSubstanceGroup(molecule, "SRU"))
      groups[-1].SetAtoms([1, 2])
      groups[-1].SetBonds([0, 1, 2])
    for name, *args in calls:
      with self.subTest(name=name, args=args):
        expected, actual = (outcome(getattr(group, name), *args) for group in groups)
        self.assertIsInstance(expected, tuple)
        self.assertEqual(actual, expected)
    for group in groups:
      group.SetBonds([])
      with self.assertRaisesRegex(RuntimeError, "no bonds"):
        group.AddCState(0, Point3D())
    self.assert_same_groups(v1, mol)
    self.assertEqual(outcome(ChemV2.GetMolSubstanceGroupWithIdx, mol, 5),
                     outcome(ChemV1.GetMolSubstanceGroupWithIdx, v1, 5))
    with self.assertRaisesRegex(TypeError, "GetMolSubstanceGroupWithIdx"):
      ChemV2.GetMolSubstanceGroupWithIdx(mol, -1)
    copies = ChemV1.GetMolSubstanceGroups(v1), ChemV2.GetMolSubstanceGroups(mol)
    self.assertEqual(outcome(copies[1][0].GetIndexInMol), outcome(copies[0][0].GetIndexInMol))

  def test_properties_match_v1(self):
    v1, mol = self.read()
    v1_group, group = (chem.GetMolSubstanceGroupWithIdx(molecule, 0)
                       for chem, molecule in ((ChemV1, v1), (ChemV2, mol)))
    for target in (v1_group, group):
      target.SetProp("string", "1.5")
      target.SetProp(key="computed", val="text", computed=True)
      target.SetIntProp(key="int", val=-3)
      target.SetUnsignedProp(key="unsigned", val=4000000000)
      target.SetDoubleProp(key="double", val=2.5)
      target.SetBoolProp(key="bool", val=True)
      target.SetProp("_private", "text")
      target.SetIntProp("removed", 1, True)
      target.ClearProp(key="removed")
      target.ClearProp("missing")
    for private, computed in itertools.product((True, False), repeat=2):
      self.assertEqual(sorted(group.GetPropNames(private, computed)),
                       sorted(v1_group.GetPropNames(private, computed)))
      self.assertEqual(group.GetPropsAsDict(private, computed),
                       v1_group.GetPropsAsDict(private, computed))
    self.assertEqual(sorted(group.GetPropNames()), sorted(v1_group.GetPropNames()))
    self.assertEqual(group.GetPropsAsDict(), v1_group.GetPropsAsDict())
    self.assertEqual(group.GetPropsAsDict(autoConvertStrings=False),
                     v1_group.GetPropsAsDict(autoConvertStrings=False))
    names = [*v1_group.GetPropNames(True, True), "missing"]
    for name in names:
      self.assertEqual(group.HasProp(name), v1_group.HasProp(name))
      for getter in ("GetProp", "GetIntProp", "GetUnsignedProp", "GetDoubleProp", "GetBoolProp",
                     "GetUnsignedVectProp", "GetStringVectProp"):
        with self.subTest(name=name, getter=getter):
          expected = outcome(getattr(v1_group, getter), name)
          actual = outcome(getattr(group, getter), name)
          if isinstance(expected, tuple) and expected[0] is RuntimeError:
            # v1's atoms raise ValueError with the same reason
            self.assertIs(actual[0], ValueError)
            self.assertTrue(actual[1].endswith(f"reason: {expected[1]}"), actual[1])
          elif isinstance(expected, tuple):
            self.assertEqual(actual[0], expected[0])
          else:
            self.assertEqual(actual, expected)
            self.assertIs(type(actual), type(expected))
      self.assertEqual(outcome(group.GetProp, name, autoConvert=True),
                       outcome(v1_group.GetProp, name, autoConvert=True))
    for getter in ("GetProp", "GetIntProp", "GetUnsignedProp", "GetDoubleProp", "GetBoolProp"):
      self.assertEqual(getattr(group, getter)("missing", default=7), 7)

  def test_add_copies_groups(self):
    v1, mol = self.read()
    v1_target, target = ChemV1.RWMol(v1), ChemV2.Mol(mol)
    for chem, source, molecule in ((ChemV1, v1, v1_target), (ChemV2, mol, target)):
      groups = chem.GetMolSubstanceGroups(molecule)
      chem.ClearMolSubstanceGroups(mol=molecule)
      self.assertEqual(chem.GetMolSubstanceGroups(molecule), [])
      added = chem.AddMolSubstanceGroup(mol=molecule, sgroup=groups[2])
      added.SetProp("TYPE", "GEN")
      self.assertEqual((groups[2].GetProp("TYPE") == "GEN", added.GetIndexInMol()), (False, 0))
      added = chem.AddMolSubstanceGroup(molecule, chem.GetMolSubstanceGroupWithIdx(source, 1))
      self.assertEqual(added.GetIndexInMol(), 1)
      self.assertEqual(added.GetOwningMol().GetNumAtoms(), source.GetNumAtoms())
      chem.AddMolSubstanceGroup(molecule, added)
    self.assert_same_groups(v1_target, target)
    self.assertEqual(len(ChemV2.GetMolSubstanceGroups(target)), 3)
    self.assertEqual(ChemV2.GetMolSubstanceGroupWithIdx(mol, 1).GetOwningMol(), mol)

  def test_add_checks_atoms_and_bonds(self):
    source = ChemV2.MolFromSmiles("CCCC")
    small = ChemV2.MolFromSmiles("CC")

    def add_parent(group):
      group.SetAtoms([3])
      group.AddParentAtomWithIdx(3)
      group.SetAtoms([])

    def add_state(group):
      group.SetAtoms([0])
      group.SetBonds([0])
      group.AddCState(0, Point3D())

    for edit, message in ((lambda group: group.SetAtoms([0, 2]), "Atom index 2 is out of range"),
                          (add_parent, "Atom index 3 is out of range"),
                          (lambda group: group.SetBonds([0, 1]), "Bond index 1 is out of range"),
                          (lambda group: group.AddAttachPoint(2, -1, ""), "Atom index 2 is out"),
                          (lambda group: group.AddAttachPoint(0, 3, ""), "Atom index 3 is out")):
      group = ChemV2.CreateMolSubstanceGroup(source, "GEN")
      edit(group)
      with self.assertRaisesRegex(ValueError, message):
        ChemV2.AddMolSubstanceGroup(small, group)
      self.assertEqual(ChemV2.GetMolSubstanceGroups(small), [])
    group = ChemV2.CreateMolSubstanceGroup(source, "GEN")
    add_state(group)
    group.AddAttachPoint(1, -1, "")
    ChemV2.AddMolSubstanceGroup(small, group)
    with self.assertRaisesRegex(ValueError, "Bond index 0 is out of range|Atom index"):
      ChemV2.AddMolSubstanceGroup(ChemV2.MolFromSmiles("C.C"), group)

  def test_removals(self):
    v1, mol = self.read("sgroups_and_remove_atoms_3.mol")
    ChemV1.CreateMolDataSubstanceGroup(v1, "name", "value").SetAtoms([0])
    ChemV2.CreateMolDataSubstanceGroup(mol, "name", "value").SetAtoms([0])
    first, second = (ChemV2.GetMolSubstanceGroupWithIdx(mol, index) for index in range(2))
    copied = ChemV2.GetMolSubstanceGroups(mol)[0]
    expected = substance_group_state(copied)
    ChemV2.CreateMolSubstanceGroup(mol, "GEN")
    ChemV1.CreateMolSubstanceGroup(v1, "GEN")
    self.assertEqual(substance_group_state(first), expected)
    for molecule in (v1, mol):
      molecule.RemoveAtom(2)  # which neither group has
    self.assert_same_groups(v1, mol)
    self.assertEqual(substance_group_state(first),
                     substance_group_state(ChemV2.GetMolSubstanceGroups(mol)[0]))
    self.assertEqual(second.GetAtoms(), [0])
    for molecule in (v1, mol):
      molecule.RemoveAtom(0)
    self.assert_same_groups(v1, mol)
    self.assert_stale(first)
    self.assert_stale(second)
    self.assertEqual(substance_group_state(copied), expected)
    group = ChemV2.GetMolSubstanceGroupWithIdx(mol, 0)
    ChemV2.ClearMolSubstanceGroups(mol)
    self.assert_stale(group)

  def test_groups_compare_by_mol_and_index(self):
    _, mol = self.read()
    first, second = (ChemV2.GetMolSubstanceGroupWithIdx(mol, index) for index in range(2))
    self.assertEqual(first, ChemV2.GetMolSubstanceGroupWithIdx(mol, 0))
    self.assertNotEqual(first, second)
    self.assertNotEqual(first, ChemV2.GetMolSubstanceGroupWithIdx(ChemV2.Mol(mol), 0))
    self.assertEqual(len({first, second, ChemV2.GetMolSubstanceGroupWithIdx(mol, 0)}), 2)
    # as in v1, a copy equals only itself
    copied, other = (ChemV2.GetMolSubstanceGroups(mol)[0] for _ in range(2))
    self.assertEqual(copied, copied)
    self.assertNotEqual(copied, other)
    self.assertNotEqual(copied, first)
    self.assertNotEqual(first, copied)
    self.assertEqual(len({copied, other, first}), 3)

  def test_group_keeps_mol_alive(self):
    group = ChemV2.CreateMolSubstanceGroup(ChemV2.MolFromSmiles("CO"), "GEN")
    copied = ChemV2.GetMolSubstanceGroups(ChemV2.MolFromSmiles("CO |SgD:1:a:b::::|"))[0]
    gc.collect()
    group.AddAtomWithIdx(1)
    copied.AddAtomWithIdx(0)
    self.assertEqual((group.GetAtoms(), copied.GetAtoms()), ([1], [1, 0]))
    self.assertEqual(group.GetOwningMol().GetNumAtoms(), 2)

  def test_default_fields(self):
    self.assertEqual(ChemV2.SubstanceGroupCState().bondIdx, 0)
    self.assertEqual(ChemV2.SubstanceGroupAttach().id, "")


class TestParsing(unittest.TestCase):

  CXSMILES = [
    "C[C@H](F)Cl |&1:1|",
    "CCO |(0,0,0;1.5,0,0;2,1.2,0.5)|",
    "CCN |$C_a;;N_b$|",
    "CCO |SgD:2:PieceName:Value::::|",
    "CCO ethanol",
  ]

  def test_matches_v1(self):
    without_hs = ChemV1.SmilesParserParams()
    without_hs.removeHs = False
    for smi in SMILES + self.CXSMILES + ["[H]C([H])C"]:
      for args in ((), (False, ), (without_hs, )):
        with self.subTest(smiles=smi, args=args):
          mol = ChemV2.MolFromSmiles(smi, *args)
          self.assertIsInstance(mol, ChemV2.Mol)
          with legacy_stereo(False):
            expected = ChemV1.MolFromSmiles(smi, *args)
          self.assertEqual(ChemV1.MolToCXSmiles(mol.ToV1()), ChemV1.MolToCXSmiles(expected))
          if args != (False, ):  # unsanitized atoms have no hydrogen counts
            self.assertEqual(describe(mol), describe(expected))

  def test_stereo_has_no_legacy_mode(self):
    """v2 perceives stereo as v1 does without legacy mode, whatever v1's switch says."""
    without_hs = ChemV1.SmilesParserParams()
    without_hs.removeHs = False
    for smi in STEREO_SMILES + SMILES + self.CXSMILES + ["C[C@H](N)C(=O)O"]:
      for args in ((), (without_hs, )):
        with self.subTest(smiles=smi, args=args):
          with legacy_stereo(False):
            expected = ChemV1.MolFromSmiles(smi, *args)
          for legacy in (False, True):
            with self.subTest(legacy=legacy):
              with legacy_stereo(legacy):
                mol = ChemV2.MolFromSmiles(smi, *args).ToV1()
              self.assertEqual(describe_stereo(mol), describe_stereo(expected))
              self.assertEqual(atom_props(mol), atom_props(expected))

  def test_params_match_v1(self):
    cases = [
      ("sanitize", False, "c1cccc1"),
      ("removeHs", False, "[H]C([H])C"),
      ("parseName", False, "CCO ethanol"),
      ("allowCXSMILES", False, "CO |(0,0,0;1.4,0,0)|"),
      ("strictCXSMILES", False, "CC |foo|"),
    ]
    with rdBase.BlockLogs():
      for field, value, smi in cases:
        with self.subTest(field=field, smiles=smi):
          params = ChemV1.SmilesParserParams()
          setattr(params, field, value)
          expected = ChemV1.MolFromSmiles(smi, params)
          mol = ChemV2.MolFromSmiles(smi, params)
          if expected is None:
            self.assertIsNone(mol)
            continue
          v1 = mol.ToV1()
          self.assertEqual(ChemV1.MolToCXSmiles(v1), ChemV1.MolToCXSmiles(expected))
          self.assertEqual(v1.GetPropsAsDict(includePrivate=True),
                           expected.GetPropsAsDict(includePrivate=True))
          self.assertEqual(v1.GetNumConformers(), expected.GetNumConformers())

  def test_name_and_replacements(self):
    self.assertEqual(ChemV2.MolFromSmiles("CCO ethanol").ToV1().GetProp("_Name"), "ethanol")
    mol = ChemV2.MolFromSmiles("CC{Q}C", replacements={"{Q}": "OCCO"})
    self.assertEqual(ChemV1.MolToSmiles(mol.ToV1()), "CCOCCOC")

  def test_failures_return_none(self):
    params = ChemV1.SmilesParserParams()
    params.strictCXSMILES = False
    with rdBase.BlockLogs():
      for smi in ("C1CC", "c1cccc1", "CN(C)(C)C", "CC |foo|"):
        with self.subTest(smiles=smi):
          self.assertIsNone(ChemV2.MolFromSmiles(smi))
      self.assertEqual(ChemV2.MolFromSmiles("CC |foo|", params).GetNumAtoms(), 2)

  MOL_BLOCK_SMILES = [
    "C[C@H](F)Cl |&1:1|",
    "[H]C([H])[C@@H](F)/C=C/C",
    "CCO |SgD:2:PieceName:Value::::|",
    "c1ccccc1[N+](=O)[O-]",
    "[13CH3][C@@H](C#N)C=CC",
    "CO* |$;;Q_e$|",
  ]

  def mol_blocks(self):
    """Yields each molecule's V2000 and V3000 blocks, flat and with 3D coordinates."""
    generator = random.Random(0xF00D)
    for smi in STEREO_SMILES + SMILES + self.MOL_BLOCK_SMILES:
      params = ChemV1.SmilesParserParams()
      params.removeHs = False
      mol = ChemV1.MolFromSmiles(smi, params)
      flat = ChemV1.Mol(mol)
      rdDepictor.Compute2DCoords(flat)
      add_random_conformer(mol, generator, 0, is_3d=True)
      for molecule, force_v3000 in itertools.product((flat, mol), (False, True)):
        yield smi, ChemV1.MolToMolBlock(molecule, forceV3000=force_v3000)

  def test_mol_from_mol_block_matches_v1(self):
    for (smi, block), (sanitize, remove_hs), legacy in itertools.product(
        self.mol_blocks(), ((True, True), (True, False), (False, False)), (False, True)):
      with self.subTest(smiles=smi, sanitize=sanitize, removeHs=remove_hs, legacy=legacy):
        with legacy_stereo(False):
          expected = ChemV1.MolFromMolBlock(block, sanitize=sanitize, removeHs=remove_hs)
        with legacy_stereo(legacy):
          mol = ChemV2.MolFromMolBlock(block, sanitize=sanitize, removeHs=remove_hs)
        self.assertIsInstance(mol, ChemV2.Mol)
        v1 = mol.ToV1()
        self.assertEqual(describe_stereo(v1), describe_stereo(expected))
        self.assertEqual(atom_props(v1), atom_props(expected))
        self.assertEqual(ChemV1.MolToCXSmiles(v1), ChemV1.MolToCXSmiles(expected))

  def test_parsers_take_bytes(self):
    for args in ((), (ChemV1.SmilesParserParams(), )):
      with self.subTest(parser="SMILES", arguments=args):
        mol = ChemV2.MolFromSmiles("C[C@H](F)Cl".encode(), *args)
        self.assertEqual(ChemV2.MolToSmiles(mol), "C[C@H](F)Cl")
    for args in ((), (ChemV1.SmartsParserParams(), )):
      with self.subTest(parser="SMARTS", arguments=args):
        query = ChemV2.MolFromSmarts("[#6]O".encode(), *args)
        self.assertEqual(ChemV1.MolToSmarts(query.ToV1()), "[#6]O")

  def test_mol_from_mol_block_takes_bytes(self):
    block = ChemV1.MolToMolBlock(ChemV1.MolFromSmiles("CCO"))
    self.assertEqual(ChemV2.MolToSmiles(ChemV2.MolFromMolBlock(block.encode())), "CCO")

  def test_mol_from_mol_block_failures_match_v1(self):
    block = ChemV1.MolToMolBlock(ChemV1.MolFromSmiles("CCO"))
    bad_valence = ChemV1.MolFromSmiles("CN(C)(C)C", sanitize=False)
    blocks = (
      ("empty", ""),
      ("cut off", block[:len(block) // 2]),
      ("bad version", block.replace("V2000", "V2001")),
      ("bad valence", ChemV1.MolToMolBlock(bad_valence, kekulize=False)),
    )
    options = ({}, {"sanitize": False}, {"strictParsing": False})
    read = set()
    with rdBase.BlockLogs():
      for (name, text), kwargs in itertools.product(blocks, options):
        with self.subTest(block=name, **kwargs):
          expected = ChemV1.MolFromMolBlock(text, **kwargs)
          self.assertEqual(ChemV2.MolFromMolBlock(text, **kwargs) is None, expected is None)
          if expected is not None:
            read.add((name, *kwargs))
    self.assertEqual(read, {("bad version", "strictParsing"), ("bad valence", "sanitize")})

  def test_mol_from_mol_block_logs_why_it_failed(self):
    self.addCleanup(rdBase.LogToCppStreams)
    rdBase.LogToPythonLogger()
    with self.assertLogs("rdkit", logging.WARNING) as logs:
      self.assertIsNone(ChemV2.MolFromMolBlock("name\n\n\n0"))
    self.assertIn("Counts line too short", "".join(logs.output))

  def test_mol_from_mol_file_matches_v1(self):
    with tempfile.TemporaryDirectory() as directory:
      filename = os.path.join(directory, "test.mol")
      ChemV1.MolToMolFile(ChemV1.MolFromSmiles("C[C@H](F)Cl"), filename)
      for kwargs in ({}, {"sanitize": False}, {"removeHs": False}, {"strictParsing": False}):
        with self.subTest(**kwargs):
          with legacy_stereo(False):
            expected = ChemV1.MolFromMolFile(filename, **kwargs)
          self.assertEqual(ChemV2.MolToSmiles(ChemV2.MolFromMolFile(filename, **kwargs)),
                           ChemV1.MolToSmiles(expected))
      missing = os.path.join(directory, "missing.mol")
      for module in (ChemV1, ChemV2):
        with self.assertRaisesRegex(OSError, f"Bad input file {re.escape(missing)}"):
          module.MolFromMolFile(missing)

  def test_queries(self):
    for smi in ("C~C", "CO* |$;;star_e$|", "CC* |$;;Q_e$|"):
      with self.subTest(smiles=smi):
        self.assertEqual(ChemV1.MolToCXSmarts(ChemV2.MolFromSmiles(smi).ToV1()),
                         ChemV1.MolToCXSmarts(ChemV1.MolFromSmiles(smi)))


SD_FILES = pathlib.Path(RDConfig.RDBaseDir) / "Code/GraphMol/FileParsers/test_data"


def describe_record(mol):
  """Returns a v1 or v2 molecule's stereo, atoms, CXSMILES, and properties, or None for None."""
  if mol is None:
    return None
  if isinstance(mol, ChemV2.Mol):
    mol = mol.ToV1()
  return (describe_stereo(mol), atom_props(mol), ChemV1.MolToCXSmiles(mol), mol.GetPropsAsDict())


def record_outcome(function):
  """Returns describe_record of the function's result, or the error it raises."""
  try:
    res = function()
  except Exception as error:
    return type(error), str(error)
  return res if isinstance(res, (str, int)) else describe_record(res)


class TestSDFiles(unittest.TestCase):
  """v2's SD file suppliers against v1's without legacy modes."""

  FILES = ("NCI_aids_few", "good_bad_good_bad", "earlyEOF", "esters_end", "sdErrors1", "sdErrors2",
           "sdErrors3", "sdErrors4", "SkipLines", "empty", "missingCR", "strictLax1", "strictLax2",
           "BlankPropLines", "m_with_enh_stereo")
  OPTIONS = ({}, {"sanitize": False}, {"removeHs": False}, {"strictParsing": False})

  def setUp(self):
    for context in (legacy_stereo(False), rdBase.BlockLogs()):
      context.__enter__()
      self.addCleanup(context.__exit__, None, None, None)

  def records(self, count):
    """Returns SD records named by number, every tenth of which cannot be sanitized."""
    good = ChemV1.MolFromSmiles("CCO")
    bad = ChemV1.MolFromSmiles("CN(C)(C)C", sanitize=False)
    res = []
    for i in range(count):
      mol = bad if i % 10 == 9 else good
      block = ChemV1.MolToMolBlock(mol, kekulize=False)
      res.append(f"{block}>  <number>\n{i}\n\n$$$$\n")
    return res

  def read_all(self, supplier):
    """Returns the outcome of every next(supplier) until it stops."""
    res = []
    while True:
      try:
        res.append(describe_record(next(supplier)))
      except StopIteration:
        return res

  def test_suppliers_match_v1(self):
    for name, options in itertools.product(self.FILES, self.OPTIONS):
      path = str(SD_FILES / f"{name}.sdf")
      for supplier in ("SDMolSupplier", "ForwardSDMolSupplier"):
        with self.subTest(file=name, supplier=supplier, **options):
          v1 = getattr(ChemV1, supplier)(path, **options)
          v2 = getattr(ChemV2, supplier)(path, **options)
          self.assertEqual(self.read_all(v2), self.read_all(v1))
          self.assertEqual(v2.atEnd(), v1.atEnd())
      with self.subTest(file=name, supplier="file object", **options):
        with open(path, "rb") as v1_file, open(path, "rb") as v2_file:
          v1 = ChemV1.ForwardSDMolSupplier(v1_file, **options)
          v2 = ChemV2.ForwardSDMolSupplier(v2_file, **options)
          self.assertEqual(self.read_all(v2), self.read_all(v1))
          self.assertEqual(v2.GetEOFHitOnRead(), v1.GetEOFHitOnRead())

  def test_random_access_matches_v1(self):
    for name in self.FILES:
      path = str(SD_FILES / f"{name}.sdf")
      v1 = ChemV1.SDMolSupplier(path)
      v2 = ChemV2.SDMolSupplier(path)
      with self.subTest(file=name):
        self.assertEqual(len(v2), len(v1))
        for idx in range(-len(v1) - 1, len(v1) + 1):
          self.assertEqual(record_outcome(lambda: v2[idx]), record_outcome(lambda: v1[idx]), idx)
          self.assertEqual(v2.atEnd(), v1.atEnd())
        for idx in range(len(v1) + 1):
          self.assertEqual(record_outcome(lambda: v2.GetItemText(idx)),
                           record_outcome(lambda: v1.GetItemText(idx)), idx)

  def test_iterating_starts_over(self):
    supplier = ChemV2.SDMolSupplier()
    supplier.SetData("".join(self.records(3)))
    self.assertIs(iter(supplier), supplier)
    next(supplier)
    self.assertEqual([mol.GetProp("number") for mol in supplier], ["0", "1", "2"])
    self.assertTrue(supplier.atEnd())
    supplier.reset()
    self.assertFalse(supplier.atEnd())
    self.assertEqual(next(supplier).GetProp("number"), "0")

  def test_set_data(self):
    data = "".join(self.records(2))
    supplier = ChemV2.SDMolSupplier()
    for text in (data, data.encode()):
      supplier.SetData(text, removeHs=False)
      self.assertEqual([mol.GetProp("number") for mol in supplier], ["0", "1"])

  def test_set_stream_indices(self):
    records = self.records(4)
    starts = [0, *itertools.accumulate(map(len, records))]
    supplier = ChemV2.SDMolSupplier()
    supplier.SetData("".join(records))
    supplier._SetStreamIndices([starts[1], starts[3]])
    self.assertEqual(len(supplier), 2)
    self.assertEqual([mol.GetProp("number") for mol in supplier], ["1", "3"])

  def test_property_lists(self):
    data = self.records(1)[0].replace("$$$$", ">  <atom.iprop.rank>\n3 n/a 1\n\n$$$$")
    supplier = ChemV2.SDMolSupplier()
    for process in (True, False):
      supplier.SetData(data)
      supplier.SetProcessPropertyLists(process)
      self.assertEqual(supplier.GetProcessPropertyLists(), process)
      ranks = [dict(atom.GetPropsAsDict()).get("rank") for atom in supplier[0].GetAtoms()]
      self.assertEqual(ranks, [3, None, 1] if process else [None] * 3)
      forward = ChemV2.ForwardSDMolSupplier(io.BytesIO(data.encode()))
      forward.SetProcessPropertyLists(process)
      self.assertEqual(forward.GetProcessPropertyLists(), process)
      self.assertEqual(next(forward).GetAtomWithIdx(0).HasProp("rank"), process)

  def test_opening(self):
    path = SD_FILES / "esters_end.sdf"
    for supplier in (ChemV2.SDMolSupplier, ChemV2.ForwardSDMolSupplier):
      with self.subTest(supplier=supplier.__name__):
        self.assertIsNotNone(next(supplier(path)))
        with self.assertRaisesRegex(OSError, "Bad input file /missing.sdf"):
          supplier("/missing.sdf")
    with self.assertRaisesRegex(ValueError, "Need a binary mode file object"):
      ChemV2.ForwardSDMolSupplier(io.StringIO(path.read_text()))

  def test_closing(self):
    path = str(SD_FILES / "esters_end.sdf")
    for supplier in (ChemV2.SDMolSupplier(path), ChemV2.ForwardSDMolSupplier(path),
                     ChemV2.ForwardSDMolSupplier(io.BytesIO("".join(self.records(2)).encode()))):
      with supplier as opened:
        self.assertIs(opened, supplier)
        self.assertIsNotNone(next(opened))
      with self.assertRaisesRegex(RuntimeError, "no stream"):
        next(supplier)

  def test_compressed_file(self):
    data = io.BytesIO(gzip.compress("".join(self.records(3)).encode()))
    with gzip.open(data) as file:
      numbers = [mol.GetProp("number") for mol in ChemV2.ForwardSDMolSupplier(file)]
    self.assertEqual(numbers, ["0", "1", "2"])

  def test_error_in_python_file_raises(self):

    class Failing(io.BytesIO):
      """Fails to read past the first buffers."""

      def read(self, size=-1):
        if self.tell() > 2000:
          raise OSError("disk failure")
        return super().read(size)

    supplier = ChemV2.ForwardSDMolSupplier(Failing("".join(self.records(20)).encode()))
    read = 0
    with self.assertRaisesRegex(OSError, "disk failure"):
      for mol in supplier:
        self.assertIsNotNone(mol)
        read += 1
    self.assertGreater(read, 0)
    self.assertEqual(list(supplier), [])
    with self.assertRaisesRegex(ValueError, "has no 'read' attribute"):
      next(ChemV2.ForwardSDMolSupplier(5))

  def test_threads_share_a_supplier(self):
    count = 400
    data = "".join(self.records(count)).encode()
    compressed = gzip.compress(data)
    expected = sorted(str(i) for i in range(count) if i % 10 != 9)

    def read(supplier):
      res = []
      while True:
        try:
          mol = next(supplier)
        except StopIteration:
          return res
        res.append(mol.GetProp("number") if mol is not None else None)

    with tempfile.TemporaryDirectory() as directory, ThreadPoolExecutor(4) as pool:
      path = os.path.join(directory, "test.sdf")
      with open(path, "wb") as file:
        file.write(data)
      suppliers = {
        "random access": ChemV2.SDMolSupplier(path),
        "forward": ChemV2.ForwardSDMolSupplier(path),
        # Reads with Python code, which lets go of the GIL.
        "compressed": ChemV2.ForwardSDMolSupplier(gzip.open(io.BytesIO(compressed))),
      }
      for name, supplier in suppliers.items():
        with self.subTest(supplier=name):
          numbers = [n for part in pool.map(read, [supplier] * 4) for n in part]
          self.assertEqual(sorted(n for n in numbers if n is not None), expected)
          self.assertEqual(numbers.count(None), count // 10)
      supplier = ChemV2.SDMolSupplier(path)
      by_index = pool.map(lambda idx: supplier[idx], range(count))
      for idx, mol in enumerate(by_index):
        if idx % 10 == 9:
          self.assertIsNone(mol)
        else:
          self.assertEqual(mol.GetProp("number"), str(idx))

  def test_threads_log_to_python(self):
    """A thread that logs a bad record to Python needs the GIL that others wait with."""
    self.addCleanup(rdBase.LogToCppStreams)
    rdBase.LogToPythonLogger()
    rdBase.EnableLog("rdApp.error")
    data = "".join(record for record in self.records(200)[9::10]) * 5
    supplier = ChemV2.SDMolSupplier()
    supplier.SetData(data)
    with self.assertLogs("rdkit", logging.ERROR), ThreadPoolExecutor(4) as pool:
      self.assertEqual(set(pool.map(lambda idx: supplier[idx], range(100))), {None})


SMARTS = [
  "*",
  "[#6]~[#7,#8]",
  "c:c-!@c",
  "[D3]~[D1]",
  "[r5,r6]1~*~*~*~*~1",
  "[R2]@[R2]",
  "[$(CO),$(CN)]",
  "[C;!$(C=O)]",
  "[$(C[$(O[$(C=O)])])]",
  "C[C@H](N)C(=O)O",
  "F/C=C/F",
  "O=C.O",
  "[Xe]",
]

SEARCH_METHODS = ("HasSubstructMatch", "GetSubstructMatch", "GetSubstructMatches")


def search_params(**fields):
  """Returns a ChemV1.SubstructMatchParameters with the fields given."""
  params = ChemV1.SubstructMatchParameters()
  for field, value in fields.items():
    setattr(params, field, value)
  return params


class TestSubstructure(unittest.TestCase):

  def assert_matches_v1(self, mol, query, *args, **kwargs):
    """Checks each search method against v1 and returns v1's GetSubstructMatches."""
    for method in SEARCH_METHODS:
      expected = getattr(mol, method)(query, *args, **kwargs)
      self.assertEqual(
        getattr(ChemV2.Mol(mol), method)(ChemV2.Mol(query), *args, **kwargs), expected, method)
    return expected

  def test_mol_from_smarts_matches_v1(self):
    for sma in SMARTS + ["CO |$a;b$| name"]:
      with self.subTest(smarts=sma):
        mol = ChemV2.MolFromSmarts(sma)
        self.assertIsInstance(mol, ChemV2.Mol)
        expected = ChemV1.MolFromSmarts(sma)
        self.assertEqual(ChemV1.MolToCXSmarts(mol.ToV1()), ChemV1.MolToCXSmarts(expected))
        self.assertEqual(mol.ToV1().GetPropsAsDict(True), expected.GetPropsAsDict(True))

  def test_mol_from_smarts_arguments_match_v1(self):
    merge_hs = ChemV1.SmartsParserParams()
    merge_hs.mergeHs = True
    without_name = ChemV1.SmartsParserParams()
    without_name.parseName = False
    without_cxsmiles = ChemV1.SmartsParserParams()
    without_cxsmiles.allowCXSMILES = False
    lenient = ChemV1.SmartsParserParams()
    lenient.strictCXSMILES = False
    cases = [
      ("[H]CO", (True, ), {}),
      ("[H]CO", (merge_hs, ), {}),
      ("C{Q}", (), {"replacements": {"{Q}": "[N,O]"}}),
      ("C{Q}[H]", (True, {"{Q}": "[N,O]"}), {}),
      ("CO", (without_name, ), {}),
      ("CO |$a;b$|", (without_cxsmiles, ), {}),
      ("CO |foo|", (lenient, ), {}),
    ]
    with rdBase.BlockLogs():
      for sma, args, kwargs in cases:
        with self.subTest(smarts=sma, args=args, kwargs=kwargs):
          mol = ChemV2.MolFromSmarts(sma, *args, **kwargs).ToV1()
          expected = ChemV1.MolFromSmarts(sma, *args, **kwargs)
          self.assertEqual(ChemV1.MolToCXSmarts(mol), ChemV1.MolToCXSmarts(expected))
          self.assertEqual(mol.GetPropsAsDict(True), expected.GetPropsAsDict(True))

  def test_mol_from_smarts_failures_return_none(self):
    without_name = ChemV1.SmartsParserParams()
    without_name.parseName = False
    with rdBase.BlockLogs():
      for args in (("C(", ), ("[C", ), ("CC |foo|", ), ("CO name", without_name)):
        with self.subTest(args=args):
          self.assertIsNone(ChemV1.MolFromSmarts(*args))
          self.assertIsNone(ChemV2.MolFromSmarts(*args))

  def test_searches_match_v1(self):
    num_matches = dict.fromkeys(SMARTS, 0)
    for smi in SMILES:
      mol = ChemV1.MolFromSmiles(smi)
      for sma in SMARTS:
        with self.subTest(smiles=smi, smarts=sma):
          num_matches[sma] += len(self.assert_matches_v1(mol, ChemV1.MolFromSmarts(sma)))
    self.assertEqual([sma for sma, num in num_matches.items() if not num], ["[Xe]"])

  def test_search_parameters_match_v1(self):
    """Each parameter changes v2's matches as it does v1's."""
    racemic = "C[C@H](F)Cl |&1:1|"
    chirality = {"useChirality": True}
    # a molecule, a query, the parameters to start from, and the one to add
    cases = [
      ("C[C@@H](F)Cl", "C[C@H](F)Cl", {}, chirality),
      ("C[C@H](F)Cl", racemic, chirality, {"useEnhancedStereo": True}),
      ("CC(F)Cl", "C[C@H](F)Cl", chirality, {"specifiedStereoQueryMatchesUnspecified": True}),
      ("C1=CC=CC=C1C=CC=C", "c:c:c", {}, {"aromaticMatchesConjugated": True}),
      ("C1CCC=CC1", "c1ccccc1", {}, {"aromaticMatchesSingleOrDouble": True}),
      ("C1CC1", "CCC", {}, {"uniquify": False}),
      ("CCCCC", "C", {}, {"maxMatches": 2}),
      ("CCO", "CO", {}, {"atomProperties": ["label"]}),
      ("CCO", "CO", {}, {"bondProperties": ["label"]}),
    ]
    cases = [(ChemV1.MolFromSmiles(mol), ChemV1.MolFromSmiles(query, sanitize=False), start, added)
             for mol, query, start, added in cases]
    mol = ChemV1.MolFromSmiles("CCN")
    cases += [
      (mol, ChemV1.MolFromSmarts("[$(C~*)]N"), {}, {
        "recursionPossible": False
      }),
      (mol, ChemV1.MolFromSmarts("[$(C~*)]N"), {
        "maxMatches": 1
      }, {
        "maxRecursiveMatches": 1
      }),
      (ChemV1.MolFromSmarts("[C,N]OC"), ChemV1.MolFromSmarts("[N,C]O"), {}, {
        "useQueryQueryMatches": True
      }),
    ]
    for mol, query, start, added in cases:
      with self.subTest(query=ChemV1.MolToSmarts(query), start=start, added=added):
        for item in (mol.GetAtomWithIdx(2), mol.GetBondWithIdx(1)):
          item.SetProp("label", "x")
        params = search_params(**start, **added)
        changed = self.assert_matches_v1(mol, query, params)
        self.assertEqual(self.assert_matches_v1(mol, query, params=params), changed)
        self.assertNotEqual(self.assert_matches_v1(mol, query, search_params(**start)), changed)

  def test_num_threads_matches_v1(self):
    mol, query = ChemV1.MolFromSmiles("C" * 40), ChemV1.MolFromSmarts("[$(CC)]CC")
    self.assertEqual(
      len(self.assert_matches_v1(mol, query, search_params(numThreads=4, uniquify=False))), 76)

  def test_search_arguments_match_v1(self):
    mol = ChemV1.MolFromSmiles("C[C@H](N)C(=O)O.C[C@@H](N)C(=O)O")
    chiral = ChemV1.MolFromSmiles("C[C@H](N)C(=O)O")
    recursive = ChemV1.MolFromSmarts("[$(CO)]")
    v2_mol, v2_chiral, v2_recursive = ChemV2.Mol(mol), ChemV2.Mol(chiral), ChemV2.Mol(recursive)
    for args in ((), (False, ), (True, True), (True, True, False)):
      with self.subTest(args=args):
        self.assertEqual(v2_mol.HasSubstructMatch(v2_recursive, *args),
                         mol.HasSubstructMatch(recursive, *args))
        self.assertEqual(v2_mol.GetSubstructMatch(v2_chiral, *args[:2]),
                         mol.GetSubstructMatch(chiral, *args[:2]))
        self.assertEqual(v2_mol.GetSubstructMatches(v2_chiral, *args),
                         mol.GetSubstructMatches(chiral, *args))
    self.assertFalse(v2_mol.HasSubstructMatch(v2_recursive, recursionPossible=False))
    self.assertEqual(len(v2_mol.GetSubstructMatches(v2_chiral, useChirality=True)), 1)
    carbon = ChemV2.MolFromSmarts("C")
    self.assertEqual(len(v2_mol.GetSubstructMatches(carbon, maxMatches=3)), 3)
    ethane = ChemV2.MolFromSmiles("CC")
    self.assertEqual(len(ethane.GetSubstructMatches(ChemV2.MolFromSmarts("CC"), False)), 2)

  def test_callbacks_raise(self):
    """v1's callbacks take v1's atoms, bonds, and molecules, so v2 refuses them."""
    mol, query = ChemV2.MolFromSmiles("CCO"), ChemV2.MolFromSmarts("CO")
    for setter in ("setExtraFinalCheck", "setExtraAtomCheckFunc", "setExtraBondCheckFunc"):
      params = ChemV1.SubstructMatchParameters()
      getattr(params, setter)(lambda first, second: True)
      for method in SEARCH_METHODS:
        with self.subTest(setter=setter, method=method):
          with self.assertRaisesRegex(ValueError, f"{setter}.* cannot call them"):
            getattr(mol, method)(query, params)

  def test_generic_matchers_match_v1(self):
    params = search_params(useGenericMatchers=True)
    query = ChemV1.MolFromSmarts("[CH3]* |$;ARY_p$|")
    mols = [ChemV1.MolFromSmiles(smi) for smi in ("Cc1ccccc1", "CC1CCCCC1")]
    self.assertEqual([self.assert_matches_v1(mol, query, params) for mol in mols],
                     [[[0, 1]], [[0, 1]]])
    v2_query = ChemV2.Mol(query)
    ChemV1.SetGenericQueriesFromProperties(query)
    ChemV2.SetGenericQueriesFromProperties(v2_query)
    self.assertEqual([self.assert_matches_v1(mol, query, params) for mol in mols], [[[0, 1]], []])
    self.assertEqual([ChemV2.Mol(mol).GetSubstructMatches(v2_query, params) for mol in mols],
                     [[[0, 1]], []])
    unringed = ChemV2.MolFromSmiles("Cc1ccccc1", sanitize=False)
    unringed.UpdatePropertyCache()
    with self.assertRaisesRegex(ValueError, "need the molecule's rings"):
      unringed.HasSubstructMatch(v2_query, params)

  def test_generic_queries_from_properties_matches_v1(self):
    for args in ((), (False, ), (True, False)):
      with self.subTest(args=args):
        query = ChemV1.MolFromSmarts("C* |$;ARY_p$|")
        v2_query = ChemV2.Mol(query)
        ChemV1.SetGenericQueriesFromProperties(query, *args)
        ChemV2.SetGenericQueriesFromProperties(v2_query, *args)
        self.assertEqual(atom_props(v2_query.ToV1()), atom_props(query))

  def test_generic_queries_from_substance_groups_matches_v1(self):
    for args in ((), (True, False), (False, True)):
      with self.subTest(args=args):
        query = ChemV1.MolFromSmarts("C*")
        for label in ("ARY", "Other"):
          group = ChemV1.CreateMolSubstanceGroup(query, "SUP")
          group.SetProp("LABEL", label)
          group.AddAtomWithIdx(1)
        v2_query = ChemV2.Mol(query)
        ChemV1.SetGenericQueriesFromProperties(query, *args)
        ChemV2.SetGenericQueriesFromProperties(v2_query, *args)
        res = v2_query.ToV1()
        self.assertEqual(atom_props(res), atom_props(query))
        self.assertEqual([group.GetProp("LABEL") for group in ChemV1.GetMolSubstanceGroups(res)],
                         [group.GetProp("LABEL") for group in ChemV1.GetMolSubstanceGroups(query)])

  def test_molecule_matches_itself(self):
    mol = ChemV2.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    self.assertEqual(mol.GetSubstructMatches(mol), [list(range(mol.GetNumAtoms()))])

  def test_atoms_and_bonds_match_as_in_v1(self):
    """HasQuery and Match give v1's answer for each pair of atoms and of bonds."""
    queries = [ChemV1.MolFromSmarts(sma) for sma in SMARTS if "$(" not in sma]
    mols = [ChemV1.MolFromSmiles(smi) for smi in SMILES]
    for first, second in itertools.product(queries + mols[:4], mols + queries[1:3]):
      v2_first, v2_second = ChemV2.Mol(first), ChemV2.Mol(second)
      for getter in ("GetAtoms", "GetBonds"):
        smarts = ChemV1.MolToSmarts(first), ChemV1.MolToSmarts(second)
        # a ring query raises for an atom of a molecule whose rings are not known
        with self.subTest(smarts=smarts, getter=getter), rdBase.BlockLogs():
          self.assertEqual([item.HasQuery() for item in getattr(v2_first, getter)()],
                           [item.HasQuery() for item in getattr(first, getter)()])
          self.assertEqual([
            outcome(a.Match, b) for a in getattr(v2_first, getter)()
            for b in getattr(v2_second, getter)()
          ], [
            outcome(a.Match, b) for a in getattr(first, getter)()
            for b in getattr(second, getter)()
          ])

  def test_query_descriptions_match_v1(self):

    def describe_queries(mol):
      res = []
      for atom in mol.GetAtoms():
        # v1's recursive queries add the atoms they match, which v2's don't hold
        description = atom.DescribeQuery().replace("RecursiveStructure val in ()",
                                                   "RecursiveStructure")
        description = description.replace("RecursiveStructure val not in )",
                                          "not RecursiveStructure")
        res.append((description, atom.GetQueryType()))
      return res

    for sma in SMARTS:
      with self.subTest(smarts=sma):
        v1 = ChemV1.MolFromSmarts(sma)
        mol = ChemV2.Mol(v1)
        self.assertEqual(describe_queries(mol), describe_queries(v1))
        self.assertEqual([bond.DescribeQuery() for bond in mol.GetBonds()],
                         [bond.DescribeQuery() for bond in v1.GetBonds()])
        self.assertEqual(mol.HasQuery(), v1.HasQuery())
    mol = ChemV2.MolFromSmiles("CO")
    self.assertFalse(mol.HasQuery())
    self.assertEqual(mol.GetAtomWithIdx(0).DescribeQuery(), "")
    self.assertEqual(mol.GetAtomWithIdx(0).GetQueryType(), "")
    self.assertEqual(mol.GetBondWithIdx(0).DescribeQuery(), "")

  def test_match_with_a_recursive_query_raises(self):
    """Only a search has a recursive query's matches, without which v1 answers False."""
    atom = ChemV2.MolFromSmarts("[$(CO)]").GetAtomWithIdx(0)
    with self.assertRaisesRegex(ValueError, "recursive"):
      atom.Match(ChemV2.MolFromSmiles("CO").GetAtomWithIdx(0))

  def test_match_with_a_stale_atom_raises(self):
    mol, query = ChemV2.MolFromSmiles("CCO"), ChemV2.MolFromSmarts("CO")
    pairs = ((query.GetAtomWithIdx(0), mol.GetAtomWithIdx(0)),
             (query.GetBondWithIdx(0), mol.GetBondWithIdx(1)))
    for item, other in pairs:
      self.assertTrue(item.Match(other))
    mol.RemoveAtom(0)
    for item, other in pairs:
      for first, second in ((item, other), (other, item)):
        with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
          first.Match(second)


# Writer inputs that SMILES and STEREO_SMILES lack: double-bond stereo across
# a ring closure and along a conjugated chain, non-tetrahedral centers, atom
# maps, an isotope next to a cation, and molecules with more than one
# fragment.
WRITING_SMILES = [
  "C/C=C/1CCCCC/1",
  "C/C=C/C=C/C",
  "F[Pt@SP1](Cl)(Br)I",
  "S[As@TB1](F)(Cl)(Br)N",
  "[*:1]CC[*:2]",
  "[CH3:2]C[CH3:1]",
  "[13CH3][CH2+]",
  "CC.O.[Na+].[Cl-]",
  "C[C@H](F)Cl.C[C@@H](F)Cl",
]


def writing_mols():
  """Returns (label, v1 molecule, v2 copy) for each input of the writers' tests.

  One molecule has explicit hydrogens, some of them on a double bond's atoms.
  """
  labeled = [(smi, ChemV1.MolFromSmiles(smi)) for smi in SMILES + STEREO_SMILES + WRITING_SMILES]
  hydrogens = "C[C@H](F)/C=C/C with explicit hydrogens"
  labeled.append((hydrogens, ChemV1.AddHs(ChemV1.MolFromSmiles("C[C@H](F)/C=C/C"))))
  return [(label, v1, ChemV2.Mol(v1)) for label, v1 in labeled]


def written(write, *args, **kwargs):
  """Returns write's output, or its exception's type and the first two lines of its message.

  An invariant violation's message goes on to give the check's file and line, which differ between
  v1 and v2.
  """
  try:
    return write(*args, **kwargs)
  except (RuntimeError, ValueError) as error:
    return type(error), [line.strip() for line in str(error).splitlines()[:2]]


# CXSMILES with the extensions the writers write: enhanced stereo, data and
# polymer groups, attachment points, link nodes, coordinates with wedged and
# wavy bonds, radicals, atom labels and properties, coordinate, hydrogen, and
# zero-order bonds, and ring double bond stereo.
CX_SMILES = [
  "C[C@H](F)Cl.C[C@@H](F)Br.CC.O |&1:1,o1:5|",
  "C[C@H](O)[C@H](F)[C@@H](C)F |o2:1,5,&1:3,SgD:4:atom_data:foo::::|",
  "CNCCOC |Sg:n:1,2::ht,Sg:any:3,4::hh|",
  "CCCC* |$;;;;_AP1$,Sg:n:2:2&#44;6-7:ht|",
  "CCCC |atomProp:3.molAttchpt.1,Sg:n:2:2&#44;6-7:ht:::|",
  "COC1=NNC(*)=C1 |$;;;;;;AEL_p;$,LN:1:1.3|",
  "[Fe]N([O])[O] |^1:2,3,C:1.0|",
  "CN |$_AV:val1;val2$,atomProp:0.p2.v2:1.p1.v1|",
  "CC(F)Cl |(-1.3,0,;0,0,;0.75,1.3,;0.75,-1.3,),wU:1.2|",
  "CC=CC |(0,0,;1,0,;2,0,;3,0,),w:1.0|",
  "Cc1cccc(Cl)c1-c1c(C)cccc1I |wU:7.6,&1:7|",
  "C->[Fe]<-N",
  "CC1O[H]O=C(C)C1 |H:4.3|",
  "C[Fe] |Z:0|",
  "C1CCC/C=C/CCCCC1",
  "[CH3:3][CH2:1][OH:2]",
]

# Mol files with wedged atropisomers, enhanced stereo, and substance groups.
CX_MOL_FILES = [
  ("FileParsers", "test_data", "atropisomers", "AtropTest.sdf"),
  ("FileParsers", "test_data", "atropisomers", "JDQ443_atrop1.sdf"),
  ("FileParsers", "test_data", "two_centers_and.mol"),
  ("FileParsers", "test_data", "github1034.1.mol"),
  ("FileParsers", "test_data", "AtomProps2.mol"),
  ("test_data", "sgroups_copolymer.mol"),
]


def cx_writing_mols():
  """Returns (label, v1 molecule, v2 copy) for each input of the CXSMILES writers' tests."""
  labeled = [(smi, ChemV1.MolFromSmiles(smi)) for smi in CX_SMILES]
  for parts in CX_MOL_FILES:
    path = os.path.join(RDConfig.RDBaseDir, "Code", "GraphMol", *parts)
    labeled.append((parts[-1], ChemV1.MolFromMolFile(path)))
  return [(label, v1, ChemV2.Mol(v1)) for label, v1 in labeled]


def seed_random_smiles(mol):
  """Seeds the generator that random SMILES draw from, through v1's MolToRandomSmilesVect."""
  ChemV1.MolToRandomSmilesVect(mol, 1, randomSeed=42)


def v1_output_order(mol):
  """Returns the atom and bond output order that v1's last SMILES writer stored on mol."""
  props = mol.GetPropsAsDict(includePrivate=True, includeComputed=True)
  return list(props["_smilesAtomOutputOrder"]), list(props["_smilesBondOutputOrder"])


class TestWriting(unittest.TestCase):

  KEYWORDS = ("isomericSmiles", "kekuleSmiles", "canonical", "allBondsExplicit", "allHsExplicit",
              "ignoreAtomMapNumbers")
  FRAGMENT_KEYWORDS = KEYWORDS[:-1]
  PARAMS = (
    ("doIsomericSmiles", False),
    ("doKekule", True),
    ("canonical", False),
    ("cleanStereo", False),
    ("allBondsExplicit", True),
    ("allHsExplicit", True),
    ("rootedAtAtom", 1),
    ("includeDativeBonds", False),
    ("ignoreAtomMapNumbers", True),
  )

  def test_mol_to_smiles_matches_v1(self):
    for label, v1, mol in writing_mols():
      for rootedAtAtom in (-1, 0, v1.GetNumAtoms() - 1):
        for values in itertools.product((False, True), repeat=len(self.KEYWORDS)):
          kwargs = dict(zip(self.KEYWORDS, values), rootedAtAtom=rootedAtAtom)
          with self.subTest(smiles=label, kwargs=kwargs):
            self.assertEqual(ChemV2.MolToSmiles(mol, **kwargs), ChemV1.MolToSmiles(v1, **kwargs))

  def test_params_match_v1(self):
    for label, v1, mol in writing_mols():
      atoms = range(v1.GetNumAtoms())
      for field, value in self.PARAMS:
        params = ChemV1.SmilesWriteParams()
        setattr(params, field, value)
        with self.subTest(smiles=label, field=field):
          self.assertEqual(ChemV2.MolToSmiles(mol, params), ChemV1.MolToSmiles(v1, params))
          self.assertEqual(written(ChemV2.MolFragmentToSmiles, mol, params, atoms),
                           written(ChemV1.MolFragmentToSmiles, v1, params, atoms))

  def test_positional_arguments_match_v1(self):
    v1 = ChemV1.MolFromSmiles("[CH3:1]/C=C/c1ccccc1")
    mol = ChemV2.Mol(v1)
    args = (False, True, 2, False, True, True, False, True)
    self.assertEqual(ChemV2.MolToSmiles(mol, *args), ChemV1.MolToSmiles(v1, *args))
    args = ([0, 1, 2, 3], [0, 1, 2], None, None, False, True, 2, False, True, True)
    self.assertEqual(ChemV2.MolFragmentToSmiles(mol, *args), ChemV1.MolFragmentToSmiles(v1, *args))

  def test_with_order_takes_the_writers_arguments(self):
    v1 = ChemV1.MolFromSmiles("[CH3:1]/C=C/c1ccccc1")
    mol = ChemV2.Mol(v1)
    for args, kwargs in (((False, True, 2, False, True, True, False, True), {}),
                         ((), {"kekuleSmiles": True, "rootedAtAtom": 3})):
      with self.subTest(args=args, kwargs=kwargs):
        smiles = ChemV1.MolToSmiles(v1, *args, **kwargs)
        self.assertEqual(ChemV2.MolToSmilesWithOrder(mol, *args, **kwargs),
                         (smiles, *v1_output_order(v1)))
    for args, kwargs in ((([0, 1, 2, 3], [0, 1, 2], None, None, False, True, 2), {}),
                         (([0, 1, 2], ), {"kekuleSmiles": True, "canonical": False})):
      with self.subTest(args=args, kwargs=kwargs):
        smiles = ChemV1.MolFragmentToSmiles(v1, *args, **kwargs)
        self.assertEqual(ChemV2.MolFragmentToSmilesWithOrder(mol, *args, **kwargs),
                         (smiles, *v1_output_order(v1)))
        written_on = ChemV1.Mol(v1)
        smiles = ChemV1.MolFragmentToCXSmiles(written_on, *args, **kwargs)
        self.assertEqual(ChemV2.MolFragmentToCXSmilesWithOrder(mol, *args, **kwargs),
                         (smiles, *v1_output_order(written_on)))

  def test_random_smiles_match_v1(self):
    params = ChemV1.SmilesWriteParams()
    params.doRandom = True
    for label, v1, mol in writing_mols():
      atoms = range(v1.GetNumAtoms())
      with self.subTest(smiles=label):
        seed_random_smiles(v1)
        expected = [ChemV1.MolToSmiles(v1, doRandom=True) for _ in range(5)]
        expected += [ChemV1.MolFragmentToSmiles(v1, params, atoms) for _ in range(5)]
        seed_random_smiles(v1)
        actual = [ChemV2.MolToSmiles(mol, doRandom=True) for _ in range(5)]
        actual += [ChemV2.MolFragmentToSmiles(mol, params, atoms) for _ in range(5)]
        self.assertEqual(actual, expected)

  def test_output_order_matches_v1(self):
    params = ChemV1.SmilesWriteParams()
    for label, v1, mol in writing_mols():
      even = list(range(0, v1.GetNumAtoms(), 2))
      with self.subTest(smiles=label):
        smiles = ChemV1.MolToSmiles(v1, params)
        self.assertEqual(ChemV2.MolToSmilesWithOrder(mol, params), (smiles, *v1_output_order(v1)))
        smiles = ChemV1.MolFragmentToSmiles(v1, params, even)
        self.assertEqual(ChemV2.MolFragmentToSmilesWithOrder(mol, params, even),
                         (smiles, *v1_output_order(v1)))
    self.assertEqual(ChemV2.MolToSmilesWithOrder(ChemV2.Mol(ChemV1.MolFromSmiles("OCC"))),
                     ("CCO", [2, 1, 0], [1, 0]))
    self.assertEqual(ChemV2.MolToSmilesWithOrder(ChemV2.Mol(ChemV1.Mol())), ("", [], []))

  def test_random_output_order_matches_v1(self):
    params = ChemV1.SmilesWriteParams()
    params.doRandom = True
    for label, v1, mol in writing_mols():
      atoms = list(range(v1.GetNumAtoms()))
      with self.subTest(smiles=label):
        seed_random_smiles(v1)
        expected = []
        for _ in range(3):
          expected.append((ChemV1.MolToSmiles(v1, params), *v1_output_order(v1)))
          expected.append((ChemV1.MolFragmentToSmiles(v1, params, atoms), *v1_output_order(v1)))
        seed_random_smiles(v1)
        actual = []
        for _ in range(3):
          actual.append(ChemV2.MolToSmilesWithOrder(mol, params))
          actual.append(ChemV2.MolFragmentToSmilesWithOrder(mol, params, atoms))
        self.assertEqual(actual, expected)

  def test_mol_fragment_to_smiles_matches_v1(self):
    for label, v1, mol in writing_mols():
      even = range(0, v1.GetNumAtoms(), 2)
      between = [
        bond.GetIdx() for bond in v1.GetBonds()
        if bond.GetBeginAtomIdx() % 2 == 0 and bond.GetEndAtomIdx() % 2 == 0
      ]
      atoms = range(v1.GetNumAtoms())
      symbols = [f"[{atom.GetSymbol()}:{atom.GetIdx()}]" for atom in v1.GetAtoms()]
      fragments = [
        dict(atomsToUse=atoms),
        dict(atomsToUse=atoms, bondsToUse=range(v1.GetNumBonds())),
        dict(atomsToUse=atoms, bondsToUse=[]),
        dict(atomsToUse=even, bondsToUse=between),
        dict(atomsToUse=even, rootedAtAtom=even[-1]),
        dict(atomsToUse=atoms, atomSymbols=symbols, bondSymbols=["~"] * v1.GetNumBonds()),
      ]
      for fragment in fragments:
        for values in itertools.product((False, True), repeat=len(self.FRAGMENT_KEYWORDS)):
          kwargs = dict(fragment, **dict(zip(self.FRAGMENT_KEYWORDS, values)))
          with self.subTest(smiles=label, kwargs=kwargs):
            self.assertEqual(written(ChemV2.MolFragmentToSmiles, mol, **kwargs),
                             written(ChemV1.MolFragmentToSmiles, v1, **kwargs))

  def test_mol_fragment_to_smiles_errors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CCO")
    mol = ChemV2.Mol(v1)
    cases = [
      (dict(atomsToUse=[]), "atomsToUse must not be empty"),
      (dict(atomsToUse=[0, 3]), "list element larger than allowed value"),
      (dict(atomsToUse=[0, 1], bondsToUse=[2]), "list element larger than allowed value"),
      (dict(atomsToUse=[0, 1], atomSymbols=["C"]), "length of atom symbol list != number of atoms"),
      (dict(atomsToUse=[0, 1], bondSymbols=["-"]), "length of bond symbol list != number of bonds"),
    ]
    for kwargs, message in cases:
      with self.subTest(kwargs=kwargs):
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          ChemV1.MolFragmentToSmiles(v1, **kwargs)
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          ChemV2.MolFragmentToSmiles(mol, **kwargs)

  def test_mol_fragment_to_smiles_rejects_negative_indices(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("CCO"))
    with self.assertRaisesRegex(ValueError, "list element is negative"):
      ChemV2.MolFragmentToSmiles(mol, atomsToUse=[0, -1])
    with self.assertRaisesRegex(ValueError, "list element is negative"):
      ChemV2.MolFragmentToSmiles(mol, atomsToUse=[0, 1], bondsToUse=[-1])

  def test_rooted_errors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CC.O")
    mol = ChemV2.Mol(v1)
    cases = [
      ("MolToSmiles", (), "rootedAtAtom must be less than the number of atoms", 3),
      ("MolFragmentToSmiles", ([0, 1], ), "rootedAtAtom not found in atomsToUse", 2),
      ("MolFragmentToSmiles", ([0, 1], ), "rootedAtomAtom must be less than the number of atoms",
       7),
      ("MolFragmentToSmiles", ([0, 1, 2], ),
       "rootedAtAtom can only be used with molecules that have a single fragment", 0),
    ]
    for name, args, message, rootedAtAtom in cases:
      with self.subTest(name=name, rootedAtAtom=rootedAtAtom):
        with self.assertRaisesRegex(RuntimeError, re.escape(message)):
          getattr(ChemV1, name)(v1, *args, rootedAtAtom=rootedAtAtom)
        with self.assertRaisesRegex(RuntimeError, re.escape(message)):
          getattr(ChemV2, name)(mol, *args, rootedAtAtom=rootedAtAtom)


# SMARTS with chirality, recursion, atom maps, logic on atoms and bonds, bond
# directions, and CXSMARTS extensions.
WRITING_SMARTS = [
  "[C@H](F)(Cl)[#6]",
  "F[C@&H1,C@@&H1](Cl)Br",
  "[$([C@@H](F)Cl),$(CN):3]C",
  "[C&D2,N;!R:1]-,=;!@[#6]",
  "[D{2-3}]~[!#6]",
  "C->[Cu]<-N",
  "CC[C@H](F)O |&1:2|",
  "*C* |$_AP1;;Q_e$|",
]


class TestSmartsWriting(unittest.TestCase):

  def setUp(self):
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)
    queries = [(sma, ChemV1.MolFromSmarts(sma)) for sma in SMARTS + WRITING_SMARTS]
    self.mols = writing_mols() + [(sma, v1, ChemV2.Mol(v1)) for sma, v1 in queries]

  def test_mol_to_smarts_matches_v1(self):
    params = ChemV1.SmilesWriteParams()
    params.includeDativeBonds = False
    for label, v1, mol in self.mols:
      for args, kwargs in (((), {}), ((False, ), {}), ((True, 0), {}),
                           ((), dict(isomericSmiles=False, rootedAtAtom=v1.GetNumAtoms() - 1)),
                           ((params, ), {}), ((), dict(params=params))):
        with self.subTest(mol=label, args=args, kwargs=kwargs):
          expected = ChemV1.MolToSmarts(v1, *args, **kwargs)
          self.assertEqual(ChemV2.MolToSmarts(mol, *args, **kwargs), expected)
          self.assertEqual(ChemV2.MolToSmartsWithOrder(mol, *args, **kwargs),
                           (expected, *v1_output_order(v1)))
      for args, kwargs in (((), {}), ((False, ), {}), ((), dict(isomericSmiles=False))):
        with self.subTest(mol=label, args=args, kwargs=kwargs):
          self.assertEqual(ChemV2.MolToCXSmarts(mol, *args, **kwargs),
                           ChemV1.MolToCXSmarts(v1, *args, **kwargs))

  def test_mol_fragment_to_smarts_matches_v1(self):
    for label, v1, mol in self.mols:
      atoms = range(0, v1.GetNumAtoms(), 2)
      cases = [((atoms, ), {}), ((atoms, None, False), {}),
               ((), dict(atomsToUse=atoms, isomericSmarts=False))]
      if v1.GetNumBonds():
        bonds = range(0, v1.GetNumBonds(), 2)
        atoms = range(v1.GetNumAtoms())
        cases += [((atoms, bonds), {}), ((), dict(atomsToUse=atoms, bondsToUse=bonds))]
      for args, kwargs in cases:
        with self.subTest(mol=label, args=args, kwargs=kwargs):
          expected = ChemV1.MolFragmentToSmarts(v1, *args, **kwargs)
          self.assertEqual(ChemV2.MolFragmentToSmarts(mol, *args, **kwargs), expected)
          self.assertEqual(ChemV2.MolFragmentToSmartsWithOrder(mol, *args, **kwargs),
                           (expected, *v1_output_order(v1)))
          self.assertEqual(ChemV2.MolFragmentToCXSmarts(mol, *args, **kwargs),
                           ChemV1.MolFragmentToCXSmarts(v1, *args, **kwargs))

  def test_atoms_and_bonds_match_v1(self):
    atom_cases = (((), {}), ((True, True, False), {}), ((), dict(doKekule=True)),
                  ((), dict(allHsExplicit=True)), ((), dict(isomericSmiles=False)))
    for label, v1, mol in self.mols:
      for args, kwargs in atom_cases:
        with self.subTest(mol=label, args=args, kwargs=kwargs):
          self.assertEqual([atom.GetSmarts(*args, **kwargs) for atom in mol.GetAtoms()],
                           [atom.GetSmarts(*args, **kwargs) for atom in v1.GetAtoms()])
      for args, kwargs in (((), {}), ((True, ), {}), ((), dict(allBondsExplicit=True))):
        with self.subTest(mol=label, args=args, kwargs=kwargs):
          self.assertEqual([bond.GetSmarts(*args, **kwargs) for bond in mol.GetBonds()],
                           [bond.GetSmarts(*args, **kwargs) for bond in v1.GetBonds()])

  def test_smiles_of_queries_match_v1(self):
    for sma in SMARTS + WRITING_SMARTS:
      v1 = ChemV1.MolFromSmarts(sma)
      mol = ChemV2.MolFromSmarts(sma)
      with self.subTest(smarts=sma):
        self.assertEqual(ChemV2.MolToSmiles(mol), ChemV1.MolToSmiles(v1))
        self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))

  def test_writing_leaves_the_molecule_as_it_is(self):
    for label, _, mol in self.mols:
      with self.subTest(mol=label):
        before = mol.ToBinary(int(ChemV1.PropertyPickleOptions.AllProps))
        ChemV2.MolToSmarts(mol)
        ChemV2.MolToCXSmarts(mol)
        ChemV2.MolFragmentToSmarts(mol, [0])
        [atom.GetSmarts() for atom in mol.GetAtoms()]
        self.assertEqual(mol.ToBinary(int(ChemV1.PropertyPickleOptions.AllProps)), before)

  def test_fragment_errors(self):
    mol = ChemV2.MolFromSmarts("CCO")
    for atoms, bonds, message in (([], None, "atomsToUse must not be empty"),
                                  ([0, 3], None, "list element larger than allowed value"),
                                  ([-1], None, "list element is negative"),
                                  ([0, 1], [2], "list element larger than allowed value"),
                                  ([0, 1], [-1], "list element is negative")):
      for write in (ChemV2.MolFragmentToSmarts, ChemV2.MolFragmentToSmartsWithOrder,
                    ChemV2.MolFragmentToCXSmarts):
        with self.subTest(atoms=atoms, bonds=bonds, write=write.__name__):
          with self.assertRaisesRegex(ValueError, re.escape(message)):
            write(mol, atoms, bonds)


class TestCXSmilesWriting(unittest.TestCase):

  KEYWORDS = TestWriting.FRAGMENT_KEYWORDS

  def setUp(self):
    # v2's cleanStereo perceives stereo with the new algorithm only.
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)

  def test_fields_match_v1(self):
    params = ChemV1.SmilesWriteParams()
    for label, v1, mol in cx_writing_mols():
      for flags in ChemV1.CXSmilesFields:
        for restore in ChemV1.RestoreBondDirOption:
          with self.subTest(smiles=label, flags=flags, restoreBondDirs=restore):
            self.assertEqual(ChemV2.MolToCXSmiles(mol, params, flags, restore),
                             ChemV1.MolToCXSmiles(v1, params, flags, restore))
            self.assertEqual(
              ChemV2.MolToCXSmiles(mol, params, flags=flags, restoreBondDirs=restore),
              ChemV1.MolToCXSmiles(v1, params, flags=flags, restoreBondDirs=restore))

  def test_keywords_match_v1(self):
    for label, v1, mol in cx_writing_mols():
      for rootedAtAtom in (-1, v1.GetNumAtoms() - 1):
        for values in itertools.product((False, True), repeat=len(self.KEYWORDS)):
          kwargs = dict(zip(self.KEYWORDS, values), rootedAtAtom=rootedAtAtom)
          with self.subTest(smiles=label, kwargs=kwargs):
            self.assertEqual(written(ChemV2.MolToCXSmiles, mol, **kwargs),
                             written(ChemV1.MolToCXSmiles, v1, **kwargs))

  def test_params_match_v1(self):
    for label, v1, mol in cx_writing_mols():
      atoms = range(v1.GetNumAtoms())
      for field, value in TestWriting.PARAMS:
        params = ChemV1.SmilesWriteParams()
        setattr(params, field, value)
        with self.subTest(smiles=label, field=field):
          self.assertEqual(written(ChemV2.MolToCXSmiles, mol, params),
                           written(ChemV1.MolToCXSmiles, v1, params))
          self.assertEqual(written(ChemV2.MolFragmentToCXSmiles, mol, params, atoms),
                           written(ChemV1.MolFragmentToCXSmiles, ChemV1.Mol(v1), params, atoms))

  def test_positional_arguments_match_v1(self):
    v1 = ChemV1.MolFromSmiles("C[C@H](F)/C=C/c1ccccc1 |a:1|")
    mol = ChemV2.Mol(v1)
    args = (False, True, 2, False, True, True, False)
    self.assertEqual(ChemV2.MolToCXSmiles(mol, *args), ChemV1.MolToCXSmiles(v1, *args))
    args = ([0, 1, 2, 3], [0, 1, 2], None, None, False, True, 2, False, True, True)
    self.assertEqual(ChemV2.MolFragmentToCXSmiles(mol, *args),
                     ChemV1.MolFragmentToCXSmiles(v1, *args))

  def test_random_cx_smiles_match_v1(self):
    params = ChemV1.SmilesWriteParams()
    params.doRandom = True
    for label, v1, mol in cx_writing_mols():
      atoms = range(v1.GetNumAtoms())
      with self.subTest(smiles=label):
        seed_random_smiles(v1)
        expected = [ChemV1.MolToCXSmiles(v1, doRandom=True) for _ in range(5)]
        expected += [ChemV1.MolFragmentToCXSmiles(ChemV1.Mol(v1), params, atoms) for _ in range(5)]
        seed_random_smiles(v1)
        actual = [ChemV2.MolToCXSmiles(mol, doRandom=True) for _ in range(5)]
        actual += [ChemV2.MolFragmentToCXSmiles(mol, params, atoms) for _ in range(5)]
        self.assertEqual(actual, expected)

  def test_fragment_output_order_matches_v1(self):
    params = ChemV1.SmilesWriteParams()
    for label, v1, mol in cx_writing_mols():
      for atoms in (list(range(v1.GetNumAtoms())), list(range(0, v1.GetNumAtoms(), 2))):
        with self.subTest(smiles=label, atoms=atoms):
          written_on = ChemV1.Mol(v1)
          smiles = ChemV1.MolFragmentToCXSmiles(written_on, params, atoms)
          self.assertEqual(ChemV2.MolFragmentToCXSmilesWithOrder(mol, params, atoms),
                           (smiles, *v1_output_order(written_on)))

  def test_mol_fragment_to_cx_smiles_matches_v1(self):
    for label, v1, mol in cx_writing_mols():
      even = range(0, v1.GetNumAtoms(), 2)
      between = [
        bond.GetIdx() for bond in v1.GetBonds()
        if bond.GetBeginAtomIdx() % 2 == 0 and bond.GetEndAtomIdx() % 2 == 0
      ]
      atoms = range(v1.GetNumAtoms())
      symbols = [f"[{atom.GetSymbol()}:{atom.GetIdx()}]" for atom in v1.GetAtoms()]
      fragments = [
        dict(atomsToUse=atoms),
        dict(atomsToUse=atoms, bondsToUse=[]),
        dict(atomsToUse=even, bondsToUse=between),
        dict(atomsToUse=atoms, atomSymbols=symbols, bondSymbols=["~"] * v1.GetNumBonds()),
      ]
      for fragment in fragments:
        for values in itertools.product((False, True), repeat=len(self.KEYWORDS)):
          kwargs = dict(fragment, **dict(zip(self.KEYWORDS, values)))
          with self.subTest(smiles=label, kwargs=kwargs):
            self.assertEqual(written(ChemV2.MolFragmentToCXSmiles, mol, **kwargs),
                             written(ChemV1.MolFragmentToCXSmiles, ChemV1.Mol(v1), **kwargs))

  def test_mol_fragment_to_cx_smiles_errors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CCO")
    mol = ChemV2.Mol(v1)
    cases = [
      (dict(atomsToUse=[]), "atomsToUse must not be empty"),
      (dict(atomsToUse=[0, 3]), "list element larger than allowed value"),
      (dict(atomsToUse=[0, 1], bondsToUse=[2]), "list element larger than allowed value"),
      (dict(atomsToUse=[0, 1], atomSymbols=["C"]), "length of atom symbol list != number of atoms"),
      (dict(atomsToUse=[0, 1], bondSymbols=["-"]), "length of bond symbol list != number of bonds"),
    ]
    for kwargs, message in cases:
      with self.subTest(kwargs=kwargs):
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          ChemV1.MolFragmentToCXSmiles(v1, **kwargs)
        with self.assertRaisesRegex(ValueError, re.escape(message)):
          ChemV2.MolFragmentToCXSmiles(mol, **kwargs)
    with self.assertRaisesRegex(ValueError, "list element is negative"):
      ChemV2.MolFragmentToCXSmiles(mol, atomsToUse=[0, -1])

  def test_writing_leaves_the_molecule_unchanged(self):
    # v1's MolFragmentToCXSmiles wedges an atropisomer on its input
    # (skearnes/rdkit#104); v2's wedges a copy.
    path = os.path.join(RDConfig.RDBaseDir, "Code", "GraphMol", *CX_MOL_FILES[0])
    v1 = ChemV1.MolFromMolFile(path)
    ChemV1.WedgeMolBonds(v1, v1.GetConformer())
    for bond in v1.GetBonds():
      bond.SetBondDir(ChemV1.BondDir.NONE)
    mol = ChemV2.Mol(v1)
    before = ChemV1.MolToMolBlock(mol.ToV1())
    atoms = range(v1.GetNumAtoms())
    ChemV2.MolToCXSmiles(mol)
    ChemV2.MolToCXSmiles(mol, ChemV1.SmilesWriteParams(),
                         restoreBondDirs=ChemV1.RestoreBondDirOption.RestoreBondDirOptionTrue)
    self.assertEqual(ChemV2.MolFragmentToCXSmiles(mol, atoms),
                     ChemV1.MolFragmentToCXSmiles(v1, atoms))
    self.assertEqual(ChemV1.MolToMolBlock(mol.ToV1()), before)
    self.assertNotEqual(ChemV1.MolToMolBlock(v1), before)


def mol_block_writing_mols():
  """Returns (label, v1 molecule, v2 copy) for each input of the mol block writers' tests.

  The CXSMILES and mol files add substance groups, enhanced stereo, and wedged bonds; one molecule
  is 3D. The SMARTS hold queries that mol blocks have fields for, and others. Only molecules that
  come with conformers have them.
  """
  labeled = [(label, v1) for label, v1, _ in writing_mols() + cx_writing_mols()]
  labeled += [(smarts, ChemV1.MolFromSmarts(smarts)) for smarts in SMARTS + WRITING_SMARTS]
  labeled.append(("alanine with a 3D conformer", with_conformers("C[C@H](N)C(=O)O", [0])))
  return [(label, v1, ChemV2.Mol(v1)) for label, v1 in labeled]


def mol_writer_params(mask):
  """Returns a MolWriterParams with each field whose bit is set in mask changed from its default."""
  params = ChemV1.MolWriterParams()
  params.includeStereo = not mask & 1
  params.kekulize = not mask & 2
  params.forceV3000 = bool(mask & 4)
  params.precision = 3 if mask & 8 else 6
  return params


class TestMolBlockWriting(unittest.TestCase):

  WRITERS = ("MolToMolBlock", "MolToV2KMolBlock", "MolToV3KMolBlock")
  FILE_WRITERS = ("MolToMolFile", "MolToV3KMolFile")

  def setUp(self):
    # v2's writers read the atom ranks of the new stereo perception, not legacy
    # perception's _CIPRank, to tell whether a double bond is crossed.
    previous = ChemV1.GetUseLegacyStereoPerception()
    ChemV1.SetUseLegacyStereoPerception(False)
    self.addCleanup(ChemV1.SetUseLegacyStereoPerception, previous)

  def test_writers_match_v1(self):
    for label, v1, mol in mol_block_writing_mols():
      for mask in range(16):
        params = mol_writer_params(mask)
        for name in self.WRITERS:
          with self.subTest(mol=label, mask=mask, writer=name):
            self.assertEqual(written(getattr(ChemV2, name), mol, params),
                             written(getattr(ChemV1, name), v1, params))

  def test_defaults_match_v1(self):
    for label, v1, mol in mol_block_writing_mols():
      for name in self.WRITERS:
        with self.subTest(mol=label, writer=name):
          self.assertEqual(getattr(ChemV2, name)(mol), getattr(ChemV1, name)(v1))
      with self.subTest(mol=label, writer="MolToV2KMolBlock"):
        self.assertEqual(ChemV2.MolToV2KMolBlock(mol, None), ChemV1.MolToV2KMolBlock(v1, None))

  def test_keywords_match_v1(self):
    """The writers take v1's keywords, and v1's arguments in order."""
    keywords = {
      "MolToMolBlock": ("includeStereo", "kekulize", "forceV3000"),
      "MolToV3KMolBlock": ("includeStereo", "kekulize"),
    }
    for label, v1, mol in mol_block_writing_mols():
      for name, names in keywords.items():
        for values in itertools.product((False, True), repeat=len(names)):
          kwargs = dict(zip(names, values))
          with self.subTest(mol=label, writer=name, kwargs=kwargs):
            self.assertEqual(written(getattr(ChemV2, name), mol, **kwargs),
                             written(getattr(ChemV1, name), v1, **kwargs))
    v1 = with_conformers("C[C@H](N)C(=O)O", [0, 5])
    mol = ChemV2.Mol(v1)
    for name, args in (("MolToMolBlock", (True, 5, False, True)), ("MolToV3KMolBlock",
                                                                    (False, 5, False))):
      with self.subTest(writer=name, args=args):
        self.assertEqual(getattr(ChemV2, name)(mol, *args), getattr(ChemV1, name)(v1, *args))

  def test_conformers_match_v1(self):
    v1 = with_conformers("C[C@H](N)C(=O)O", [0, 5])
    mol = ChemV2.Mol(v1)
    for conf_id in (-1, 0, 5):
      for name in self.WRITERS:
        with self.subTest(confId=conf_id, writer=name):
          expected = getattr(ChemV1, name)(v1, ChemV1.MolWriterParams(), conf_id)
          self.assertEqual(getattr(ChemV2, name)(mol, ChemV1.MolWriterParams(), conf_id), expected)
          self.assertEqual(getattr(ChemV2, name)(mol, confId=conf_id), expected)

  def test_missing_conformer_raises(self):
    v1 = with_conformers("CCO", [0])
    mol = ChemV2.Mol(v1)
    for name in self.WRITERS:
      with self.subTest(writer=name):
        for module, molecule in ((ChemV1, v1), (ChemV2, mol)):
          with self.assertRaisesRegex(ChemV1.ConformerException,
                                      "^Can't find conformation with ID: 7$"):
            getattr(module, name)(molecule, ChemV1.MolWriterParams(), 7)

  def test_without_a_conformer(self):
    v1 = ChemV1.MolFromSmiles("C[C@H](N)C(=O)O")
    mol = ChemV2.Mol(v1)
    params = ChemV1.MolWriterParams()
    params.includeStereo = False
    for name in self.WRITERS:
      with self.subTest(writer=name):
        block = getattr(ChemV2, name)(mol)
        self.assertEqual(block, getattr(ChemV1, name)(v1))
        flat = getattr(ChemV2, name)(mol, params)
        self.assertEqual(flat, getattr(ChemV1, name)(v1, params))
        self.assertNotEqual(flat, block)
    self.assertEqual(mol.GetNumConformers(), 0)

  def test_more_than_999_atoms(self):
    v1 = ChemV1.MolFromSmiles("C" * 1000)
    mol = ChemV2.Mol(v1)
    params = ChemV1.MolWriterParams()
    params.includeStereo = False
    for name in self.WRITERS:
      with self.subTest(writer=name):
        self.assertEqual(written(getattr(ChemV2, name), mol, params),
                         written(getattr(ChemV1, name), v1, params))
    with self.assertRaisesRegex(ValueError, "V2000 format does not support more than 999 atoms"):
      ChemV2.MolToV2KMolBlock(mol, params)

  def test_files_match_v1(self):
    with tempfile.TemporaryDirectory() as directory:
      expected_path = os.path.join(directory, "v1.mol")
      actual_path = os.path.join(directory, "v2.mol")
      for label, v1, mol in mol_block_writing_mols():
        for mask in (0, 5, 10):
          params = mol_writer_params(mask)
          for name in self.FILE_WRITERS:
            with self.subTest(mol=label, mask=mask, writer=name):
              getattr(ChemV1, name)(v1, expected_path, params)
              getattr(ChemV2, name)(mol, actual_path, params)
              with open(expected_path) as expected, open(actual_path) as actual:
                self.assertEqual(actual.read(), expected.read())
        for name, kwargs in (("MolToMolFile", {"kekulize": False, "forceV3000": True}),
                             ("MolToV3KMolFile", {"includeStereo": False, "kekulize": False})):
          with self.subTest(mol=label, writer=name, kwargs=kwargs):
            getattr(ChemV1, name)(v1, expected_path, **kwargs)
            getattr(ChemV2, name)(mol, actual_path, **kwargs)
            with open(expected_path) as expected, open(actual_path) as actual:
              self.assertEqual(actual.read(), expected.read())

  def test_file_errors(self):
    v1 = with_conformers("CCO", [0])
    mol = ChemV2.Mol(v1)
    with tempfile.TemporaryDirectory() as directory:
      missing = os.path.join(directory, "missing", "out.mol")
      for name in self.FILE_WRITERS:
        with self.subTest(writer=name):
          for module, molecule in ((ChemV1, v1), (ChemV2, mol)):
            with self.assertRaisesRegex(ChemV1.BadFileException,
                                        re.escape(f"Bad output file {missing}")):
              getattr(module, name)(molecule, missing)
          # v2 writes the block before it opens the file; v1 opens the file first.
          path = os.path.join(directory, f"{name}.mol")
          with self.assertRaisesRegex(ChemV1.ConformerException, "Can't find conformation"):
            getattr(ChemV2, name)(mol, path, confId=7)
          self.assertFalse(os.path.exists(path))
          with self.assertRaisesRegex(ChemV1.ConformerException, "Can't find conformation"):
            getattr(ChemV1, name)(v1, path, ChemV1.MolWriterParams(), 7)
          self.assertEqual(os.path.getsize(path), 0)

  def test_writing_leaves_the_molecule_unchanged(self):
    v1 = ChemV1.MolFromSmiles("c1ccccc1C[C@H](F)/C=C/C")
    rdDepictor.Compute2DCoords(v1)
    mol = ChemV2.Mol(v1)
    before = describe(mol)
    for name in self.WRITERS:
      getattr(ChemV2, name)(mol)
    self.assertEqual(describe(mol), before)
    self.assertTrue(mol.GetAtomWithIdx(0).GetIsAromatic())


def split_parameters(signature):
  """Returns the parameters in a nanobind signature, split at its top-level commas."""
  inner = signature[signature.index("(") + 1:signature.rindex(") ->")]
  parameters, depth, start = [], 0, 0
  for i, char in enumerate(inner):
    if char in "[(":
      depth += 1
    elif char in "])":
      depth -= 1
    if char == "," and depth == 0:
      parameters.append(inner[start:i].strip())
      start = i + 1
  if inner[start:].strip():
    parameters.append(inner[start:].strip())
  return parameters


def overloads(function):
  """Returns each overload of a nanobind function: its parameter names and defaults by name."""
  result = []
  for signature, _, defaults in function.__nb_signature__:
    names, by_name = [], {}
    for parameter in split_parameters(signature):
      name = re.match(r"\w+", parameter).group()
      names.append(name)
      default = re.search(r"= \\(\d+)$", parameter)
      if default:
        by_name[name] = defaults[int(default.group(1))]
    result.append((tuple(names), by_name))
  return result


def outcome(function, *args, **kwargs):
  """Returns what a call returns, or the type and text of the exception it raises."""
  try:
    return function(*args, **kwargs)
  except Exception as error:
    return type(error), str(error)


class TestProperties(unittest.TestCase):

  # A setter and a value for each type, with strings that read as numbers.
  VALUES = (("SetProp", "text"), ("SetProp", "12"), ("SetProp", " 1.5 "), ("SetProp", ""),
            ("SetIntProp", -3), ("SetIntProp", 0), ("SetUnsignedProp", 4000000000),
            ("SetUnsignedProp", 7), ("SetDoubleProp", 2.5), ("SetDoubleProp", 4.0),
            ("SetBoolProp", True), ("SetBoolProp", False))
  GETTERS = ("GetProp", "GetIntProp", "GetUnsignedProp", "GetDoubleProp", "GetBoolProp")

  def pairs(self, smiles="CCO"):
    """Yields v1's and v2's molecule, second atom, and second bond."""
    v1 = ChemV1.MolFromSmiles(smiles)
    mol = ChemV2.Mol(v1)
    yield "mol", v1, mol
    yield "atom", v1.GetAtomWithIdx(1), mol.GetAtomWithIdx(1)
    yield "bond", v1.GetBondWithIdx(1), mol.GetBondWithIdx(1)

  def assert_same(self, expected, actual):
    self.assertEqual(actual, expected)
    self.assertIs(type(actual), type(expected))

  def test_values_match_v1(self):
    for kind, expected, actual in self.pairs():
      for setter, value in self.VALUES:
        with self.subTest(kind=kind, setter=setter, value=value):
          for target in (expected, actual):
            getattr(target, setter)("key", value)
          self.assertTrue(actual.HasProp("key"))
          for getter in self.GETTERS:
            for args in (("key", ), ("key", "default")):
              if getter == "GetProp" and len(args) == 2:
                args = ("key", False, "default")
              self.assert_same(outcome(getattr(expected, getter), *args),
                               outcome(getattr(actual, getter), *args))
          self.assert_same(outcome(expected.GetProp, "key", autoConvert=True),
                           outcome(actual.GetProp, "key", autoConvert=True))
          for auto_convert in (True, False):
            v1_dict = expected.GetPropsAsDict(autoConvertStrings=auto_convert)
            v2_dict = actual.GetPropsAsDict(autoConvertStrings=auto_convert)
            self.assert_same(v1_dict["key"], v2_dict["key"])

  def test_missing_properties_match_v1(self):
    for kind, expected, actual in self.pairs():
      with self.subTest(kind=kind):
        self.assertFalse(actual.HasProp("missing"))
        for getter in self.GETTERS:
          self.assertEqual(outcome(getattr(actual, getter), "missing"),
                           outcome(getattr(expected, getter), "missing"))
          with self.assertRaisesRegex(KeyError, "missing"):
            getattr(actual, getter)("missing")
          default = object()
          self.assertIs(getattr(actual, getter)("missing", default=default), default)
        self.assertIsNone(actual.GetProp("missing", default=None))
        actual.ClearProp("missing")

  def test_replacing_and_clearing(self):
    for kind, _, actual in self.pairs():
      with self.subTest(kind=kind):
        actual.SetIntProp("key", 1)
        actual.SetProp("key", "text")
        self.assertEqual(actual.GetProp("key"), "text")
        with self.assertRaisesRegex(ValueError, "key `key` exists but does not result in"):
          actual.GetIntProp("key")
        actual.ClearProp("key")
        self.assertFalse(actual.HasProp("key"))
        self.assertEqual(list(actual.GetPropNames()), [])

  def test_names_match_v1(self):
    for kind, expected, actual in self.pairs():
      for target in (expected, actual):
        target.SetProp("public", "a")
        target.SetIntProp("_private", 1)
        if kind == "mol":
          target.SetDoubleProp("computed", 1.5, computed=True)
          target.SetBoolProp("_both", True, True)
      for private, computed in itertools.product((False, True), repeat=2):
        with self.subTest(kind=kind, private=private, computed=computed):
          # v1 keeps these as properties. v2 marks each computed property, and
          # keeps whether stereo was perceived as a flag.
          v1_only = {"__computedProps", "_StereochemDone"}
          self.assertEqual(set(actual.GetPropNames(private, computed)),
                           set(expected.GetPropNames(private, computed)) - v1_only)
          v1_dict = expected.GetPropsAsDict(private, computed)
          self.assertEqual(actual.GetPropsAsDict(private, computed),
                           {name: value
                            for name, value in v1_dict.items() if name not in v1_only})
      self.assertIn("public", actual.GetPropsAsDict())
      self.assertEqual("_private" in actual.GetPropsAsDict(), kind != "mol")

  def test_clear_computed_props(self):
    mol = ChemV2.MolFromSmiles("C1CC1")
    mol.SetIntProp("computed", 1, computed=True)
    mol.SetIntProp("kept", 1)
    mol.ClearComputedProps(includeRings=False)
    self.assertFalse(mol.HasProp("computed"))
    self.assertTrue(mol.HasProp("kept"))
    self.assertTrue(mol.GetAtomWithIdx(0).IsInRing())
    mol.ClearComputedProps()
    with self.assertRaisesRegex(RuntimeError, "RingInfo not initialized"):
      mol.GetAtomWithIdx(0).IsInRing()

  def test_elements_are_separate(self):
    mol = ChemV2.MolFromSmiles("CCO")
    first, second, _ = mol.GetAtoms()
    first.SetIntProp("key", 1)
    self.assertFalse(second.HasProp("key"))
    second.SetProp("key", "text")
    self.assertEqual((first.GetIntProp("key"), second.GetProp("key")), (1, "text"))
    self.assertFalse(mol.HasProp("key"))
    self.assertFalse(mol.GetBondWithIdx(0).HasProp("key"))
    first.ClearProp("key")
    self.assertEqual(second.GetProp("key"), "text")

  def test_name(self):
    mol = ChemV2.MolFromSmiles("CCO ethanol")
    self.assertEqual(mol.GetName(), "ethanol")
    mol.SetName("renamed")
    self.assertEqual(mol.GetProp("_Name"), "renamed")
    self.assertEqual(ChemV2.MolFromSmiles("CCO").GetName(), "")

  def test_empty_key_raises(self):
    for kind, expected, actual in self.pairs():
      with self.subTest(kind=kind):
        for target in (expected, actual):
          with self.assertRaisesRegex(ValueError, "empty key"):
            target.SetProp("", "text")

  def test_vectors_match_v1(self):
    v1 = ChemV1.MolFromSmiles("OCC")
    ChemV1.MolToSmiles(v1)
    mol = ChemV2.Mol(v1)
    name = "_smilesAtomOutputOrder"
    expected = list(v1.GetPropsAsDict(True, True)[name])
    self.assertEqual(list(mol.GetPropsAsDict(True, True)[name]), expected)
    self.assertEqual(list(mol.GetProp(name, autoConvert=True)), expected)

  def test_bit_vectors(self):
    bits = DataStructs.CreateFromBitString("0101")
    atom = ChemV2.MolFromSmiles("C").GetAtomWithIdx(0)
    atom.SetExplicitBitVectProp("bits", bits)
    self.assertEqual(atom.GetExplicitBitVectProp("bits"), bits)
    with self.assertRaisesRegex(KeyError, "missing"):
      atom.GetExplicitBitVectProp("missing")
    self.assertNotIn("bits", atom.GetPropsAsDict())

  def test_properties_reach_v1_and_the_writers(self):
    mol = ChemV2.MolFromSmiles("CCO")
    mol.SetProp("mol", "a")
    mol.GetAtomWithIdx(1).SetProp("atomNote", "b")
    mol.GetBondWithIdx(1).SetDoubleProp("bond", 1.5)
    v1 = mol.ToV1()
    self.assertEqual(v1.GetProp("mol"), "a")
    self.assertEqual(v1.GetAtomWithIdx(1).GetProp("atomNote"), "b")
    self.assertEqual(v1.GetBondWithIdx(1).GetDoubleProp("bond"), 1.5)
    self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))
    self.assertIn("atomNote", ChemV2.MolToCXSmiles(mol))


def atom_state(atom):
  """Returns the fields and properties that v1's and v2's atoms share."""
  return (atom.GetAtomicNum(), atom.GetFormalCharge(), atom.GetIsotope(),
          atom.GetNumRadicalElectrons(), atom.GetIsAromatic(), atom.GetChiralTag(),
          atom.GetHybridization(), atom.GetAtomMapNum(), atom.NeedsUpdatePropertyCache(),
          [neighbor.GetIdx() for neighbor in atom.GetNeighbors()],
          [bond.GetIdx() for bond in atom.GetBonds()], atom.GetPropsAsDict(includeComputed=False))


def bond_state(bond):
  """Returns the fields and properties that v1's and v2's bonds share."""
  return (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondType(), bond.GetBondDir(),
          bond.GetStereo(), list(bond.GetStereoAtoms()), bond.GetIsAromatic(),
          bond.GetIsConjugated(), bond.GetPropsAsDict(includeComputed=False))


def stereo_groups(mol):
  """Returns the type, atoms, bonds, and IDs of a v1 molecule's stereo groups."""
  return [(group.GetGroupType(), [atom.GetIdx() for atom in group.GetAtoms()],
           [bond.GetIdx() for bond in group.GetBonds()], group.GetReadId(), group.GetWriteId())
          for group in mol.GetStereoGroups()]


class TestEditing(unittest.TestCase):

  def assert_same_mol(self, v1, mol):
    self.assertEqual([atom_state(atom) for atom in mol.GetAtoms()],
                     [atom_state(atom) for atom in v1.GetAtoms()])
    self.assertEqual([bond_state(bond) for bond in mol.GetBonds()],
                     [bond_state(bond) for bond in v1.GetBonds()])
    self.assertEqual(mol.GetNumConformers(), v1.GetNumConformers())
    if v1.GetNumConformers():
      np.testing.assert_array_equal(
        mol.GetAllConformerPositions(),
        [conformer.GetPositions() for conformer in v1.GetConformers()])
    self.assertEqual(mol.GetPropsAsDict(includePrivate=True),
                     v1.GetPropsAsDict(includePrivate=True))

  def test_build_a_molecule(self):
    mol = ChemV2.Mol()
    self.assertEqual((mol.GetNumAtoms(), mol.GetNumBonds()), (0, 0))
    for i, number in enumerate((6, 6, 8)):
      self.assertEqual(mol.AddAtom(ChemV2.Atom(number)), i)
    self.assertEqual(mol.AddBond(0, 1, ChemV1.BondType.SINGLE), 1)
    self.assertEqual(mol.AddBond(1, 2, ChemV1.BondType.DOUBLE), 2)
    ChemV2.SanitizeMol(mol)
    self.assertEqual(ChemV2.MolToSmiles(mol), "CC=O")

  def test_new_atoms(self):
    for what in (6, 0, 118, "C", "Cl", "*"):
      with self.subTest(what=what):
        expected, actual = ChemV1.Atom(what), ChemV2.Atom(what)
        self.assertEqual(actual.GetAtomicNum(), expected.GetAtomicNum())
        self.assertEqual(actual.GetIdx(), 0)
        self.assertTrue(actual.NeedsUpdatePropertyCache())
    with self.assertRaisesRegex(RuntimeError, "Element 'Xx' not found"):
      ChemV2.Atom("Xx")
    for number in (-1, 256):
      with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
        ChemV2.Atom(number)

  def test_atom_copies_are_separate(self):
    mol = ChemV2.MolFromSmiles("[13CH3:5]O")
    atom = mol.GetAtomWithIdx(0)
    atom.SetProp("key", "text")
    copied = ChemV2.Atom(atom)
    mol.RemoveAtom(0)
    self.assertEqual((copied.GetIsotope(), copied.GetAtomMapNum(), copied.GetProp("key")),
                     (13, 5, "text"))
    self.assertEqual((copied.GetDegree(), copied.GetNumImplicitHs()), (0, 3))
    copied.SetIsotope(0)
    index = mol.AddAtom(copied)
    copied.SetProp("key", "changed")
    self.assertEqual(mol.GetAtomWithIdx(index).GetProp("key"), "text")

  def test_add_atom_copies_everything(self):
    v1 = ChemV1.RWMol(with_conformers("[13CH3:5][N+](C)(C)[C@H](F)Cl", [0, 4]))
    v1.GetAtomWithIdx(0).SetProp("text", "a")
    v1.GetAtomWithIdx(0).SetDoubleProp("mixed", 1.5)
    v1.GetAtomWithIdx(1).SetIntProp("mixed", 2)
    v1.GetAtomWithIdx(0).SetMonomerInfo(
      ChemV1.AtomPDBResidueInfo(" CA ", residueName="ALA", residueNumber=3))
    donor = ChemV1.MolFromSmiles("[CH2]O")
    donor.GetAtomWithIdx(0).SetBoolProp("mixed", True)
    donor.GetAtomWithIdx(0).SetProp("new", "b")
    mol, v2_donor = ChemV2.Mol(v1), ChemV2.Mol(donor)
    # Atoms from the molecule itself, then from another.
    for index in range(v1.GetNumAtoms()):
      self.assertEqual(mol.AddAtom(mol.GetAtomWithIdx(index)),
                       v1.AddAtom(v1.GetAtomWithIdx(index)))
    for index in range(2):
      mol.AddAtom(v2_donor.GetAtomWithIdx(index))
      v1.AddAtom(donor.GetAtomWithIdx(index))
    self.assert_same_mol(v1, mol)
    info = mol.ToV1().GetAtomWithIdx(7).GetPDBResidueInfo()
    self.assertEqual((info.GetResidueName(), info.GetResidueNumber()), ("ALA", 3))

  def test_random_edits_match_v1(self):
    orders = (ChemV1.BondType.SINGLE, ChemV1.BondType.DOUBLE, ChemV1.BondType.AROMATIC,
              ChemV1.BondType.DATIVE)
    for seed, smiles in enumerate(SMILES * 4):
      rng = random.Random(seed)
      v1 = ChemV1.RWMol(with_conformers(smiles, [0, 1]))
      for atom in v1.GetAtoms():
        atom.SetIntProp("index", atom.GetIdx())
      for bond in v1.GetBonds():
        bond.SetProp("index", str(bond.GetIdx()))
      mol = ChemV2.Mol(v1)
      batch = False
      for step in range(25):
        count = v1.GetNumAtoms()
        pair = [rng.randrange(count + 1) for _ in range(2)]
        edits = {
          "AddBond": (*pair, rng.choice(orders)),
          "RemoveBond": pair,
          "RemoveAtom": pair[:1],
          "AddAtom": None,
        }
        name = rng.choice(["AddBond"] * 3 + ["AddAtom"] * 2 + ["RemoveBond", "RemoveAtom"])
        with self.subTest(smiles=smiles, seed=seed, step=step, edit=name, batch=batch):
          if name == "AddAtom":
            number = rng.choice((6, 7, 8))
            expected, actual = v1.AddAtom(ChemV1.Atom(number)), mol.AddAtom(ChemV2.Atom(number))
          else:
            expected = outcome(getattr(v1, name), *edits[name])
            actual = outcome(getattr(mol, name), *edits[name])
          if isinstance(expected, tuple):
            self.assertEqual(actual[0], expected[0])
          else:
            self.assertEqual(actual, expected)
          if rng.random() < 0.2:
            method = (rng.choice(
              ("CommitBatchEdit", "RollbackBatchEdit")) if batch else "BeginBatchEdit")
            getattr(v1, method)()
            getattr(mol, method)()
            batch = not batch
          # When v1 removes a bond's stereo atom, it clears only cis and trans.
          for bond in v1.GetBonds():
            if (bond.GetStereo() in (ChemV1.BondStereo.STEREOE, ChemV1.BondStereo.STEREOZ)
                and not bond.GetStereoAtoms()):
              bond.SetStereo(ChemV1.BondStereo.STEREONONE)
          self.assert_same_mol(v1, mol)

  def test_insert_mol_matches_v1(self):
    smiles = CX_SMILES + ["C[C@H]1CC[C@@H](F)CC1", "C/C=C/C", "CC.[13CH4:3]"]
    pairs = list(itertools.product(smiles, repeat=2))
    for first, second in random.Random(0).sample(pairs, 300):
      with self.subTest(first=first, second=second):
        v1, other = ChemV1.RWMol(ChemV1.MolFromSmiles(first)), ChemV1.MolFromSmiles(second)
        mol, v2_other = ChemV2.Mol(v1), ChemV2.Mol(other)
        before = ChemV2.MolToCXSmiles(v2_other)
        v1.InsertMol(other)
        mol.InsertMol(v2_other)
        self.assert_same_mol(v1, mol)
        self.assertEqual([atom.GetPropsAsDict() for atom in mol.GetAtoms()],
                         [{key: value for key, value in atom.GetPropsAsDict().items()
                           if key != "__computedProps"} for atom in v1.GetAtoms()])
        self.assertEqual(stereo_groups(mol.ToV1()), stereo_groups(v1))
        self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))
        self.assertEqual(ChemV2.MolToCXSmiles(v2_other), before)

  def test_insert_mol_conformers_match_v1(self):
    for ids, other_ids in itertools.product(([], [0], [3], [0, 1], [2, 5]), repeat=2):
      with self.subTest(ids=ids, other_ids=other_ids):
        v1 = ChemV1.RWMol(with_conformers("CO", ids))
        other = with_conformers("CCN", other_ids)
        mol = ChemV2.Mol(v1)
        v1.InsertMol(other)
        mol.InsertMol(ChemV2.Mol(other))
        self.assert_same_mol(v1, mol)
        self.assertEqual([mol.GetConformerId(k) for k in range(mol.GetNumConformers())],
                         [conformer.GetId() for conformer in v1.GetConformers()])

  def test_insert_mol_into_itself(self):
    for smiles in CX_SMILES:
      with self.subTest(smiles=smiles):
        v1 = ChemV1.RWMol(ChemV1.MolFromSmiles(smiles))
        mol = ChemV2.Mol(v1)
        v1.InsertMol(ChemV1.Mol(v1))
        mol.InsertMol(mol)
        self.assert_same_mol(v1, mol)
        self.assertEqual(ChemV2.MolToCXSmiles(mol), ChemV1.MolToCXSmiles(v1))

  def test_insert_mol_keeps_handles(self):
    mol = ChemV2.MolFromSmiles("CO")
    atom, bond = mol.GetAtomWithIdx(1), mol.GetBondWithIdx(0)
    mol.InsertMol(ChemV2.MolFromSmiles("CCN"))
    self.assertEqual((atom.GetSymbol(), bond.GetEndAtomIdx()), ("O", 1))
    self.assertEqual(ChemV2.MolToSmiles(mol), "CCN.CO")

  def test_replace_atom_matches_v1(self):
    for smiles in SMILES + CX_SMILES:
      v1 = ChemV1.RWMol(with_conformers(smiles, [0]))
      v1.GetAtomWithIdx(0).SetProp("old", "text")
      mol = ChemV2.Mol(v1)
      with self.subTest(smiles=smiles):
        for index in range(v1.GetNumAtoms()):
          new_atom, v2_new_atom = ChemV1.Atom(7), ChemV2.Atom(7)
          for atom in (new_atom, v2_new_atom):
            atom.SetIntProp("new", index)
            atom.SetFormalCharge(1)
          v1.ReplaceAtom(index, new_atom)
          mol.ReplaceAtom(index, v2_new_atom)
          self.assert_same_mol(v1, mol)
        self.assertEqual(stereo_groups(mol.ToV1()), stereo_groups(v1))
        # Atoms of the molecule itself.
        for index, new_index in ((0, -1), (-1, 0), (0, 0)):
          index, new_index = index % v1.GetNumAtoms(), new_index % v1.GetNumAtoms()
          v1.ReplaceAtom(index, v1.GetAtomWithIdx(new_index))
          mol.ReplaceAtom(index, mol.GetAtomWithIdx(new_index))
          self.assert_same_mol(v1, mol)

  def test_replace_bond_matches_v1(self):
    donor = ChemV1.MolFromSmiles("CC=CC#CC:C->[Fe]", sanitize=False)
    for bond in donor.GetBonds():
      bond.SetIntProp("new", bond.GetIdx())
    v2_donor = ChemV2.Mol(donor)
    for smiles in SMILES + CX_SMILES + ["[CH3][CH2][NH]O"]:
      for new_index in range(donor.GetNumBonds()):
        for keep_groups in (True, False):
          v1 = ChemV1.RWMol(ChemV1.MolFromSmiles(smiles))
          # v2's fixed count, which v1 would add computed hydrogens to.
          for atom in v1.GetAtoms():
            if atom.GetNumExplicitHs():
              atom.SetNoImplicit(True)
          mol = ChemV2.Mol(v1)
          for index in range(v1.GetNumBonds()):
            with self.subTest(smiles=smiles, index=index, new=new_index, keep=keep_groups):
              v1.ReplaceBond(index, donor.GetBondWithIdx(new_index), keepSGroups=keep_groups)
              mol.ReplaceBond(index, v2_donor.GetBondWithIdx(new_index), keepSGroups=keep_groups)
              v1_groups = ChemV1.GetMolSubstanceGroups(v1)
              v2_groups = ChemV1.GetMolSubstanceGroups(mol.ToV1())
              self.assertEqual([list(group.GetBonds()) for group in v2_groups],
                               [list(group.GetBonds()) for group in v1_groups])
              self.assertEqual([bond_state(bond) for bond in mol.GetBonds()],
                               [bond_state(bond) for bond in v1.GetBonds()])
          v1.UpdatePropertyCache(strict=False)
          mol.UpdatePropertyCache(strict=False)
          self.assertEqual([atom.GetTotalNumHs() for atom in mol.GetAtoms()],
                           [atom.GetTotalNumHs() for atom in v1.GetAtoms()])

  def test_replace_bond_keeps_stereo_atoms_that_are_neighbors(self):
    cis, trans = (ChemV2.MolFromSmiles(smiles) for smiles in ("F/C=C\\F", "F/C=C/F"))
    for mol in (cis, trans):
      bond = mol.GetBondWithIdx(1)
      bond.SetStereo(ChemV1.BondStereo.STEREOCIS if mol is cis else ChemV1.BondStereo.STEREOTRANS)
    cis.ReplaceBond(1, trans.GetBondWithIdx(1))
    bond = cis.GetBondWithIdx(1)
    self.assertEqual((bond.GetStereo(), bond.GetStereoAtoms()),
                     (ChemV1.BondStereo.STEREOTRANS, [0, 3]))
    mol = ChemV2.MolFromSmiles("CCCCC=C")
    mol.ReplaceBond(4, trans.GetBondWithIdx(1))
    bond = mol.GetBondWithIdx(4)
    self.assertEqual((bond.GetBondType(), bond.GetStereo(), bond.GetStereoAtoms()),
                     (ChemV1.BondType.DOUBLE, ChemV1.BondStereo.STEREONONE, []))

  def test_replace_preserving_props(self):
    # v1 drops the new atom's and bond's properties (skearnes/rdkit#159).
    mol, donor = ChemV2.MolFromSmiles("CC"), ChemV2.MolFromSmiles("NN")
    for target, source, replace in ((mol.GetAtomWithIdx(0), donor.GetAtomWithIdx(0),
                                     mol.ReplaceAtom),
                                    (mol.GetBondWithIdx(0), donor.GetBondWithIdx(0),
                                     mol.ReplaceBond)):
      with self.subTest(function=replace.__name__):
        target.SetProp("both", "old")
        target.SetProp("old", "old")
        source.SetIntProp("both", 1)
        source.SetProp("new", "new")
        replace(0, source, preserveProps=True)
        self.assertEqual(target.GetPropsAsDict(includePrivate=False),
                         {"both": 1, "old": "old", "new": "new"})
        replace(0, source)
        self.assertEqual(target.GetPropsAsDict(includePrivate=False), {"both": 1, "new": "new"})

  def test_replace_errors(self):
    mol = ChemV2.MolFromSmiles("CO")
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.ReplaceAtom(2, ChemV2.Atom(6))
    with self.assertRaisesRegex(RuntimeError, "Range Error"):
      mol.ReplaceBond(1, mol.GetBondWithIdx(0))
    stale, stale_bond = mol.GetAtomWithIdx(0), mol.GetBondWithIdx(0)
    other = ChemV2.MolFromSmiles("CO")
    mol.RemoveAtom(1)
    for replace, handle in ((other.ReplaceAtom, stale), (other.ReplaceBond, stale_bond)):
      with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
        replace(0, handle)

  def test_add_bond_clears_the_cached_valences(self):
    mol = ChemV2.MolFromSmiles("C.C.C")
    mol.AddBond(0, 1, ChemV1.BondType.SINGLE)
    self.assertEqual([atom.NeedsUpdatePropertyCache() for atom in mol.GetAtoms()],
                     [True, True, False])
    self.assertTrue(mol.NeedsUpdatePropertyCache())
    mol.GetAtomWithIdx(0).UpdatePropertyCache()
    self.assertEqual(mol.GetAtomWithIdx(0).GetNumImplicitHs(), 3)
    mol.UpdatePropertyCache()
    self.assertFalse(mol.NeedsUpdatePropertyCache())
    mol.GetAtomWithIdx(0).ClearPropertyCache()
    self.assertTrue(mol.GetAtomWithIdx(0).NeedsUpdatePropertyCache())
    mol.ClearPropertyCache()
    self.assertTrue(mol.GetAtomWithIdx(2).NeedsUpdatePropertyCache())

  def test_strict_property_cache_matches_v1(self):
    v1 = ChemV1.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False)
    mol = ChemV2.Mol(v1)
    for update in (mol.UpdatePropertyCache, mol.GetAtomWithIdx(0).UpdatePropertyCache):
      with self.assertRaisesRegex(ChemV1.AtomValenceException, "Explicit valence for atom # 0 C"):
        update()
      update(strict=False)

  def test_context_manager(self):
    mol = ChemV2.MolFromSmiles("CCON")
    with mol as editing:
      self.assertIs(editing, mol)
      for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 6:
          mol.RemoveAtom(atom.GetIdx())
      self.assertEqual(mol.GetNumAtoms(), 4)
      with self.assertRaisesRegex(ValueError, "re-enter batchEdit"):
        mol.BeginBatchEdit()
    self.assertEqual(ChemV2.MolToSmiles(mol), "NO")
    with self.assertRaisesRegex(KeyError, "stop"):
      with mol:
        mol.RemoveAtom(0)
        raise KeyError("stop")
    self.assertEqual(mol.GetNumAtoms(), 2)
    mol.RemoveAtom(0)
    self.assertEqual(mol.GetNumAtoms(), 1)

  def test_constructor_copies_a_molecule(self):
    mol = ChemV2.MolFromSmiles("CO")
    copied = ChemV2.Mol(mol)
    self.assertIsInstance(copied, ChemV2.Mol)
    mol.RemoveAtom(0)
    self.assertEqual(copied.GetNumAtoms(), 2)

  def test_atom_setters_match_v1(self):
    v1 = ChemV1.MolFromSmiles("C[C@H](F)Cl")
    mol = ChemV2.Mol(v1)
    edits = (
      ("SetAtomicNum", 7),
      ("SetFormalCharge", -2),
      ("SetIsotope", 15),
      ("SetNumRadicalElectrons", 2),
      ("SetIsAromatic", True),
      ("SetHybridization", ChemV1.HybridizationType.SP2D),
      ("InvertChirality", ),
      ("SetChiralTag", ChemV1.ChiralType.CHI_SQUAREPLANAR),
      ("InvertChirality", ),
      ("SetAtomMapNum", 3),
      ("SetAtomMapNum", 2000),
      ("SetAtomMapNum", 0),
      ("SetAtomMapNum", 2000, True),
      ("SetAtomMapNum", -1, True),
    )
    for name, *args in edits:
      with self.subTest(edit=name, args=args):
        expected = outcome(getattr(v1.GetAtomWithIdx(1), name), *args)
        actual = outcome(getattr(mol.GetAtomWithIdx(1), name), *args)
        self.assertEqual(actual if expected is None else type(actual),
                         expected if expected is None else type(expected))
        self.assert_same_mol(v1, mol)
    with self.assertRaisesRegex(RuntimeError, "atom map number out of range"):
      mol.GetAtomWithIdx(0).SetAtomMapNum(1000, strict=True)

  def test_out_of_range_values_raise(self):
    atom = ChemV2.Atom(6)
    for name, value in (("SetAtomicNum", 256), ("SetFormalCharge", 128), ("SetIsotope", 65536),
                        ("SetNumRadicalElectrons", -1)):
      with self.subTest(method=name):
        with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
          getattr(atom, name)(value)

  def test_bond_setters_match_v1(self):
    v1 = ChemV1.MolFromSmiles("CC(F)=C(Cl)C")
    mol = ChemV2.Mol(v1)
    edits = (
      ("SetStereo", ChemV1.BondStereo.STEREOCIS),
      ("SetStereoAtoms", 5, 0),
      ("SetStereoAtoms", 0, 1),
      ("SetStereoAtoms", 0, 4),
      ("SetStereo", ChemV1.BondStereo.STEREOCIS),
      ("SetBondDir", ChemV1.BondDir.EITHERDOUBLE),
      ("SetIsAromatic", True),
      ("SetIsConjugated", True),
      ("SetBondType", ChemV1.BondType.TRIPLE),
      ("SetStereo", ChemV1.BondStereo.STEREONONE),
    )
    for name, *args in edits:
      with self.subTest(edit=name, args=args):
        expected = outcome(getattr(v1.GetBondWithIdx(2), name), *args)
        actual = outcome(getattr(mol.GetBondWithIdx(2), name), *args)
        self.assertEqual(type(actual), type(expected))
        self.assert_same_mol(v1, mol)

  def test_removals_make_handles_stale(self):
    message = "Get it from the molecule again"
    mol = ChemV2.MolFromSmiles("CCCC")
    atom, bond = mol.GetAtomWithIdx(3), mol.GetBondWithIdx(2)
    mol.AddBond(3, mol.AddAtom(ChemV2.Atom(8)), ChemV1.BondType.SINGLE)
    self.assertEqual((atom.GetIdx(), bond.GetIdx()), (3, 2))

    # Removing a bond leaves atoms' indices as they are.
    mol.RemoveBond(3, 4)
    self.assertEqual(atom.GetDegree(), 1)
    self.assertEqual(atom, mol.GetAtomWithIdx(3))
    for use in (bond.GetIdx, bond.GetBondType, bond.GetBeginAtom,
                lambda: bond.SetIsAromatic(True), lambda: bond.SetProp("key", "text")):
      with self.assertRaisesRegex(RuntimeError, message):
        use()
    self.assertNotEqual(bond, mol.GetBondWithIdx(2))

    bond = mol.GetBondWithIdx(0)
    neighbor, bond_atom = atom.GetNeighbors()[0], bond.GetBeginAtom()
    mol.RemoveAtom(4)
    for handle in (atom, bond, neighbor, bond_atom):
      with self.assertRaisesRegex(RuntimeError, message):
        handle.GetIdx()
    for use in (atom.GetAtomicNum, atom.GetNeighbors, atom.GetPropNames,
                lambda: atom.SetFormalCharge(1), lambda: mol.AddAtom(atom),
                lambda: ChemV2.Atom(atom)):
      with self.assertRaisesRegex(RuntimeError, message):
        use()
    self.assertNotEqual(atom, mol.GetAtomWithIdx(3))
    self.assertIs(atom.GetOwningMol(), mol)

  def test_batch_removals_count_when_committed(self):
    mol = ChemV2.MolFromSmiles("CCCC")
    atom, bond = mol.GetAtomWithIdx(0), mol.GetBondWithIdx(0)
    mol.BeginBatchEdit()
    mol.RemoveAtom(3)
    mol.RemoveBond(1, 2)
    self.assertEqual((atom.GetIdx(), bond.GetIdx()), (0, 0))
    mol.RollbackBatchEdit()
    self.assertEqual((atom.GetIdx(), bond.GetIdx()), (0, 0))
    mol.BeginBatchEdit()
    mol.RemoveAtom(3)
    mol.CommitBatchEdit()
    for handle in (atom, bond):
      with self.assertRaisesRegex(RuntimeError, "Get it from the molecule again"):
        handle.GetIdx()

  def test_new_atom_keeps_its_molecule_alive(self):
    atom = ChemV2.Atom("N")
    gc.collect()
    atom.SetFormalCharge(1)
    owner = atom.GetOwningMol()
    self.assertEqual(owner.GetNumAtoms(), 1)
    self.assertEqual(owner.GetAtomWithIdx(0), atom)


@contextlib.contextmanager
def pickled_properties(flags):
  """Sets the properties that pickles keep by default to those that flags names."""
  default = ChemV2.GetDefaultPickleProperties()
  ChemV2.SetDefaultPickleProperties(flags)
  try:
    yield
  finally:
    ChemV2.SetDefaultPickleProperties(default)


class NamedMol(ChemV2.Mol):
  """A subclass whose instances have attributes."""


def without_atom(mol, index):
  """Returns the molecule after removing an atom, for a worker process to call."""
  mol.RemoveAtom(index)
  return mol


class TestPickling(unittest.TestCase):

  def write(self, mol):
    return ChemV2.MolToCXSmiles(mol), ChemV2.MolToV3KMolBlock(mol, includeStereo=False)

  @pickled_properties(ChemV2.PropertyPickleOptions.AllProps)
  def test_round_trip(self):
    for smi in SMILES + ["C[C@H](F)Cl |(0,0,;1,0,;2,1,;2,-1,),&1:1,$a;;;b$|", ""]:
      mol = ChemV2.MolFromSmiles(smi)
      mol.SetProp("_Name", smi)
      mol.SetIntProp("count", 3)
      with self.subTest(smiles=smi):
        copies = [ChemV2.Mol(mol.ToBinary()), ChemV2.Mol(pklString=mol.ToBinary())]
        for protocol in range(2, pickle.HIGHEST_PROTOCOL + 1):
          copies.append(pickle.loads(pickle.dumps(mol, protocol)))
        for copied in copies:
          self.assertIs(type(copied), ChemV2.Mol)
          self.assertEqual(copied.GetNumAtoms(), mol.GetNumAtoms())
          if smi:
            self.assertEqual(self.write(copied), self.write(mol))
          self.assertEqual(ChemV1.MolToSmiles(copied.ToV1()), ChemV1.MolToSmiles(mol.ToV1()))

  def test_queries(self):
    query = ChemV2.MolFromSmarts("[$(C=O),N;!R]-[#6;D{2-}]")
    copied = pickle.loads(pickle.dumps(query))
    mol = ChemV2.MolFromSmiles("CC(=O)CCNCC")
    matches = mol.GetSubstructMatches(query)
    self.assertTrue(matches)
    self.assertEqual(mol.GetSubstructMatches(copied), matches)

  def test_property_flags(self):
    options = ChemV2.PropertyPickleOptions
    mol = ChemV2.MolFromSmiles("CO")
    mol.SetProp("public", "a")
    mol.SetProp("_private", "b")
    mol.GetAtomWithIdx(0).SetProp("atom", "c")

    def names(copied):
      return (copied.HasProp("public"), copied.HasProp("_private"),
              copied.GetAtomWithIdx(0).HasProp("atom"))

    for flags, expected in (
      (options.NoProps, (False, False, False)),
      (options.MolProps, (True, False, False)),
      (options.MolProps | options.PrivateProps, (True, True, False)),
      (options.AtomProps, (False, False, True)),
      (options.AllProps, (True, True, True)),
    ):
      with self.subTest(flags=flags):
        self.assertEqual(names(ChemV2.Mol(mol.ToBinary(flags))), expected)
        self.assertEqual(names(ChemV2.Mol(mol.ToBinary(propertyFlags=flags))), expected)
        with pickled_properties(flags):
          self.assertEqual(names(ChemV2.Mol(mol.ToBinary())), expected)
          self.assertEqual(names(pickle.loads(pickle.dumps(mol))), expected)
    everything = mol.ToBinary(options.AllProps)
    self.assertEqual(names(ChemV2.Mol(everything, options.AtomProps)), (False, False, True))
    self.assertEqual(names(ChemV2.Mol(everything, propertyFlags=options.NoProps)),
                     (False, False, False))

  def test_default_properties_match_v1(self):
    v1 = ChemV1.MolFromSmiles("C[C@H](F)Cl")
    v1.SetProp("_Name", "name")
    v1.SetProp("public", "a")
    v1.GetAtomWithIdx(0).SetAtomMapNum(3)
    v1.GetAtomWithIdx(1).SetProp("atom", "c")
    copied = ChemV1.Mol(v1.ToBinary())
    mol = ChemV2.Mol(ChemV2.Mol(v1).ToBinary())
    self.assertEqual(mol.GetPropsAsDict(True), copied.GetPropsAsDict(True))
    self.assertEqual([atom.GetPropsAsDict(True) for atom in mol.GetAtoms()],
                     [atom.GetPropsAsDict(True) for atom in copied.GetAtoms()])

  def test_subclass_keeps_its_attributes(self):
    mol = NamedMol(ChemV2.MolFromSmiles("CO"))
    for attributes in ({}, {"label": "methanol", "values": [1, 2]}):
      with self.subTest(attributes=attributes):
        mol.__dict__.update(attributes)
        copied = pickle.loads(pickle.dumps(mol))
        self.assertIs(type(copied), NamedMol)
        self.assertEqual(copied.__dict__, attributes)
        self.assertEqual(ChemV2.MolToSmiles(copied), "CO")

  def test_worker_process(self):
    with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as pool:
      mol = pool.submit(without_atom, ChemV2.MolFromSmiles("CCO"), 0).result(timeout=120)
    self.assertEqual(ChemV2.MolToSmiles(mol), "CO")

  def test_shared_references(self):
    mol = ChemV2.MolFromSmiles("CO")
    first, second = pickle.loads(pickle.dumps([mol, mol]))
    self.assertIs(first, second)

  def test_unpickled_molecules_can_be_edited(self):
    mol = pickle.loads(pickle.dumps(ChemV2.MolFromSmiles("CO")))
    atom = mol.GetAtomWithIdx(1)
    mol.RemoveAtom(0)
    self.assertEqual(ChemV2.MolToSmiles(mol), "O")
    with self.assertRaisesRegex(RuntimeError, "removed"):
      atom.GetAtomicNum()

  def test_errors(self):
    data = ChemV2.MolFromSmiles("CO").ToBinary()
    for damaged in (b"", b"not a pickle", data[:-1]):
      with self.subTest(data=damaged):
        with self.assertRaisesRegex(RuntimeError, "Bad pickle format"):
          ChemV2.Mol(damaged)
    with self.assertRaisesRegex(RuntimeError, "holds an ROMol"):
      ChemV2.Mol(ChemV1.MolFromSmiles("CO").ToBinary())
    with self.assertRaisesRegex(RuntimeError, "holds an RDMol"):
      ChemV1.Mol(data)
    for state in ((), (data, ), (data, None), "CO"):
      with self.subTest(state=state):
        with self.assertRaises(TypeError):  # with a message that lists the types
          ChemV2.Mol.__new__(ChemV2.Mol).__setstate__(state)


class TestSignatures(unittest.TestCase):

  MODULES = (
    (ChemV1, ChemV2),
    (rdFingerprintGeneratorV1, rdFingerprintGeneratorV2),
    (rdCIPLabelerV1, rdCIPLabelerV2),
    (rdDepictor, rdDepictorV2),
  )
  # v1 overloads that v2 binds differently, with the reason.
  EXCEPTIONS = {
    ("MolToV3KMolFile", ("mol", "filename", "params", "confId")):
    "v1 defaults params to True, which is not a MolWriterParams",
  }

  def test_takes_v1s_arguments(self):
    """Each v2 function binds every overload of its v1 namesake, with v1's names and defaults."""
    if not hasattr(ChemV1.MolToSmiles, "__nb_signature__"):
      self.skipTest("v1's bindings are not nanobind's")
    for v1_module, v2_module in self.MODULES:
      for name in dir(v2_module):
        v2_function = getattr(v2_module, name)
        v1_function = getattr(v1_module, name, None)
        if name.startswith("_") or isinstance(v2_function, type) or not callable(v1_function):
          continue
        v2_overloads = overloads(v2_function)
        for names, defaults in overloads(v1_function):
          if (name, names) in self.EXCEPTIONS:
            continue
          with self.subTest(function=name, parameters=names):
            matching = [
              v2_defaults for v2_names, v2_defaults in v2_overloads if v2_names == names
            ]
            self.assertTrue(matching, f"v2 binds {[names for names, _ in v2_overloads]}")
            self.assertIn(defaults,
                          [{key: v2_defaults.get(key)
                            for key in defaults} for v2_defaults in matching])

  def test_modules_have_the_v1_types_they_use(self):
    """Each v1 type in a v2 signature is in the v2 module named after the type's own."""
    modules = [
      importlib.import_module(f"rdkit.V2.Chem.{name}")
      for name in ("rdchem", "rdmolops", "rdmolfiles", "rdCIPLabeler", "rdDepictor",
                   "rdFingerprintGenerator")
    ]
    functions = []
    for module in modules:
      for value in vars(module).values():
        functions.append(value)
        if isinstance(value, type) and value.__module__.startswith("rdkit.V2."):
          functions.extend(getattr(value, name) for name in dir(value))
    used = set()
    for function in functions:
      for signature, *_ in getattr(function, "__nb_signature__", ()):
        used.update(re.findall(r"\brdkit\.Chem\.(\w+)\.(\w+)", signature))
    used.remove(("rdchem", "Mol"))  # which ChemV2.Mol converts, and has the name of
    used.update(
      ("rdchem", name)
      for name in ("AtomKekulizeException", "AtomSanitizeException", "AtomValenceException",
                   "AtomMonomerType", "AtomPDBResidueInfo", "ConformerException",
                   "KekulizeException", "MolSanitizeException", "StereoDescriptor",
                   "StereoGroupType", "StereoSpecified", "StereoType"))
    used.update((("rdmolfiles", "BadFileException"), ("rdmolfiles", "CXSmilesFields"),
                 ("rdmolfiles", "FileParseException"), ("rdCIPLabeler", "MaxIterationsExceeded")))
    used.update(
      ("rdFingerprintGenerator", name)
      for name in ("AdditionalOutput", "AtomPairFingerprintOptions", "MorganFingerprintOptions",
                   "RDKitFingerprintOptions", "TopologicalTorsionFingerprintOptions"))
    for module, name in sorted(used):
      with self.subTest(module=module, name=name):
        expected = getattr(importlib.import_module(f"rdkit.V1.Chem.{module}"), name)
        self.assertIs(getattr(importlib.import_module(f"rdkit.V2.Chem.{module}"), name, None),
                      expected)
        if hasattr(ChemV1, name):
          self.assertIs(getattr(ChemV2, name, None), expected)

  def test_exports_the_values_of_v1s_enums(self):
    exported = set()
    for module in ("rdchem", "rdmolfiles", "rdmolops", "rdFingerprintGenerator", "rdCIPLabeler"):
      v1 = importlib.import_module(f"rdkit.V1.Chem.{module}")
      v2 = importlib.import_module(f"rdkit.V2.Chem.{module}")
      for enumeration in vars(v2).copy().values():
        if not (isinstance(enumeration, type) and issubclass(enumeration, enum.Enum)):
          continue
        for name, value in enumeration.__members__.items():
          if getattr(v1, name, None) is value:
            with self.subTest(module=module, name=name):
              self.assertIs(getattr(v2, name, None), value)
              exported.add(name)
    self.assertLessEqual({"SANITIZE_ALL", "CHI_TETRAHEDRAL_CW", "AROMATICITY_MDL", "STEREO_OR"},
                         exported)
    self.assertIs(ChemV2.SANITIZE_ALL, ChemV1.SANITIZE_ALL)
    self.assertFalse(hasattr(ChemV2, "SINGLE"))

  def test_methods_take_v1s_arguments(self):
    """Each method v2 shares with v1 binds v1's overloads, with v1's names and defaults."""
    if not hasattr(ChemV1.Mol.SetProp, "__nb_signature__"):
      self.skipTest("v1's bindings are not nanobind's")
    classes = (
      (ChemV1.RWMol, ChemV2.Mol),
      (ChemV1.Atom, ChemV2.Atom),
      (ChemV1.Bond, ChemV2.Bond),
    )
    for v1_class, v2_class in classes:
      for name in dir(v2_class):
        v1_method = getattr(v1_class, name, None)
        if name.startswith("_") or v1_method is None:
          continue
        with self.subTest(cls=v2_class.__name__, method=name):
          expected = [(parameters[1:], defaults) for parameters, defaults in overloads(v1_method)]
          if name in SEARCH_METHODS:
            # v1 repeats each overload for a MolBundle, which v2 does not have.
            expected = expected[::2]
          if name == "GetNumAtoms":
            # v1's overload without arguments repeats the defaults of the other.
            expected.remove(((), {}))
          actual = [(parameters[1:], defaults)
                    for parameters, defaults in overloads(getattr(v2_class, name))]
          self.assertEqual(actual, expected)


class TestThreads(unittest.TestCase):

  def run_threads(self, *workers):
    """Runs each worker on its own thread and fails if any takes over a minute."""
    with ThreadPoolExecutor(len(workers)) as pool:
      futures = [pool.submit(worker) for worker in workers]
      return [future.result(timeout=60) for future in futures]

  def test_concurrent_parsing(self):

    def parse():
      return [ChemV1.MolToSmiles(ChemV2.MolFromSmiles(smi).ToV1()) for smi in SMILES * 10]

    expected = [ChemV1.MolToSmiles(ChemV1.MolFromSmiles(smi)) for smi in SMILES * 10]
    for result in self.run_threads(*[parse] * 8):
      self.assertEqual(result, expected)

  def test_concurrent_reads(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccc2ccccc2c1"))

    def copy_and_convert():
      return {ChemV1.MolToSmiles(ChemV2.Mol(mol).ToV1()) for _ in range(100)}

    results = self.run_threads(*[copy_and_convert] * 8)
    self.assertEqual(set().union(*results), {"c1ccc2ccccc2c1"})

  def test_concurrent_pickling(self):
    mol = ChemV2.MolFromSmiles("C[C@H](N)C(=O)O.c1ccc2ccccc2c1")
    data = mol.ToBinary()

    def pickle_and_read():
      return {(mol.ToBinary(), ChemV2.Mol(data).ToBinary()) for _ in range(100)}

    for result in self.run_threads(*[pickle_and_read] * 8):
      self.assertEqual(result, {(data, data)})

  def test_concurrent_writing(self):
    v1 = ChemV1.MolFromSmiles("C[C@H](N)C(=O)O.c1ccc2ccccc2c1")
    mol = ChemV2.Mol(v1)
    params = ChemV1.SmilesWriteParams()
    params.doKekule = True

    def write():
      return [(ChemV2.MolToSmiles(mol), ChemV2.MolToSmiles(mol, params),
               ChemV2.MolFragmentToSmiles(mol, [0, 1, 2, 3])) for _ in range(100)]

    expected = [(ChemV1.MolToSmiles(v1), ChemV1.MolToSmiles(
      v1, params), ChemV1.MolFragmentToSmiles(v1, [0, 1, 2, 3]))] * 100
    for result in self.run_threads(*[write] * 8):
      self.assertEqual(result, expected)

  def test_concurrent_cx_writing(self):
    v1 = ChemV1.MolFromSmiles("C[C@H](F)Cl.C[C@@H](F)Br |(-1.3,0,;0,0,;0.75,1.3,;0.75,-1.3,;"
                              "3,0,;4,0,;4.75,1.3,;4.75,-1.3,),&1:1,o1:5,atomProp:0.p.v|")
    mol = ChemV2.Mol(v1)
    params = ChemV1.SmilesWriteParams()
    restore = ChemV1.RestoreBondDirOption.RestoreBondDirOptionTrue

    def write():
      return [(
        ChemV2.MolToCXSmiles(mol),
        ChemV2.MolToCXSmiles(mol, params, restoreBondDirs=restore),
        ChemV2.MolFragmentToCXSmiles(mol, [0, 1, 2, 3]),
      ) for _ in range(100)]

    expected = [(ChemV1.MolToCXSmiles(v1), ChemV1.MolToCXSmiles(
      v1, params,
      restoreBondDirs=restore), ChemV1.MolFragmentToCXSmiles(ChemV1.Mol(v1), [0, 1, 2, 3]))] * 100
    for result in self.run_threads(*[write] * 8):
      self.assertEqual(result, expected)

  def test_concurrent_mol_block_writing(self):
    params = ChemV1.MolWriterParams()
    params.kekulize = False
    with legacy_stereo(False):
      v1 = ChemV1.MolFromSmiles("C[C@H](N)C(=O)O.c1ccc2ccccc2c1")
      rdDepictor.Compute2DCoords(v1)
      expected = [(ChemV1.MolToMolBlock(v1), ChemV1.MolToV2KMolBlock(
        v1, params), ChemV1.MolToV3KMolBlock(v1))] * 100
    mol = ChemV2.Mol(v1)

    def write():
      return [(ChemV2.MolToMolBlock(mol), ChemV2.MolToV2KMolBlock(mol, params),
               ChemV2.MolToV3KMolBlock(mol)) for _ in range(100)]

    for result in self.run_threads(*[write] * 8):
      self.assertEqual(result, expected)

  def test_concurrent_random_writing(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C[C@H](N)C(=O)O.c1ccc2ccccc2c1"))

    def write():
      return {ChemV1.CanonSmiles(ChemV2.MolToSmiles(mol, doRandom=True)) for _ in range(100)}

    results = self.run_threads(*[write] * 8)
    self.assertEqual(set().union(*results), {ChemV2.MolToSmiles(mol)})

  def test_concurrent_searches(self):
    """Threads share a recursive query while another changes a molecule being searched."""
    mols = [ChemV2.MolFromSmiles(smi) for smi in SMILES]
    query = ChemV2.MolFromSmarts("[$([#6]~[#8]),$([#6]~[#7])]")
    carbon, edited = ChemV2.MolFromSmarts("[#6]"), ChemV2.MolFromSmiles("CCO")

    def search():
      return [[mol.GetSubstructMatches(query) for mol in mols] for _ in range(50)]

    def match():
      return {(edited.HasSubstructMatch(query),
               carbon.GetAtomWithIdx(0).Match(edited.GetAtomWithIdx(0))) for _ in range(1000)}

    def write():
      for _ in range(1000):
        edited.GetAtomWithIdx(0).SetIsotope(13)
        edited.GetAtomWithIdx(0).SetIsotope(0)

    v1_query = ChemV1.MolFromSmarts("[$([#6]~[#8]),$([#6]~[#7])]")
    expected = [ChemV1.MolFromSmiles(smi).GetSubstructMatches(v1_query) for smi in SMILES]
    results = self.run_threads(*[search] * 4, match, match, write)
    self.assertEqual(results[:4], [[expected] * 50] * 4)
    self.assertEqual(results[4:6], [{(True, True)}] * 2)

  def test_reads_during_writes(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1ccc2ccccc2c1"))

    def write():
      for _ in range(200):
        ChemV2.Kekulize(mol, clearAromaticFlags=True)
        ChemV2.SetAromaticity(mol)

    def read():
      seen = set()
      for _ in range(200):
        seen.add(ChemV1.MolToSmiles(ChemV2.Mol(mol).ToV1()))
        mol.GetAtomWithIdx(0).GetIsAromatic()
      return seen

    results = self.run_threads(write, read, read, read, read)
    self.assertLessEqual(set().union(*results[1:]), {"c1ccc2ccccc2c1", "C1=CC=C2C=CC=CC2=C1"})

  def test_concurrent_edits(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C" * 20))

    def edit():
      for _ in range(300):
        mol.AddBond(0, mol.AddAtom(ChemV2.Atom(8)), ChemV1.BondType.SINGLE)
        mol.RemoveAtom(20)

    def read():
      stale = 0
      for _ in range(300):
        try:
          for atom in mol.GetAtoms():
            self.assertEqual(atom.GetAtomicNum(), 6 if atom.GetIdx() < 20 else 8)
        except RuntimeError as error:
          self.assertIn("Get it from the molecule again", str(error))
          stale += 1
        starts, neighbors, _ = mol.GetAdjacency()
        self.assertEqual(starts[-1], len(neighbors))
      return stale

    self.run_threads(edit, read, read, read)
    self.assertEqual(mol.GetNumAtoms(), 20)

  def test_concurrent_inserts_in_both_directions(self):
    first, second = ChemV2.MolFromSmiles("CO"), ChemV2.MolFromSmiles("NCC")
    atom, second_atom = first.GetAtomWithIdx(0), second.GetAtomWithIdx(0)

    def copy_atoms(target, source):
      for _ in range(500):
        target.AddAtom(source)
        target.ReplaceAtom(1, source)

    def insert(target, source):
      for _ in range(5):
        target.InsertMol(source)

    self.run_threads(lambda: copy_atoms(first, second_atom), lambda: copy_atoms(second, atom),
                     lambda: insert(first, second), lambda: insert(second, first),
                     lambda: insert(first, first))
    self.assertGreaterEqual(first.GetNumAtoms(), 502)
    self.assertGreaterEqual(second.GetNumAtoms(), 503)

  def test_concurrent_properties(self):
    mol = ChemV2.Mol(ChemV1.MolFromSmiles("C" * 20))

    def write(name):
      for i in range(500):
        mol.SetProp(name, "x" * (i % 50))
        mol.GetAtomWithIdx(i % 20).SetIntProp(name, i)
        mol.GetAtomWithIdx(i % 20).ClearProp(name)
        mol.ClearProp(name)

    def read():
      for i in range(500):
        for text in mol.GetPropsAsDict(autoConvertStrings=False).values():
          self.assertEqual(text.strip("x"), "")
        mol.GetAtomWithIdx(i % 20).GetPropsAsDict()
        mol.GetProp("a", default=None)

    self.run_threads(*(lambda name=name: write(name) for name in "ab"), read, read)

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
      mol = ChemV2.Mol(ChemV1.MolFromSmiles("c1cccc1", sanitize=False))

      def write():
        for _ in range(100):
          ChemV2.SanitizeMol(mol, catchErrors=True)

      def read():
        for _ in range(2000):
          mol.GetAtomWithIdx(0).GetAtomicNum()

      self.run_threads(write, read, read, read)
    finally:
      rdBase.LogToCppStreams()
      logger.propagate = propagate
      logger.removeHandler(handler)


class TestSDWriter(unittest.TestCase):

  def setUp(self):
    for context in (legacy_stereo(False), rdBase.BlockLogs()):
      context.__enter__()
      self.addCleanup(context.__exit__, None, None, None)

  def with_properties(self):
    """Returns a v1 molecule with each kind of property, and its v2 copy."""
    v1 = with_conformers("CCO", [0, 3])
    v1.SetProp("_Name", "ethanol")
    v1.SetProp("text", "caf\u00e9")
    v1.SetProp("two lines", "a\nb")
    v1.SetProp("blank line", "a\n\nb")
    v1.SetProp("computed", "c", computed=True)
    v1.SetProp("_private", "p")
    v1.SetIntProp("int", -3)
    v1.SetDoubleProp("double", 0.1)
    v1.SetBoolProp("bool", True)
    return v1, ChemV2.Mol(v1)

  def test_text_matches_v1(self):
    for label, v1, mol in mol_block_writing_mols() + [("properties", *self.with_properties())]:
      for args, kwargs in (((), {}), ((-1, False, True, 4), {}), ((), dict(kekulize=False)),
                           ((), dict(force_v3000=True)), ((), dict(molid=0)), ((), dict(confId=3))):
        with self.subTest(mol=label, args=args, kwargs=kwargs):
          self.assertEqual(written(ChemV2.SDWriter.GetText, mol, *args, **kwargs),
                           written(ChemV1.SDWriter.GetText, v1, *args, **kwargs))

  def write_all(self, writer, mols):
    """Writes the molecules with each setting."""
    for mol in mols:
      writer.write(mol)
    writer.write(mols[-1], 3)
    writer.write(mol=mols[-1], confId=3)
    writer.SetForceV3000(True)
    writer.SetKekulize(False)
    for props in (("int", "missing", "_Name"), ["computed"], []):
      writer.SetProps(props)
      writer.write(mols[-1])

  def test_files_match_v1(self):
    inputs = [(v1, mol) for _, v1, mol in mol_block_writing_mols()] + [self.with_properties()]
    texts = []
    for chem, mols in zip((ChemV1, ChemV2), zip(*inputs)):
      file = io.StringIO()
      with tempfile.TemporaryDirectory() as directory:
        path = pathlib.Path(directory, "test.sdf")
        for target in (str(path), path, file):
          with chem.SDWriter(target) as writer:
            self.write_all(writer, mols)
            self.assertEqual(writer.NumMols(), len(mols) + 5)
          texts.append(file.getvalue() if target is file else path.read_text(encoding="utf-8"))
        compressed = os.path.join(directory, "test.sdf.gz")
        with gzip.open(compressed, "wt", encoding="utf-8") as zipped:
          with chem.SDWriter(zipped) as writer:
            self.write_all(writer, mols)
        with gzip.open(compressed, "rt", encoding="utf-8") as zipped:
          texts.append(zipped.read())
    self.assertEqual(texts[0].count("$$$$"), len(inputs) + 5)
    for text in texts[1:]:
      self.assertEqual(text, texts[0])

  def test_written_records_read_back(self):
    _, mol = self.with_properties()
    file = io.StringIO()
    with ChemV2.SDWriter(file) as writer:
      writer.write(mol)
    supplier = ChemV2.SDMolSupplier()
    supplier.SetData(file.getvalue())
    read, = supplier
    self.assertEqual(ChemV2.MolToSmiles(read), "CCO")
    for name in ("_Name", "text", "two lines", "int"):
      self.assertEqual(read.GetProp(name), mol.GetProp(name))

  def test_settings(self):
    writer = ChemV2.SDWriter(io.StringIO())
    self.assertEqual((writer.GetForceV3000(), writer.GetKekulize(), writer.NumMols()),
                     (False, True, 0))
    writer.SetForceV3000(True)
    writer.SetKekulize(False)
    self.assertEqual((writer.GetForceV3000(), writer.GetKekulize()), (True, False))

  def test_opening(self):
    with self.assertRaisesRegex(OSError, "Bad output file /missing/test.sdf"):
      ChemV2.SDWriter("/missing/test.sdf")
    for file in (io.BytesIO(), 5):
      with self.subTest(file=file):
        with self.assertRaisesRegex(ValueError, "Need a text mode file object"):
          ChemV2.SDWriter(file)
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      ChemV2.SDWriter(None)

  def test_closing(self):
    _, mol = self.with_properties()
    file = io.StringIO()
    writer = ChemV2.SDWriter(file)
    with writer as opened:
      self.assertIs(opened, writer)
      opened.write(mol)
    writer.close()
    self.assertFalse(file.closed)
    self.assertEqual(writer.NumMols(), 1)
    for call in (writer.flush, lambda: writer.write(mol)):
      with self.assertRaisesRegex(RuntimeError, "no output stream"):
        call()
    self.assertEqual(file.getvalue(), ChemV2.SDWriter.GetText(mol, molid=0))

  def test_flushing(self):
    _, mol = self.with_properties()
    expected = ChemV2.SDWriter.GetText(mol, molid=0)
    with tempfile.TemporaryDirectory() as directory:
      path = pathlib.Path(directory, "test.sdf")
      with ChemV2.SDWriter(path) as writer:
        writer.write(mol)
        writer.flush()
        self.assertEqual(path.read_text(encoding="utf-8"), expected)
      with open(path, "w", encoding="utf-8") as file:
        writer = ChemV2.SDWriter(file)
        writer.write(mol)
        writer.flush()
        self.assertEqual(path.read_text(encoding="utf-8"), expected)

  def test_molecules_that_cannot_be_written(self):
    _, mol = self.with_properties()
    file = io.StringIO()
    writer = ChemV2.SDWriter(file)
    writer.write(mol)
    with self.assertRaisesRegex(ValueError, "Can.t find conformation with ID: 9"):
      writer.write(mol, confId=9)
    with self.assertRaisesRegex(TypeError, "incompatible function arguments"):
      writer.write(ChemV1.MolFromSmiles("CC"))
    writer.write(mol)
    self.assertEqual(writer.NumMols(), 2)
    self.assertEqual(file.getvalue(),
                     "".join(ChemV2.SDWriter.GetText(mol, molid=molid) for molid in range(2)))

  def test_error_in_python_file_raises(self):

    class Failing(io.StringIO):
      """Fails to write its second record."""

      def write(self, text):
        if self.tell() and not self.failed:
          self.failed = True
          raise OSError("disk failure")
        return super().write(text)

    _, mol = self.with_properties()
    file = Failing()
    file.failed = False
    writer = ChemV2.SDWriter(file)
    writer.write(mol)
    with self.assertRaisesRegex(OSError, "disk failure"):
      writer.write(mol)
    writer.write(mol)
    self.assertEqual(file.getvalue(),
                     "".join(ChemV2.SDWriter.GetText(mol, molid=molid) for molid in (0, 2)))

  def test_threads_share_a_writer(self):
    count = 200
    mols = []
    for i in range(count):
      mol = ChemV2.Mol(with_conformers("CCO", [0]))
      mol.SetIntProp("number", i)
      mols.append(mol)
    with tempfile.TemporaryDirectory() as directory, ThreadPoolExecutor(4) as pool:
      path = os.path.join(directory, "test.sdf")
      with gzip.open(path + ".gz", "wt") as zipped:
        for target in (path, zipped):
          with ChemV2.SDWriter(target) as writer:
            list(pool.map(writer.write, mols))
            self.assertEqual(writer.NumMols(), count)
      with open(path) as file, gzip.open(path + ".gz", "rt") as zipped:
        for source in (file, zipped):
          records = source.read().split("$$$$\n")
          self.assertEqual(records.pop(), "")
          numbers = set()
          for i, record in enumerate(records):
            self.assertIn(f">  <number>  ({i + 1}) \n", record)
            numbers.add(int(record.splitlines()[-2]))
          self.assertEqual(numbers, set(range(count)))


if __name__ == "__main__":
  unittest.main()
