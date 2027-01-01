#
#  Copyright (C) 2027 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Tests for rdkit.V1, the alias of rdkit."""

import importlib
import importlib.util
import pickle
import subprocess
import sys
import unittest

from rdkit import Chem
from rdkit.V1 import Chem as ChemV1


class TestV1(unittest.TestCase):

  def test_modules_are_rdkits(self):
    for name in ("Chem", "Chem.AllChem", "Chem.rdchem", "Chem.rdFingerprintGenerator",
                 "Chem.Scaffolds.MurckoScaffold", "DataStructs", "DataStructs.cDataStructs",
                 "Geometry", "rdBase"):
      with self.subTest(name=name):
        self.assertIs(importlib.import_module(f"rdkit.V1.{name}"),
                      importlib.import_module(f"rdkit.{name}"))

  def test_import_statements(self):
    import rdkit.V1.Chem.Descriptors
    from rdkit.Chem import AllChem, Descriptors
    from rdkit.V1.Chem import AllChem as AllChemV1
    self.assertIs(ChemV1, Chem)
    self.assertIs(AllChemV1, AllChem)
    self.assertIs(rdkit.V1.Chem.Descriptors, Descriptors)

  def test_v1_first(self):
    """A module that rdkit.V1 loads is the one that rdkit gives afterwards, and has its name."""
    code = """
import sys
from rdkit.V1.Chem import rdFingerprintGenerator as v1
assert sys.modules["rdkit.Chem.rdFingerprintGenerator"] is v1
from rdkit.Chem import rdFingerprintGenerator
assert rdFingerprintGenerator is v1
print(v1.__name__, v1.__spec__.name)
"""
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    self.assertEqual(result.returncode, 0, result.stderr)
    self.assertEqual(result.stdout.split(), ["rdkit.Chem.rdFingerprintGenerator"] * 2)
    self.assertNotIn("already registered", result.stderr)

  def test_pickles_name_rdkit(self):
    data = pickle.dumps(ChemV1.MolFromSmiles("CCO"))
    self.assertNotIn(b"V1", data)
    self.assertIs(type(pickle.loads(data)), Chem.Mol)

  def test_missing_modules(self):
    for name in ("Missing", "Chem.Missing"):
      with self.subTest(name=name):
        self.assertIsNone(importlib.util.find_spec(f"rdkit.V1.{name}"))
        with self.assertRaisesRegex(ModuleNotFoundError, rf"No module named 'rdkit\.V1\.{name}'"):
          importlib.import_module(f"rdkit.V1.{name}")


if __name__ == "__main__":
  unittest.main()
