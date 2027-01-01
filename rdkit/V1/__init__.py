#
#  Copyright (C) 2027 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""RDKit v1 by name: rdkit.V1.Chem is rdkit.Chem, and so on for each module of rdkit.

>>> from rdkit import Chem
>>> from rdkit.V1 import Chem as ChemV1
>>> ChemV1 is Chem
True
"""

import importlib
import importlib.abc
import importlib.util
import sys


def _rdkit_name(name):
  """Returns the name in rdkit of a module of this package."""
  return "rdkit" + name[len(__name__):]


class _AliasImporter(importlib.abc.MetaPathFinder, importlib.abc.Loader):
  """Imports the modules of rdkit as modules of this package, without a second copy."""

  def find_spec(self, fullname, path, target=None):
    if not fullname.startswith(__name__ + "."):
      return None
    if importlib.util.find_spec(_rdkit_name(fullname)) is None:
      return None
    return importlib.util.spec_from_loader(fullname, self)

  def exec_module(self, module):
    # The import system returns what is in sys.modules once this is done.
    sys.modules[module.__name__] = importlib.import_module(_rdkit_name(module.__name__))


# This goes ahead of Python's own finder, which would find rdkit.V1.Chem.AllChem's file through
# the path of rdkit.Chem and load it again.
sys.meta_path.insert(0, _AliasImporter())
