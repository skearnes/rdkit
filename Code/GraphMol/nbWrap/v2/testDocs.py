#
#  Copyright (C) 2026 RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Runs the pycon examples in the v2 Markdown documents as doctests.

The examples in each document share one namespace, in document order.
"""

import doctest
import os
import re
import unittest

DOCUMENTS = ("README-v2.md", "README-v2-porting.md")
BLOCK = re.compile(r"^```pycon\n(.*?)^```", re.MULTILINE | re.DOTALL)


class TestDocs(unittest.TestCase):

  def test_documents(self):
    parser = doctest.DocTestParser()
    for name in DOCUMENTS:
      with self.subTest(document=name):
        path = os.path.join(os.environ["RDBASE"], name)
        with open(path) as f:
          text = f.read()
        examples = []
        for block in BLOCK.finditer(text):
          offset = text.count("\n", 0, block.start(1))
          for example in parser.get_examples(block.group(1)):
            example.lineno += offset
            examples.append(example)
        self.assertTrue(examples, f"{name} has no pycon examples")
        test = doctest.DocTest(examples, {}, name, path, 0, None)
        runner = doctest.DocTestRunner(optionflags=doctest.ELLIPSIS)
        runner.run(test)
        self.assertEqual(runner.failures, 0, f"{name}: {runner.failures} examples failed")


if __name__ == "__main__":
  unittest.main()
