# SPDX-License-Identifier: GPL-3.0-only
"""Run the code of the example notebooks."""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import unittest

import numpy as np

EXAMPLES = Path(__file__).resolve().parents[1]/"examples"
NATIVE = importlib.util.find_spec("lisa_noise_native") is not None


@unittest.skipUnless(NATIVE or os.environ.get("LISA_NOISE_REQUIRE_NATIVE") == "1",
                     "native extension required")
class ExampleTests(unittest.TestCase):
    def test_correlated_links(self):
        notebook = json.loads((EXAMPLES/"correlated_links.ipynb").read_text())
        names, out = {}, io.StringIO()
        with contextlib.redirect_stdout(out):
            for cell in notebook["cells"]:
                if cell["cell_type"] == "code":
                    self.assertEqual(cell["outputs"], [])
                    exec("".join(cell["source"]), names)
        self.assertIn("coherence 12-13", out.getvalue())
        low = names["coherence"](names["correlated"], 0, 2)[0]
        self.assertTrue(.10 < low < 1/9, low)  # 1/9 for test-mass noise alone
        self.assertEqual(names["coherence"](names["independent"], 0, 2).max(), 0)
        self.assertTrue(np.all(names["power"] > 0))


if __name__ == "__main__":
    unittest.main()
