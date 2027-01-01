# SPDX-License-Identifier: GPL-3.0-only
"""Run the code of the example notebooks."""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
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


    def test_distributed_csd(self):
        script = EXAMPLES/"distributed"/"correlated_csd.py"

        def call(*args):
            return subprocess.run([sys.executable, str(script), *map(str, args)], capture_output=True, text=True)
        with tempfile.TemporaryDirectory() as scratch:
            outputs = []
            for tasks, block in ((1, 16), (5, 1)):
                run = Path(scratch)/str(tasks)
                grid = ("--bins", 4099, "--spacing-hz", 1e-6, "--tasks", tasks)
                self.assertEqual(call("prepare", run, *grid).returncode, 0)
                for i in range(tasks):
                    self.assertEqual(call("task", run, i, "--workers", 2, "--block-mib", block).returncode, 0)
                self.assertEqual(call("merge", run).returncode, 0)
                outputs.append((run/"csd.c128").read_bytes())
            self.assertEqual(outputs[0], outputs[1])
            self.assertEqual(len(outputs[0]), 4099*36*16)
            part = run/"parts"/"00002.c128"
            data = part.read_bytes()
            part.write_bytes(data[:-1]+bytes([data[-1] ^ 1]))
            broken = call("merge", run)
            self.assertNotEqual(broken.returncode, 0)
            self.assertIn("submit again: 2", broken.stderr)
            self.assertEqual(call("task", run, 2).returncode, 0)
            self.assertEqual(part.read_bytes(), data)
            self.assertNotEqual(call("prepare", run, *grid[:-1], 4).returncode, 0)


if __name__ == "__main__":
    unittest.main()
