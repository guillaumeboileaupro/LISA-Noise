# SPDX-License-Identifier: GPL-3.0-only
import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np

from lisa_noise import noise_evidence
from lisa_noise.link_covariance import LINKS

NATIVE = importlib.util.find_spec("lisa_noise_native") is not None
BACKEND = "rust" if NATIVE else "python"


class EvidenceTests(unittest.TestCase):
    def test_command_and_files(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)/"evidence"
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(noise_evidence.main(
                    [str(out), "--seed", "3", "--backend", BACKEND]), 0)
            evidence = json.loads((out/"evidence.json").read_text())
            self.assertEqual(json.loads(stdout.getvalue()), evidence)
            self.assertEqual(evidence["qualification"], "numerical fixture")
            self.assertEqual({p.name for p in out.iterdir()},
                             set(evidence["files_sha256"]) | {"evidence.json"})
            for name, digest in evidence["files_sha256"].items():
                self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(), digest)
            # The published driver samples reproduce the published link samples.
            with np.load(out/"samples.npz", allow_pickle=False) as x:
                np.testing.assert_allclose(
                    x["link_samples"], x["tm_samples"]+x["oms_samples"]
                    + x["retarded_reverse_tm_samples"], rtol=1e-13, atol=0)
            with np.load(out/"spectra.npz", allow_pickle=False) as x:
                i, j = LINKS.index("12"), LINKS.index("21")
                np.testing.assert_allclose(x["link_csd"][:, i, i].real,
                                           x["oms_psd"][:, i]+x["tm_psd"][:, i]+x["tm_psd"][:, j],
                                           rtol=1e-13, atol=0)
            first = {p.name: p.read_bytes() for p in out.iterdir()}
            noise_evidence.write(Path(root)/"again", 3, BACKEND)
            self.assertEqual(first, {p.name: p.read_bytes()
                                     for p in (Path(root)/"again").iterdir()})
            with self.assertRaises(FileExistsError):
                noise_evidence.write(out, 3, BACKEND)

    def test_seeds_and_backends(self):
        for seed in range(5):
            self.assertTrue(noise_evidence.build(seed, "python")[1]["passed"], seed)
        for seed in (-1, 1.5, True, 2**53):
            with self.assertRaises(ValueError):
                noise_evidence.build(seed, "python")
        with self.assertRaises(ValueError):
            noise_evidence.build(1, "other")
        self.assertNotIn("native_reference_error", noise_evidence.build(1, "python")[1]["checks"])
        if os.environ.get("LISA_NOISE_REQUIRE_NATIVE") == "1":
            self.assertTrue(NATIVE)
        if NATIVE:
            evidence = noise_evidence.build(1, "rust")[1]
            self.assertTrue(evidence["checks"]["native_reference_error"]["passed"])

    def test_wrong_delay_sign_is_reported(self):
        advance = tuple(-x for x in noise_evidence.LIGHT_TIMES_S)
        real = noise_evidence._retarded_reverse

        def wrong(tm):
            with mock.patch.object(noise_evidence, "LIGHT_TIMES_S", advance):
                return real(tm)

        with mock.patch.object(noise_evidence, "_retarded_reverse", wrong):
            evidence = noise_evidence.build(1, "python")[1]
        self.assertFalse(evidence["passed"])
        failed = {k for k, c in evidence["checks"].items() if not c["passed"]}
        self.assertIn("measured_delay_max_standard_errors", failed)
        self.assertLessEqual(failed, {"measured_delay_max_standard_errors",
                                      "measured_links_max_standard_errors"})


if __name__ == "__main__":
    unittest.main()
