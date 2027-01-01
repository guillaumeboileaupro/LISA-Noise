# SPDX-License-Identifier: GPL-3.0-only
"""Expected spectra of the noise-4a archive, without downloading it."""
from pathlib import Path
import sys
import unittest

import numpy as np

from lisa_noise.fractional_frequency import C_M_S

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import noise_reference_model as model  # noqa: E402


class NoiseReferenceTests(unittest.TestCase):
    def test_published_michelson_formula(self):
        """Transfer functions printed in the archive's generation notebook."""
        f = np.geomspace(1e-4, .1, 200)
        w, arm = 2*np.pi*f, model.LIGHT_TIME_S
        common = 16*np.sin(w*arm)**2*np.sin(2*w*arm)**2
        tm = (2*model.ACCELERATION_ASD/(w*C_M_S))**2*(1+(4e-4/f)**2)
        oms = (model.DISPLACEMENT_ASD*w/C_M_S)**2*(1+(2e-3/f)**4)
        expected = model.CARRIER_HZ**2*common*(4*oms+(3+np.cos(2*w*arm))*tm)
        aet = model.expected_csd(f)
        xyz = model.AET.T@aet@model.AET
        for i in range(3):
            np.testing.assert_allclose(xyz[:, i, i].real, expected, rtol=1e-11)
        # Equal arms and levels: A, E and T are uncorrelated.
        scale = np.sqrt(np.einsum("fii->fi", aet.real))
        cross = abs(aet)/scale[:, :, None]/scale[:, None, :]-np.eye(3)
        self.assertLess(cross.max(), 1e-6)

    def test_digital_filters_vanish_at_low_frequency(self):
        f = np.array([1e-4, 1e-3, 1e-2, .05])
        tm, oms = model._discrete_over_continuous(f)
        np.testing.assert_allclose(tm[:2], 1, atol=2e-4)
        np.testing.assert_allclose(oms[:2], 1, atol=2e-4)
        self.assertLess(oms[3], .9)

    def test_committed_archive_values(self):
        for variant in model.VARIANTS:
            _, ratio, score = model.committed_comparison(variant)
            self.assertEqual(ratio.shape, (5, 3))
            self.assertLess(abs(score).max(), 4)
            # 99.9 % point of chi2 with 15 degrees of freedom.
            self.assertLess((score**2).sum(), 37.7)

    def test_band_residuals(self):
        """Hann periodograms of white noise, scaled to the model."""
        n, segments = 4096, 120
        rng = np.random.default_rng(4)
        window = np.hanning(n)
        power = np.zeros((n//2+1, 3))
        for _ in range(segments):
            z = np.fft.rfft(rng.standard_normal((n, 3))*window[:, None], axis=0)
            power += abs(z)**2/(segments*np.sum(window**2))
        f = np.fft.rfftfreq(n, 2.)
        keep = slice(3, -3)
        expected = np.diagonal(model.expected_csd(f[keep]), axis1=1, axis2=2).real
        edges = np.linspace(.001, .1, 12)
        rows = model.band_residuals(f[keep], expected*power[keep], segments, edges, "archive")
        ratio = np.array([r["ratio"] for r in rows])
        error = np.array([r["standard_error"] for r in rows])[:, None]
        score = (ratio-1)/error
        self.assertLess(abs(score).max(), 4)
        self.assertTrue(.5 < (score**2).mean() < 1.7, (score**2).mean())
        with self.assertRaises(ValueError):
            model.band_residuals(f[keep], expected, segments, [1e-3, 1.0001e-3], "archive")
        with self.assertRaises(ValueError):
            model.expected_csd(f[keep], "unknown")


if __name__ == "__main__":
    unittest.main()
