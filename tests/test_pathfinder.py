# SPDX-License-Identifier: GPL-3.0-only
import unittest
import numpy as np
from lisa_noise.pathfinder import correlated_link_psds, witness_msc
from lisa_noise.spectral import NormalizedNoiseLevels


class PathfinderTests(unittest.TestCase):
    def test_equation_8(self):
        f = np.array([1e-4, 1e-3, 1e-2])
        c = np.array([[0, 0, 0], [1, 0.5, 0], [1, 1, 1]])
        p, a = correlated_link_psds(f, c)
        base = np.array([NormalizedNoiseLevels().link_psds(x) for x in f])
        np.testing.assert_array_equal(p, base[:, 0])
        np.testing.assert_allclose(a/base[:, 1], [1, 1.5, 2], rtol=1e-14)
        with self.assertRaises(ValueError):
            correlated_link_psds(f, c[:, :2])
        with self.assertRaises(ValueError):
            correlated_link_psds(f, c + 1)

    def test_coherence_contract(self):
        rng = np.random.default_rng(42)
        x = rng.normal(size=4096)
        f, c, n = witness_msc(x, np.column_stack((2*x, rng.normal(size=x.size))),
                              sample_rate_hz=1, segment_samples=64)
        self.assertEqual(n, 64)
        np.testing.assert_allclose(c[:, 0], 1, atol=1e-14)
        self.assertLess(c[:, 1].mean(), 0.05)
        self.assertLessEqual(f[-1], 0.5)

    def test_magnetic_norm(self):
        from lisa_noise.pathfinder import magnetic_field_norms
        b = np.array([[[3.,4.,0.],[0.,0.,2.],[1.,2.,2.],[-3.,0.,4.]]])
        np.testing.assert_array_equal(magnetic_field_norms(b), [[5.,2.,3.,5.]])
