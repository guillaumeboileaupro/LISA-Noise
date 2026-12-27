# SPDX-License-Identifier: GPL-3.0-only
import math
import unittest

from lisa_noise.spectral import NormalizedNoiseLevels


class SpectralTests(unittest.TestCase):
    def test_reference_values(self):
        levels = NormalizedNoiseLevels()
        for f in (1e-5,4e-4,2e-3,0.1):
            position, acceleration = levels.link_psds(f)
            self.assertEqual(position, 3.6e-41)
            expected = 1.44e-48*(1+(4e-4/f)**2)/(2*math.pi*f)**4
            self.assertAlmostEqual(acceleration/expected, 1, delta=1e-14)

    def test_asymptotic_low_frequency(self):
        levels = NormalizedNoiseLevels()
        a = levels.link_psds(1e-7)[1]
        b = levels.link_psds(2e-7)[1]
        self.assertAlmostEqual(a/b, 64, delta=2e-5)

    def test_zero_and_linear_scaling(self):
        self.assertEqual(NormalizedNoiseLevels(0,0).link_psds(1e-3), (0,0))
        _, a = NormalizedNoiseLevels(0, 1e-48).link_psds(1e-3)
        _, b = NormalizedNoiseLevels(0, 2e-48).link_psds(1e-3)
        self.assertAlmostEqual(b/a, 2)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            NormalizedNoiseLevels(-1,1)
        for f in (0,-1,math.inf,math.nan):
            with self.assertRaises(ValueError):
                NormalizedNoiseLevels().link_psds(f)
