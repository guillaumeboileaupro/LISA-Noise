# SPDX-License-Identifier: GPL-3.0-only
import unittest

from lisa_noise.fixtures import white_noise_samples


class FixtureTests(unittest.TestCase):
    def test_seed_reproducibility(self):
        first = list(white_noise_samples(20, 1.0, 42))
        self.assertEqual(first, list(white_noise_samples(20, 1.0, 42)))
        self.assertNotEqual(first, list(white_noise_samples(20, 1.0, 43)))

    def test_zero_amplitude(self):
        self.assertEqual(list(white_noise_samples(4, 0.0, 42)), [0.0] * 4)

    def test_invalid_standard_deviation(self):
        for value in (-1.0, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                list(white_noise_samples(3, value, 42))
