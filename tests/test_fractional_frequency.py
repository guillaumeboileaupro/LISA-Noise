# SPDX-License-Identifier: GPL-3.0-only
import unittest

import numpy as np

from gw_core.contracts import FrequencyAxis
from lisa_noise.fractional_frequency import C_M_S, FractionalFrequencyNoise
from lisa_noise.link_covariance import LINKS


class TestFractionalFrequency(unittest.TestCase):
    def test_component_conversion_and_limits(self):
        f = np.array([4e-4, 2e-3, 8e-3])
        tm, oms = FractionalFrequencyNoise().component_psds(f)
        acceleration_psd = (3e-15)**2 * (1+(4e-4/f)**2) * (1+(f/8e-3)**4)
        displacement_psd = (15e-12)**2 * (1+(2e-3/f)**4)
        np.testing.assert_allclose(tm*(2*np.pi*f*C_M_S)**2, acceleration_psd, rtol=1e-14, atol=0)
        np.testing.assert_allclose(oms*(C_M_S/(2*np.pi*f))**2, displacement_psd, rtol=1e-14, atol=0)

    def test_covariance_from_independent_drivers(self):
        f = np.array([0., .001, .01, .02])
        axis = FrequencyAxis(tuple(f))
        model = FractionalFrequencyNoise()
        tau = 8.33
        matrix = model.link_spectrum(axis, tau, low_cut_hz=.001, high_cut_hz=.02, backend="python")
        tm, oms = model.component_psds(f[1:])
        for k, frequency in enumerate(f[1:]):
            weights = np.eye(6, dtype=complex)
            for i, link in enumerate(LINKS):
                weights[i, LINKS.index(link[::-1])] = np.exp(-2j*np.pi*frequency*tau)
            expected = oms[k]*np.eye(6) + tm[k]*weights@weights.conj().T
            np.testing.assert_allclose(matrix.values[k+1], expected, rtol=1e-14, atol=1e-60)
        self.assertEqual(matrix.amplitude_unit, "fractional_frequency")
        self.assertFalse(matrix.values[0].any())
        with self.assertRaises(ValueError):
            model.component_psds(np.array([0.]))
