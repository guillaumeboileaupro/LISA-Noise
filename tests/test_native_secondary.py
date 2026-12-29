# SPDX-License-Identifier: GPL-3.0-only
"""Independent native/reference/latent-driver qualification."""
import os
import sys
import unittest
from unittest.mock import patch

import numpy as np

from gw_core.contracts import FrequencyAxis
from lisa_noise.directed_secondary import DirectedSecondaryNoise
from lisa_noise.fractional_frequency import FractionalFrequencyNoise
from lisa_noise.link_covariance import LINKS

try:
    import lisa_noise_native
except ImportError:
    lisa_noise_native = None


class BackendContractTests(unittest.TestCase):
    def test_explicit_missing_backend_is_not_silently_substituted(self):
        model = DirectedSecondaryNoise((FractionalFrequencyNoise(),)*6)
        axis = FrequencyAxis((0.001,))
        with patch.dict(sys.modules, {"lisa_noise_native": None}):
            with self.assertRaisesRegex(ImportError, "Rust backend requested"):
                model.driver_psds(axis, low_cut_hz=.001, high_cut_hz=.01)
        with self.assertRaises(ValueError):
            model.driver_psds(axis, low_cut_hz=.001, high_cut_hz=.01, backend="invalid")
        with self.assertRaises(ValueError):
            model.driver_psds(axis, low_cut_hz=.001, high_cut_hz=.01, backend="python", workers=4)
        with self.assertRaises(ValueError):
            model.static_link_spectrum(axis, np.full(6, 8.+1j), low_cut_hz=.001, high_cut_hz=.01)

    def test_native_availability_when_required(self):
        if os.environ.get("LISA_NOISE_REQUIRE_NATIVE") == "1":
            self.assertIsNotNone(lisa_noise_native, "required Rust extension is unavailable")


@unittest.skipIf(lisa_noise_native is None, "optional Rust backend not installed")
class NativeSecondaryTests(unittest.TestCase):
    def setUp(self):
        # Widely separated, unequal and zero-amplitude components, plus DC and
        # exact turn-on/off bin edges. No mission-specific inference is made.
        self.f = np.r_[0., 1e-7, np.geomspace(1e-6, .1, 257), .2]
        self.axis = FrequencyAxis(tuple(self.f))
        self.low = 1e-6
        self.high = .1
        self.levels = tuple(FractionalFrequencyNoise(a*1e-15, x*1e-12)
                            for a,x in ((0, 15), (3, 5), (4.2, 0), (1.1, 20), (3, 14), (3.4, 17)))
        self.tau = np.array([8.1, 8.6, 8.2, 8.51, 8.3, 8.4])
        self.model = DirectedSecondaryNoise(self.levels)
        self.kwargs = dict(low_cut_hz=self.low, high_cut_hz=self.high)

    def test_driver_psds_and_complex_covariance(self):
        tm, oms = self.model.driver_psds(self.axis, **self.kwargs)
        ref_tm, ref_oms = self.model.driver_psds(self.axis, backend="python", **self.kwargs)
        np.testing.assert_allclose(tm, ref_tm, rtol=2e-14, atol=0)
        np.testing.assert_allclose(oms, ref_oms, rtol=2e-14, atol=0)
        matrix = self.model.static_link_spectrum(self.axis, self.tau, **self.kwargs)
        ref = self.model.static_link_spectrum(self.axis, self.tau, backend="python", **self.kwargs)
        self.assertEqual(matrix.channels, LINKS)
        self.assertEqual(matrix.amplitude_unit, "fractional_frequency")
        self.assertEqual(matrix.sidedness, "one-sided")
        self.assertEqual(matrix.frequencies, self.axis)
        self.assertFalse(matrix.values[[0,1,-1]].any())
        self.assertTrue(matrix.values[2].any() and matrix.values[-2].any())
        np.testing.assert_array_equal(matrix.values, matrix.values.conj().swapaxes(1,2))
        # Error is relative to each pair's own auto/cross scale, not a global
        # maximum or relative to a numerical cancellation in the cross term.
        for pair in ((0,1), (2,3), (4,5)):
            i, j = pair
            scale = np.maximum(ref.values[:,i,i].real, ref.values[:,j,j].real)
            self.assertTrue(np.all(np.abs(matrix.values[:,i,j]-ref.values[:,i,j]) <= 3e-14*scale))
        np.testing.assert_allclose(matrix.values.diagonal(axis1=1,axis2=2),
                                   ref.values.diagonal(axis1=1,axis2=2), rtol=2e-14, atol=0)
        # Separate independent physical units and twelve-driver factorization:
        # no native or reference output is used to compute this oracle.
        for k, frequency in enumerate(self.f):
            if not self.low <= frequency <= self.high:
                continue
            omega = 2*np.pi*frequency
            speed = 299792458.
            w = np.zeros((6,12), complex)
            for i,link in enumerate(LINKS):
                j = LINKS.index(link[::-1])
                def tm_asd(level):
                    return level.acceleration_asd*np.sqrt(
                        (1+(.0004/frequency)**2)*(1+(frequency/.008)**4))/(omega*speed)
                w[i,i] = tm_asd(self.levels[i])
                w[i,j] = np.exp(-1j*omega*self.tau[i])*tm_asd(self.levels[j])
                level = self.levels[i]
                w[i,6+i] = level.displacement_asd*omega/speed*np.sqrt(1+(.002/frequency)**4)
            expected = w@w.conj().T
            for i,j in ((0,1),(2,3),(4,5)):
                scale = max(expected[i,i].real,expected[j,j].real)
                np.testing.assert_allclose(matrix.values[k,i:j+1,i:j+1],
                                           expected[i:j+1,i:j+1], rtol=3e-14, atol=3e-14*scale)
            self.assertFalse(matrix.values[k,:2,2:].any())
            self.assertFalse(matrix.values[k,2:4,4:].any())

    def test_worker_determinism_and_equal_arm_limit(self):
        a = self.model.driver_psds(self.axis, **self.kwargs, workers=1)
        b = self.model.driver_psds(self.axis, **self.kwargs, workers=4)
        for x,y in zip(a,b):
            np.testing.assert_array_equal(x,y)
        a = self.model.static_link_spectrum(self.axis, self.tau, **self.kwargs, workers=1)
        b = self.model.static_link_spectrum(self.axis, self.tau, **self.kwargs, workers=4)
        np.testing.assert_array_equal(a.values,b.values)
        level = FractionalFrequencyNoise()
        native = level.link_spectrum(self.axis,8.33,**self.kwargs,workers=4)
        ref = level.link_spectrum(self.axis,8.33,**self.kwargs,backend="python")
        scale = np.max(np.abs(ref.values), axis=(1,2))
        self.assertTrue(np.all(np.max(np.abs(native.values-ref.values), axis=(1,2)) <= 3e-14*scale))
        # Near a physical cross-transfer zero, use the local auto-power scale.
        f_zero = 1/(4*8.33)
        zero = level.link_spectrum(FrequencyAxis((f_zero,)),8.33,
                                   low_cut_hz=f_zero,high_cut_hz=f_zero)
        self.assertLessEqual(abs(zero.values[0,0,1]),1e-14*zero.values[0,0,0].real)

    def test_native_rejects_bad_contract_and_unrepresentable_psd(self):
        levels = [[3e-15,15e-12]]*6
        for f,lo,hi,workers in [([0.],.001,.1,1), ([.01,.01],.001,.1,1),
                                  ([.01],.001,.1,0), ([float("nan")],.001,.1,1),
                                  ([1e-200],1e-200,1e-200,1)]:
            with self.assertRaises(ValueError):
                lisa_noise_native.driver_psds(f,levels,lo,hi,workers)
        with self.assertRaises(ValueError):
            lisa_noise_native.static_covariance([.01],levels,[0.]*6,.001,.1,1)
        with self.assertRaises(ValueError):
            lisa_noise_native.driver_psds([.01],[[-1.,0.]]*6,.001,.1,1)
        for zero in lisa_noise_native.driver_psds([1e-200],[[0.,0.]]*6,1e-200,1e-200,1)[0]:
            self.assertEqual(zero,0.)
