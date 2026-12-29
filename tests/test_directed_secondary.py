# SPDX-License-Identifier: GPL-3.0-only
import unittest

import numpy as np

from gw_core.contracts import FrequencyAxis
from lisa_noise.directed_secondary import DirectedSecondaryNoise, REVERSE, combine_secondary_measurements
from lisa_noise.fractional_frequency import FractionalFrequencyNoise


class TestDirectedSecondary(unittest.TestCase):
    def test_equal_limit_and_asymmetric_covariance(self):
        f = np.array([0.,.001,.01,.03])
        axis = FrequencyAxis(tuple(f))
        kwargs = dict(low_cut_hz=.001, high_cut_hz=.03, backend="python")
        equal = FractionalFrequencyNoise()
        common = DirectedSecondaryNoise((equal,)*6)
        np.testing.assert_allclose(common.static_link_spectrum(axis,np.full(6,8.33),**kwargs).values,
                                   equal.link_spectrum(axis,8.33,**kwargs).values,rtol=2e-14,atol=1e-57)
        levels = tuple(FractionalFrequencyNoise((2.5+.2*i)*1e-15,(11.+i)*1e-12)
                       for i in range(6))
        model = DirectedSecondaryNoise(levels)
        tau = np.array([8.1,8.2,8.4,8.3,8.5,8.6])
        covariance = model.static_link_spectrum(axis,tau,**kwargs)
        tm,oms = model.driver_psds(axis,**kwargs)
        # Independent factorization through twelve latent drivers.
        for k,frequency in enumerate(f):
            w = np.zeros((6,12),complex)
            for i,j in enumerate(REVERSE):
                w[i,i] = np.sqrt(tm[k,i])
                w[i,j] = np.exp(-2j*np.pi*frequency*tau[i])*np.sqrt(tm[k,j])
                w[i,6+i] = np.sqrt(oms[k,i])
            np.testing.assert_allclose(covariance.values[k],w@w.conj().T,rtol=1e-14,atol=1e-57)
        self.assertGreater(abs(covariance.values[2,0,1].imag),0)
        self.assertFalse(covariance.values[0].any())

    def test_combine_explicit_retarded_drivers(self):
        oms = np.arange(24.).reshape(4,6)
        tm = 2*oms
        delayed = np.flip(tm,axis=0)[:,REVERSE]
        np.testing.assert_array_equal(combine_secondary_measurements(oms,tm,delayed),
                                      oms+tm+delayed)
        with self.assertRaises(ValueError):
            combine_secondary_measurements(oms,tm,delayed[:3])
        with self.assertRaises(ValueError):
            combine_secondary_measurements(oms,tm,delayed+np.nan)
