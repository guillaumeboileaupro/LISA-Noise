# SPDX-License-Identifier: GPL-3.0-only
import unittest

import numpy as np

from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.stochastic import GaussianSpectrumSampler, coherence
from lisa_noise.link_covariance import LINKS, SharedDriver, link_noise_covariances
from lisa_noise.spectral import NormalizedNoiseLevels


class LinkCovarianceTests(unittest.TestCase):
    def setUp(self):
        self.axis = FrequencyAxis((1e-3,3e-3,1e-2))
        self.levels = tuple(NormalizedNoiseLevels(3.6e-41*(i+1),1.44e-48*(i+1))
                            for i in range(6))

    def test_independent_and_correlated_autos_and_phase(self):
        fraction = np.array([0.3,0.6,0.1,0.,0.9,1.])
        delay = (0.,8.,1.,-2.,4.,5.)
        driver = SharedDriver(fraction,delay)
        independent = link_noise_covariances(self.axis,self.levels)
        model = link_noise_covariances(self.axis,self.levels,optical_driver=driver)
        self.assertEqual(model.total.channels,LINKS)
        for k,f in enumerate(self.axis.frequencies_hz):
            p = np.array([level.link_psds(f)[0] for level in self.levels])
            a = np.array([level.link_psds(f)[1] for level in self.levels])
            np.testing.assert_allclose(independent.total.values[k],np.diag(p+a))
            np.testing.assert_allclose(model.optical.values[k].diagonal(),p,rtol=1e-14)
            expected = np.sqrt(p[0])*np.sqrt(p[1])*np.sqrt(fraction[0]*fraction[1])*np.exp(
                -2j*np.pi*f*(delay[0]-delay[1]))
            np.testing.assert_allclose(model.optical.values[k,0,1],expected,rtol=1e-14,atol=0)
            np.testing.assert_allclose(model.integrated_acceleration.values[k],np.diag(a))
            self.assertGreaterEqual(np.linalg.eigvalsh(model.total.values[k]).min(),0.)
        np.testing.assert_array_equal(model.total.values,
                                      model.optical.values+model.integrated_acceleration.values)

    def test_frequency_dependent_fraction_and_rank_one(self):
        f = np.array([0.,0.5,1.])[:,None]*np.ones((1,6))
        model = link_noise_covariances(self.axis,self.levels,
             optical_driver=SharedDriver(f,(0.,)*6))
        corr,valid = coherence(model.optical)
        self.assertTrue(valid.all())
        np.testing.assert_allclose(corr[:,0,1],[0.,0.5,1.],rtol=1e-14,atol=1e-15)
        self.assertEqual(np.linalg.matrix_rank(model.optical.values[-1]),1)

    def test_invalid_fractions_band_and_dc(self):
        axis = FrequencyAxis((0.,1e-3))
        with self.assertRaises(ValueError):
            link_noise_covariances(axis,self.levels)
        with self.assertRaises(ValueError):
            link_noise_covariances(axis,self.levels,low_cut_hz=2e-3)
        for fraction in (np.full(6,1.01),np.ones(5),np.full(6,np.nan)):
            with self.assertRaises(ValueError):
                link_noise_covariances(self.axis,self.levels,
                     optical_driver=SharedDriver(fraction,(0.,)*6))

        with self.assertRaises(ValueError):
            link_noise_covariances(self.axis, self.levels,
                optical_driver=SharedDriver(np.ones(6), (0j,) * 6))

    def test_bandlimited_seeded_noise_ensemble(self):
        n = 64
        sample_axis = SampleAxis(0.1,n)
        axis = FrequencyAxis(tuple(np.fft.rfftfreq(n,d=10.)))
        driver = SharedDriver(np.full(6,0.4),(0.,1.,2.,3.,4.,5.))
        model = link_noise_covariances(axis,self.levels,optical_driver=driver,
             acceleration_driver=driver,low_cut_hz=0.002,high_cut_hz=0.018)
        self.assertFalse(model.in_band[0])
        self.assertFalse(model.in_band[-1])
        np.testing.assert_array_equal(model.total.values[~model.in_band],0.)
        sampler = GaussianSpectrumSampler(model.total,sample_axis)
        rng = np.random.default_rng(2026)
        total = np.zeros_like(model.total.values)
        count = 768
        for _ in range(count):
            x = sampler.draw_time_series(rng)
            y = np.fft.rfft(x,axis=0)
            c = y[:,:,None]*y[:,None,:].conj()/(sample_axis.sample_rate_hz*n)
            c[1:-1] *= 2
            total += c/count
        expected = model.total.values[model.in_band]
        power = np.diagonal(expected,axis1=1,axis2=2).real
        scale = np.sqrt(power[:,:,None])*np.sqrt(power[:,None,:])
        self.assertLess(np.max(np.abs(total[model.in_band]-expected)/scale),0.24)
