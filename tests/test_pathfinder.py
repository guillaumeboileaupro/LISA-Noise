# SPDX-License-Identifier: GPL-3.0-only
import json
import unittest
import numpy as np
from lisa_noise.pathfinder import (FAMILIES, FamilyCoherence, correlated_link_psds,
                                   extrapolate_link_psds, family_coherence, witness_msc)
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

    def synthetic(self, coherence, seed, segments=64, n=32, witnesses=2):
        """White records whose true coherence with the acceleration is known."""
        rng = np.random.default_rng(seed)
        x = rng.normal(size=segments*n)
        families = {}
        for name, c in zip(FAMILIES, coherence):
            noise = rng.normal(size=(x.size, witnesses))
            families[name] = np.sqrt(c)*x[:, None]+np.sqrt(1-c)*noise
        return family_coherence(x, families, sample_rate_hz=1, segment_samples=n,
                                origin="synthetic", source=f"white noise, seed {seed}")

    def test_synthetic_coherence_and_its_error(self):
        truth = np.array([0., .3, .8])
        draws = [self.synthetic(truth, seed, witnesses=1) for seed in range(200)]
        msc = np.array([d.msc[3:-3] for d in draws])
        quoted = np.array([d.standard_error[3:-3] for d in draws])
        # Bias near (1-C)^2/K, not corrected.
        means = msc.mean(axis=1)
        error = means.std(axis=0, ddof=1)/np.sqrt(len(draws))
        score = (means.mean(axis=0)-truth-(1-truth)**2/64)/error
        self.assertLess(abs(score).max(), 4)
        self.assertGreater((means.mean(axis=0)-truth)[0]/error[0], 20)
        # Quoted errors against the real scatter of one witness; they are
        # slightly large at zero coherence.
        ratio = np.sqrt((quoted**2).mean(axis=(0, 1)))/msc.std(axis=0).mean(axis=0)
        self.assertTrue(np.all((ratio > .93) & (ratio < 1.45)), ratio)

    def test_extrapolation_keeps_input_and_assumptions_apart(self):
        data = self.synthetic((0., .3, .8), 7)
        out = extrapolate_link_psds(data)
        base = np.array([NormalizedNoiseLevels().link_psds(x) for x in data.frequency_hz])
        np.testing.assert_array_equal(out.optical_psd, base[:, 0])
        np.testing.assert_allclose(out.acceleration_psd/base[:, 1], 1+data.msc.mean(axis=1), rtol=1e-14)
        np.testing.assert_allclose(out.acceleration_standard_error/base[:, 1],
                                   data.standard_error.mean(axis=1), rtol=1e-14)
        meta = json.loads(json.dumps(out.metadata))
        self.assertEqual(meta["input"]["origin"], "synthetic")
        self.assertEqual(meta["input"]["segments"], 64)
        self.assertEqual(meta["uncertainty"]["extrapolation"], "not quantified")
        self.assertEqual(len(meta["assumptions"]), 3)

    def test_invalid_metadata(self):
        good = dict(frequency_hz=[1e-3], msc=[[0., .5, 1.]], standard_error=[[.1]*3],
                    segments=17, origin="measured", source="example")
        FamilyCoherence(**good)
        for change in (dict(origin="LISA"), dict(source=" "), dict(segments=1),
                       dict(msc=[[0., .5, 1.1]]), dict(standard_error=[[-.1]*3]),
                       dict(standard_error=[[.1]*2]), dict(frequency_hz=[0.])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                FamilyCoherence(**(good | change))
        with self.assertRaises(ValueError):
            extrapolate_link_psds(np.zeros((1, 3)))
        with self.assertRaises(ValueError):
            family_coherence(np.ones(64), {"magnetic": np.ones((64, 1))}, sample_rate_hz=1,
                             segment_samples=8, origin="synthetic", source="x")
