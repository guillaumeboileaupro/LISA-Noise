# SPDX-License-Identifier: GPL-3.0-only
"""Correlated primitive noises through the measurement graphs."""
import os
import unittest

import numpy as np

from gw_core.contracts import FrequencyAxis
from lisa_noise.carrier_topology import CARRIER_PRIMITIVES, MOSAS, project_carrier_factors
from lisa_noise.correlated import (LINK_PRIMITIVES, MeasurementGraph, SharedModes,
                                   correlated_spectrum, covariance_blocks, reduced_link_graph,
                                   secondary_psds, split_carrier_graph, split_sideband_graph)
from lisa_noise.directed_secondary import DirectedSecondaryNoise
from lisa_noise.fractional_frequency import FractionalFrequencyNoise
from lisa_noise.link_covariance import LINKS, SharedDriver, link_noise_covariances
from lisa_noise.spectral import NormalizedNoiseLevels

try:
    import lisa_noise_native
except ImportError:
    lisa_noise_native = None

TAU = np.array([8.1, 8.6, 8.2, 8.51, 8.3, 8.4])
LEVELS = tuple(FractionalFrequencyNoise((2.5+.2*i)*1e-15, (11.+i)*1e-12) for i in range(6))
BUDGET = 2**20


def scaled_error(actual, expected):
    """Largest error relative to the auto spectra of both channels."""
    power = np.sqrt(np.einsum("fii->fi", expected).real)
    return float(np.max(abs(actual-expected)/power[:, :, None]/power[:, None, :]))


def random_modes(graph, count, seed):
    rng = np.random.default_rng(seed)
    w = rng.normal(size=(len(graph.primitives), count))
    w *= np.sqrt(rng.uniform(0, 1, len(w))/(w**2).sum(axis=1))[:, None]
    return SharedModes(w, rng.uniform(-20, 20, w.shape))


def dense(graph, f, psds, modes, **options):
    options = dict(max_block_bytes=BUDGET) | options
    return np.concatenate([b for _, b in covariance_blocks(graph, f, psds, TAU, modes, **options)])


class CorrelatedTests(unittest.TestCase):
    backends = ("python", "rust")

    def setUp(self):
        if lisa_noise_native is None:
            if os.environ.get("LISA_NOISE_REQUIRE_NATIVE") == "1":
                self.fail("native correlated kernel required")
            self.backends = ("python",)
        self.f = np.geomspace(1e-5, .1, 57)

    def test_named_link_equations(self):
        """Expand every pair of latent terms by name, one link pair at a time."""
        graph = reduced_link_graph()
        modes = random_modes(graph, 3, 1)
        s = secondary_psds(LEVELS)(self.f)
        expected = np.zeros((len(self.f), 6, 6), complex)

        def terms(i):
            tm = LINK_PRIMITIVES.index
            link = LINKS[i]
            return ((tm(f"oms_{link}"), 0.), (tm(f"tm_{link}"), 0.), (tm(f"tm_{link[::-1]}"), TAU[i]))
        for i in range(6):
            for j in range(6):
                for a, delay_a in terms(i):
                    for b, delay_b in terms(j):
                        # E[x_a x_b*] of two primitives, then their arm delays.
                        w, d = modes.weights, modes.delays_s
                        c = sum(w[a, r]*w[b, r]*np.exp(-2j*np.pi*self.f*(d[a, r]-d[b, r]))
                                for r in range(3))
                        if a == b:
                            c = c+1-(w[a]**2).sum()
                        expected[:, i, j] += (np.sqrt(s[:, a]*s[:, b])*c
                                              * np.exp(-2j*np.pi*self.f*(delay_a-delay_b)))
        for backend in self.backends:
            actual = dense(graph, self.f, secondary_psds(LEVELS), modes, backend=backend)
            self.assertLess(scaled_error(actual, expected), 2e-14, backend)
            self.assertGreater(abs(actual[:, 0, 2]).max(), 0)

    def test_independent_limit_is_the_existing_model(self):
        graph = reduced_link_graph()
        old = DirectedSecondaryNoise(LEVELS).static_link_spectrum(
            FrequencyAxis(tuple(self.f)), TAU, low_cut_hz=1e-5, high_cut_hz=.1, backend="python")
        for backend in self.backends:
            new = dense(graph, self.f, secondary_psds(LEVELS), SharedModes.independent(graph),
                        backend=backend)
            self.assertLess(scaled_error(new, old.values), 3e-15)
            self.assertFalse(new[:, :2, 2:].any())

    def test_existing_shared_driver_scenario(self):
        """link_covariance optical and acceleration scenario, now in Rust."""
        levels = tuple(NormalizedNoiseLevels(3.6e-41*(i+1), 1.44e-48*(i+1)) for i in range(6))
        fraction, delay = np.array([.3, .6, .1, 0., .9, 1.]), np.array([0., 8., 1., -2., 4., 5.])
        axis = FrequencyAxis(tuple(self.f))
        driver = SharedDriver(fraction, tuple(delay))
        old = link_noise_covariances(axis, levels, optical_driver=driver, acceleration_driver=driver)
        graph = MeasurementGraph(LINKS, LINK_PRIMITIVES, LINKS,
                                 tuple((i, k+i, None, 1.) for i in range(6) for k in (0, 6)))
        w, d = np.zeros((12, 2)), np.zeros((12, 2))
        for mode in range(2):
            w[6*mode:6*mode+6, mode], d[6*mode:6*mode+6, mode] = np.sqrt(fraction), delay

        def psds(f):
            x = np.array([[level.link_psds(float(v)) for level in levels] for v in f])
            return np.column_stack([x[:, :, 1], x[:, :, 0]])
        for backend in self.backends:
            new = correlated_spectrum(graph, axis, psds, TAU, SharedModes(w, d),
                                      amplitude_unit="normalized_path_length", backend=backend)
            self.assertLess(scaled_error(new.values, old.total.values), 1e-14)

    def test_split_topologies(self):
        if lisa_noise_native is None:
            self.skipTest("split graphs are native")
        rng = np.random.default_rng(5)
        gains, optical = rng.uniform(-4e-7, 4e-7, 30), rng.uniform(.95, 1.05, 6)
        carriers = split_carrier_graph(gains[:18], optical)
        sidebands = split_sideband_graph(gains, optical, rng.uniform(5e-6, 9e-6, 6))
        for graph in (carriers, sidebands):
            level = rng.uniform(.1, 10., len(graph.primitives))*1e-40

            def psds(f):
                return level*(1+(1e-3/f[:, None])**2)
            modes = random_modes(graph, 4, 6)
            reference = dense(graph, self.f, psds, modes, backend="python", max_block_bytes=2**24)
            actual = dense(graph, self.f, psds, modes)
            self.assertLess(scaled_error(actual, reference), 2e-14)
            if graph is carriers:
                # Separate path: explicit factors through the qualified carrier kernel.
                p = len(graph.primitives)
                factor = np.zeros((len(self.f), p, p+4), complex)
                factor[:, np.arange(p), np.arange(p)] = np.sqrt(1-(modes.weights**2).sum(axis=1))
                factor[:, :, p:] = modes.weights*np.exp(
                    -2j*np.pi*self.f[:, None, None]*modes.delays_s)
                factor *= np.sqrt(psds(self.f))[:, :, None]
                remote = [CARRIER_PRIMITIVES.index(f"laser_{m[::-1]}") for m in MOSAS]
                incoming = factor[:, remote]*np.exp(-2j*np.pi*self.f[:, None]*TAU)[:, :, None]
                y = project_carrier_factors(factor, incoming, gains[:18], optical,
                                            primitive_labels=CARRIER_PRIMITIVES, incoming_mosas=MOSAS,
                                            max_working_bytes=2**26, max_terms=10**7)
                self.assertLess(scaled_error(actual, y@y.conj().swapaxes(1, 2)), 2e-14)

    def test_full_correlation_has_rank_one(self):
        graph = reduced_link_graph()
        modes = SharedModes(np.ones((12, 1)), np.zeros((12, 1)))
        for backend in self.backends:
            x = dense(graph, self.f, secondary_psds(LEVELS), modes, backend=backend)
            np.testing.assert_array_equal(x, x.conj().swapaxes(1, 2))
            x = x/np.trace(x, axis1=1, axis2=2).real[:, None, None]
            values = np.linalg.eigvalsh(x)
            self.assertLess(abs(values[:, :-1]).max(), 2e-15)

    def test_blocks_workers_and_budget(self):
        graph = reduced_link_graph()
        modes = random_modes(graph, 2, 8)
        f = np.linspace(1e-4, .1, 1000)
        for backend in self.backends:
            whole = dense(graph, f, secondary_psds(LEVELS), modes, backend=backend, max_block_bytes=2**24)
            parts = list(covariance_blocks(graph, f, secondary_psds(LEVELS), TAU, modes,
                                           backend=backend, max_block_bytes=50_000))
            self.assertGreater(len(parts), 10)
            self.assertTrue(all(b.nbytes < 50_000 and not b.flags.writeable for _, b in parts))
            self.assertEqual([p.start for p, _ in parts][1:], [p.stop for p, _ in parts][:-1])
            joined = np.concatenate([b for _, b in parts])
            if backend == "rust":
                np.testing.assert_array_equal(joined, whole)
                np.testing.assert_array_equal(whole, dense(graph, f, secondary_psds(LEVELS), modes, workers=4))
            else:
                self.assertLess(scaled_error(joined, whole), 1e-15)

    def test_invalid_input(self):
        graph = reduced_link_graph()
        modes = SharedModes.independent(graph)
        psds = secondary_psds(LEVELS)
        for w, d in ((np.full((12, 2), .8), np.zeros((12, 2))), (np.ones((12, 1)), np.zeros((12, 2))),
                     (np.full((12, 1), np.nan), np.zeros((12, 1))), (np.ones((12, 1))*1j, np.zeros((12, 1)))):
            with self.assertRaises(ValueError):
                SharedModes(w, d)
        with self.assertRaises(ValueError):
            MeasurementGraph(("a",), ("b",), LINKS, ((0, 1, None, 1.),))
        for backend in self.backends:
            run = dict(max_block_bytes=BUDGET, backend=backend)
            for f, p, tau, m in ((np.array([0., 1.]), psds, TAU, modes), (self.f[::-1], psds, TAU, modes),
                                 (self.f, psds, -TAU, modes), (self.f, psds, TAU[:5], modes),
                                 (self.f, lambda f: -psds(f), TAU, modes),
                                 (self.f, lambda f: psds(f)[:, :5], TAU, modes),
                                 (self.f, psds, TAU, SharedModes(np.zeros((6, 1)), np.zeros((6, 1))))):
                with self.assertRaises(ValueError):
                    list(covariance_blocks(graph, f, p, tau, m, **run))
            with self.assertRaises(MemoryError):
                covariance_blocks(graph, self.f, psds, TAU, modes, max_block_bytes=100, backend=backend)


if __name__ == "__main__":
    unittest.main()
