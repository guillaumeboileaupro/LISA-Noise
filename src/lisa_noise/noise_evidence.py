# SPDX-License-Identifier: GPL-3.0-only
"""Deterministic six-link noise fixture with machine-readable evidence.

    python -m lisa_noise.noise_evidence OUTPUT_DIRECTORY [--seed SEED] [--backend python]

A synthetic numerical fixture for notebooks. It uses static arms and assumed
noise levels; it is not a qualified mission noise model or measured data.
"""
import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from math import sqrt
from pathlib import Path
import platform

import numpy as np

from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.stochastic import GaussianSpectrumSampler

from .directed_secondary import DirectedSecondaryNoise, REVERSE, combine_secondary_measurements
from .fractional_frequency import FractionalFrequencyNoise
from .link_covariance import LINKS, SharedDriver, link_noise_covariances
from .spectral import NormalizedNoiseLevels

SCHEMA = "lisa-noise/noise-evidence/1"
AXIS = SampleAxis(.25, 1024)
BAND_HZ = (1e-3, .1)  # excludes DC and Nyquist
REALIZATIONS = 64
ACCELERATION_ASD = (2e-15, 4e-15, 3e-15, 2.4e-15, 2.5e-15, 3.5e-15)  # m/s^2/sqrt(Hz)
# Ten times below the reference level. At 15e-12 optical noise hides the shared
# test-mass noise, and these records could not reveal a wrong light time.
DISPLACEMENT_ASD = (1.1e-12, 1.2e-12, 1.3e-12, 1.4e-12, 1.5e-12, 1.6e-12)  # m/sqrt(Hz)
LIGHT_TIMES_S = (8.1, 8.6, 8.2, 8.51, 8.3, 8.4)
SHARED_FRACTION = (.3, .6, .1, 0., .9, .5)
SHARED_DELAYS_S = (0., 8., 1., -2., 4., 5.)
SPEED_OF_LIGHT_M_S = 299792458.  # independent of the package constant
# Acceptance limits, chosen before evaluation: the tolerance of the native
# parity tests, and five standard errors for sampled statistics.
ROUNDOFF, STANDARD_ERRORS = 3e-14, 5.


def _grid():
    return np.fft.rfftfreq(AXIS.sample_count, 1/AXIS.sample_rate_hz)


def _auto_scaled_error(values, reference):
    """Largest error of any element relative to the autos of its channels."""
    auto = np.sqrt(np.einsum("fii->fi", reference).real)
    used = np.all(auto > 0, axis=1)
    scale = auto[used, :, None]*auto[used, None, :]
    return float(np.max(np.abs(values[used]-reference[used])/scale))


def _oracle_covariance(f):
    """W W^H from twelve independent SI drivers, without package models."""
    w = np.zeros((len(f), 6, 12), complex)
    omega = 2*np.pi*f
    tm = [a/(omega*SPEED_OF_LIGHT_M_S)*np.sqrt((1+(4e-4/f)**2)*(1+(f/8e-3)**4))
          for a in ACCELERATION_ASD]
    for i, link in enumerate(LINKS):
        j = LINKS.index(link[::-1])
        w[:, i, i] = tm[i]
        w[:, i, j] = np.exp(-1j*omega*LIGHT_TIMES_S[i])*tm[j]
        w[:, i, 6+i] = (DISPLACEMENT_ASD[i]*omega/SPEED_OF_LIGHT_M_S
                        * np.sqrt(1+(2e-3/f)**4))
    return w @ w.conj().swapaxes(1, 2)


def _retarded_reverse(tm):
    """Exact periodic delay of the test-mass noise received on each link."""
    phase = np.exp(-2j*np.pi*_grid()[:, None]*np.array(LIGHT_TIMES_S))
    return np.fft.irfft(phase*np.fft.rfft(tm[:, REVERSE], axis=0), n=len(tm), axis=0)


def _periodogram(samples):
    """One-sided X X^H per Hz; the modeled band excludes DC and Nyquist."""
    x = np.fft.rfft(samples, axis=0)
    return 2*x[:, :, None]*x[:, None, :].conj()/(AXIS.sample_rate_hz*AXIS.sample_count)


def _standard_errors(estimates, model):
    """Whitened mean periodogram minus identity, in standard errors."""
    scale = np.sqrt(np.einsum("fii->fi", model).real)
    norm = scale[:, :, None]*scale[:, None, :]
    lower = np.linalg.cholesky(model/norm)
    half = np.linalg.solve(lower, np.mean(estimates, axis=0)/norm)
    white = np.linalg.solve(lower, half.conj().swapaxes(1, 2)).mean(axis=0)
    return float(np.max(np.abs(white-np.eye(model.shape[1])))*sqrt(len(estimates)*len(model)))


def _delay_standard_errors(estimates, model, tm, f):
    """Largest Gaussian score for the six light times, in standard errors.

    The whitened mean averages over frequency and can hide a phase error.
    The score weights each bin by its sensitivity to one light time.
    """
    inverse = np.linalg.inv(model/model.real.max())/model.real.max()
    residual = np.mean(estimates, axis=0)-model
    scores = []
    for i, j in enumerate(REVERSE):
        slope = np.zeros_like(model)
        slope[:, i, j] = -2j*np.pi*f*tm[:, j]*np.exp(-2j*np.pi*f*LIGHT_TIMES_S[i])
        slope[:, j, i] = slope[:, i, j].conj()
        weight = inverse @ slope
        score = len(estimates)*np.einsum("fab,fbc,fca->", weight, inverse, residual).real
        information = len(estimates)*np.einsum("fab,fba->", weight, weight).real
        scores.append(abs(score)/sqrt(information))
    return float(max(scores))


def _version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "not installed"


def build(seed: int, backend: str = "rust"):
    """Return (arrays by file name, evidence dictionary)."""
    if type(seed) is not int or not 0 <= seed < 2**53:
        raise ValueError("nonnegative integer seed below 2^53 required")
    f = _grid()
    axis = FrequencyAxis(tuple(f.tolist()))
    band = dict(low_cut_hz=BAND_HZ[0], high_cut_hz=BAND_HZ[1])
    inside = (f >= BAND_HZ[0]) & (f <= BAND_HZ[1])
    model = DirectedSecondaryNoise(tuple(
        FractionalFrequencyNoise(a, x) for a, x in zip(ACCELERATION_ASD, DISPLACEMENT_ASD)))
    tm, oms = model.driver_psds(axis, backend=backend, **band)
    links = model.static_link_spectrum(axis, np.array(LIGHT_TIMES_S), backend=backend, **band)

    driver = SharedDriver(np.array(SHARED_FRACTION), SHARED_DELAYS_S)
    levels = tuple(NormalizedNoiseLevels(3.6e-41*(i+1), 1.44e-48*(i+1)) for i in range(6))
    correlated = link_noise_covariances(axis, levels, optical_driver=driver, **band)

    # Measured realizations: independent drivers are delayed and composed in
    # the time domain, so the link covariance is not used to generate them.
    drivers = SpectralMatrix(axis, tuple(f"tm{x}" for x in LINKS)+tuple(f"oms{x}" for x in LINKS),
                             "fractional_frequency",
                             np.concatenate((tm, oms), axis=1)[:, :, None]*np.eye(12))
    sampler = GaussianSpectrumSampler(drivers, AXIS)
    shared_sampler = GaussianSpectrumSampler(correlated.total, AXIS)
    estimates, shared_estimates, outside, first = [], [], 0., None
    for stream in np.random.SeedSequence(seed).spawn(REALIZATIONS):
        measured, shared = (np.random.Generator(np.random.PCG64(s)) for s in stream.spawn(2))
        x = sampler.draw_time_series(measured)
        delayed = _retarded_reverse(x[:, :6])
        eta = combine_secondary_measurements(x[:, 6:], x[:, :6], delayed)
        csd = _periodogram(eta)
        power = np.einsum("fii->f", csd).real
        outside = max(outside, float(power[~inside].max()/power[inside].max()))
        estimates.append(csd[inside])
        shared_estimates.append(_periodogram(shared_sampler.draw_time_series(shared))[inside])
        if first is None:
            first = {"link_samples": eta, "tm_samples": x[:, :6], "oms_samples": x[:, 6:],
                     "retarded_reverse_tm_samples": delayed}

    # Independent elementwise form of the correlated optical scenario.
    position = np.array([x.position_psd for x in levels])
    acceleration = np.array([[x.link_psds(float(v))[1] for x in levels] for v in f[inside]])
    amplitude = (np.sqrt(position*np.array(SHARED_FRACTION))
                 * np.exp(-2j*np.pi*f[inside, None]*np.array(SHARED_DELAYS_S)))
    expected = amplitude[:, :, None]*amplitude[:, None, :].conj()
    expected[:, range(6), range(6)] = position+acceleration
    checks = {
        "twelve_driver_oracle_error": (
            _auto_scaled_error(links.values[inside], _oracle_covariance(f[inside])), ROUNDOFF),
        "out_of_band_model_power": (
            float(max(np.abs(links.values[~inside]).max(),
                      np.abs(correlated.total.values[~inside]).max())), 0.),
        "correlated_scenario_oracle_error": (
            _auto_scaled_error(correlated.total.values[inside], expected), ROUNDOFF),
        "out_of_band_measured_power_relative": (outside, 1e-20),
        "measured_links_max_standard_errors": (
            _standard_errors(estimates, links.values[inside]), STANDARD_ERRORS),
        "measured_delay_max_standard_errors": (
            _delay_standard_errors(estimates, links.values[inside], tm[inside], f[inside]),
            STANDARD_ERRORS),
        "correlated_links_max_standard_errors": (
            _standard_errors(shared_estimates, correlated.total.values[inside]), STANDARD_ERRORS),
    }
    if backend == "rust":
        reference = model.static_link_spectrum(axis, np.array(LIGHT_TIMES_S),
                                               backend="python", **band)
        checks["native_reference_error"] = (
            _auto_scaled_error(links.values, reference.values), ROUNDOFF)

    config = {"seed": seed, "rng": "PCG64/SeedSequence.spawn", "realizations": REALIZATIONS,
              "backend": backend, "sample_rate_hz": AXIS.sample_rate_hz,
              "sample_count": AXIS.sample_count, "band_hz": list(BAND_HZ),
              "links_sender_receiver": list(LINKS), "light_times_s": list(LIGHT_TIMES_S),
              "acceleration_asd_m_s2_rthz": list(ACCELERATION_ASD),
              "displacement_asd_m_rthz": list(DISPLACEMENT_ASD),
              "correlated_position_psd_per_hz": [x.position_psd for x in levels],
              "correlated_acceleration_psd_s4_per_hz": [x.acceleration_psd for x in levels],
              "shared_optical_fraction": list(SHARED_FRACTION),
              "shared_optical_delays_s": list(SHARED_DELAYS_S)}
    evidence = {
        "schema": SCHEMA, "qualification": "numerical fixture", "configuration": config,
        "configuration_sha256": hashlib.sha256(
            json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "environment": {**{name: _version(name) for name in
                           ("lisa-noise", "lisa-noise-native", "gw-core", "gw-constants")},
                        "numpy": np.__version__, "python": platform.python_version(),
                        "machine": platform.machine()},
        "checks": {name: {"value": value, "limit": limit, "passed": bool(value <= limit)}
                   for name, (value, limit) in checks.items()},
    }
    evidence["passed"] = all(c["passed"] for c in evidence["checks"].values())
    arrays = {
        "spectra.npz": {"frequency_hz": f, "tm_psd": tm, "oms_psd": oms, "link_csd": links.values,
                        "correlated_optical_csd": correlated.optical.values,
                        "correlated_acceleration_csd": correlated.integrated_acceleration.values},
        "samples.npz": first,
    }
    return arrays, evidence


def write(directory: Path, seed: int, backend: str = "rust") -> dict:
    """Write into a new directory; an existing one is never modified."""
    arrays, evidence = build(seed, backend)
    directory = Path(directory)
    directory.mkdir(parents=True)
    evidence["files_sha256"] = {}
    for name, items in arrays.items():
        np.savez(directory/name, **items)
        evidence["files_sha256"][name] = hashlib.sha256((directory/name).read_bytes()).hexdigest()
    (directory/"evidence.json").write_text(
        json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False)+"\n", encoding="ascii")
    return evidence


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Write a synthetic link-noise fixture and evidence.")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=20270101)
    parser.add_argument("--backend", choices=("rust", "python"), default="rust")
    args = parser.parse_args(argv)
    evidence = write(args.directory, args.seed, args.backend)
    print(json.dumps(evidence, indent=2, sort_keys=True))
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
