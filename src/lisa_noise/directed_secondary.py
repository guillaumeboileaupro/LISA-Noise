# SPDX-License-Identifier: GPL-3.0-only
"""Independent OMS and test-mass drivers for six directed links.

Static covariance follows Hartwig et al., arXiv:2303.15929, Eqs. 2.18-2.22,
including unequal levels and nonreciprocal propagation. Link labels use
sender-receiver order; translate receiver-first labels when importing data.
Time-dependent delays belong to the instrument/TDI layer.
"""
from dataclasses import dataclass

import numpy as np

from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix
from .fractional_frequency import FractionalFrequencyNoise
from .link_covariance import LINKS

REVERSE = tuple(LINKS.index(link[::-1]) for link in LINKS)


def _backend(backend: str, workers: int):
    if type(workers) is not int or workers <= 0:
        raise ValueError("workers must be a positive integer")
    if backend == "python":
        if workers != 1:
            raise ValueError("Python reference supports one worker")
        return None
    if backend != "rust":
        raise ValueError("backend must be rust or python")
    try:
        import lisa_noise_native
    except ImportError as exc:
        raise ImportError("Rust backend requested: install ./native/python; "
                          "select backend='python' for the reference") from exc
    if tuple(lisa_noise_native.LINKS) != LINKS:
        raise RuntimeError("native directed-link ordering mismatch")
    return lisa_noise_native


@dataclass(frozen=True)
class DirectedSecondaryNoise:
    """One independent noise-level pair per directed optical link."""
    levels: tuple[FractionalFrequencyNoise, ...]

    def __post_init__(self):
        levels = tuple(self.levels)
        if len(levels) != 6 or any(not isinstance(x, FractionalFrequencyNoise) for x in levels):
            raise ValueError("six ordered TM and OMS noise-level pairs required")
        object.__setattr__(self, "levels", levels)

    def _grid(self, axis, low_cut_hz, high_cut_hz):
        if (not isinstance(axis, FrequencyAxis)
                or not (np.isfinite(low_cut_hz) and np.isfinite(high_cut_hz)
                        and 0 < low_cut_hz <= high_cut_hz)):
            raise ValueError("explicit positive modeled band required")
        f = np.asarray(axis.frequencies_hz, dtype=float)
        mask = (f >= low_cut_hz) & (f <= high_cut_hz)
        if not np.any(mask):
            raise ValueError("empty frequency band on requested grid")
        return f, mask

    def _asds(self):
        return [(level.acceleration_asd, level.displacement_asd) for level in self.levels]

    def _reference_drivers(self, f, mask):
        tm = np.zeros((len(f), 6))
        oms = np.zeros_like(tm)
        for i, level in enumerate(self.levels):
            tm[mask, i], oms[mask, i] = level.component_psds(f[mask])
        return tm, oms

    def driver_psds(self, axis: FrequencyAxis, *, low_cut_hz: float,
                    high_cut_hz: float, backend: str = "rust",
                    workers: int = 1) -> tuple[np.ndarray, np.ndarray]:
        """Independent TM and OMS one-sided fractional-frequency PSDs (f,6).

        Rust is the production backend. The independent Python reference
        is explicitly selected with backend="python"; there is no fallback.
        """
        f, mask = self._grid(axis, low_cut_hz, high_cut_hz)
        native = _backend(backend, workers)
        if native is None:
            return self._reference_drivers(f, mask)
        rows = np.asarray(native.driver_psds(
            f.tolist(), self._asds(), low_cut_hz, high_cut_hz, workers), dtype=float)
        if rows.shape != (len(f), 12):
            raise RuntimeError("invalid native driver PSD shape")
        return rows[:, :6].copy(), rows[:, 6:].copy()

    def static_link_spectrum(self, axis: FrequencyAxis, light_times_s: np.ndarray, *,
                             low_cut_hz: float, high_cut_hz: float,
                             backend: str = "rust", workers: int = 1) -> SpectralMatrix:
        """Stationary CSD for six unequal, directed light times and noise levels.

        eta_i = OMS_i + TM_i + D_i TM_reverse(i).
        C_ij = E[eta_i eta_j*] per Hz. Only opposite directed links share
        test-mass drivers; their CSD need not be real. This is not a
        time-dependent PSD or a strain-calibrated observation.
        """
        if np.iscomplexobj(light_times_s):
            raise ValueError("expected real directed light times")
        tau = np.asarray(light_times_s, dtype=float)
        if tau.shape != (6,) or not np.all(np.isfinite(tau) & (tau > 0)):
            raise ValueError("expected six positive finite directed light times")
        f, mask = self._grid(axis, low_cut_hz, high_cut_hz)
        native = _backend(backend, workers)
        out = np.zeros((len(f), 6, 6), complex)
        if native is None:
            tm, oms = self._reference_drivers(f, mask)
            with np.errstate(over="ignore", invalid="ignore"):
                phase = 2*np.pi*f[mask, None]*tau
            if not np.isfinite(phase).all():
                raise ValueError("delay phase outside floating-point range")
            delay = np.exp(-1j*phase)
            for i, j in enumerate(REVERSE):
                out[mask, i, i] = oms[mask, i]+tm[mask, i]+tm[mask, j]
                out[mask, i, j] = tm[mask, i]*delay[:, j].conj()+tm[mask, j]*delay[:, i]
        else:
            rows = np.asarray(native.static_covariance(
                f.tolist(), self._asds(), tau.tolist(), low_cut_hz, high_cut_hz, workers), dtype=float)
            if rows.shape != (len(f), 12):
                raise RuntimeError("invalid native CSD shape")
            i = np.arange(6)
            out[:, i, i] = rows[:, :6]
            for pair in range(3):
                i, j = 2*pair, 2*pair+1
                cross = rows[:, 6+pair]+1j*rows[:, 9+pair]
                out[:, i, j], out[:, j, i] = cross, cross.conj()
        return SpectralMatrix(axis, LINKS, "fractional_frequency", out)


def combine_secondary_measurements(oms: np.ndarray, tm: np.ndarray,
                                   retarded_reverse_tm: np.ndarray) -> np.ndarray:
    """Compose the reduced link measurement from calibrated SI noise drivers.

    Each argument is a finite real (sample,6) fractional-frequency array.
    The instrument layer supplies retarded_reverse_tm[:,i] from
    TM[:,REVERSE[i]] including its chosen propagation convention. No
    implicit delay, interpolation, or boundary padding is performed here.
    """
    args = (oms,tm,retarded_reverse_tm)
    if any(np.iscomplexobj(x) for x in args):
        raise ValueError("real fractional-frequency drivers required")
    arrays = tuple(np.asarray(x,dtype=float) for x in args)
    shape = arrays[0].shape
    if (len(shape)!=2 or shape[1]!=6
            or any(x.shape!=shape or not np.isfinite(x).all() for x in arrays)):
        raise ValueError("expected three finite arrays with shape (sample,6)")
    out = arrays[0]+arrays[1]+arrays[2]
    if not np.isfinite(out).all():
        raise ValueError("overflow composing secondary noise")
    return out
