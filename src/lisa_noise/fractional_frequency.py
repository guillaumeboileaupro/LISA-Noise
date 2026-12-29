# SPDX-License-Identifier: GPL-3.0-only
"""Stationary equal-arm secondary fractional-frequency noise.

Hartwig et al., arXiv:2303.15929, Eqs. (2.18)-(2.22). No laser noise,
moving-arm delay, or instrument-to-strain calibration is included.
"""
from dataclasses import dataclass

import numpy as np

from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix

from .link_covariance import LINKS

from gw_constants import C_M_S


@dataclass(frozen=True)
class FractionalFrequencyNoise:
    """Physical TM acceleration and OMS displacement ASD normalizations."""

    acceleration_asd: float = 3e-15  # m/s^2/sqrt(Hz)
    displacement_asd: float = 15e-12  # m/sqrt(Hz)

    def __post_init__(self):
        if not all(np.ndim(v) == 0 and not np.iscomplexobj(v)
                   and np.isfinite(v) and v >= 0
                   for v in (self.acceleration_asd, self.displacement_asd)):
            raise ValueError("noise ASD normalizations must be finite and nonnegative")

    def component_psds(self, frequency_hz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """TM and OMS one-sided fractional-frequency PSDs, both in Hz^-1."""
        f = np.asarray(frequency_hz, dtype=float)
        if not np.all(np.isfinite(f) & (f > 0)):
            raise ValueError("positive finite frequencies required")
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            tm = ((self.acceleration_asd / (2*np.pi*f*C_M_S))**2
                  * (1+(4e-4/f)**2) * (1+(f/8e-3)**4))
            oms = ((self.displacement_asd * 2*np.pi*f/C_M_S)**2
                   * (1+(2e-3/f)**4))
        if not np.all(np.isfinite(tm) & np.isfinite(oms)):
            raise ValueError("component PSD outside floating-point range")
        return tm, oms

    def link_spectrum(self, axis: FrequencyAxis, light_time_s: float, *,
                      low_cut_hz: float, high_cut_hz: float,
                      backend: str = "rust", workers: int = 1) -> SpectralMatrix:
        """Six directed measurements, symmetric TM/OMS levels and static arms.

        Opposite links share the two independent TM noises with propagation
        phase D=exp(-2 pi i f L/c). Their CSD is 2 cos(2 pi f L/c) S_TM.
        Other link pairs have zero CSD. Explicit band limits exclude DC and
        prevent arbitrary extrapolation into unmodelled frequencies.
        Rust is the production backend. backend="python" selects the
        independent analytic equal-arm reference.
        """
        if (np.ndim(light_time_s) != 0 or np.iscomplexobj(light_time_s)
                or not np.isfinite(light_time_s) or light_time_s <= 0):
            raise ValueError("positive finite scalar light time required")
        if backend != "python":
            from .directed_secondary import DirectedSecondaryNoise
            return DirectedSecondaryNoise((self,)*6).static_link_spectrum(
                axis, np.full(6, light_time_s), low_cut_hz=low_cut_hz,
                high_cut_hz=high_cut_hz, backend=backend, workers=workers)
        if type(workers) is not int or workers != 1:
            raise ValueError("Python reference supports one worker")
        if not isinstance(axis, FrequencyAxis):
            raise ValueError("expected FrequencyAxis")
        if not (np.isfinite(low_cut_hz) and np.isfinite(high_cut_hz)
                and 0 < low_cut_hz <= high_cut_hz):
            raise ValueError("explicit positive frequency band required")
        f = np.asarray(axis.frequencies_hz)
        mask = (f >= low_cut_hz) & (f <= high_cut_hz)
        if not np.any(mask):
            raise ValueError("empty frequency band on requested grid")
        tm, oms = self.component_psds(f[mask])
        values = np.zeros((len(f), len(LINKS), len(LINKS)), dtype=complex)
        with np.errstate(over="ignore", invalid="ignore"):
            cross = 2*np.cos(2*np.pi*f[mask]*light_time_s)*tm
        for i, link in enumerate(LINKS):
            values[mask, i, i] = oms + 2*tm
            values[mask, i, LINKS.index(link[::-1])] = cross
        return SpectralMatrix(axis, LINKS, "fractional_frequency", values)
