# SPDX-License-Identifier: GPL-3.0-only
"""Controlled directed-link correlations of normalized path-length noise terms."""

from dataclasses import dataclass

import numpy as np

from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.stochastic import covariance_from_modes

from .spectral import NormalizedNoiseLevels

LINKS = ("12", "21", "13", "31", "23", "32")
UNIT = "normalized_path_length"


@dataclass(frozen=True)
class SharedDriver:
    """One coherent latent driver and independent residuals for one noise term.

    Fractions are power fractions in [0,1], shape (6,) or (frequency,6),
    ordered as LINKS. Relative delays in seconds (six finite signed values)
    define exp(-2 pi i f delay). They are synthetic driver couplings,
    not physical LISA arm propagation or proof-mass topology.
    """
    shared_fraction: np.ndarray
    relative_delays_s: tuple[float, ...]


@dataclass(frozen=True, eq=False)
class LinkNoiseCovariances:
    optical: SpectralMatrix
    integrated_acceleration: SpectralMatrix
    total: SpectralMatrix
    in_band: np.ndarray


def _component(axis: FrequencyAxis, psd: np.ndarray,
               driver: SharedDriver | None) -> SpectralMatrix:
    if driver is None:
        return covariance_from_modes(axis, LINKS, UNIT, psd,
                                     np.empty((*psd.shape,0),complex))
    if (not isinstance(driver, SharedDriver)
            or np.iscomplexobj(driver.shared_fraction)
            or np.iscomplexobj(driver.relative_delays_s)):
        raise ValueError("expected real shared power fractions and delays")
    fraction = np.asarray(driver.shared_fraction,dtype=float)
    if fraction.shape == (len(LINKS),):
        fraction = np.broadcast_to(fraction,psd.shape)
    delay = np.asarray(driver.relative_delays_s,dtype=float)
    if (fraction.shape != psd.shape or delay.shape != (len(LINKS),)
            or not np.isfinite(fraction).all() or np.any((fraction<0)|(fraction>1))
            or not np.isfinite(delay).all()):
        raise ValueError("invalid driver fractions or relative delays")
    with np.errstate(over="ignore",invalid="ignore"):
        phase = -2*np.pi*np.asarray(axis.frequencies_hz)[:,None]*delay[None,:]
    if not np.isfinite(phase).all():
        raise ValueError("driver phase outside floating-point range")
    mode_asd = (np.sqrt(psd)*np.sqrt(fraction)*np.exp(1j*phase))[:,:,None]
    return covariance_from_modes(axis, LINKS, UNIT, psd*(1-fraction), mode_asd)


def link_noise_covariances(frequencies: FrequencyAxis,
                           levels: tuple[NormalizedNoiseLevels, ...], *,
                           optical_driver: SharedDriver | None = None,
                           acceleration_driver: SharedDriver | None = None,
                           low_cut_hz: float | None = None,
                           high_cut_hz: float | None = None) -> LinkNoiseCovariances:
    """Separate optical and integrated acceleration CSDs on six directed links.

    Each set of per-link auto powers uses the existing simplified reference
    model. The two term families are independent; each optionally includes
    its own coherent driver. Integrating acceleration to normalized path
    length makes the two covariance units compatible. This is a controlled
    correlation scenario, not an actual link measurement equation, laser
    noise model, moving-arm TDI, or Pathfinder-derived correlation.
    An explicitly selected inclusive band zeros all out-of-band bins.
    DC requires a positive low cutoff because the acceleration term
    diverges there. No implicit extrapolation or band selection.
    """
    if not isinstance(frequencies,FrequencyAxis):
        raise ValueError("expected a frequency axis")
    if len(levels) != len(LINKS) or any(not isinstance(x,NormalizedNoiseLevels) for x in levels):
        raise ValueError("six ordered normalized link noise levels required")
    f = np.asarray(frequencies.frequencies_hz)
    for cut in (low_cut_hz,high_cut_hz):
        if cut is not None and (not np.isfinite(cut) or cut <= 0):
            raise ValueError("band limits must be positive and finite")
    if low_cut_hz is not None and high_cut_hz is not None and low_cut_hz > high_cut_hz:
        raise ValueError("empty frequency band")
    if f[0] == 0 and low_cut_hz is None:
        raise ValueError("DC requires an explicit positive low cutoff")
    in_band = np.ones(len(f),bool)
    if low_cut_hz is not None:
        in_band &= f >= low_cut_hz
    if high_cut_hz is not None:
        in_band &= f <= high_cut_hz
    if not np.any(in_band):
        raise ValueError("no frequencies in the requested band")
    p = np.zeros((len(f),len(LINKS),2))
    for k in np.flatnonzero(in_band):
        p[k] = [level.link_psds(float(f[k])) for level in levels]
    optical = _component(frequencies,p[:,:,0],optical_driver)
    acceleration = _component(frequencies,p[:,:,1],acceleration_driver)
    total = SpectralMatrix(frequencies,LINKS,UNIT,optical.values+acceleration.values)
    in_band.setflags(write=False)
    return LinkNoiseCovariances(optical,acceleration,total,in_band)
