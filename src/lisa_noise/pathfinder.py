# SPDX-License-Identifier: GPL-3.0-only
"""The historical Pathfinder coherence extrapolation (arXiv:2204.03867v2, Eq. 8).

This is a scalar acceleration-power modification, not a measured LISA
inter-link cross spectrum. Inputs must share a calibrated frequency grid.
"""
import numpy as np
from .spectral import NormalizedNoiseLevels


def witness_msc(acceleration, witnesses, *, sample_rate_hz, segment_samples,
                overlap_samples=0):
    """Individual magnitude-squared coherences on a common time grid.

    Arrays contain aligned, calibrated samples (time, witness); their physical
    units may differ. No resampling, gap repair or anti-aliasing is implicit.
    Hann-windowed detrended Welch estimates; no bias correction. Return
    strictly positive frequencies, per-witness MSC, and number of segments.
    """
    x, y = np.asarray(acceleration), np.asarray(witnesses)
    if (x.ndim != 1 or y.ndim != 2 or y.shape[0] != x.size or y.shape[1] == 0
            or np.iscomplexobj(x) or np.iscomplexobj(y)
            or not np.isfinite(x).all() or not np.isfinite(y).all()
            or not np.isfinite(sample_rate_hz) or sample_rate_hz <= 0
            or type(segment_samples) is not int or segment_samples < 4
            or type(overlap_samples) is not int or not 0 <= overlap_samples < segment_samples):
        raise ValueError("invalid aligned witness samples or Welch configuration")
    step = segment_samples - overlap_samples
    starts = range(0, x.size - segment_samples + 1, step)
    if len(starts) < 2:
        raise ValueError("coherence requires multiple segments")
    # Normalize each channel independently; units cancel in MSC.
    data = np.column_stack((x, y)).astype(float)
    scale = np.max(np.abs(data), axis=0)
    if np.any(scale == 0):
        raise ValueError("zero-power witness or differential acceleration")
    data /= scale
    window = np.hanning(segment_samples)[:, None]
    shape = (segment_samples // 2 + 1, y.shape[1])
    cross = np.zeros(shape, complex)
    power = np.zeros((shape[0], y.shape[1] + 1))
    for start in starts:
        block = data[start:start + segment_samples]
        z = np.fft.rfft((block - block.mean(axis=0)) * window, axis=0)
        power += np.abs(z)**2
        cross += z[:, :1] * z[:, 1:].conj()
    denominator = power[:, :1] * power[:, 1:]
    if np.any(denominator[1:] <= 0):
        raise ValueError("undefined MSC in positive frequency bins")
    msc = np.abs(cross[1:])**2 / denominator[1:]
    if not np.isfinite(msc).all() or np.any(msc > 1 + 1e-12):
        raise ValueError("invalid coherence estimate")
    return np.fft.rfftfreq(segment_samples, 1/sample_rate_hz)[1:], np.minimum(msc, 1.), len(starts)


def correlated_link_psds(frequency_hz, family_msc, levels=NormalizedNoiseLevels()):
    """Return optical and modified integrated acceleration PSD (Hz^-1).

    family_msc columns: magnetic, thermal, micro-thruster family means.
    Equal family weights reproduce Eq. 8 for M=3; no invented phase or
    cross-link coherence. A missing family/band must be handled upstream.
    """
    f, c = np.asarray(frequency_hz), np.asarray(family_msc)
    if (f.ndim != 1 or f.size == 0 or np.iscomplexobj(f) or np.iscomplexobj(c)
            or c.shape != (f.size, 3) or not np.isfinite(f).all()
            or np.any(f <= 0) or np.any(np.diff(f) <= 0)
            or not np.isfinite(c).all() or np.any(c < 0) or np.any(c > 1)):
        raise ValueError("expected positive increasing frequencies and three MSC columns")
    baseline = np.array([levels.link_psds(float(v)) for v in f])
    baseline[:, 1] *= 1 + c.mean(axis=1)
    if not np.isfinite(baseline).all():
        raise ValueError("modified acceleration PSD outside numerical range")
    return baseline[:, 0], baseline[:, 1]


def magnetic_field_norms(components):
    """Four magnetic norms from aligned calibrated MX, MY, PX, PY xyz samples.

    Shape (time, 4, 3); Eq. 2 of arXiv:2204.03867v2. Components must share units.
    """
    b = np.asarray(components)
    if (b.ndim != 3 or b.shape[1:] != (4,3) or b.shape[0] == 0
            or np.iscomplexobj(b) or not np.isfinite(b).all()):
        raise ValueError("expected four calibrated magnetic xyz triplets")
    return np.hypot(np.hypot(b[:,:,0],b[:,:,1]),b[:,:,2])
