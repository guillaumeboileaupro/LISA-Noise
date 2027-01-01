# SPDX-License-Identifier: GPL-3.0-only
"""The historical Pathfinder coherence extrapolation (arXiv:2204.03867v2, Eq. 8).

This is a scalar acceleration-power modification, not a measured LISA
inter-link cross spectrum. Inputs must share a calibrated frequency grid.
"""
from dataclasses import dataclass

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


FAMILIES = ("magnetic", "thermal", "micro-thruster")
ORIGINS = ("measured", "synthetic")
ASSUMPTIONS = (
    "Pathfinder coherence applies unchanged to every LISA test mass",
    "the three families have equal weights (Eq. 8)",
    "only acceleration power changes; no cross-link phase or coherence is inferred",
)


def msc_standard_error(msc, segments):
    """Approximate sampling error of an MSC from independent segments.

    sqrt(2 C (1-C)^2/K + 1/K^2): the large-K variance, plus the scatter 1/K
    that remains at zero coherence. C is the estimate less 1/K, its bias at
    zero coherence, and at least 0.
    """
    c = np.asarray(msc, dtype=float)
    if type(segments) is not int or segments < 2:
        raise ValueError("coherence requires multiple segments")
    if not np.isfinite(c).all() or np.any((c < 0) | (c > 1)):
        raise ValueError("expected coherences between 0 and 1")
    c = np.maximum(c-1/segments, 0)
    return np.sqrt(2*c*(1-c)**2/segments + 1/segments**2)


@dataclass(frozen=True, eq=False)
class FamilyCoherence:
    """Input of the extrapolation: one mean MSC per family and its uncertainty.

    Columns follow FAMILIES. origin separates measured from synthetic input;
    source identifies the data (archive products and epoch, or generator and
    seed). Estimates are not corrected for their bias, close to 1/segments
    at zero coherence. No LISA quantity is stored here.
    """
    frequency_hz: np.ndarray
    msc: np.ndarray
    standard_error: np.ndarray
    segments: int
    origin: str
    source: str

    def __post_init__(self):
        f, c, e = (np.array(x, dtype=float) for x in
                   (self.frequency_hz, self.msc, self.standard_error))
        if (f.ndim != 1 or f.size == 0 or not np.isfinite(f).all() or f[0] <= 0
                or np.any(np.diff(f) <= 0)):
            raise ValueError("expected positive increasing frequencies")
        shape = (f.size, len(FAMILIES))
        if (c.shape != shape or e.shape != shape or not np.isfinite(c).all()
                or not np.isfinite(e).all() or np.any((c < 0) | (c > 1)) or np.any(e < 0)):
            raise ValueError("expected one valid MSC and standard error per family")
        if type(self.segments) is not int or self.segments < 2:
            raise ValueError("coherence requires multiple segments")
        if self.origin not in ORIGINS:
            raise ValueError("origin must be measured or synthetic")
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError("the data source must be identified")
        for name, value in (("frequency_hz", f), ("msc", c), ("standard_error", e)):
            value.setflags(write=False)
            object.__setattr__(self, name, value)


def family_coherence(acceleration, families, *, sample_rate_hz, segment_samples,
                     origin, source):
    """Average witness MSCs within each family, with sampling errors.

    families maps each name of FAMILIES to samples (time, witness) aligned with
    acceleration. Segments do not overlap, so that they can be counted as
    independent. Witnesses of one family may be fully correlated: errors are
    averaged, not reduced by the number of witnesses.
    """
    if set(families) != set(FAMILIES):
        raise ValueError("magnetic, thermal and micro-thruster witnesses required")
    msc, error = [], []
    for name in FAMILIES:
        f, c, segments = witness_msc(acceleration, families[name], sample_rate_hz=sample_rate_hz,
                                     segment_samples=segment_samples)
        msc.append(c.mean(axis=1))
        error.append(msc_standard_error(c, segments).mean(axis=1))
    return FamilyCoherence(f, np.column_stack(msc), np.column_stack(error), segments,
                           origin, source)


@dataclass(frozen=True, eq=False)
class LinkExtrapolation:
    """Extrapolated link PSDs (Hz^-1); the error covers input sampling only."""
    frequency_hz: np.ndarray
    optical_psd: np.ndarray
    acceleration_psd: np.ndarray
    acceleration_standard_error: np.ndarray
    metadata: dict


def extrapolate_link_psds(coherence, levels=NormalizedNoiseLevels()):
    """Apply Eq. 8 and keep the input apart from the assumptions behind it.

    Errors of the three families are added linearly, since they share the same
    acceleration record. The error of the extrapolation itself is unknown and
    stated as such in the metadata, never set to zero.
    """
    if not isinstance(coherence, FamilyCoherence):
        raise ValueError("expected a FamilyCoherence input")
    optical, acceleration = correlated_link_psds(coherence.frequency_hz, coherence.msc, levels)
    baseline = np.array([levels.link_psds(float(v))[1] for v in coherence.frequency_hz])
    metadata = {
        "schema": "lisa-noise/pathfinder-extrapolation/1",
        "input": {"origin": coherence.origin, "source": coherence.source,
                  "families": list(FAMILIES), "segments": coherence.segments,
                  "zero_coherence_bias": 1/coherence.segments,
                  "band_hz": [float(coherence.frequency_hz[0]), float(coherence.frequency_hz[-1])]},
        "assumptions": list(ASSUMPTIONS),
        "levels": {"position_psd": levels.position_psd, "acceleration_psd": levels.acceleration_psd},
        "uncertainty": {"input_sampling": "one standard error, families added linearly",
                        "bias": "not corrected", "extrapolation": "not quantified"},
    }
    return LinkExtrapolation(coherence.frequency_hz, optical, acceleration,
                             baseline*coherence.standard_error.mean(axis=1), metadata)
