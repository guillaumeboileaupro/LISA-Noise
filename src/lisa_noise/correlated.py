# SPDX-License-Identifier: GPL-3.0-only
"""Static CSD of a measurement graph with correlated primitive noises.

Primitive a has the one-sided PSD S_a(f) and the amplitude

    sqrt(S_a) [ sqrt(1 - sum_r w_ar^2) n_a + sum_r w_ar exp(-2 pi i f d_ar) s_r ]

with independent unit drivers n_a and s_r. Auto PSDs are unchanged by the
correlations. Correlations are caller assumptions, not measured values. Light
times are constant; moving arms belong to LISA-TDI.
"""
from dataclasses import dataclass

import numpy as np

from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix

from .carrier_topology import CARRIER_LABELS, CARRIER_PRIMITIVES, MOSAS, carrier_terms
from .directed_secondary import DirectedSecondaryNoise, _backend
from .link_covariance import LINKS

LINK_PRIMITIVES = tuple(f"{family}_{link}" for family in ("tm", "oms") for link in LINKS)


@dataclass(frozen=True)
class MeasurementGraph:
    """Sparse terms (measurement, primitive, reception or None, coefficient).

    A reception k delays the term by the k-th light time, named receptions[k].
    """
    channels: tuple[str, ...]
    primitives: tuple[str, ...]
    receptions: tuple[str, ...]
    terms: tuple[tuple, ...]

    def __post_init__(self):
        if (len(set(self.channels)) != len(self.channels) or not self.channels
                or len(set(self.primitives)) != len(self.primitives)
                or len(self.receptions) != 6 or not self.terms):
            raise ValueError("expected unique labels, six receptions and at least one term")
        for m, p, k, c in self.terms:
            if not (0 <= m < len(self.channels) and 0 <= p < len(self.primitives)
                    and (k is None or 0 <= k < 6) and np.isfinite(c)):
                raise ValueError("term outside the measurement graph")


def reduced_link_graph():
    """eta_i = OMS_i + TM_i + D_i TM_reverse(i), sender-receiver LINKS."""
    terms = []
    for i, link in enumerate(LINKS):
        terms += [(i, 6+i, None, 1.), (i, i, None, 1.), (i, LINKS.index(link[::-1]), i, 1.)]
    return MeasurementGraph(LINKS, LINK_PRIMITIVES, LINKS, tuple(terms))


def split_carrier_graph(clock_gains, optical_ratios):
    """SCI, REF and TMI carriers; receptions are receiver-first MOSAS."""
    return MeasurementGraph(CARRIER_LABELS, CARRIER_PRIMITIVES, MOSAS,
                            carrier_terms(clock_gains, optical_ratios))


def split_sideband_graph(clock_gains, optical_ratios, modulation):
    """Carriers plus SCI and REF clock sidebands; receptions are MOSAS."""
    from .sideband_topology import SIDEBAND_MEASUREMENTS, SIDEBAND_PRIMITIVES, sideband_terms
    return MeasurementGraph(SIDEBAND_MEASUREMENTS, SIDEBAND_PRIMITIVES, MOSAS,
                            sideband_terms(clock_gains, optical_ratios, modulation))


@dataclass(frozen=True, eq=False)
class SharedModes:
    """Real amplitude weights w and delays d in seconds, both (primitive, mode).

    The squares of each primitive's weights sum to at most one. A negative
    weight is an anticorrelation.
    """
    weights: np.ndarray
    delays_s: np.ndarray

    def __post_init__(self):
        if np.iscomplexobj(self.weights) or np.iscomplexobj(self.delays_s):
            raise ValueError("expected real weights and delays")
        w, d = np.array(self.weights, dtype=float), np.array(self.delays_s, dtype=float)
        if (w.ndim != 2 or d.shape != w.shape or not np.isfinite(w).all()
                or not np.isfinite(d).all() or np.any((w**2).sum(axis=1) > 1+1e-14)):
            raise ValueError("expected finite weights with squares summing to at most one")
        for name, x in (("weights", w), ("delays_s", d)):
            x.setflags(write=False)
            object.__setattr__(self, name, x)

    @classmethod
    def independent(cls, graph):
        empty = np.zeros((len(graph.primitives), 0))
        return cls(empty, empty)


def secondary_psds(levels):
    """Function of frequency giving the LINK_PRIMITIVES PSDs, per Hz."""
    levels = DirectedSecondaryNoise(tuple(levels)).levels

    def psds(f):
        return np.column_stack([x for k in (0, 1) for x in
                                (level.component_psds(f)[k] for level in levels)])
    return psds


def _reference(graph, f, psd, tau, modes):
    """NumPy reference through dense transfer matrices."""
    transfer = np.zeros((len(f), len(graph.channels), len(graph.primitives)), complex)
    for m, p, k, c in graph.terms:
        transfer[:, m, p] += c if k is None else c*np.exp(-2j*np.pi*f*tau[k])
    amplitude = transfer*np.sqrt(psd)[:, None, :]
    own = amplitude*np.sqrt(np.maximum(1-(modes.weights**2).sum(axis=1), 0))
    shared = np.einsum("fma,far->fmr", amplitude,
                       modes.weights*np.exp(-2j*np.pi*f[:, None, None]*modes.delays_s))
    return own@own.conj().swapaxes(1, 2)+shared@shared.conj().swapaxes(1, 2)


def covariance_blocks(graph, frequencies_hz, psds, light_times_s, modes, *,
                      max_block_bytes, backend="rust", workers=1):
    """Yield (slice, CSD block) along an increasing positive frequency grid.

    psds(f) returns the one-sided primitive PSDs, shape (len(f), primitive),
    and is called on one block at a time. C_ij = E[x_i x_j*] per Hz, in the
    squared units of psds. Blocks have shape (frequency, channel, channel), are
    read-only, and their arrays stay below max_block_bytes, including the
    copies made for the native call. Results do not depend on the block size
    or, in Rust, on the worker count. There is no fallback between backends.
    """
    if not isinstance(graph, MeasurementGraph) or not isinstance(modes, SharedModes):
        raise ValueError("expected a MeasurementGraph and SharedModes")
    f = np.asarray(frequencies_hz)
    tau = np.asarray(light_times_s)
    n, p = len(graph.channels), len(graph.primitives)
    if (f.ndim != 1 or f.size == 0 or f.dtype.kind != "f" or not np.isfinite(f).all()
            or f[0] <= 0 or np.any(f[1:] <= f[:-1])):
        raise ValueError("expected increasing positive frequencies")
    if (tau.shape != (6,) or np.iscomplexobj(tau) or not np.isfinite(tau).all() or np.any(tau <= 0)
            or modes.weights.shape[0] != p):
        raise ValueError("expected six positive light times and one weight row per primitive")
    if type(max_block_bytes) is not int:
        raise ValueError("explicit integer block budget required")
    # Input, packed and decoded copies, then the kernel output and its bytes.
    step = max_block_bytes//(3*8*(1+p)+2*16*n*n)
    if step < 1:
        raise MemoryError("block budget below one frequency")
    native = _backend(backend, workers)

    def blocks():
        for start in range(0, f.size, step):
            part = slice(start, min(start+step, f.size))
            x = np.ascontiguousarray(f[part], dtype="<f8")
            s = np.asarray(psds(x))
            if (s.shape != (x.size, p) or np.iscomplexobj(s) or not np.isfinite(s).all()
                    or np.any(s < 0)):
                raise ValueError("expected finite nonnegative PSDs for every primitive")
            if native is None:
                out = _reference(graph, x, s, tau, modes)
                out.setflags(write=False)
            else:
                raw = native.correlated_covariance(
                    x.tobytes(), np.ascontiguousarray(s, dtype="<f8").tobytes(), n, p,
                    modes.weights.shape[1], list(graph.terms), tau.tolist(),
                    modes.weights.ravel().tolist(), modes.delays_s.ravel().tolist(), workers)
                out = np.frombuffer(raw, dtype="<c16").reshape(x.size, n, n)
            yield part, out
    return blocks()


def correlated_spectrum(graph, axis, psds, light_times_s, modes, *, amplitude_unit,
                        max_block_bytes=2**24, backend="rust", workers=1):
    """Whole CSD as a checked GW-Core SpectralMatrix, for grids that fit in memory."""
    if not isinstance(axis, FrequencyAxis):
        raise ValueError("expected FrequencyAxis")
    f = np.asarray(axis.frequencies_hz)
    out = np.empty((f.size, len(graph.channels), len(graph.channels)), complex)
    for part, block in covariance_blocks(graph, f, psds, light_times_s, modes, workers=workers,
                                         max_block_bytes=max_block_bytes, backend=backend):
        out[part] = block
    return SpectralMatrix(axis, graph.channels, amplitude_unit, out)
