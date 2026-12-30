# SPDX-License-Identifier: GPL-3.0-only
"""SCI and REF clock sidebands extending the split DDPC carrier graph."""
import numpy as np

from .carrier_topology import CARRIER_LABELS,CARRIER_PRIMITIVES,MOSAS

SIDEBAND_MEASUREMENTS=CARRIER_LABELS+tuple(f"{k}_{m}" for k in ("sci_sb","ref_sb") for m in MOSAS)
SIDEBAND_PRIMITIVES=CARRIER_PRIMITIVES+tuple(
    f"{k}_{m}" for k in ("modulation","oms_sci_sb","oms_ref_sb") for m in MOSAS)


def sideband_terms(clock_gains,optical_ratios,modulation_ratios):
    """Native sparse graph: (measurement, primitive, reception-or-None, coefficient).

    clock_gains: 30 signed beatnote offsets in SIDEBAND_MEASUREMENTS order,
    over the nominal optical frequency and (1 + nominal local clock rate).
    A sideband gain includes the modulation frequency difference, not only
    the carrier offset. modulation_ratios: six positive modulation over
    nominal optical frequencies, MOSA order. All fluctuations are fractional
    frequencies except clock and modulation noise, in seconds per second.

    A term with a reception belongs to the distant beam and must be delayed
    and Doppler-scaled by the geometry layer. Calibration is fixed.
    """
    import lisa_noise_native
    if (tuple(lisa_noise_native.SIDEBAND_MEASUREMENTS)!=SIDEBAND_MEASUREMENTS or
        tuple(lisa_noise_native.SIDEBAND_PRIMITIVES)!=SIDEBAND_PRIMITIVES):
        raise RuntimeError("native sideband topology identity mismatch")
    values=[]
    for x,n in ((clock_gains,30),(optical_ratios,6),(modulation_ratios,6)):
        if not isinstance(x,np.ndarray) or x.shape!=(n,) or x.dtype.kind not in "fiu":
            raise ValueError(f"expected real array with shape ({n},)")
        values.append(x.tolist())
    return tuple(tuple(t) for t in lisa_noise_native.sideband_terms(*values))
