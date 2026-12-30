# SPDX-License-Identifier: GPL-3.0-only
"""Split DDPC carrier measurements in fractional-frequency perturbations.

MOSA ij is on spacecraft i and points towards j (receiver-first). This is
NOT the sender-first directed-link convention in directed_secondary.
The native layer owns the local measurement graph; the TDI layer supplies
propagated inputs and performs all retarded path composition.
"""
import numpy as np


MOSAS=("12","21","13","31","23","32")
CARRIER_LABELS=tuple(f"{family}_{m}" for family in ("sci","ref","tmi") for m in MOSAS)
CARRIER_PRIMITIVES=tuple(f"{family}_{m}" for family in (
    "laser","tm","backlink","oms_sci","oms_ref","oms_tmi") for m in MOSAS)+("clock_1","clock_2","clock_3")


def _native():
    import lisa_noise_native
    if (tuple(lisa_noise_native.MOSAS)!=MOSAS or
        tuple(lisa_noise_native.CARRIER_LABELS)!=CARRIER_LABELS or
        tuple(lisa_noise_native.CARRIER_PRIMITIVES)!=CARRIER_PRIMITIVES):
        raise RuntimeError("native split carrier topology identity mismatch")
    return lisa_noise_native


def _labels(primitive_labels,incoming_mosas):
    if (not isinstance(primitive_labels,(list,tuple)) or tuple(primitive_labels)!=CARRIER_PRIMITIVES or
        not isinstance(incoming_mosas,(list,tuple)) or tuple(incoming_mosas)!=MOSAS):
        raise ValueError("explicit DDPC receiver-first primitive and reception labels required")


def _budget(value):
    if type(value) is not int or value<0:
        raise ValueError("explicit nonnegative integer budget required")
    return value


def _array(x,shape,kinds):
    if not isinstance(x,np.ndarray) or x.shape!=shape or x.dtype.kind not in kinds:
        raise ValueError(f"expected numeric array with shape {shape}")


def carrier_terms(clock_gains,optical_ratios):
    """Native sparse graph: (measurement, primitive, reception-or-None, coefficient).

    A reception denotes the differentiated retarded LASER at that MOSA,
    whose primitive label identifies the remote MOSA. A term with reception
    None is evaluated at the local reception time. The eighteen clock gains
    are signed beatnote offsets divided by nominal optical frequency and
    (1 + nominal local clock rate). The graph uses the negative of each gain.
    """
    _array(clock_gains,(18,),"fiu")
    _array(optical_ratios,(6,),"fiu")
    return tuple(tuple(t) for t in _native().carrier_terms(clock_gains.tolist(),optical_ratios.tolist()))


def compose_carriers(local,incoming,clock_gains,optical_ratios,*,primitive_labels,incoming_mosas,max_working_bytes):
    """Native split SCI, REF, TMI carrier fluctuations, row order CARRIER_LABELS.

    local: (reception sample, CARRIER_PRIMITIVES), all fractional frequency.
    Laser is delta nu / nu0; TM is velocity towards the local bench / c;
    backlink and OMS are signed additive optical beatnote contributions /
    nu0; clocks are delta qdot in seconds/second. No physical ASD is
    silently converted. incoming: (sample, reception MOSA) for the remote
    laser, already delayed and multiplied by its Doppler Jacobian.
    clock_gains: (sample, carrier) signed offset / nu0 / (1 + qdot_nominal).
    optical_ratios: (sample, MOSA) local mean carrier / common nominal nu0.
    The caller owns the epoch, clock and sample-grid calibration, and may
    supply time-varying gains. Return read-only carrier perturbations;
    large total carrier offsets are deliberately not mixed with small noise.
    """
    _labels(primitive_labels,incoming_mosas)
    if not isinstance(local,np.ndarray) or local.ndim!=2 or local.shape[0]<=0:
        raise ValueError("positive reception sample count required")
    n=local.shape[0]
    for x,shape in ((local,(n,39)),(incoming,(n,6)),(clock_gains,(n,18)),(optical_ratios,(n,6))):
        _array(x,shape,"fiu")
    budget=_budget(max_working_bytes)
    size=8*(local.size+incoming.size+clock_gains.size+optical_ratios.size)
    output=8*n*18
    # Charge numeric conversion, decoded native input and returned array;
    # caller-owned buffers and Python object overhead are not RSS bounds.
    if 2*size+2*output>budget:
        raise MemoryError("carrier input/output conversion exceeds numeric budget")
    raw=_native().compose_carriers(local.tolist(),incoming.tolist(),clock_gains.tolist(),optical_ratios.tolist(),budget-size-output)
    result=np.asarray(raw,dtype=np.float64)
    result.setflags(write=False)
    return result


def project_carrier_factors(local,incoming,clock_gains,optical_ratios,*,primitive_labels,incoming_mosas,
                            max_working_bytes,max_terms):
    """Project complex factors at fixed calibration using common latent columns.

    local has shape (node, 39 primitive, mode), incoming (node, 6 reception
    MOSA, mode). Both use identical independent-mode columns; incoming is
    the propagated factor of the corresponding remote laser, not a second
    independent source. clock_gains has shape (18,) and optical_ratios
    (6,); both calibrations are fixed. Each
    factor may represent sqrt-integrated-power or sqrt-PSD amplitudes,
    but all inputs must use the same explicitly calibrated convention.
    Output shape (node, 18 carrier, mode) preserves that convention.
    No factorization, noise realization, propagation or clock correction
    is performed here. Time-varying calibration uses the sparse graph.
    """
    _labels(primitive_labels,incoming_mosas)
    if not isinstance(local,np.ndarray) or local.ndim!=3 or min(local.shape[0],local.shape[2])<=0:
        raise ValueError("positive node and mode counts required")
    nodes,_,rank=local.shape
    _array(local,(nodes,39,rank),"fciu")
    _array(incoming,(nodes,6,rank),"fciu")
    _array(clock_gains,(18,),"fiu")
    _array(optical_ratios,(6,),"fiu")
    budget=_budget(max_working_bytes)
    terms=_budget(max_terms)
    size=16*(local.size+incoming.size)+8*24
    out_bytes=16*nodes*18*rank
    if 3*size+2*out_bytes>budget:
        raise MemoryError("carrier factor conversion exceeds numeric budget")
    x=np.ascontiguousarray(local,dtype="<c16").tobytes()
    y=np.ascontiguousarray(incoming,dtype="<c16").tobytes()
    raw=_native().project_carrier_factors(x,y,nodes,rank,clock_gains.tolist(),optical_ratios.tolist(),budget-size,terms)
    return np.frombuffer(raw,dtype="<c16").reshape(nodes,18,rank)
