# SPDX-License-Identifier: GPL-3.0-only
"""Deterministic glitches entering the split measurement graph.

A glitch is a known function of time added to one primitive of the carrier
graph, in the same fractional-frequency units and with the same sign as the
noise of that primitive. Propagation through delays belongs to LISA-TDI.

All shapes derive from one pulse, a difference of two exponentials that starts
at the onset, has unit area and no jump. Amplitudes and time constants are
chosen by the caller: no event catalogue or rate is assumed here.
"""
from dataclasses import dataclass

import numpy as np
from gw_constants import C_M_S

from .carrier_topology import MOSAS

READOUTS=("sci","ref","tmi","sci_sb","ref_sb")


def pulse(t,rise_s,decay_s):
    """Unit-area pulse (exp(-t/a)-exp(-t/b))/(a-b) for t > 0, zero before.

    Symmetric in both time constants. Written without the subtraction, so
    equal constants give their limit t exp(-t/a)/a^2.
    """
    a,b=max(rise_s,decay_s),min(rise_s,decay_s)
    u=np.maximum(np.asarray(t,dtype=float),0.)
    x=u*(a-b)/(a*b)
    ratio=np.divide(-np.expm1(-x),x,out=np.ones_like(x),where=x>0)
    return u/(a*b)*np.exp(-u/a)*ratio


def step(t,rise_s,decay_s):
    """Integral of pulse: a smooth step from 0 to 1."""
    a,b=max(rise_s,decay_s),min(rise_s,decay_s)
    u=np.maximum(np.asarray(t,dtype=float),0.)
    return -np.expm1(-u/a)-b*pulse(u,a,b)


@dataclass(frozen=True)
class Glitch:
    """Callable fractional-frequency signal of one primitive.

    amplitude multiplies the step when permanent, and otherwise the unit-area
    pulse, then in seconds. Prefer the constructors, which take physical units.
    """
    primitive: str
    onset_s: float
    rise_s: float
    decay_s: float
    amplitude: float
    permanent: bool

    def __post_init__(self):
        if not isinstance(self.primitive,str) or self.primitive.rsplit("_",1)[-1] not in MOSAS:
            raise ValueError("primitive of an explicit MOSA required")
        for name in ("onset_s","rise_s","decay_s","amplitude"):
            v=getattr(self,name)
            if isinstance(v,bool) or not np.isreal(v) or not np.isfinite(v):
                raise ValueError(f"finite real {name} required")
            object.__setattr__(self,name,float(v))
        if min(self.rise_s,self.decay_s)<=0.:
            raise ValueError("positive time constants required")
        if type(self.permanent) is not bool:
            raise ValueError("explicit pulse or permanent step required")

    def __call__(self,t):
        shape=step if self.permanent else pulse
        return self.amplitude*shape(np.asarray(t,dtype=float)-self.onset_s,self.rise_s,self.decay_s)


def _mosa(mosa):
    if mosa not in MOSAS:
        raise ValueError("unknown receiver-first MOSA")
    return mosa


def mass_glitch(mosa,*,onset_s,velocity_change_m_s,rise_s,decay_s):
    """Force pulse on a test mass: its velocity changes for good.

    Velocity is positive towards the local bench, as for test-mass noise.
    The acceleration is velocity_change_m_s times the unit pulse.
    """
    return Glitch(f"tm_{_mosa(mosa)}",onset_s,rise_s,decay_s,velocity_change_m_s/C_M_S,True)


def readout_glitch(readout,mosa,*,onset_s,displacement_m,rise_s,decay_s):
    """Lasting jump of one interferometer phase, as an apparent displacement.

    A frequency measurement sees the derivative: a pulse of that area. A
    positive displacement raises the beatnote frequency during the pulse.
    """
    if readout not in READOUTS:
        raise ValueError(f"readout must be one of {READOUTS}")
    return Glitch(f"oms_{readout}_{_mosa(mosa)}",onset_s,rise_s,decay_s,displacement_m/C_M_S,False)


def laser_glitch(mosa,*,onset_s,frequency_step_hz,carrier_hz,rise_s,decay_s):
    """Lasting frequency step of one free-running laser."""
    if not (np.isfinite(carrier_hz) and carrier_hz>0.):
        raise ValueError("positive carrier frequency required")
    return Glitch(f"laser_{_mosa(mosa)}",onset_s,rise_s,decay_s,frequency_step_hz/carrier_hz,True)
