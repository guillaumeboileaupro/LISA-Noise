# SPDX-License-Identifier: GPL-3.0-only
"""Pinned LISA Instrument comparison of the native SCI/REF sideband graph.

Reads the simulator's own noise streams and beatnote offsets. The emitted
beam (remote terms) and the received beatnote (local terms) are compared
separately, so no light-time interpolation enters. Static arms, no clock
frequency offset, filter or TMI sideband.

The simulator also resamples SCET data at noisy clock times. That product of
two fluctuations is outside a linear noise model, so strict comparisons use a
reduced clock amplitude and a separate check verifies the linear scaling.
"""
import json
from importlib.metadata import version
from pathlib import Path
import resource
import tempfile
import time

import h5py
import numpy as np
from gw_constants import C_M_S
from lisainstrument import Instrument

from lisa_noise.carrier_topology import MOSAS
from lisa_noise.sideband_topology import (SIDEBAND_MEASUREMENTS as Y,SIDEBAND_PRIMITIVES as P,sideband_terms)

PIN="2.3.0"
SIZE=512
REVERSE=[MOSAS.index(m[::-1]) for m in MOSAS]
ADJACENT=[MOSAS.index(m[0]+next(s for s in "123" if s not in m)) for m in MOSAS]
HOST=[int(m[0])-1 for m in MOSAS]


def compare(case,enabled,clock_asd,tolerance):
    sim=Instrument(size=SIZE,dt=.25,t0=0.,seed=842,physics_upsampling=1,aafilter=None,
        telemetry_downsampling=SIZE,orbits="static",clock_freqoffsets=0.,
        clock_freqlindrifts=0.,clock_freqquaddrifts=0.,clock_asds=clock_asd)
    sim.disable_all_noises(excluding=enabled)
    sim.disable_dopplers()
    nu=float(sim.central_freq)
    m=np.array([sim.modulation_freqs[k] for k in MOSAS])/nu
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"sidebands.h5"
        sim.export_hdf5(path,keep_all=True)
        with h5py.File(path,"r") as h5:
            def read(name,keys=MOSAS):
                return np.column_stack([np.broadcast_to(np.asarray(h5[f"debug/{name}/{k}"],float),(SIZE,))
                                        for k in keys])
            laser=read("local_carrier_fluctuations")/nu
            backlink=read("adjacent_carrier_fluctuations")/nu-laser[:,ADJACENT]
            clock=read("clock_noise_fluctuations","123")
            rate=1+read("clock_noise_offsets","123")
            x=np.column_stack([laser,read("testmass_noises")/C_M_S,backlink,
                *(read(f"oms_{k}_carrier_noises") for k in ("sci","ref","tmi")),clock,
                read("modulation_noises"),read("oms_sci_usb_noises"),read("oms_ref_usb_noises")])
            beat=np.column_stack([read(f"tps_{k}_offsets") for k in
                ("sci_carrier","ref_carrier","tmi_carrier","sci_usb","ref_usb")])/nu
            gains=beat/rate[:,HOST*5]
            optical=1+read("local_carrier_offsets")/nu
            local_beam=read("local_usb_fluctuations")/nu
            distant={k:read(f"distant_{k}_fluctuations")/nu for k in ("carrier","usb")}
            # Undo only the common 1/(1+q0) readout scale kept out of the graph.
            reference=np.column_stack([read(f"scet_{k}_fluctuations") for k in
                ("sci_carrier","ref_carrier","tmi_carrier","sci_usb","ref_usb")])/nu*rate[:,HOST*5]
    # The graph takes a fixed calibration; the fixture must provide one.
    spread=float(max(np.ptp(gains,axis=0).max(),np.ptp(optical,axis=0).max()))
    assert spread<1e-15
    local=np.zeros((30,57));remote=np.zeros((30,57))
    for row,primitive,reception,c in sideband_terms(gains[0],optical[0],m):
        (local if reception is None else remote)[row,primitive]+=c
    emitted=x@remote[18:24].T
    emission_error=float(np.max(abs(emitted-local_beam[:,REVERSE]))/np.max(abs(local_beam)))
    received=np.zeros((SIZE,30))
    received[:,:6]=distant["carrier"];received[:,18:24]=distant["usb"]
    got=x@local.T+received
    # The simulator timestamps SCET data; edges of that interpolation are not
    # part of the measurement equations.
    inner=slice(64,-64)
    scale=max(np.max(abs(reference[inner])),np.max(abs(x[:,:6])),np.max(abs(received)))
    errors={k:float(np.max(abs(got-reference)[inner,6*i:6*i+6])/scale)
            for i,k in enumerate(("sci","ref","tmi","sci_sb","ref_sb"))}
    flipped=local.copy();flipped[:,36:39]*=-1
    control=float(np.max(abs(x@flipped.T+received-reference)[inner])/scale)
    print(f"{case}: emission={emission_error:.2e}, reception={errors}, clock sign control={control:.2e}")
    assert emission_error<1e-14 and max(errors.values())<tolerance, case
    if enabled==["clock"]:
        assert control>1e-3
    return dict(case=case,enabled=enabled,emission_error=emission_error,
        clock_asd=clock_asd,
        max_scaled_error=errors,clock_sign_control=control,modulation_ratio=m.tolist(),
        max_abs_gain=float(np.max(abs(gains))),scale_fractional_frequency=float(scale))


def main():
    assert version("lisainstrument")==PIN
    start=time.perf_counter()
    nominal,small=6.32e-14,6.32e-18
    everything=["laser","clock","modulation","test-mass","backlink","oms"]
    results=[compare("clock-only",["clock"],small,2e-14),
        compare("modulation-only",["modulation"],small,2e-15),
        compare("all, reduced clock",everything,small,5e-14),
        compare("clock-only, nominal amplitude",["clock"],nominal,1e-9),
        compare("all, nominal clock",everything,nominal,1e-9)]
    # Relative error proportional to amplitude: a second-order timing effect.
    for low,high in ((0,3),(2,4)):
        a,b=(results[k]["max_scaled_error"]["sci_sb"] for k in (low,high))
        assert abs(b/a*small/nominal-1)<.05,(a,b)
    print(json.dumps(dict(reference="lisainstrument",version=PIN,samples=SIZE,measurements=Y,
        cases=results,elapsed_s=time.perf_counter()-start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2,allow_nan=False))


if __name__=="__main__":
    main()
