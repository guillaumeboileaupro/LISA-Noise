# SPDX-License-Identifier: GPL-3.0-only
"""Independent pinned LISA Instrument carrier-chain comparison.

Use simulator TPS debug streams before clock resampling/filtering. Compare
the Rust local graph on exactly the simulated (possibly locked) laser
fluctuations, propagated distant lasers, physical test-mass velocities and
signed effective backlink/OMS inputs. This is a carrier fixture, not a
full telemetry, clock correction, sideband, ranging or mission validation.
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

from lisa_noise.carrier_topology import (MOSAS,CARRIER_LABELS,CARRIER_PRIMITIVES,compose_carriers)

PIN="2.3.0"
SIZE=512
OPTIONS=dict(primitive_labels=CARRIER_PRIMITIVES,incoming_mosas=MOSAS,max_working_bytes=8_000_000)


def columns(h5,name):
    arrays=[]
    for m in MOSAS:
        ds=h5[f"debug/{name}/{m}"]
        # The pinned simulator stores constant streams as scalar HDF5
        # datasets (including disabled noises); expand the exact constant.
        if ds.ndim==0:
            arrays.append(np.full(SIZE,float(ds[()])))
        else:
            assert ds.ndim==1 and ds.shape==(SIZE,), (name,m,ds.shape)
            arrays.append(np.asarray(ds,dtype=np.float64))
    return np.column_stack(arrays)


def compare(case, enabled):
    # No clock distortion, moving geometry or filters in this bounded comparison.
    # Do not constrain the laser locking; read the actual locked laser streams.
    sim=Instrument(size=SIZE,dt=.25,t0=0.,seed=842,physics_upsampling=1,aafilter=None,
        telemetry_downsampling=SIZE,orbits="static")
    sim.disable_all_noises(excluding=enabled)
    sim.disable_dopplers()
    nu=float(sim.central_freq)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"carrier-reference.h5"
        sim.export_hdf5(path,keep_all=True)
        with h5py.File(path,"r") as h5:
            local_hz=columns(h5,"local_carrier_fluctuations")
            distant=columns(h5,"distant_carrier_fluctuations")/nu
            adjacent_hz=columns(h5,"adjacent_carrier_fluctuations")
            # The effective signed backlink is measured at the adjacent
            # beam stage, not inferred from the final carrier measurements.
            adjacent_indices=[MOSAS.index(m[0]+next(sc for sc in "123" if sc not in m)) for m in MOSAS]
            backlink=(adjacent_hz-local_hz[:,adjacent_indices])/nu
            tm=columns(h5,"testmass_noises")/C_M_S
            oms=[columns(h5,f"oms_{family}_carrier_noises") for family in ("sci","ref","tmi")]
            reference=np.column_stack([columns(h5,f"tps_{family}_carrier_fluctuations")
                                       for family in ("sci","ref","tmi")])/nu
            x=np.column_stack([local_hz/nu,tm,backlink,*oms,np.zeros((SIZE,3))])
            optical=1.+columns(h5,"local_carrier_offsets")/nu
            got=compose_carriers(x,distant,np.zeros((SIZE,18)),optical,**OPTIONS)
            nominal_only=compose_carriers(x,distant,np.zeros((SIZE,18)),np.ones_like(optical),**OPTIONS)
            scale=max(np.max(abs(reference)),np.max(abs(x)),np.max(abs(distant)))
            errors={family:float(np.max(abs(got[:,6*k:6*k+6]-reference[:,6*k:6*k+6]))/scale)
                    for k,family in enumerate(("sci","ref","tmi"))}
            # Raw carrier cancellation can make an individual channel
            # exactly zero. Use the maximum input/output magnitude, not
            # division by the zero carrier or by MHz nominal offsets.
            assert scale>0.
            nominal_control=float(np.max(abs(nominal_only-reference))/scale)
            # Check the optical-offset coefficient, not just the nominal
            # carrier approximation. Retain the previous approximation as
            # a discriminating control on the test-mass fixture.
            print(f"{case}: calibrated errors={errors}, nominal-only={nominal_control:.3e}")
            assert max(errors.values())<2e-12, (case,errors,scale,nominal_control)
            if "test-mass" in enabled:
                assert nominal_control>1e-10, (case,nominal_control)
            wrong=x.copy();wrong[:,6:12]*=-1.
            wrong_prediction=compose_carriers(wrong,distant,np.zeros((SIZE,18)),optical,**OPTIONS)
            tm_sign_control=float(np.max(abs(wrong_prediction-got))/scale)
            if "test-mass" in enabled:
                assert tm_sign_control>1e-5, (case,tm_sign_control)
            return dict(case=case,enabled=enabled,scale_fractional_frequency=float(scale),
                max_scaled_error=errors,testmass_sign_control=tm_sign_control,
                nominal_only_control_error=nominal_control,
                optical_ratio_range=[float(np.min(optical)),float(np.max(optical))],
                input_backlink_peak=float(np.max(abs(backlink))),
                input_testmass_peak=float(np.max(abs(tm))),
                input_oms_peak_by_family=[float(np.max(abs(o))) for o in oms],nominal_hz=nu)


def main():
    assert version("lisainstrument")==PIN
    start=time.perf_counter()
    results=[compare("laser-only",["laser"]),compare("secondary",["test-mass","backlink","oms"])]
    print(json.dumps(dict(reference="lisainstrument",version=PIN,samples=SIZE,mosa_order=MOSAS,
        carrier_order=CARRIER_LABELS,cases=results,elapsed_s=time.perf_counter()-start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2,allow_nan=False))


if __name__=="__main__":
    main()
