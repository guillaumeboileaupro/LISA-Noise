# SPDX-License-Identifier: GPL-3.0-only
"""Inspect every sample of the pinned official TDI-2 data and estimate CSDs.

Archive identity and numerical integrity are separate from physical model
comparison, which uses scripts/noise_reference_model.py. Nothing is fitted.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from gw_core.reference_data import Artifact, verify

from noise_reference_model import VARIANTS, band_residuals

BAND_EDGES_HZ = (1e-4, 3e-4, 1e-3, 3e-3, 1e-2, .02, .04, .06, .08, .1, .15, .2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    manifest = Path(__file__).resolve().parents[1] / "data/noise-4a.json"
    specs = [Artifact(**item) for item in json.loads(manifest.read_text())]
    for spec in specs:
        print(json.dumps(verify(spec, args.directory/spec.filename)))
    # Source documentation is read, not used as executable code.
    print("Archive README:", (args.directory/"README.md").read_text())
    notebook = json.loads((args.directory/"noise-4.ipynb").read_text())
    for cell in notebook["cells"]:
        if cell.get("cell_type") != "code":
            continue
        lines = "".join(cell.get("source", [])).splitlines()
        for line in lines:
            if any(k in line.lower() for k in ("fractional", "frequency", "laser", "noise", "tdi", "hdf5", "h5py", "create_dataset", "export")):
                print("Generation code:", line[:250])
    with h5py.File(args.directory/"tdi.h5", "r") as file:
        labels = ("X2", "Y2", "Z2")
        channels = [file[k] for k in labels]
        t = file["t"]
        n = len(t)
        dt = float(file.attrs["dt"])
        t0 = float(file.attrs["t0"])
        if (dt != 2 or t0 != 0 or n != 15778801 or int(file.attrs["size"]) != n
                or any(d.shape != (n,) or d.dtype.kind != "f" for d in (t,*channels))):
            raise ValueError("unexpected noise-4a sample layout")
        segment = 2**17
        window = np.hanning(segment)
        norm = 2*dt/np.sum(window**2)
        covariance = np.zeros((segment//2+1, 3, 3), complex)
        count = 0
        for offset in range(0,n,segment):
            end = min(offset+segment,n)
            times = t[offset:end]
            block = np.column_stack([d[offset:end] for d in channels])
            if not np.array_equal(times,t0+dt*np.arange(offset,end)):
                raise ValueError(f"nonuniform time stamps in block {offset}")
            if not np.isfinite(block).all():
                raise ValueError(f"nonfinite TDI values in block {offset}")
            if end-offset != segment:
                continue
            z = np.fft.rfft((block - block.mean(axis=0))*window[:,None],axis=0)
            covariance += z[:,:,None]*z[:,None,:].conj()
            count += 1
        covariance *= norm/count
        covariance[[0,-1]] *= 0.5
        a = np.array([[-1/np.sqrt(2),0,1/np.sqrt(2)],
                      [1/np.sqrt(6),-2/np.sqrt(6),1/np.sqrt(6)],
                      [1/np.sqrt(3),1/np.sqrt(3),1/np.sqrt(3)]])
        aet = a @ covariance @ a.T
        f = np.fft.rfftfreq(segment,dt)
        auto = np.diagonal(aet,axis1=1,axis2=2).real
        if not np.isfinite(aet).all() or np.any(auto<0):
            raise ValueError("invalid estimated covariance")
        selected = []
        for freq in (1e-4,1e-3,3e-3,1e-2,3e-2):
            i = int(np.argmin(abs(f-freq)))
            MSC = abs(aet[i])**2 / (auto[i,:,None]*auto[i,None,:])
            selected.append({"frequency_hz":float(f[i]),"auto_psd":auto[i].tolist(),
                             "coherence_squared":MSC.tolist()})
        print(json.dumps({"reference":"doi:10.5281/zenodo.15698080",
                          "observable":"TDI-2 Michelson; see source calibration",
                          "spectral_units":"Hz^2/Hz, carrier beatnote frequency",
                          "sample_count":n,"dt_s":dt,"all_samples_finite":True,
                          "uniform_timestamps":True,"segment_samples":segment,
                          "segment_count":count,"tail_samples":n-count*segment,
                          "basis":"A=(Z-X)/sqrt(2), E=(X-2Y+Z)/sqrt(6), T=(X+Y+Z)/sqrt(3)",
                          "window":"Hann","one_sided":True,"frequency_resolution_hz":float(f[1]),
                          "summary":selected,
                          "band_residuals":{v:band_residuals(f,auto,count,BAND_EDGES_HZ,v)
                                            for v in VARIANTS},"physics_qualified":False},indent=2))


if __name__ == "__main__":
    main()
