# SPDX-License-Identifier: GPL-3.0-only
"""Unaveraged, native-grid periodograms of the complete noise-4a realization."""
import argparse
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import periodogram


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.archive / "tdi.h5", "r") as source:
        dt = float(source.attrs["dt"])
        n = len(source["t"])
        if dt != 2 or n != 15778801:
            raise ValueError("unexpected noise-4a grid")
        x, y, z = (source[key][:] for key in ("X2", "Y2", "Z2"))
    if not all(a.shape == (n,) and np.isfinite(a).all() for a in (x, y, z)):
        raise ValueError("invalid input channels")
    channels = (
        ("A", lambda: (z-x)/np.sqrt(2)),
        ("E", lambda: (x-2*y+z)/np.sqrt(6)),
        ("T", lambda: (x+y+z)/np.sqrt(3)),
    )
    fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True, constrained_layout=True)
    checks = {}
    for ax, (label, transform), color in zip(axes, channels, ("#1664a8", "#db761a", "#188464")):
        values = transform()
        f, power = periodogram(values, fs=1/dt, window="boxcar", detrend="constant",
                               return_onesided=True, scaling="density", nfft=n)
        df = 1/(n*dt)
        variance = float(np.var(values))
        integrated = float(np.sum(power)*df)
        if not np.isclose(variance, integrated, rtol=2e-10, atol=0):
            raise ValueError(f"{label}: Parseval failed")
        if f.size != n//2 + 1 or not np.isfinite(power).all() or np.any(power < 0):
            raise ValueError(f"{label}: invalid periodogram")
        checks[label] = {"variance": variance, "integral": integrated}
        if label == "A":
            np.save(args.output/"frequency_hz.npy", f)
        np.save(args.output/f"periodogram_{label}.npy", power)
        # Render the actual native bins in the LISA band, with no arithmetic
        # or geometric averaging. The complete grid, including DC, is saved.
        mask = (f >= 1e-5) & (f <= 0.1) & (power > 0)
        ax.plot(f[mask], power[mask], linestyle="None", marker=",", color=color, alpha=0.28)
        ax.set(xscale="log", yscale="log", ylabel=f"$I_{label}$ [Hz²/Hz]")
        ax.grid(True, which="major", alpha=0.22)
        ax.text(0.01, 0.97, label, transform=ax.transAxes, ha="left", va="top",
                fontweight="bold")
        del values, f, power, mask

    axes[-1].set(xlabel="Frequency [Hz]", xlim=(1e-5,0.1))
    fig.suptitle("LISA noise-4a | native-grid, unaveraged periodograms\n"
                 f"N = {n:,} per channel, dt = {dt:g} s | rectangular window, mean removed")
    fig.savefig(args.output/"lisa_periodograms.png", dpi=150)
    plt.close(fig)
    (args.output/"metadata.json").write_text(json.dumps({
        "doi": "10.5281/zenodo.15698080", "sample_count": n, "dt_s": dt,
        "frequency_bins": n//2+1, "df_hz": df, "units": "Hz^2/Hz",
        "basis": ["(Z-X)/sqrt(2)", "(X-2Y+Z)/sqrt(6)", "(X+Y+Z)/sqrt(3)"],
        "estimator": "one-sided full-record rectangular periodogram; mean removed; no averaging or zero padding",
        "plot_band_hz": [1e-5,0.1], "parseval": checks,
        "physics_qualified": False
    }, indent=2)+"\n")
    print(json.dumps(checks))


if __name__ == "__main__":
    main()
