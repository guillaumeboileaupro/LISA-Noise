# SPDX-License-Identifier: GPL-3.0-only
"""Expected TDI-2 A/E/T spectra of the published noise-4a archive.

    python scripts/noise_reference_model.py

compares them with the values committed in docs/results/noise-4a_reference.json.
The configuration is read from the published generation notebook
(doi:10.5281/zenodo.15698080): equal constant light times, test-mass noise, and
readout noise in the inter-spacecraft interferometers only. Nothing is fitted.
"""
import json
from pathlib import Path

import numpy as np

from gw_constants import C_M_S
from gw_core.contracts import FrequencyAxis
from lisa_noise.fractional_frequency import FractionalFrequencyNoise
from lisa_noise.link_covariance import LINKS

ACCELERATION_ASD = 2.4e-15  # m/s^2/sqrt(Hz), notebook
DISPLACEMENT_ASD = 7.9e-12  # m/sqrt(Hz), notebook
LIGHT_TIME_S = 8.3  # notebook
CARRIER_HZ = 2.816e14  # LISA Instrument default central frequency
SAMPLE_RATE_HZ = .5
DURATION_S = 31557602.
AET = np.array([[-1, 0, 1], [1, -2, 1], [1, 1, 1]])/np.sqrt([[2], [6], [3]])
VARIANTS = ("package", "archive", "archive-discrete")
REFERENCE = Path(__file__).resolve().parents[1]/"docs/results/noise-4a_reference.json"


def michelson_transfer(f):
    """Second-generation X, Y, Z of six links, equal static arms."""
    d = np.exp(-2j*np.pi*np.asarray(f)*LIGHT_TIME_S)
    common = (1-d**2)*(1-d**4)
    out = np.zeros((len(d), 3, 6), complex)
    for row, (a, b, c) in enumerate(("123", "231", "312")):
        for other, sign in ((c, 1), (b, -1)):
            out[:, row, LINKS.index(other+a)] = sign*common
            out[:, row, LINKS.index(a+other)] = sign*common*d
    return out


def _discrete_over_continuous(f):
    """Notebook ratios of the simulator's digital filters to the analog curves."""
    w = 2*np.pi*f
    x = w/SAMPLE_RATE_HZ
    pole = np.exp(-2*np.pi/DURATION_S/SAMPLE_RATE_HZ)
    integral = (w/SAMPLE_RATE_HZ)**2/abs(1-pole*np.exp(-1j*x))**2
    double = integral*(w/SAMPLE_RATE_HZ)**2/abs(1-np.exp(-1j*x))**2
    oms_red, tm_red = (2e-3/f)**4, (4e-4/f)**2
    oms = ((np.sin(x)/x)**2+oms_red*integral)/(1+oms_red)
    tm = (integral+tm_red*double)/(1+tm_red)
    return tm, oms


def expected_csd(f, variant="archive", *, backend="python"):
    """Complex A/E/T CSD in Hz^2/Hz, shape (frequency, 3, 3).

    "package" is the LISA-Noise model with the archive levels. "archive" removes
    its (f/8 mHz)^4 test-mass term, which the archive does not have.
    "archive-discrete" also applies the simulator's digital filters.
    """
    if variant not in VARIANTS:
        raise ValueError("unknown model variant")
    f = np.asarray(f, dtype=float)
    axis = FrequencyAxis(tuple(f))

    def links(acceleration, displacement):
        return FractionalFrequencyNoise(acceleration, displacement).link_spectrum(
            axis, LIGHT_TIME_S, low_cut_hz=f[0], high_cut_hz=f[-1], backend=backend).values
    tm, oms = links(ACCELERATION_ASD, 0.), links(0., DISPLACEMENT_ASD)
    if variant != "package":
        tm = tm/(1+(f/8e-3)**4)[:, None, None]
    if variant == "archive-discrete":
        tm_ratio, oms_ratio = _discrete_over_continuous(f)
        tm, oms = tm*tm_ratio[:, None, None], oms*oms_ratio[:, None, None]
    transfer = AET@michelson_transfer(f)
    return CARRIER_HZ**2*(transfer@(tm+oms)@transfer.conj().swapaxes(1, 2))


def band_residuals(f, auto, segments, edges, variant, *, null_margin_hz=5e-4):
    """Mean measured/expected power per band and channel, with standard errors.

    auto holds Hann periodograms averaged over independent segments. Adjacent
    Hann bins are correlated: powers by 4/9 at one bin and 1/36 at two. Bins
    near the TDI-2 zeros, at multiples of 1/(4 L), are left out.
    """
    f = np.asarray(f, dtype=float)
    zero = 1/(4*LIGHT_TIME_S)
    nearest = np.round(f/zero)
    clear = (nearest == 0) | (abs(f-nearest*zero) > null_margin_hz)
    out = []
    for low, high in zip(edges[:-1], edges[1:]):
        keep = (f >= low) & (f < high) & clear
        n = int(keep.sum())
        if n < 3:
            raise ValueError("too few bins in a comparison band")
        expected = np.diagonal(expected_csd(f[keep], variant), axis1=1, axis2=2).real
        ratio = (np.asarray(auto)[keep]/expected).mean(axis=0)
        error = np.sqrt((1+2*(1-1/n)*4/9+2*(1-2/n)/36)/(n*segments))
        out.append({"band_hz": [float(low), float(high)], "bins": n,
                    "ratio": ratio.tolist(), "standard_error": float(error)})
    return out


def committed_comparison(variant):
    """Residuals of the 15 committed values, in their sampling errors."""
    reference = json.loads(REFERENCE.read_text())
    f = np.array([x["frequency_hz"] for x in reference["summary"]])
    measured = np.array([x["auto_psd"] for x in reference["summary"]])
    expected = np.diagonal(expected_csd(f, variant), axis1=1, axis2=2).real
    ratio = measured/expected
    return f, ratio, (ratio-1)*np.sqrt(reference["segment_count"])


def main():
    out = {}
    for variant in VARIANTS:
        f, ratio, score = committed_comparison(variant)
        out[variant] = {"frequency_hz": f.tolist(), "measured_over_expected": ratio.round(3).tolist(),
                        "chi2": round(float((score**2).sum()), 1), "values": score.size,
                        "largest_standard_errors": round(float(abs(score).max()), 2)}
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
