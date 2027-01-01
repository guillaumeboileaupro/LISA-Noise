# Notebook interface

This page lists the LISA-Noise interfaces that scientific notebooks can use, the evidence available for them and what remains unqualified. Notebooks call these functions; they do not reimplement them.

## Installation

LISA-Noise has no published release. Pin a full commit SHA and record it with the notebook output:

```bash
git clone https://github.com/guillaumeboileaupro/LISA-Noise.git && cd LISA-Noise
git checkout <commit>
python -m pip install -r requirements-test.txt ".[spectral]" ./native/python
```

`requirements-test.txt` pins the compatible GW-Core commit. `./native/python` builds the Rust backend and needs a Rust toolchain. Rust is the default backend; `backend="python"` selects the reference explicitly. There is no silent fallback.

To install without a Rust toolchain on the target machine, build the Linux x86_64 wheels once (glibc 2.28 or later, Python 3.10 to 3.13):

```bash
python -m pip install maturin==1.8.7 ziglang==0.13.0
bash scripts/build_packages.sh dist-linux python3.12
python3.12 -m venv env
env/bin/pip install --no-deps dist-linux/gw_*.whl dist-linux/lisa_noise-*.whl dist-linux/lisa_noise_native-*-cp312-*.whl
env/bin/pip install "numpy>=1.26,<3"
env/bin/python -I scripts/check_installation.py
```

`--no-deps` is needed because the GW packages are pinned to git revisions: without it, pip would fetch them again. The output directory includes them, with SHA-256 sums.

[examples/correlated_links.ipynb](../examples/correlated_links.ipynb) is a short example; CI runs its code.

## Reproducible evidence

```bash
python -m lisa_noise.noise_evidence results/lisa-noise --seed 20270101
```

The command creates a new directory, prints the evidence and exits with status 1 if a check fails. It needs no network, about one second and 100 MB of memory. Without the native extension, add `--backend python`; the native comparison is then absent from the evidence.

| File | Content |
| --- | --- |
| `evidence.json` | Configuration, seed, software versions, check values with limits, file digests; schema `lisa-noise/noise-evidence/1` |
| `spectra.npz` | `frequency_hz`; `tm_psd`, `oms_psd` (frequency, link); `link_csd` (frequency, link, link); `correlated_optical_csd`, `correlated_acceleration_csd` |
| `samples.npz` | First realization (sample, link): `link_samples`, `tm_samples`, `oms_samples`, `retarded_reverse_tm_samples` |

Spectra without the `correlated_` prefix are fractional-frequency densities in Hz^-1. The `correlated_` spectra are normalized path-length densities in Hz^-1. They are different observables and must not be added. The two correlated components are independent, so their sum is the total.

| Check | Limit | Meaning |
| --- | --- | --- |
| Twelve-driver oracle | 3e-14 | Link CSD equals a separate SI factorization with six TM and six OMS drivers, including unequal light times |
| Correlated scenario oracle | 3e-14 | Optical cross spectra and phases match their elementwise expression |
| Native reference | 3e-14 | Rust and Python link CSDs agree |
| Out-of-band model power | 0 | Both models are exactly zero outside 1 mHz to 0.1 Hz |
| Out-of-band measured power | 1e-20 relative | The same cutoffs hold in every measured link realization |
| Measured links | 5 standard errors | Drivers delayed and composed in the time domain reproduce the complex link CSD; 64 realizations |
| Measured delays | 5 standard errors | The Gaussian score of each light time is zero; this detects a wrong propagation phase or sign that a frequency average can hide |
| Correlated links | 5 standard errors | Realizations of the correlated scenario reproduce its complex CSD; 64 realizations |

Spectral errors are relative to the auto spectra of the two channels. Repeated runs in the same environment give identical files. Other NumPy, CPU or FFT versions can change the last digits, so compare values with tolerances and digests only within one environment.

## Supported interfaces

| Interface | Input | Output |
| --- | --- | --- |
| `fractional_frequency.FractionalFrequencyNoise` | TM acceleration ASD in m s^-2 Hz^-1/2, OMS displacement ASD in m Hz^-1/2 | TM and OMS PSDs; equal-arm link CSD |
| `directed_secondary.DirectedSecondaryNoise` | Six level pairs, six directed light times in s, explicit band in Hz | Driver PSDs (frequency, 6); static link `SpectralMatrix` |
| `directed_secondary.combine_secondary_measurements` | OMS, TM and already retarded reverse TM samples (sample, 6) | Link samples |
| `correlated.covariance_blocks`, `correlated.correlated_spectrum` | Measurement graph, function giving the primitive PSDs, six light times in s, shared-mode weights and delays in s | Blocks of the complex CSD, or the whole `SpectralMatrix` |
| `link_covariance.link_noise_covariances` | Six normalized levels; optional shared power fractions and delays | Separate optical and acceleration CSDs, total and band mask |

Conventions: links are in sender-receiver order `12, 21, 13, 31, 23, 32`. The link measurement is eta_i = OMS_i + TM_i + D_i TM_reverse(i), with D_i = exp(-2 pi i f tau_i). Spectra are one-sided per Hz with S_ij = E[X_i X_j*] and X_k = sum x_n exp(-2 pi i k n / N). The band is always explicit; values outside it are zero, not extrapolated. Invalid input raises `ValueError`; a missing native extension raises `ImportError`.

## Qualification status and blockers

The evidence level is **numerical fixture**. Arms are static, delays are periodic over the record, and noise levels and correlations are assumed values. The fixture uses optical noise ten times below the 15 pm/sqrt(Hz) reference level, because at that level these short records cannot reveal a wrong light time. Nothing here is a mission noise budget, a measured precursor correlation or physically qualified noise. All content is generated under GPL-3.0-only; no external data are used. See [data qualification](DATA_QUALIFICATION.md) for the separate external references and their terms.

| Open item | Consequence for notebooks |
| --- | --- |
| Scope of this fixture (the split contract, LN-02.3, is separate) | Laser, clock, ranging and optical-bench noise are not in the link spectra |
| LN-03.2, Pathfinder inputs | Shared fractions and delays are synthetic; do not present them as Pathfinder results |
| LN-05, reference qualification | Comparison with the published noise-only archive is incomplete |
| No published release | Pin commits, or build the wheels above |

Moving arms and time-delay interferometry belong to LISA-TDI.
