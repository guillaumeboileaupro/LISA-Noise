# Acceptance review of LN-01 to LN-06 (2027-01-01)

Each requirement of [SPECIFICATIONS.md](../SPECIFICATIONS.md) against tests and CI.
"Done" means the evidence exists and its CI passed. It is not a mission-level
qualification: noise levels are nominal or illustrative. Evidence from LISA-TDI is
named as such; the pull requests and CI runs are in [TODO.md](../TODO.md).

| Task | Status | What is missing |
|---|---|---|
| LN-01 Contracts | Done | - |
| LN-02 Acceleration and optical metrology noise | Done | - |
| LN-03 Correlated noise | Done | - |
| LN-04 Reproducible realizations | Done | - |
| LN-05 Reference spectra and ensembles | Done | - |
| LN-06 Performance and packaging | Done | - |

## LN-01

| Requirement | Evidence |
|---|---|
| Measurement labels | Six directed links; 18 carrier and 30 carrier-plus-sideband measurements with named primitives; other orders are refused (`test_carrier_topology`, `test_sideband_topology`) |
| Units and PSD convention | One-sided, per Hz, explicit amplitude unit in every `SpectralMatrix` ([conventions](NOTEBOOK_INTERFACE.md#supported-interfaces)) |
| Sampling axes | GW-Core `SampleAxis` and `FrequencyAxis` |
| Parameter domains | Explicit positive band; negative, nonfinite and out-of-range inputs are refused, in Python and Rust |

## LN-02

| Requirement | Evidence |
|---|---|
| Reference expressions | arXiv:2105.04283, Eq. 38 (`test_spectral`); arXiv:2303.15929, Eqs. 2.18-2.22 (`test_fractional_frequency`, `test_directed_secondary`, `test_native_secondary`) |
| Instrument configuration | Separate acceleration and displacement levels for each link, six unequal light times |
| Split interferometry | Carriers and SCI/REF sidebands against LISA Instrument 2.3.0 ([results](VALIDATION.md#recorded-split-carrier-qualification)) |

Limits kept: TMI sidebands are not modelled; glitches have no measured catalogue and were
not compared with LISA Instrument glitch files.

## LN-03

| Requirement | Evidence |
|---|---|
| Hermitian symmetry, positive semidefiniteness, coherence bounds | `test_link_covariance`, including the rank-one limit |
| Correlation scenarios | Shared drivers on links and on the split graphs, in Rust (`test_correlated`); correlated factors through the split equations; 57 correlated primitives through TDI (LISA-TDI) |
| Clocks and ranging | LISA-TDI, against nested equations |
| Pathfinder inputs | Coherence with sampling errors and Eq. 8 of arXiv:2204.03867, on synthetic data; assumptions listed in the output (`test_pathfinder`). No measured data here |

## LN-04

| Requirement | Evidence |
|---|---|
| Normalization | 768 draws against the complex CSD (`test_bandlimited_seeded_noise_ensemble`) |
| Time and frequency domains, seeds | `python -m lisa_noise.noise_evidence`, run in CI; repeated runs give identical files |
| Metadata and disjoint realizations | `lisa_tdi.mixture` in LISA-TDI, for the reduced TM/OMS model only |

## LN-05

| Requirement | Evidence |
|---|---|
| Units, spectral shape, limits | `test_fractional_frequency`, `test_spectral` |
| Ensemble statistics and covariance | `noise_evidence`; static arms and orbital segments in LISA-TDI |
| Independent simulator | LISA Instrument carriers and sidebands through TDI, with locked lasers, three clocks and measured ranges (LISA-TDI, `scripts/simulated_clock_pilot.py`): the A/E/T CSD agrees with the sideband model within 2.2 standard errors. Angular jitter and tilt-to-length coupling are not modelled |
| Low-frequency precision | 50-digit references from 10 nHz to 10 mHz ([limits](VALIDATION.md#low-frequency-precision-ln-051)) |
| Published archive | All samples of noise-4a, 0.1 to 150 mHz, agree with the model and the simulator's digital filters within 0.1 to 2 % sampling errors ([comparison](DATA_QUALIFICATION.md#comparison-with-the-noise-model)) |

## LN-06

| Requirement | Evidence |
|---|---|
| Time, memory and agreement | `scripts/benchmark_secondary.py` and `scripts/benchmark_correlated.py`, run in CI on small grids; long grids measured locally ([results](VALIDATION.md#correlated-primitives-in-rust-ln-035-ln-061-ln-062)) |
| Python API, CLI, notebook example | [Notebook interface](NOTEBOOK_INTERFACE.md) and its command; `examples/correlated_links.ipynb`; both run in CI |
| Installation | Linux wheels for Python 3.10 to 3.13, installed and checked in clean environments and on glibc 2.28 in CI. Not published; the conda recipe is not tested |

Local run, 200,000 bins, one worker: NumPy 2.1 s, Rust 2.7 s, about 700 MiB each.
Most of the time is spent in the GW-Core matrix checks, not in either kernel.
**The Rust kernel gives no speedup in this call.** The block interface of
`lisa_noise.correlated` is 3 to 5 times faster than NumPy on one worker.

## Native production gate

Done on Linux CPU. TM/OMS spectra, link covariance, split carriers and sidebands are in Rust, with
mandatory native tests in CI.

- Correlated noise in Rust: links, split carriers and sidebands, in bounded blocks.
- Python only: `glitches.py` and `pathfinder.py`, which are not part of the covariance computation. `link_covariance.py` remains as a reference.
- Distributed: identical results on two Slurm nodes in containers of one computer, in CI
  ([results](VALIDATION.md#distributed-csd)). Not tested on a real cluster.
- GPU: not required by the workload, 14 s on four CPU workers for four years of data.

## Constants gate

Done. `test_constants` finds no copied catalog value in the production code, except the
independent speed of light of `noise_evidence.py`, and checks the native kernel.

GW-Core is pinned to `d489b04`, the revision used by LISA-TDI.
