# Validation

**Physical reference status:** historical correlated-link results are numerical fixtures. Pathfinder coherence and the external mission reference require separate [data qualification](DATA_QUALIFICATION.md).

`white_noise_samples` generates a deterministic synthetic Gaussian white-noise fixture, not a physical LISA noise model.

| Qualification | Evidence |
| --- | --- |
| Contract tests | Valid and invalid inputs, units, dimensions and schema compatibility. |
| Numerical checks | Explicit reference equations or calculations, independent fixtures and tolerances. |
| Integration | Versioned dependencies and reproducible end-to-end examples. |
| Performance | Input size, CPU/GPU model, wall time, peak memory, precision and scaling. |
| Release | Linux installation, artifact integrity and documented limitations. |

## Domain-specific checks

- LN-01: Define measurement labels, units, sampling axes, power spectral density conventions and parameter domains.
- LN-02: Implement documented reference expressions with explicit instrument configurations and physically admissible parameter ranges.
- LN-03: Specify cross-spectral matrices, Hermitian symmetry, positive semidefiniteness and correlation scenarios; validate numerical conditioning.
- LN-04: Establish seed-controlled time-series and frequency-domain generation with documented normalization and sampling.
- LN-05: Compare limiting behavior, units, spectral shape, ensemble statistics and covariance against identified scientific references.
- LN-06: Benchmark wall time, memory and numerical agreement on representative workloads; provide independent Python API, CLI and notebook examples.

Scientific results and performance targets are not established by documentation or contract tests alone.

## Analytic spectral reference

- LN-02.1 / LN-05.1: Eq. (38) of [Boileau et al. (2021), arXiv:2105.04283v2](https://arxiv.org/abs/2105.04283v2) is tested at four frequencies, against the low-frequency inverse-sixth-power limit, zero noise, linear power scaling and invalid frequencies. Relative agreement with the direct equation is within 1e-14.
- This is the simplified model in the cited study, not a current full mission noise budget. No modern high-frequency acceleration or optical roll-up, measured link correlations or calibrated noise realizations.

## Low-frequency precision (LN-05.1)

`tests/test_low_frequency.py` evaluates the equations at 50 digits (mpmath) and compares
the Python and Rust results at 61 frequencies from 10 nHz to 10 mHz, with unequal levels,
equal levels and test-mass noise only. No defect was found.

| Quantity | Largest error allowed |
|---|---|
| Test-mass and readout PSDs, auto spectra | 1.8e-15, relative |
| Real cross spectrum | 1.8e-15 of the shared test-mass power |
| Imaginary cross spectrum | 1.8e-15 of its two terms, which nearly cancel |
| Variance of the difference of two opposite links | 1.8e-15 times (1 + test-mass power / result) |

The last line is a limit of storing the CSD in double precision, not of a kernel.
Test-mass noise nearly cancels in that difference. With the default levels, its measured
relative error is 1e-14 at 0.1 mHz, 1e-10 at 1 microHz and 1e-6 at 10 nHz. With
test-mass noise alone it is 1e-7 at 1 microHz and 1e-3 at 10 nHz. Combinations that cancel
more strongly lose more digits: build them from the separate drivers, not from the CSD.

Frequencies down to 1e-79 Hz stay accurate; at 1e-95 Hz and below both backends refuse
the input. These are numerical checks. The noise model is not claimed to be
physical at such frequencies.

## Controlled link correlation and realization checks

- LN-03.1: independent optical and integrated acceleration link terms remain separately observable. With a shared mode the covariance is constructed as diagonal residual power plus a complex outer product; the auto PSDs are preserved. Tests compare signed delay phase, unequal link powers, positive semidefiniteness, rank-one and zero correlation limits, and coherence bounds. Relative tolerance for the direct phase and power comparison is 1e-14.
- The controlled drivers are synthetic, distinct from measured LISA Pathfinder inputs. No precursor data, extrapolation or physical measurement topology is assumed (LN-03.2 remains open).
- LN-04.1: 768 seeded independent draws on a 64-sample rFFT grid verify the ensemble complex CSD in an explicitly selected frequency band, with maximum error normalized by the geometric mean of the auto powers below 0.24. DC and Nyquist are zero outside the selected band. GW-Core tests separately cover real boundary coefficients, even/odd sample counts, Fourier normalization, reproducible spawned random streams and singular covariance.
- These tests qualify the specified stationary synthetic model, not actual mission noise or a calibrated instrument realization.

## LN-02.4 / LN-03.4 bounded native secondary covariance

The native implementation ports the existing Hartwig et al. reduced
secondary fractional-frequency model ([arXiv:2303.15929](https://arxiv.org/abs/2303.15929),
Eqs. 2.18-2.22). It uses the GW-Constants catalog revision
`9fe32be3d39e883388903c8738179a75d7972c1c`; the reference tests retain an
independent SI speed-of-light literal and the model-specific knee frequencies.

`tests/test_native_secondary.py` compares the Rust output to the NumPy
reference and a separately assembled 6x12 complex latent-driver matrix.
The scan covers 1 microHz to 100 mHz, independent and zero driver powers,
six unequal/nonreciprocal light times and exact modeled band edges. The
PSD relative agreement threshold is 2e-14 and the complex cross-power
threshold is 3e-14 times the corresponding local auto-power scale to avoid
division at a transfer zero. Check exact Hermitian symmetry and bitwise
equality across one/four native workers. These tolerances concern numerical
agreement, not uncertainty of the physical reference model.

Run the standalone Rust tests and extension-installed Python tests as
described in the README. CI also runs `scripts/benchmark_secondary.py` on
2,000 and 20,000 bins, in separate Linux processes for each backend and
worker count, to measure wall time and peak RSS including the Python
binding, dense output and spectral validation. The bounded native qualification checkpoint is recorded below. No simulator
or measured-instrument qualification, global moving-arm covariance,
HPC/GPU performance, or physical extrapolation beyond the tested band is
claimed.

### Linux evidence

[Repository checks 52478312982](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52478312982)
passed on PR head `d930fa03c01d1f574c8e249ae190f2fda4eaee34`; merged
as `99b5376fe53b657342caad0f7d3f0cd4cff3e9b2`. Two standalone Rust
tests and all 23 extension-installed Python/PyO3 tests passed, including
the independent factorization and bitwise 1/4-worker equality.

| Bins | Backend/workers | Wall time (s) | Peak RSS (KiB) |
| ---: | --- | ---: | ---: |
| 2,000 | Python / 1 | 0.009575 | 54,764 |
| 2,000 | Rust / 1 | 0.009091 | 55,992 |
| 2,000 | Rust / 4 | 0.009143 | 56,244 |
| 20,000 | Python / 1 | 0.061613 | 112,320 |
| 20,000 | Rust / 1 | 0.070318 | 113,728 |
| 20,000 | Rust / 4 | 0.070646 | 113,880 |

At 20,000 bins, the dense complex128 output alone is 11,520,000 bytes.
Trace sums agreed at the printed precision (2.1448922870795725e-27);
the scientific comparisons use per-bin, per-pair scales rather than
this aggregate. These are isolated single-run process measurements on
the GitHub Ubuntu runner, not statistically controlled kernel timing.
The native adapter is slightly slower and uses more process memory for
this workload; neither speedup nor scalable multithreading is established.
Profile the PyO3 transfer, reconstruction and GW-Core validation
separately before optimization or GPU claims. Full LN-02/LN-03/LN-06
and the native production gate remain open.


### Split carrier topology (LN-02.3; TDI-04.1f.2b prerequisite)

The native carrier graph uses DDPC receiver-first MOSA labels (ij: the
bench on spacecraft i aimed at spacecraft j). The existing reduced
directed link model is sender-first: its link ji arrives at MOSA ij.
The graph is derived from Bayle and Hartwig, *Unified model for the LISA
measurements and instrument simulations*, Phys. Rev. D 107, 083019 (2023),
[DOI](https://doi.org/10.1103/PhysRevD.107.083019), carrier fluctuation
equations (83), (85), (87), and the [LISA Instrument measurement convention
and on-board equations](https://lisa-simulation.pages.in2p3.fr/instrument/model/onboard-processing.html).
It uses the signed beatnote (other beam minus local beam) and a nominal
optical frequency explicitly supplied by the calibration layer.

For a reception MOSA ij, let k be the remaining spacecraft. With all
quantities expressed as fractional-frequency perturbations, the graph is

- SCI_ij = externally propagated p_ji - p_ij + OMS_SCI_ij - a_ij q_i.
- REF_ij = p_ik - p_ij + backlink_ij + OMS_REF_ij - b_ij q_i.
- TMI_ij = p_ik - p_ij + backlink_ij + OMS_TMI_ij - 2 r_ij v_ij/c - b'_ij q_i.

Here p is the laser frequency fluctuation divided by the nominal optical
frequency, r is the local mean optical-frequency ratio to that nominal
frequency (including the signed local offset), and v is the test-mass
velocity towards the local optical bench,
backlink and OMS are signed additive beatnote contributions, and q is
the local oscillator rate perturbation. The signed gains a, b and b'
are the appropriate carrier offset divided by the nominal optical frequency
and by (1 + the nominal local oscillator rate). REF and TMI usually share
the same beatnote offset; the interface takes explicit per-carrier gains.
The carrier output is the fluctuation only, not the large nominal offset.
The OMS groups combine optical/readout terms at the calibrated carrier
beatnote boundary; no assumed individual optical or electronics noise
decomposition is inserted. There is one effective backlink per receiver
MOSA, and a single common clock primitive per spacecraft. Correlations
between all 39 primitives may be specified in common factor columns.
No new physical constants or assumed calibration values are embedded.

A native sparse graph describes the 18 carriers in SCI, REF, TMI blocks.
The six distant laser terms have both a primitive identity and a receiver
MOSA identity. Geometry/TDI supplies the differentiated retarded input
(including the Doppler Jacobian) along the correct light path. The graph
does not invent a delay, apply a filter, lock lasers or align clocks.
The sample operator supports time-varying signed gains and local carrier ratios;
the complex factor
operator is explicitly fixed-calibration and returns the projected
factor, preserving common complex mode columns. Numeric allocations
are bounded; Python conversion uses explicit budgets and no fallback.

Independent tests form a named full linear measurement matrix for
time-variable calibration, compare all complex CSD entries, and verify
the reduced limit of xi = SCI - (TMI-REF)/2 - D(TMI_reverse-REF_reverse)/2
using the same externally supplied directed delays. In that limit, all
laser, local reference/test-mass OMS, backlink and clock terms are zero,
the local carrier ratios are set to one, and the existing OMS + TM + D TM_reverse model is recovered. This is not
a TDI eta computation; TDI owns the delay and laser-reduction combinations.

The separate `split-carrier-reference.yml` workflow installs pinned
LISA Instrument 2.3.0 and compares simulated TPS carrier fluctuations
with the native graph on a bounded static fixture, using the actual
simulated nominal frequency, locked laser and propagated distant streams,
signed adjacent-beam backlink, test-mass velocity, local carrier offsets
and OMS streams. The nominal-frequency-only TMI coefficient is retained
as a discriminating approximation control.
Reference comparison uses clock noise disabled and no onboard filtering
or moving-arm geometry. The full split-model qualification remains open:
sideband modulation and clock/ranging measurements, angular/longitudinal
bench dynamics, locking and clock synchronization, actual calibration
data, and TDI composition and all mission-length resource gates are not
covered by this carrier checkpoint.


#### Recorded split-carrier qualification

[PR #10](https://github.com/guillaumeboileaupro/LISA-Noise/pull/10),
[ordinary/native CI 52755493985](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52755493985)
and [LISA Instrument CI 52755493919](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52755493919)
passed: 4 Rust and 26 integration tests. See [measurements](results/split-carrier-instrument.json).

| Independent numerical fixture | Result |
|---|---:|
| Time-variable calibration sample scaled error | 1.262e-15 |
| Full complex carrier CSD scaled error | 4.141e-16 |
| Reduced xi limit | 0 |
| Explicit graph | 18 carriers, 39 primitives, 90 terms |

The pinned LISA Instrument 2.3.0 oracle compares 512 samples each in
laser-only and combined TM/backlink/OMS cases on the static constellation
with disabled clock noises and filtering.

| TPS carrier comparison (maximum across both fixtures) | Scaled error |
|---|---:|
| SCI | 1.818e-16 |
| REF | 9.090e-17 |
| TMI | 1.364e-16 |
| Control: replace calibrated local carrier ratio with one | 5.225e-9 |
| Control: reverse TM sign | 0.3618 |

Optical frequency ratios span 0.9999999936079546..1.0000000308948864.
Measured complete independent simulator fixture elapsed time 0.865 s,
peak RSS 300,520 KiB including package, HDF5 and Python reference work;
not an isolated Rust resource or mission-duration benchmark. Constant
debug streams are exported as scalar datasets and expanded without
interpolation. The nominal-frequency-only control exposed the need for
the local mean optical-frequency ratio in the two-way test-mass
conversion. Preserving it reduces the previous TMI discrepancy to
floating-point precision. Signed clock gains are only algorithmically
checked against the independent matrix fixture, not against enabled
simulated clock noise. Full split/sideband and ranging topology,
clock synchronization and moving TDI/production scaling remain open.


#### SCI and REF clock sidebands

`sideband.rs` extends the unchanged carrier graph to 30 measurements and 57
primitives. A sideband beam is its carrier plus m (q + M), with m the
modulation over nominal optical frequency, q the emitting spacecraft's clock
rate noise and M the emitting MOSA's modulation noise. Hence

- SCI_SB_ij = D [p_ji + m_ji (q_j + M_ji)] - p_ij - m_ij (q_i + M_ij) + OMS_SCI_SB_ij - a_sb q_i
- REF_SB_ij = p_ik + m_ik (q_i + M_ik) - p_ij - m_ij (q_i + M_ij) + backlink_ij + OMS_REF_SB_ij - b_sb q_i

The gains a_sb and b_sb use the full sideband beatnote, including the
modulation frequency difference. Terms carrying a reception index belong to
the distant beam; LISA-TDI applies the delay and owns the clock correction.

`scripts/qualify_split_sidebands.py` compares 512 samples per case with LISA
Instrument 2.3.0 on static arms, now with clock noise enabled. Emitted beams
and received beatnotes are checked separately.

| Scaled error | Emission | SCI_SB | REF_SB |
|---|---:|---:|---:|
| Clock only, ASD 6.32e-18 | 1.31e-16 | 9.29e-15 | 1.42e-16 |
| Modulation only | 1.27e-16 | 2.50e-16 | 1.25e-16 |
| All noises, clock ASD 6.32e-18 | 2.22e-16 | 2.11e-14 | 1.75e-16 |
| Clock only, nominal ASD 6.32e-14 | 2.14e-16 | 9.29e-11 | 1.01e-16 |
| All noises, nominal clock ASD | 2.22e-16 | 2.11e-10 | 3.46e-15 |

At the nominal amplitude the simulator resamples data at noisy clock times.
That second-order product is outside this linear model: the relative error
scales exactly with clock amplitude, which the script asserts. Reversing the
clock readout sign gives an error of 1.25. [Results](results/split-sideband-instrument.json).
CI runs [52773804892](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52773804892) and
[52773804865](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52773804865)
passed. Nominal clock frequency offsets,
moving arms, TMI sidebands, ranging, locking and filtering are not covered by
this comparison.

## Deterministic glitches (LN-02.3c)

`lisa_noise.glitches` gives functions of time for one primitive of the split
graph, with the units and sign of its noise. All use one unit-area pulse,
`(exp(-t/a)-exp(-t/b))/(a-b)`, or its integral, a smooth step.

| Glitch | Primitive | Fractional frequency |
|---|---|---|
| Test-mass velocity change `dv` | `tm_ij` | `dv/c` times the step |
| Readout phase jump `dx`, as a displacement | `oms_sci`, `oms_ref`, `oms_tmi`, `oms_sci_sb`, `oms_ref_sb` | `dx/c` times the pulse |
| Laser frequency step `dnu` | `laser_ij` | `dnu/nu` times the step |

Tests check the step against the numerical integral of the pulse, equal time
constants, zero before the onset, final values in physical units, and that every
label exists in the graph. Amplitudes, durations and shapes are caller inputs.
No measured catalogue or rate is included, and no comparison with LISA
Instrument glitch files has been made.

## Correlated primitives in Rust (LN-03.5, LN-06.1, LN-06.2)

`lisa_noise.correlated` gives the static complex CSD of a sparse measurement graph whose
primitive noises share common modes, with real weights and delays. Auto PSDs do not
depend on the correlations, and the CSD is positive semidefinite by construction. Three
graphs are provided: the six reduced links, the 18 split carriers, and the 30 carriers
and sidebands. Weights and delays are assumptions of the caller, not measured values.

`tests/test_correlated.py` checks, for Python and Rust:

| Check | Limit, relative to the auto spectra |
|---|---:|
| Link CSD against the equations expanded pair by pair, three modes | 2e-14 |
| No correlation, against the existing link model | 3e-15 |
| `link_covariance` shared-driver scenario | 1e-14 |
| Split carriers (39 primitives) and sidebands (57), Rust against NumPy | 2e-14 |
| Split carriers against `project_carrier_factors` | 2e-14 |
| Fully shared noise has rank one | 2e-15 |
| Rust, any block size or worker count | same bits |

The result comes in blocks below a stated budget, so a long grid never has to be held in
memory. Single local runs of `scripts/benchmark_correlated.py`, 16 MiB blocks, NumPy on
one thread. The time includes the PSDs, computed in NumPy:

| Case | NumPy | Rust, 1 worker | Rust, 4 workers | Memory added by Rust | Whole CSD |
|---|---:|---:|---:|---:|---:|
| 6 links, 200,000 bins | 1.25 s | 0.31 s | 0.23 s | 22 MiB | 109 MiB |
| 6 links, 2,000,000 bins | 9.7 s | 3.0 s | 2.1 s | 23 MiB | 1.1 GiB |
| 30 split measurements, 20,000 bins | 1.6 s | 0.30 s | 0.20 s | 23 MiB | 274 MiB |

Four years of data at full resolution up to 0.1 Hz, 12,600,000 bins, take 14 s with four
workers and add 23 MiB; the whole CSD would need 6.8 GiB.

Profile for 6 links, 200,000 bins, one worker: PSDs in NumPy 0.13 s, packing 0.002 s,
native call 0.17 s, reading the result without a copy. With four workers the native call
takes 0.11 s: copying the result is serial. `correlated_spectrum` also runs the GW-Core
matrix checks on the whole grid and takes 2.3 s; use the blocks on long grids.

Limits: static arms, real constant weights and delays, Gaussian second-order statistics
only. Random draws are tested separately in GW-Core. The older `static_link_spectrum`
call keeps its Python lists and is still no faster than NumPy.

## Distributed CSD

`examples/distributed/correlated_csd.py` splits the frequency grid between independent batch
tasks. Parts are written atomically with a checksum, so a killed or damaged part is
submitted again, and the merge refuses missing parts. `slurm.sh` submits the tasks and merge.

`scripts/check_slurm.sh` runs it with Slurm 23.11.4: one controller and two compute nodes,
each in its own container, sharing a volume. 400,003 frequencies in six tasks, three on
each node, give the same bytes as a single task.

Workload: four years of data are 12.6 million frequencies up to 0.1 Hz. One machine computes
them in 14 s with four workers, so neither a cluster nor a GPU is required. As one of eight tasks,
1.6 million frequencies take 5.0 s with four workers, including Python and writing 865 MiB, with a peak
of 71 MiB (single local run).

Limit: all containers ran on one computer. A cluster with separate machines, a network
file system or different processor types has not been tested.
