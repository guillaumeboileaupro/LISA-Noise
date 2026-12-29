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
binding, dense output and spectral validation. The native qualification
checkpoint remains open until the CI results are recorded. No simulator
or measured-instrument qualification, global moving-arm covariance,
HPC/GPU performance, or physical extrapolation beyond the tested band is
claimed.
