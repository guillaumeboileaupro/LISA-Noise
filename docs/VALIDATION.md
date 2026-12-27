# Validation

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
