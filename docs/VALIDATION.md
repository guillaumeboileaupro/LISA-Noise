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
