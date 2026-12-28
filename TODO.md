# LISA-Noise - Backlog

- [ ] **LN-01 - Specify instrumental noise contracts**: Define measurement labels, units, sampling axes, power spectral density conventions and parameter domains.
- [ ] **LN-02 - Model acceleration and optical metrology noise**: Implement documented reference expressions with explicit instrument configurations and physically admissible parameter ranges.
- [ ] **LN-03 - Represent correlated noise**: Specify cross-spectral matrices, Hermitian symmetry, positive semidefiniteness and correlation scenarios; validate numerical conditioning.
- [ ] **LN-04 - Generate reproducible noise realizations**: Establish seed-controlled time-series and frequency-domain generation with documented normalization and sampling.
- [ ] **LN-05 - Qualify reference spectra and noise ensembles**: Compare limiting behavior, units, spectral shape, ensemble statistics and covariance against identified scientific references.
- [ ] **LN-06 - Optimize and package noise workflows**: Benchmark wall time, memory and numerical agreement on representative workloads; provide independent Python API, CLI and notebook examples.

## Implementation checkpoints

Complete these checkpoints within their parent tasks; keep the parent open until its acceptance checks are satisfied.

- [ ] **LN-02.1 - Separate acceleration and optical metrology terms**: Declare measurement quantity, frequency dependence, transfer assumptions and configuration; compare reference curves and low-frequency limits.
- [ ] **LN-03.1 - Develop correlation scenarios**: Distinguish independently generated LISA noise, correlated link noise and measured precursor noise. Validate Hermitian symmetry, positive semidefiniteness and correlation bounds.
- [ ] **LN-03.2 - Model Pathfinder-to-LISA comparison inputs**: Separate measured input quantities from extrapolation assumptions; specify uncertainty metadata and prepare synthetic correlated cases without requiring measured data.
- [x] **LN-04.1 - Validate stochastic noise realization normalization**: Compare ensemble PSD/CSD against specified spectra, document DC/Nyquist and complex Fourier conventions; test repeatable independent streams.
- [ ] **LN-05.1 - Qualify low-frequency numerical stability**: Compare analytical and high-precision reference limits; test cancellation, nonfinite outputs and frequency-domain constraints.

## Current implementation evidence

- NormalizedNoiseLevels implements the simplified position and integrated acceleration PSD terms of the 2021 modulated Galactic foreground study, with explicit normalized power units. See [validation](docs/VALIDATION.md). Further acceptance checks remain open.

- LN-03.1 / LN-04.1: Controlled complex directed-link CSDs and band-limited Gaussian realization normalization are tested against independent analytic and ensemble fixtures. See [validation](docs/VALIDATION.md). Measured precursor inputs and mission measurement topology remain outside these checks.

- LN-03.1 / LN-03.2 (partial): Published Pathfinder acceleration-coherence extrapolation implemented; actual precursor inputs and mission reference data qualification remain open. See [data qualification](docs/DATA_QUALIFICATION.md).
