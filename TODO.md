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

## Observation and spectral qualification checkpoints

- [x] Implement the stationary equal-arm secondary fractional-frequency TM/OMS model and opposite-link covariance (Hartwig et al., [arXiv:2303.15929](https://arxiv.org/abs/2303.15929), Eqs. 2.18-2.22). Independently test SI conversion and shared-driver covariance. Keep the 2021 normalized-path-length model separate.
- [ ] Compare short, independently seeded fractional-frequency observation periodograms against the new model after TDI propagation. Record sample interval, duration, modeled band and ensemble sampling uncertainty. Laser and moving-arm measurements are separate qualification stages.
- [ ] Treat the external noise-4a archive as an opt-in comparison; identify its calibration before comparing any native frequency fluctuation to fractional frequency.

### Directed secondary noise

- [x] Implement the full complex static link CSD of Hartwig et al. (arXiv:2303.15929, Eqs. 2.18-2.22) with independent per-link TM/OMS levels and six unequal, nonreciprocal propagation times. Validate against an independent twelve-driver matrix factorization and the equal-arm limit (`tests/test_directed_secondary.py`).
- [x] Expose separate TM/OMS driver PSDs and explicit link composition from already-retarded reverse-link drivers. The instrument layer owns propagation and interpolation; no moving-arm stationary-PSD claim is made.
- [ ] Qualify the full split-interferometry measurement model with realistic optical benches, clocks and ranging errors; compare against an independent LISA simulator.
