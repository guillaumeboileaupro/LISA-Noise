# LISA-Noise - Development plan

## 1. LN-01 - Specify instrumental noise contracts

Define measurement labels, units, sampling axes, power spectral density conventions and parameter domains.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 2. LN-02 - Model acceleration and optical metrology noise

Implement documented reference expressions with explicit instrument configurations and physically admissible parameter ranges.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 3. LN-03 - Represent correlated noise

Specify cross-spectral matrices, Hermitian symmetry, positive semidefiniteness and correlation scenarios; validate numerical conditioning.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 4. LN-04 - Generate reproducible noise realizations

Establish seed-controlled time-series and frequency-domain generation with documented normalization and sampling.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 5. LN-05 - Qualify reference spectra and noise ensembles

Compare limiting behavior, units, spectral shape, ensemble statistics and covariance against identified scientific references.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 6. LN-06 - Optimize and package noise workflows

Benchmark wall time, memory and numerical agreement on representative workloads; provide independent Python API, CLI and notebook examples.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## Release sequence

1. Qualify the initial interface and independent synthetic fixtures.
2. Implement the domain-specific functionality and compare against documented references.
3. Integrate compatible dependency releases with contract tests.
4. Qualify Linux distribution artifacts and document limitations.

## Implementation sequence and acceptance

Own link-level instrumental noise, correlation scenarios and noise realizations, not TDI delay composition or inference. Expose cross-spectral matrices with explicit labels and units.

Start with contracts and independently runnable synthetic fixtures. Implement model families in isolation; integrate only compatible interfaces. Run scientific reference comparisons separately from software checks.

| Checkpoint | Parent | Work | Acceptance evidence |
| --- | --- | --- | --- |
| LN-02.1 | LN-02 | Separate acceleration and optical metrology terms | Declare measurement quantity, frequency dependence, transfer assumptions and configuration; compare reference curves and low-frequency limits. |
| LN-03.1 | LN-03 | Develop correlation scenarios | Distinguish independently generated LISA noise, correlated link noise and measured precursor noise. Validate Hermitian symmetry, positive semidefiniteness and correlation bounds. |
| LN-03.2 | LN-03 | Model Pathfinder-to-LISA comparison inputs | Separate measured input quantities from extrapolation assumptions; specify uncertainty metadata and prepare synthetic correlated cases without requiring measured data. |
| LN-04.1 | LN-04 | Validate stochastic noise realization normalization | Compare ensemble PSD/CSD against specified spectra, document DC/Nyquist and complex Fourier conventions; test repeatable independent streams. |
| LN-05.1 | LN-05 | Qualify low-frequency numerical stability | Compare analytical and high-precision reference limits; test cancellation, nonfinite outputs and frequency-domain constraints. |

Record the exact test command, input/model versions, expected quantities and tolerance rationale in the validation documentation. Mark a checkpoint complete only when its required evidence exists.

## Next cross-repository qualification gate

Execute the new domain-specific milestones listed in TODO.md in their
declared dependency order. Require numerical reference comparisons,
explicit observation/calibration/geometry metadata, and independent
simulation realizations before closing a parent milestone. Do not
treat the deterministic harmonic or illustrative correlated-noise
pilot as a qualified broadband astrophysical dataset.

## Native production gate

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated link-level noise and covariance propagation to Rust; use C++ for qualified GPU kernels; keep physical model parameters and topology explicit. Python is a scientific reference and wrapper.

1. Inventory validated reference kernels and boundary contracts.
2. Implement independent Rust production libraries and C++ scientific/GPU kernels by demonstrated need; expose safe PyO3/pybind11 adapters.
3. Compare against Python/reference physics using versioned constants, data, seeds and tolerances.
4. Measure parallel scaling, memory, deterministic CPU behavior and supported GPU/HPC execution through GW-Compute; preserve Linux-only qualification.

Python-only implementation is not production completion.

### LN-02.4 / LN-03.4 acceptance

1. Rust owns the directed secondary model with fixed sender-receiver labels
   and independently specified acceleration/displacement ASD levels. Use
   GW-Constants for the SI speed of light, retain model-specific knee
   frequencies, and require an inclusive strictly positive modeled band.
2. Expose compact per-frequency driver and CSD rows to PyO3; reconstruct
   the GW-Core one-sided fractional-frequency SpectralMatrix at the boundary.
   Explicit Python selection preserves an independent formula.
3. Require standalone Rust and installed-extension CI, independent latent
   driver matrix factorization, unequal arms/noises, canceled terms, real
   equal-arm limit, zero power, invalid inputs and bitwise 1/4-worker parity.
4. Record 2,000- and 20,000-bin isolated Linux process timing/RSS for Python,
   Rust one worker and Rust four workers. These are bounded end-to-end
   measurements, not GPU, distributed, mission-length or speedup claims.
5. Update the TDI consumer only after the native CI has passed, pin the
   revision and repeat moving- and static-arm controlled integrations.
