# LISA-Noise - Architecture

## Responsibilities

LISA instrumental noise models, spectral densities, correlations and simulation interfaces.

Validated instrument noise configurations, link-level spectra, cross-spectral matrices, reproducible noise realizations and documented units.

## Component boundary

Own link-level instrumental noise, correlation scenarios and noise realizations, not TDI delay composition or inference. Expose cross-spectral matrices with explicit labels and units.

The implementation owns domain interfaces and scientific validation. Data formats may vary by workload but shared schema versions, units, axes and provenance remain explicit. Native implementations use stable data interfaces and are independently validated. Release dependencies are versioned only when compatible artifacts exist; the initial integration contracts do not imply that dependencies have already been released.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |

```mermaid
flowchart TD
  USER[User workflow] --> API[Public interface]
  API --> IMPL[LISA-Noise implementation]
  IMPL --> OUT[LISA-Noise results and diagnostics]
  IMPL --> DEP0[GW-Core]

```

## Execution

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated link-level noise and covariance propagation to Rust; use C++ for qualified GPU kernels; keep physical model parameters and topology explicit. Python is a scientific reference and wrapper.

## Versioning

- Independent semantic-versioned releases.
- Version constraints and schema compatibility tests before adding runtime dependencies.
- Native bindings are optional until their platform builds and numerical checks pass.
- No circular dependency between implementation packages.


## Shared physical constants

Consume [GW-Constants](https://github.com/guillaumeboileaupro/GW-Constants) at a pinned compatible catalog version when physical or detector reference values are needed. Do not introduce local duplicates. Keep explicit model parameters, actual orbits, and historical reproduction fixtures distinct from the universal catalog.

## Directed secondary noise production boundary

- `native/rust`: independent library with typed ASD and band inputs; frequency
  rows are processed in disjoint CPU chunks. TM, OMS and opposite-link phase
  covariance are calculated without a dense transfer matrix.
- `native/python`: PyO3 binding releases the GIL during native calculation.
  A covariance row consists of six auto powers, three real opposite-link
  cross powers and three imaginary opposite-link cross powers.
- `DirectedSecondaryNoise` defaults to the explicit Rust production backend.
  Python reconstructs the full complex Hermitian GW-Core SpectralMatrix;
  the standalone NumPy reference is available via `backend="python"`.
  Missing native installation is an error, not a fallback. The equal-arm
  convenience method delegates to the same native kernel by default.
- Frequency bins outside the modeled band have zero covariance. Units are
  fractional-frequency squared per Hz, not strain or normalized path length.
  Static time-independent links do not model a global moving-arm covariance.
- Rust uses 96 bytes of compact output per bin, excluding input vectors and
  worker overhead. The adapter returns the existing dense 576 bytes per bin
  contract and has conversion/validation overhead. Native work is independent
  by frequency; a streaming or distributed interface remains a separate task.
