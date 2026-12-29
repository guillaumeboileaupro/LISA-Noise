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
