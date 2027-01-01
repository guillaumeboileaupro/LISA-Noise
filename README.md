# LISA-Noise

LISA instrumental noise models, spectral densities, correlations and simulation interfaces.

## Scope

Validated instrument noise configurations, link-level spectra, cross-spectral matrices, reproducible noise realizations and documented units.

## Development status

`white_noise_samples` generates a deterministic synthetic Gaussian white-noise fixture, not a physical LISA noise model.

NormalizedNoiseLevels implements the simplified position and integrated acceleration PSD terms of the 2021 modulated Galactic foreground study, with explicit normalized power units.

## Technology

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated link-level noise and covariance propagation to Rust; use C++ for qualified GPU kernels; keep physical model parameters and topology explicit. Python is a scientific reference and wrapper.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Spectral integration (optional extra) |

## Development

```bash
python3 scripts/check_specification.py
python3 -m pip install -r requirements-test.txt -e ".[spectral]"
python3 -m unittest discover -s tests -v
```

- [Requirements](SPECIFICATIONS.md)
- [Architecture](ARCHITECTURE.md)
- [Development plan](DEV_PLAN.md)
- [Tasks](TODO.md)
- [Validation](docs/VALIDATION.md)
- [User workflows](docs/USER_EXPERIENCE.md)
- [Notebook interface](docs/NOTEBOOK_INTERFACE.md)

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).

### Directed-link noise covariance

The optional `lisa_noise.link_covariance` module provides separate optical and integrated acceleration CSDs on six directed links (12, 21, 13, 31, 23, 32). Use `NormalizedNoiseLevels` for each link and optional `SharedDriver` power fractions and relative delays for controlled complex correlation scenarios. The independent case is the default. The total covariance uses GW-Core's spectral contract and can be passed to its Gaussian spectrum sampler on a matched rFFT grid. Select an explicit positive low cutoff when including DC. The model is synthetic and is not a measured precursor correlation, physical proof-mass topology, laser noise model or moving-arm TDI response.

### Rust-native directional secondary noise (static links)

Linux installation and validation:

```bash
python3 -m pip install -r requirements-test.txt -e ".[spectral]" ./native/python
cargo test --manifest-path native/rust/Cargo.toml
LISA_NOISE_REQUIRE_NATIVE=1 python3 -m unittest discover -s tests -v
```

```python
import numpy as np
from gw_core.contracts import FrequencyAxis
from lisa_noise.directed_secondary import DirectedSecondaryNoise
from lisa_noise.fractional_frequency import FractionalFrequencyNoise

axis = FrequencyAxis((0.0, 0.001, 0.01, 0.03))
model = DirectedSecondaryNoise(tuple(
    FractionalFrequencyNoise((2.5+0.2*i)*1e-15, (11+i)*1e-12)
    for i in range(6)))
link_csd = model.static_link_spectrum(
    axis, np.array([8.1, 8.6, 8.2, 8.5, 8.3, 8.4]),
    low_cut_hz=0.001, high_cut_hz=0.03, workers=4)
```

This reduced stationary secondary model uses sender-receiver order
`(12,21,13,31,23,32)` and the GW-Core one-sided fractional-frequency
spectral contract. Existing users of the Python-only installation must now
select `backend="python"` explicitly for these three bulk methods
(`driver_psds`, `static_link_spectrum`, and the equal-arm `link_spectrum`).
The single-link `component_psds` remains the Python scientific reference.
The model is not a full moving constellation measurement simulator.
