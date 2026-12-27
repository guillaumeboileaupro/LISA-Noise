# LISA-Noise

LISA instrumental noise models, spectral densities, correlations and simulation interfaces.

## Scope

Validated instrument noise configurations, link-level spectra, cross-spectral matrices, reproducible noise realizations and documented units.

## Development status

`white_noise_samples` generates a deterministic synthetic Gaussian white-noise fixture, not a physical LISA noise model.

NormalizedNoiseLevels implements the simplified position and integrated acceleration PSD terms of the 2021 modulated Galactic foreground study, with explicit normalized power units.

## Technology

Python; optional Rust and C++ numerical kernels. Linux is the target platform. Releases are distributed through GitHub Releases and applicable Python and Conda package channels.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |

## Development

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

- [Requirements](SPECIFICATIONS.md)
- [Architecture](ARCHITECTURE.md)
- [Development plan](DEV_PLAN.md)
- [Tasks](TODO.md)
- [Validation](docs/VALIDATION.md)
- [User workflows](docs/USER_EXPERIENCE.md)

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
