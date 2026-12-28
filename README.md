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

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).

### Directed-link noise covariance

The optional `lisa_noise.link_covariance` module provides separate optical and integrated acceleration CSDs on six directed links (12, 21, 13, 31, 23, 32). Use `NormalizedNoiseLevels` for each link and optional `SharedDriver` power fractions and relative delays for controlled complex correlation scenarios. The independent case is the default. The total covariance uses GW-Core's spectral contract and can be passed to its Gaussian spectrum sampler on a matched rFFT grid. Select an explicit positive low cutoff when including DC. The model is synthetic and is not a measured precursor correlation, physical proof-mass topology, laser noise model or moving-arm TDI response.
