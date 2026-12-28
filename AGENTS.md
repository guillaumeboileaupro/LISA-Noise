# LISA-Noise - Development guide

## Scope

LISA instrumental noise models, spectral densities, correlations and simulation interfaces.

## Ownership and interface boundaries

Own link-level instrumental noise, correlation scenarios and noise realizations, not TDI delay composition or inference. Expose cross-spectral matrices with explicit labels and units.

## Working on this repository

- Keep domain responsibilities and interface contracts explicit.
- Maintain documented units, parameter conventions, error handling and validation fixtures.
- Add tests for changed behavior and boundary conditions.
- For numerical changes, record reference comparisons and tolerances.
- For optimization changes, compare elapsed time, peak memory and numerical agreement.
- Keep dependency releases and contracts compatible with their documented versions.

## Development sequence

1. Select a task and checkpoint in [TODO.md](TODO.md); read its acceptance criteria in [DEV_PLAN.md](DEV_PLAN.md).
2. Define input/output contracts, units, supported domain, failure states and the smallest independent fixture before implementing behavior.
3. Keep optional backends independently installable. Compare scientifically meaningful outputs using an independently justified tolerance; record runtime and peak memory for performance changes.
4. Extend tests for normal, boundary and invalid cases. Distinguish contract fixtures from physical reference results. Update the matching task only when evidence exists.

## Domain priorities

- LN-02.1: Separate acceleration and optical metrology terms.
- LN-03.1: Develop correlation scenarios.
- LN-03.2: Model Pathfinder-to-LISA comparison inputs.
- LN-04.1: Validate stochastic noise realization normalization.
- LN-05.1: Qualify low-frequency numerical stability.

## Checks

```bash
python3 scripts/check_specification.py
python3 -m pip install -r requirements-test.txt -e ".[spectral]"
python3 -m unittest discover -s tests -v
```

See [requirements](SPECIFICATIONS.md), [architecture](ARCHITECTURE.md) and [validation](docs/VALIDATION.md).
