# Reference data and physical qualification

## LISA Pathfinder measurements

Boileau, Christensen and Meyer, [arXiv:2204.03867v2](https://arxiv.org/abs/2204.03867), Eqs. 3-8, report the February-March 2017 LPF differential-acceleration study. Obtain the science and housekeeping data from the [ESA LPF archive](https://lpf.esac.esa.int/lpfsa/), DOIs 10.5270/esa-fc52vb6 and 10.5270/esa-z8057s4. ESA data terms are separate from this software licence (CC BY-NC 3.0 IGO); do not store the archive files in this repository.

The acceleration data are sampled at 10 Hz. Native witness cadences differ, including magnetic/thermal channels around 0.2083 Hz and micro-thrusters at 1 Hz. Select the actual epoch and sensors listed in Tables I-III (including GST10094-GST10099), verify calibrations and timestamps, record exclusions, and align the data with anti-alias filtering before coherence estimation. Use the common physically supported frequency band, not the upsampled Nyquist limit. Retain the individual witness PSDs, CSDs and magnitude-squared coherences; average within each family, then across the three families. Record the segment count and finite-sample coherence floor. The 17 daily segments in the publication are the historical comparison, not a generic independence claim.

`pathfinder.witness_msc` accepts aligned samples, not raw ESA archive data. `pathfinder.correlated_link_psds` implements Eq. 8 as an acceleration PSD multiplier, without changing optical power or inventing LISA cross-link phases. Apply Eqs. 3-6 through LISA-TDI's symmetric historical transfer. Measured LPF coherence and LISA extrapolation are different observables; the latter is an assumption, not direct LISA measurements. This is not a modern moving-arm simulation.

## Independent mission reference

[Bayle, LISA SGWB dataset noise-4a](https://doi.org/10.5281/zenodo.15698080), version 1.0.0, is an official simulated noise-only reference with Spritz noise curves, constant 8.3 s light times and TDI-2 Michelson channels. It is not LPF data or a TDI-1 dataset. The manifest pins the published archive MD5. Use GW-Core's reference-data command and an external cache:

```bash
python -m gw_core.reference_data fetch data/noise-4a.json /path/to/external/cache/noise-4a
python scripts/inspect_noise_reference.py /path/to/external/cache/noise-4a
```

The inspector verifies identity, reports HDF schema and samples a few values. Qualification still requires checking full data continuity, cadence, units, TDI-2 response, window/PSD normalization and spectral agreement with the reference generation notebook. TDI generation and observable conventions must be reconciled before comparing power levels. Do not mix independent realizations with windows from this single dataset; noise-only data do not establish signal recovery.

**Status:** source metadata and analytical operators identified; LPF files have not been acquired or calibrated here. Archive identity and schema inspection are not scientific acceptance.
