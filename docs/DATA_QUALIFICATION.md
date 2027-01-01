# Reference data and physical qualification

## LISA Pathfinder measurements

Boileau, Christensen and Meyer, [arXiv:2204.03867v2](https://arxiv.org/abs/2204.03867), Eqs. 3-8, report the February-March 2017 LPF differential-acceleration study. Obtain the science and housekeeping data from the [ESA LPF archive](https://lpf.esac.esa.int/lpfsa/), DOIs 10.5270/esa-fc52vb6 and 10.5270/esa-z8057s4. ESA data terms are separate from this software licence (CC BY-NC 3.0 IGO); do not store the archive files in this repository.

The acceleration data are sampled at 10 Hz. Native witness cadences differ, including magnetic/thermal channels around 0.2083 Hz and micro-thrusters at 1 Hz. Select the actual epoch and sensors listed in Tables I-III (including GST10094-GST10099), verify calibrations and timestamps, record exclusions, and align the data with anti-alias filtering before coherence estimation. Use the common physically supported frequency band, not the upsampled Nyquist limit. Retain the individual witness PSDs, CSDs and magnitude-squared coherences; average within each family, then across the three families. Record the segment count and finite-sample coherence floor. The 17 daily segments in the publication are the historical comparison, not a generic independence claim.

`pathfinder.witness_msc` accepts aligned samples, not raw ESA archive data. `pathfinder.correlated_link_psds` implements Eq. 8 as an acceleration PSD multiplier, without changing optical power or inventing LISA cross-link phases. Apply Eqs. 3-6 through LISA-TDI's symmetric historical transfer. `pathfinder.family_coherence` adds the sampling error, segment count, origin and source of the input, and `pathfinder.extrapolate_link_psds` returns them next to the list of assumptions. Its error covers the sampling of the coherence only; the error of the extrapolation is not known. Measured LPF coherence and LISA extrapolation are different observables; the latter is an assumption, not direct LISA measurements. This is not a modern moving-arm simulation.

## Independent mission reference

[Bayle, LISA SGWB dataset noise-4a](https://doi.org/10.5281/zenodo.15698080), version 1.0.0, is an official simulated noise-only reference with Spritz noise curves, constant 8.3 s light times and TDI-2 Michelson channels. It is not LPF data or a TDI-1 dataset. The manifest pins the published archive MD5. Use GW-Core's reference-data command and an external cache:

```bash
python -m gw_core.reference_data fetch data/noise-4a.json /path/to/external/cache/noise-4a
python scripts/inspect_noise_reference.py /path/to/external/cache/noise-4a
```

The inspector verifies identity, reports HDF schema and samples a few values. Qualification still requires checking full data continuity, cadence, units, TDI-2 response, window/PSD normalization and spectral agreement with the reference generation notebook. TDI generation and observable conventions must be reconciled before comparing power levels. Do not mix independent realizations with windows from this single dataset; noise-only data do not establish signal recovery.

**Status:** source metadata and analytical operators identified; LPF files have not been acquired or calibrated here. Archive identity and schema inspection are not scientific acceptance.

### Retrieved reference evidence

[Archive acquisition and inspection](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52361586375) completed successfully. The verified TDI file is 504925728 bytes, SHA-256 `35d780481211fae1edddcefa735933abd3e65d708cb81841dadcbc88aa8fc0ae`. HDF5 contains X2, Y2, Z2 and t, each 15778801 float64 samples, with root attributes dt=2 s, t0=0. This is a one-year official simulation, not observed LISA data. Only a small sample was inspected in this first run. Full streaming integrity and CSD diagnostics are in the subsequent qualification workflow.

### LPF product identification

The [ESA AIO interface](https://lpf.esac.esa.int/lpfsa/#aio) returned actual metadata for 2017-02-14: `Delta-g-x-L0-66` (406731628 bytes) and `Delta-g-x-L3-66` (404776742 bytes), both science origin D, and GST10094-GST10099, origin F. These are archive objects, not reconstructed arrays. Query other days and exact Table I magnetic identifiers with `python scripts/pathfinder_archive.py --date 2017-02-14`. Use product retrieval only after checking origin, calibration and licence. Thermal TS1-TS24 product mappings require verification. The measured science payload has not yet been calibrated here.

### Full sampled-data evidence

[GitHub Actions run 52362544942](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52362544942) verified the generation notebook and every timestamp and sample (all finite; no gaps on the declared uniform 2 s grid). It computed one-sided XYZ and A/E/T CSDs on 120 nonoverlapping 131072-sample Hann segments, with 50161 tail samples excluded only from the Welch average. The published generation notebook labels TDI in Hz (carrier beatnote frequency fluctuations), so the PSD/CSD units are Hz^2/Hz, not normalized path-length power. See [actual reference diagnostics](results/noise-4a_reference.json). Transfer-model residuals against the exact Spritz reference and independent realization qualification are still required.
