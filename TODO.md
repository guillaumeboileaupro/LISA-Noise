# LISA-Noise - Backlog

Status of each requirement: [acceptance review](docs/ACCEPTANCE.md).

- [x] **LN-01 - Specify instrumental noise contracts**: Define measurement labels, units, sampling axes, power spectral density conventions and parameter domains.
- [x] **LN-02 - Model acceleration and optical metrology noise**: Implement documented reference expressions with explicit instrument configurations and physically admissible parameter ranges.
- [x] **LN-03 - Represent correlated noise**: Specify cross-spectral matrices, Hermitian symmetry, positive semidefiniteness and correlation scenarios; validate numerical conditioning.
- [x] **LN-04 - Generate reproducible noise realizations**: Establish seed-controlled time-series and frequency-domain generation with documented normalization and sampling.
- [x] **LN-05 - Qualify reference spectra and noise ensembles**: Compare limiting behavior, units, spectral shape, ensemble statistics and covariance against identified scientific references.
- [ ] **LN-06 - Optimize and package noise workflows**: Benchmark wall time, memory and numerical agreement on representative workloads; provide independent Python API, CLI and notebook examples.

## Implementation checkpoints

Complete these checkpoints within their parent tasks; keep the parent open until its acceptance checks are satisfied.

- [x] **LN-02.1 - Separate acceleration and optical metrology terms**: Declare measurement quantity, frequency dependence, transfer assumptions and configuration; compare reference curves and low-frequency limits.
  - Two models, kept apart: `spectral.py` (normalized path length) and `fractional_frequency.py` (SI levels). Reference values, conversion and low-frequency limit are tested.
- [x] **LN-03.1 - Develop correlation scenarios**: Distinguish independently generated LISA noise, correlated link noise and measured precursor noise. Validate Hermitian symmetry, positive semidefiniteness and correlation bounds.
  - Independent and shared-driver links in `link_covariance.py`; the measured precursor has its own module, `pathfinder.py`. Measured inputs belong to LN-03.2.
- [x] **LN-03.2 - Model Pathfinder-to-LISA comparison inputs**: Separate measured input quantities from extrapolation assumptions; specify uncertainty metadata and prepare synthetic correlated cases without requiring measured data.
  - Done: `pathfinder.FamilyCoherence` holds the input, its origin, source, segment count and sampling error; `extrapolate_link_psds` lists the extrapolation assumptions separately. Checked on synthetic records of known coherence (`tests/test_pathfinder.py`). No measured data here.
- [x] **LN-04.1 - Validate stochastic noise realization normalization**: Compare ensemble PSD/CSD against specified spectra, document DC/Nyquist and complex Fourier conventions; test repeatable independent streams.
- [x] **LN-05.1 - Qualify low-frequency numerical stability**: Compare analytical and high-precision reference limits; test cancellation, nonfinite outputs and frequency-domain constraints.
  - Done: `tests/test_low_frequency.py` compares both backends with 50-digit references from 10 nHz to 10 mHz. See [validation](docs/VALIDATION.md#low-frequency-precision-ln-051).

## Current implementation evidence

- NormalizedNoiseLevels implements the simplified position and integrated acceleration PSD terms of the 2021 modulated Galactic foreground study, with explicit normalized power units. See [validation](docs/VALIDATION.md). Further acceptance checks remain open.

- LN-03.1 / LN-04.1: Controlled complex directed-link CSDs and band-limited Gaussian realization normalization are tested against independent analytic and ensemble fixtures. See [validation](docs/VALIDATION.md). Measured precursor inputs and mission measurement topology remain outside these checks.

- LN-03.1 / LN-03.2 (partial): Published Pathfinder acceleration-coherence extrapolation implemented; actual precursor inputs and mission reference data qualification remain open. See [data qualification](docs/DATA_QUALIFICATION.md).

## Observation and spectral qualification checkpoints

- [x] Implement the stationary equal-arm secondary fractional-frequency TM/OMS model and opposite-link covariance (Hartwig et al., [arXiv:2303.15929](https://arxiv.org/abs/2303.15929), Eqs. 2.18-2.22). Independently test SI conversion and shared-driver covariance. Keep the 2021 normalized-path-length model separate.
- [x] Compare short, independently seeded fractional-frequency observation periodograms against the new model after TDI propagation. Record sample interval, duration, modeled band and ensemble sampling uncertainty. Laser and moving-arm measurements are separate qualification stages.
  - Done in LISA-TDI on static arms, TDI-1 and TDI-2, 64 records per case: full XYZ/AET CSD within 2.4 standard errors. [LISA-TDI PR #52](https://github.com/guillaumeboileaupro/LISA-TDI/pull/52), [CI 53142296651](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/53142296651), [ESA CI 53142296683](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/53142296683).
- [x] Treat the external noise-4a archive as an opt-in comparison; identify its calibration before comparing any native frequency fluctuation to fractional frequency.
  - Opt-in workflow; the archive is in Hz of beatnote frequency, so PSDs are in Hz^2/Hz ([data qualification](docs/DATA_QUALIFICATION.md)). Compared with the model on all samples: agreement from 0.1 to 150 mHz once the simulator's digital filters are included ([run 53194887944](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/53194887944)).

### Directed secondary noise

- [x] Implement the full complex static link CSD of Hartwig et al. (arXiv:2303.15929, Eqs. 2.18-2.22) with independent per-link TM/OMS levels and six unequal, nonreciprocal propagation times. Validate against an independent twelve-driver matrix factorization and the equal-arm limit (`tests/test_directed_secondary.py`).
- [x] Expose separate TM/OMS driver PSDs and explicit link composition from already-retarded reverse-link drivers. The instrument layer owns propagation and interpolation; no moving-arm stationary-PSD claim is made.
- [ ] Qualify the full split-interferometry measurement model with realistic optical benches, clocks and ranging errors; compare against an independent LISA simulator.
  - Partly done: LISA Instrument carriers with locked lasers, TMI, backlink and readout noise, on moving arms, match the model within 1.4 standard errors after TDI (local 13.7 h record; CI uses two segments). [LISA-TDI PR #55](https://github.com/guillaumeboileaupro/LISA-TDI/pull/55), [CI 53146530655](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/53146530655), [ESA CI 53146530598](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/53146530598). Open: the same with clock, ranging, sideband and jitter noise, and nominal clock offsets.

### Moving-constellation observation interfaces (LN-02 / LN-03 / LN-04)

- [x] A short reduced moving-arm secondary-noise experiment with seeded TM/OMS drivers and laser residual now exists in [LISA-TDI moving-arm validation](https://github.com/guillaumeboileaupro/LISA-TDI/blob/main/docs/MOVING_ARM_VALIDATION.md). Internal static Fourier and time-domain comparison are complete for that controlled model, not an external instrument validation.
- [x] **LN-02.3**: Define a DDPC-compatible split measurement contract (inter-spacecraft, reference and test-mass interferometers) with beatnote sign, bench/MOSA identity and carrier conventions. Map reduced model as an explicit limit; compare independently against LISA Instrument fixtures.
  - Done: contract and reduced limit tested, carriers and SCI/REF sidebands compared with LISA Instrument 2.3.0. TMI sidebands are not modelled. Clocks and ranging against a simulator stay in the full split-interferometry item above.
  - Completed and merged carrier checkpoint: explicit 18 SCI/REF/TMI carrier rows and 39 receiver-first MOSA/clock primitives, signed per-reception clock gains and local optical carrier ratios, native common-mode complex factor projection and reduced xi limit. [PR #10](https://github.com/guillaumeboileaupro/LISA-Noise/pull/10), [normal CI 52755493985](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52755493985), [LISA Instrument CI 52755493919](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52755493919): 4 Rust and 26 integration tests; scaled sample error 1.262e-15, full complex CSD error 4.141e-16, reduced limit exactly 0. Pinned 2.3.0 static TPS fixtures (512 samples each, clocks/filtering disabled) give maximum SCI/REF/TMI errors 1.818e-16 / 9.090e-17 / 1.364e-16. Nominal-frequency-only TMI approximation produces 5.225e-9; reversing TM sign produces 0.3618. [Measured results](docs/results/split-carrier-instrument.json). Carrier checkpoint supports LN-03.3 and TDI-04.1f.2b without closing the existing split topology or clock/ranging criteria; sidebands and complete mission measurement/propagation remain open.
- [x] **LN-02.3b**: Add SCI/REF clock sidebands to the split carrier graph: 30 measurements, 57 primitives. 5 Rust and 29 integration tests passed. [PR #12](https://github.com/guillaumeboileaupro/LISA-Noise/pull/12), [CI 52773804892](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52773804892), [CI 52773804865](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52773804865). Agreement with LISA Instrument 2.3.0 including clock and modulation noise: 2.11e-14 at reduced clock amplitude; nominal-amplitude difference 2.11e-10 scales linearly and comes from noisy timestamping. [Results](docs/results/split-sideband-instrument.json). TMI sidebands, nominal clock offsets and ranging remain open.
- [x] **LN-02.3c**: Add deterministic glitch shapes for test masses, readouts and lasers, on the primitives of the split graph (`lisa_noise.glitches`). Completed and merged: [PR #13](https://github.com/guillaumeboileaupro/LISA-Noise/pull/13), [CI 52953006994](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52953006994). Propagation through TDI belongs to LISA-TDI. Measured catalogue, rates and a direct comparison with LISA Instrument glitch files remain open.
- [x] **LN-03.3**: Propagate non-identical and correlated primitive drivers, clocks and ranging errors through local measurement equations; check complex covariance, independent correlated-driver factors and physical units in each channel. Keep propagation geometry in LISA-TDI.
  - Done: correlated, non-identical factors through the local equations (`tests/test_carrier_topology.py`); 57 correlated primitives with clock correction, ranging errors and first-order ranging noise in LISA-TDI, against nested equations. [LISA-TDI PR #38](https://github.com/guillaumeboileaupro/LISA-TDI/pull/38), [CI 52945259616](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52945259616), [ESA CI 52945259550](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52945259550); [LISA-TDI PR #42](https://github.com/guillaumeboileaupro/LISA-TDI/pull/42), [CI 52955093844](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52955093844), [ESA CI 52955093795](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52955093795).
- [x] **LN-04.2**: Supply versioned driver seed/PSD metadata and disjoint realizations for segmented moving-arm simulation. Compare stationary frozen covariance only within a stated approximation and do not claim global stationarity; preserve the full complex CSD.
  - Done for the reduced TM/OMS model: `lisa_tdi.mixture` records a versioned schema, seed, realization and PSD digest, and refuses two components with the same stream. Limits of the frozen covariance are measured. [LISA-TDI PR #34](https://github.com/guillaumeboileaupro/LISA-TDI/pull/34), [CI 52838287817](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52838287817), [ESA CI 52838287853](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52838287853).
- [x] **LN-05.2**: Couple the LISA-TDI directional signal experiment and GW-Core spectral provenance to noise-only/mixed observation validation. Compare across orbital segments and independently seeded ensembles; check band leakage and normalization before adding realistic instrument noise/foreground mixtures.
  - Done: noise-only and mixed records at four epochs, 64 realizations each locally and 16 in CI ([LISA-TDI PR #35](https://github.com/guillaumeboileaupro/LISA-TDI/pull/35), [CI 52840954195](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52840954195), [ESA CI 52840954189](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52840954189)); window leakage at 13 epochs, signal only ([LISA-TDI PR #51](https://github.com/guillaumeboileaupro/LISA-TDI/pull/51), [CI 53134369461](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/53134369461), [ESA CI 53134369429](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/53134369429)).

## Native-first architecture correction

- [ ] **Native production gate**: Port calibrated link-level noise and covariance propagation to Rust; use C++ for qualified GPU kernels; keep physical model parameters and topology explicit. Python is a scientific reference and wrapper. Record owned native API, shared data schema, independent scientific parity, Linux build, parallel CPU and bounded-memory measurements. Qualify CUDA/ROCm and distributed execution by workload; do not close this gate on documentation or Python-only tests.
- [x] **Constants and configuration gate**: Audit all physical literals and consume versioned GW-Constants where applicable; retain explicit configuration, reference fixtures and historical parameter sets; test unit and binary64 parity.
  - Done: `tests/test_constants.py` scans sources, scripts and production Rust for copied catalog values, requires one GW-Constants revision everywhere, and checks the native speed of light. One independent copy is allowed, in `noise_evidence.py`.

- [x] Replace audited production physical literals with GW-Constants 9fe32be; unchanged nominal model choices and independent test values. Verify remaining literals as model inputs or dedicated reference cases.

### LN-02.4 / LN-03.4 - Native directed secondary noise

The bounded [native CI 52478312982](https://github.com/guillaumeboileaupro/LISA-Noise/actions/runs/52478312982) passed 2 standalone Rust tests and all 23 Python/PyO3 tests. The 20,000-bin end-to-end Rust call was slower than the NumPy reference in this single run; do not claim a speedup. See [validation](docs/VALIDATION.md).

- [x] Qualify the standalone Rust TM/OMS and compact complex link covariance kernel, PyO3 wrapper and independent Python/12-driver numerical oracle on Linux. Check unequal nonreciprocal delays, zero-amplitude components, positive inclusive bands, near-cancellation and 1/4-worker determinism. Record completed CI and end-to-end resource measurements before closing this bounded checkpoint.
- [x] **LN-04.3**: Update LISA-TDI consumers to a pinned qualified native LISA-Noise revision. Validate the same static and moving-arm noise experiments against their previous reference results, retaining separate geometry and noise contracts.
- [x] **LN-03.5 / LN-06.1**: Generalize the native covariance operator to explicitly modeled correlated primitive drivers, test-mass/bench measurement topology, bounded chunked output and realistic long-grid memory profiles. Qualify stochastic generation separately in GW-Core/GW-Rust. Do not equate this static reduced link model with a full instrument or accelerator qualification.
  - Done: `native/rust/src/correlated.rs` and `lisa_noise.correlated`, for reduced links, split carriers and sidebands, static arms (`tests/test_correlated.py`). Random draws are tested separately in GW-Core.

- [x] **LN-06.2**: Profile compact PyO3 data transfer, dense reconstruction and GW-Core covariance admissibility separately; benchmark a typed/buffer-backed or chunked native adapter before claiming CPU scaling or speedup.
  - Local run of 2027-01-01, 200,000 bins, one worker: native call with list transfer 0.19 s, lists to array 0.19 s, GW-Core `SpectralMatrix` checks 2.2 s. The checks dominate.
  - Done: the blocks of `lisa_noise.correlated` use byte buffers and skip these checks; 3 to 5 times faster than NumPy on one worker, 23 MiB added at any length. [Profile](docs/VALIDATION.md#correlated-primitives-in-rust-ln-035-ln-061-ln-062).

The pinned native LISA-TDI consumer passed [static and CReMA integration run 52479094671](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52479094671) and [normal CI 52479094650](https://github.com/guillaumeboileaupro/LISA-TDI/actions/runs/52479094650). Maximum same-seed AET RMS discrepancy 5.004e-16; empirical CSD auto-scaled L2 difference 3.017e-16. Full instrument qualification remains open.
