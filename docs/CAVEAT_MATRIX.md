# Caveat matrix

The numbers in this repository are only as good as the assumptions behind them.
This file records the assumptions per tool and the global systematics that no
tool removes.

## 1. Global caveats

| # | caveat | severity | what it means |
|---|---|---|---|
| G1 | **Red noise is not white noise** | high | A white-noise FAP on an AGN/XRB light curve is meaningless.  Use a red-noise null (PDS continuum, DRW, bending power law). |
| G2 | **Look-elsewhere effect** | high | A 3σ peak in 10⁵ frequency bins is expected by chance.  Quote a post-trial probability or a Bayes factor. |
| G3 | **Frequency resolution is 1/T** | high | Two frequencies closer than `1/T` agree; formal errors smaller than `1/T` are not resolved. |
| G4 | **Broad QPOs have no single frequency** | high | For Q ≈ 2–10, different methods peak at different places in the line.  The spread is the systematic; the weighted mean is over-precise. |
| G5 | **Non-stationarity** | high | A QPO that drifts violates every stationary PSD/GP fit.  Use time-resolved methods or short segments. |
| G6 | **Sampling and window function** | medium | Gaps create aliases at the observing cadence.  Plot the window before believing a low-frequency peak. |
| G7 | **Poisson noise and background** | medium | A low-count light curve has a large Poisson floor; background subtraction can create artificial structure. |
| G8 | **Energy band matters** | medium | QPO rms is energy-dependent; a 0.5–10 keV result is not a 2–20 keV result. |
| G9 | **Instrumental systematics** | medium | Dead time, dropouts, attitude gaps, pile-up and calibration can mimic or hide a QPO. |
| G10 | **One epoch is not a periodicity** | high | A QPO claim needs repetition or an independent band/method. |
| G11 | **Simulation ≠ data** | medium | Injection/recovery calibrates the method, not the astrophysics.  A recovered synthetic QPO does not validate a real detection. |
| G12 | **Licences and versions** | low | Third-party codes change; pin versions and check licences before redistribution. |
| G13 | **Image drift** | medium | `qpo/*:latest` is a local tag.  The base is digest-pinned and `push_images.sh` records repo digests, but a public registry push is not performed in this release. |
| G14 | **Container-only execution** | low | Runtime is `--network none`; a tool that needs a download at analysis time will fail rather than silently fetch data. |
| G15 | **Real-data systematics** | high | TESS gaps/window and XMM GTIs are not astrophysical QPOs; the window test and GTI-aware PDS are necessary but not sufficient. |

## 2. Per-tool caveats

| tool | status | main caveat | severity |
|---|---|---|---|
| `pds_lorentz` | container | requires regular sampling; 16 averaged segments is a default, not a universal choice; a steep red-noise continuum can bias the Lorentzian width | medium |
| `stingray_pds` | container | same sampling requirement; the adapter freezes the continuum before the line fit (profile likelihood); `norm='frac'` needs a correct mean rate | medium |
| `stingray_dynamical` | container | the cell z-score is **descriptive**, not a calibrated significance; it fires at 5.1σ on the pure-noise control (one-sided `p = exp(-z)` cell tail); segment/sample choice changes the map | high |
| `astropy_lsp` | container | white-noise null; Baluev FAP assumes independent frequencies; a broad QPO is not a sinusoid | high |
| `pyastronomy_glsp` | container | same white-noise null; O(N·N_f) cost forces a frequency-grid cap; the `freq=` API has a different normalisation from `fbeg/fend` | high |
| `wwz_libwwz` | container | trial factor over time and frequency; decay constant sets the time–frequency trade-off; the χ² null is approximate | medium |
| `wavelet_morlet` | container | **fixed**: the global wavelet spectrum is fitted with a quadratic continuum + Gaussian line (1.556 Hz, ΔBIC 9113). The Monte Carlo FAP is retained as a diagnostic but is not the detection statistic. Edge/scale effects remain | medium |
| `pdm_phase` | container | phase dispersion is diluted for a Q≈8 QPO over a 20 ks baseline; the frequency is recovered (1.475 Hz) but the dip significance stays below 3σ. Use PDS/LSP for broad QPOs, PDM for coherent/narrow ones | high |
| `gp_celerite` | container | kernel choice is an assumption; a QPO kernel can absorb red noise; stationarity | medium |
| `bayes_lorentz` | container | prior-sensitive evidence; PDS decimation for speed. **fixed**: the reported rms is the undecimated maximum-likelihood value (0.132 vs injected 0.15); the posterior rms is kept as a diagnostic because line/continuum degeneracy inflates it | medium |
| `emd_hht` | container | mode mixing and the Hilbert mean frequency; **frequency recovered** from the IMF FFT peak (1.532 Hz), but the smooth-continuum EEMD null gives only ~2σ for a Q≈8 QPO; use PDS/LSP for detection | high |
| `vmd_qpo` | container | `K`/`alpha` must be chosen; **frequency recovered** by in-band power ranking (1.463 Hz) but only at ~1.3σ; VMD is a decomposition, not an independent detection (see `vmd4qpo`/U30) | high |
| `qpo_estimation` | container | Whittle likelihood on a subsampled PDS; amplitude is in PSD units, not calibrated rms; nested sampling can take minutes | medium |
| `qpoml` | container | upstream has no weights; adapter trains on synthetic injections at runtime and reports a supporting probability, not a detection | high |
| `vmd4qpo` | container | needs a PDS target; the IMF-variance Monte Carlo is only 2.1σ on the strong QPO; it is a decomposition, not an independent detection | high |
| `hendrics_pds` | container | light-curve and event-list paths; event path uses HENreadevents→HENlcurve→HENfspec; CALDB must be mounted via `QPO_CALDB`; serial, despite upstream MPI support | medium |
| `maltpynt_pds` | external (image built) | NuSTAR-specific; CALDB and mission event files required; `--nproc` is batch, not intra-object; the image `qpo/maltpynt_pds` is built by the light stack and tested on 60002046002, but `MPfspec` does not accept the canonical light curve | medium |
| `xronos_pds` | container | XRONOS `powspec` PDS; the Lorentzian fit is the shared `pipeline.statistics` model, not an XSPEC model; 16 s windows are used because the automatic seed is blind at 256 s (follow-up, see `XRONOS_SURVEY_STATISTICS.md`); no barycentric correction | medium |
| `xspec_fit` | container | spectral fitter only (PHA + RMF/ARF; never a light curve or PDS); analytic models (`powerlaw`, `tbabs`, `cutoffpl`, `pexrav`, `reflect`) work without model data, data-driven models need a mount; the fit statistic is auto-selected (`chi` for POISSERR=False, `cstat` for Poisson counts); never built in push CI; the 3C 120 M2 model is not preferred after the F-test/profiling correction | medium |
| `archival_timing` | container | needs a high-time-resolution event list; the barycentric correction covers the Earth/Sun term, not the spacecraft orbit; PHA bands are instrument-specific; broad-line QPOs need the multi-seed fit (`pipeline/broadline.py`) | medium |
| `spectral_fit` | container | a synthetic diagonal response validates the machinery, not the instrument; real science needs the mission RMF/ARF and a physical continuum; phase bins need enough counts | medium |
| `badmet` | container | a mass estimator, not a QPO detector; the NXV relation is XMM-calibrated and the timescale relation can be prior-dominated | medium |
| `phase_resolved` | container | needs an event list and a known frequency; per-bin exposure now comes from the GTI overlap, not GTI/n_bins; a drifting QPO smears the curve | medium |
| `multiband_timing` | container | coherence is not a detection; gapped-segmented mode removes interpolation and uses phase-randomised surrogates. Three real PN+OM-fast pairs give nulls; RE J1034 is only a 99% candidate | medium |
| `spectral_timing` | container | diagnostic, not a detection; PHA files need an RMF/ARF; per-phase exposure is GTI-aware | medium |
| `pylcsim` | container | simulation only; never a detector in the comparison table | low |

The U9 caveat is split in two: the **frequency** recovery for `emd_hht`,
`vmd_qpo` and `pdm_phase` (1.532/1.463/1.475 Hz, but only ~1.3–2σ for a
broad QPO) is a method-sensitivity limit; the **shared-code/VMD** caveat
(VMD/EMD ranking is a decomposition rather than an independent detection,
U30; `stingray_pds`/`pds_lorentz` share fitting code, U22) is a separate
independence limit.  Neither is a frequency error.

GHATS, QhX and BayesPSD were removed from the runnable matrix; see
`docs/UNRESOLVED_ITEMS.md` for the legal/technical reasons.

## 3. What may be claimed

| claim | allowed? | qualification |
|---|---|---|
| “A 1.5 Hz QPO is present in the synthetic source” | yes | the injection is known; this validates the pipeline |
| “All tools agree on 1.5 Hz” | no | 11/16 detected; the spread is 0.10 Hz |
| “The best fit is 1.498 Hz” | yes, with context | highest-evidence member; the QPO is broad (Q≈8–16) |
| “Tool X is the best QPO finder” | no | it depends on band, sampling, rms, red noise, runtime and the control |
| “The noise control produced no detection” | no | three of sixteen tools produced 3.1–5.1σ candidates at different frequencies; the **consensus** produced none |
| “This method is significant at 5σ” | only with a null | name the null and the trials penalty |
| “This is a new astrophysical QPO” | not from this repository alone | needs real data, repetition, independent bands and a physical model |

## 4. Severity guide

- **high** — can change a detection or a headline number.
- **container** — the tool runs only through `qpo/<tool>:latest`; see `docs/UNRESOLVED_ITEMS.md` for the image policy.
- **medium** — changes the error bar, the width or the runtime, but not usually
  the existence of a strong signal.
- **low** — bookkeeping, licensing, reproducibility.

## 5. How to add a caveat

When a tool fails the strong-QPO or noise-control test, add a row here **before**
adding it to the runnable matrix.  The caveat must state what was observed, not
what is assumed:

```text
tool | status | caveat (with the failing source and the observed number) | severity
```

A caveat without evidence is a rumour.  A caveat with a source key and a number
is a result.
