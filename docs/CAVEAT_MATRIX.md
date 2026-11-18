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
| G13 | **Image drift** | medium | `qpo/*:latest` is a local tag.  Image IDs are generated locally; a rebuild can change them. |
| G14 | **Container-only execution** | low | Runtime is `--network none`; a tool that needs a download at analysis time will fail rather than silently fetch data. |
| G15 | **Real-data systematics** | high | TESS gaps/window and XMM GTIs are not astrophysical QPOs; the window test and GTI-aware PDS are necessary but not sufficient. |

## 2. Per-tool caveats

| tool | status | main caveat | severity |
|---|---|---|---|
| `pds_lorentz` | container | requires regular sampling; 16 averaged segments is a default, not a universal choice; a steep red-noise continuum can bias the Lorentzian width | medium |
| `stingray_pds` | container | same sampling requirement; the adapter freezes the continuum before the line fit (profile likelihood); `norm='frac'` needs a correct mean rate | medium |
| `stingray_dynamical` | container | the cell z-score is **descriptive**, not a calibrated significance; it fires at 5.2σ on the pure-noise control; segment/sample choice changes the map | high |
| `astropy_lsp` | container | white-noise null; Baluev FAP assumes independent frequencies; a broad QPO is not a sinusoid | high |
| `pyastronomy_glsp` | container | same white-noise null; O(N·N_f) cost forces a frequency-grid cap; the `freq=` API has a different normalisation from `fbeg/fend` | high |
| `wwz_libwwz` | container | trial factor over time and frequency; decay constant sets the time–frequency trade-off; the χ² null is approximate | medium |
| `wavelet_morlet` | container | scale normalisation and edge effects; a stationary broad QPO is already a PSD feature; the smooth-continuum null is conservative | medium |
| `pdm_phase` | container | assumes phase coherence over the folded baseline; a broad QPO is smeared; aliases/harmonics | high |
| `gp_celerite` | container | kernel choice is an assumption; a QPO kernel can absorb red noise; stationarity; error-bar sensitivity | high |
| `bayes_lorentz` | container | prior-sensitive evidence; PDS decimation for speed; a large Bayes factor is not an astrophysical proof | medium |
| `emd_hht` | container | mode mixing; EEMD noise realisations; the Monte Carlo null is expensive and coarse | high |
| `vmd_qpo` | container | `K` and `alpha` must be chosen; low-frequency trends dominate the energy ranking; the centre frequency is not a detection | high |
| `qpo_estimation` | container | Whittle likelihood on a subsampled PDS; amplitude is in PSD units, not calibrated rms; nested sampling can take minutes | medium |
| `qpoml` | container | upstream has no weights; adapter trains on synthetic injections at runtime and reports a supporting probability, not a detection | high |
| `vmd4qpo` | container | needs a PDS target; the IMF-variance Monte Carlo is only 2.1σ on the strong QPO; it is a decomposition, not an independent detection | high |
| `hendrics_pds` | container | light-curve and event-list paths; event path uses HENreadevents→HENlcurve→HENfspec; CALDB must be mounted via `QPO_CALDB`; serial, despite upstream MPI support | medium |
| `maltpynt_pds` | external | NuSTAR-specific; CALDB and mission event files required; `--nproc` is batch, not intra-object | medium |
| `xspec_powspec` | external | large HEASoft install; needs a PHA/response; XSPEC's `powspec` is not a general periodogram | medium |
| `qpo_estimation` | container | Whittle likelihood on a subsampled PDS; amplitude is in PSD units, not calibrated rms; nested sampling can take minutes | medium |
| `qpoml` | container | upstream has no weights; adapter trains on synthetic injections at runtime and reports a supporting probability, not a detection | high |
| `vmd4qpo` | container | GPL-3.0 upstream cloned at a pinned commit; not vendored; the local `vmd_qpo` is an independent implementation | medium |
| `pylcsim` | container | simulation only; never a detector in the comparison table | low |

GHATS, QhX, BayesPSD were removed from the runnable
matrix; see `docs/UNRESOLVED_ITEMS.md` for the legal/technical reasons.
| `phase_resolved` | container | needs an event list and a known frequency; phase-bin exposure is approximated; a drifting QPO smears the curve | medium |
| `multiband_timing` | container | coherence is not a detection; interpolation can create high-frequency coherence; real simultaneous data are required for a physical lag | medium |
| `spectral_timing` | container | diagnostic, not a detection; PHA files need an RMF/ARF for an XSPEC fit; phase-bin exposure is approximate | medium |

## 3. What may be claimed

| claim | allowed? | qualification |
|---|---|---|
| “A 1.5 Hz QPO is present in the synthetic source” | yes | the injection is known; this validates the pipeline |
| “All tools agree on 1.5 Hz” | no | 9/14 detected; the spread is 0.10 Hz |
| “The best fit is 1.498 Hz” | yes, with context | highest-evidence member; the QPO is broad (Q≈8–16) |
| “Tool X is the best QPO finder” | no | it depends on band, sampling, rms, red noise, runtime and the control |
| “The noise control produced no detection” | no | three of fourteen tools produced 3.3–5.3σ candidates at different frequencies; the **consensus** produced none |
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
