# Roadmap

The current release is a working vertical slice: the detector matrix, a
canonical data contract, a planner, a comparator with a consensus rule,
injection/recovery scoring, phase-resolved spectral timing, an RMF/ARF-aware
spectral fit and a BADMET mass estimator.  The next work is ordered by
scientific value, not by tool count.

## v1.1 — real data and the missing X-ray stack

1. **HEASARC/XSA downloader (implemented for the supported tables).**
   `pipeline/fetch_data.py` has `mast_tess`, `xmm`, `heasarc`
   (`numaster`/`nicermastr`/`xmmmaster`/`swiftmastr` via astroquery) and
   direct-`url` providers, with SHA-256 provenance; the RXTE PCA search uses
   the cached 1,139-observation event-file set.
2. **XSPEC adapter (done).** `powspec` belongs to XRONOS, not XSPEC; the old
   adapter targeted a non-existent command.  XSPEC now runs as `xspec_fit` on
   the official `heasoft:v6.37.1` image; `spectral_fit` (OGIP RMF/ARF forward
   folding) remains the no-HEASoft alternative.
3. **HENDRICS adapter (done).** `qpo/hendrics_pds` runs `HENfspec` on a light
   curve and an event list, parsed into the envelope; upstream MPI is measured,
   the adapter itself is serial (documented caveat).
4. **MaLTPyNT adapter (done, event-only).** `qpo/maltpynt_pds` runs the NuSTAR
   cross-PDS with CALDB on event files and is tested on 60002046002; `MPfspec`
   does not accept the canonical light curve, so it is not a light-curve
   detector.
5. **Upper limits (done).** 90% rms limits at the search frequency, including
   fixed-frequency WWZ/GP via `pipeline/run_fixed_limits.py`.

## v1.2 — time-dependent and phase-resolved QPOs

6. **Phase-resolved spectroscopy (done).** `phase_resolved` +
   `spectral_timing` + `spectral_fit` recover soft/hard rms and the lag through
   a real RMF/ARF.
7. **Spectral timing.** Covariance spectra, energy-dependent lags and rms
   spectra; `stingray`/`pylag` adapters.
8. **Dynamical PDS significance.** Replace the descriptive cell z-score with a
   calibrated false-alarm rate from simulations of the same PSD.
9. **QPO frequency tracking (U43 module tested).** `pipeline/track_analysis.py`
   implements the pre-registered within-epoch fixed-effect model and a
   between-epoch model for single-epoch detections.  On the rebuilt catalogue
   (28 lines in 27 observations; 7 confirmed lines in 6 epochs, all 4U 1608-52;
   21 provisional) the fixed-effect model is untestable (7 rows in 6 epochs →
   zero residual dof).  On the 53 XRONOS 16 s detections (AQLX1/4U1608/4U1636),
   **4U 1636** shows a 3.1σ between-epoch frequency–rate trend (31 epochs,
   0.0506 ± 0.0149 Hz/(c/s), permutation p = 0.0018, drop-highest-rate 3.3σ);
   the pooled source-fixed 53 detections give 2.75σ.  This is a **candidate**
   parallel-track trend, not a confirmed track; product
   `outputs/track_analysis/track.json`.  Power: 3σ threshold 0.0447 Hz/(c/s)
   at 31 epochs; a 0.10 Hz/(c/s) track needs ~6 epochs, 0.05 ~25, 0.02 ~155 at
   the observed rate dispersion.  A state-space/Kalman or wavelet ridge
   estimator for drifting QPOs remains open, to be benchmarked against the
   dynamical PDS.

## v1.3 — AGN and multi-band

10. **EzTao adapter** for CARMA/DRW model comparison.  QhX and BayesPSD were
    removed; QPOEstimation and QPOML are containerised.  BADMET now provides
    the AGN mass layer.
11. **Fermi-LAT ingestion.** Aperture photometry or FSSC light-curve ingestion,
    with exposure and background columns.
12. **TESS ingestion.** `lightkurve` search/download, SAP/PDCSAP selection,
    quality masking, and a window-function artifact.
13. **Multi-band simultaneity.** Align X-ray/optical/radio segments and test
    whether a QPO is coherent across bands; this is the physically interesting
    question and the hardest engineering problem.

## v2.0 — population and automation

14. **Population mode.** Run the planner over the 29-source catalogue, store
    per-source envelopes, and produce a detection-rate/upper-limit table.
15. **ML baseline.** A small reproducible classifier trained on injections
    and evaluated on the noise control.  QPOML is not used (no licence/weights).
16. **GPU path.** Stingray's CUDA histogram for >10⁸ counts; a GPU Lomb-Scargle
    for long TESS baselines.
17. **Container registry.** Publish the heavy images with digests and SBOMs;
    the current release intentionally ships no unverified images.

## Known technical debt

- `Tools/wavelet_morlet` detects the stationary broad QPO via a fitted
  quadratic continuum + Gaussian line (U8 fixed); the smooth-continuum Monte
  Carlo FAP remains a diagnostic and edge/scale effects remain.
- `Tools/gp_celerite` uses a fixed mean and no priors; a hierarchical version
  would be more honest for heterogeneous light curves.
- `Tools/bayes_lorentz` decimates the PDS for speed; the decimation is
  statistically valid (Gamma shape increases) but should be validated against
  the un-decimated fit.
- `pipeline/fetch_data.py` covers the HEASARC tables above but not every
  mission/table; unsupported tables still print a recipe rather than guessing
  a URL.

## What will not be added

- A claim that one tool is universally best.
- A QPO “detector” trained on labels without a noise control.
- A Docker image that is not pinned and tested.
- A number without a source manifest and a command.
