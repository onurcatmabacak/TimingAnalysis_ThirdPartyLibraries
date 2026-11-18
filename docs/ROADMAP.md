# Roadmap

The current release is a working vertical slice: 16 containerised detectors, a
canonical data contract, a planner, a comparator with a consensus rule,
injection/recovery scoring, phase-resolved spectral timing, an RMF/ARF-aware
spectral fit and a BADMET mass estimator.  The next work is ordered by
scientific value, not by tool count.

## v1.1 — real data and the missing X-ray stack

1. **HEASARC/XSA downloader.** Implement mission-specific queries for
   `nicermastr`, `xmmmaster`, `numaster`, `xtemaster` and `swiftxrt`, with
   product selection and SHA-256 provenance.  The current `fetch_data.py`
   deliberately refuses to guess URLs.
2. **XSPEC adapter (blocked).** HEASoft/XSPEC 13.0.0 has no `powspec`; a newer
   HEASoft build is required.  The capability is covered by `spectral_fit`
   (OGIP RMF/ARF forward folding), which does not need XSPEC.
3. **HENDRICS adapter.** `HENfspec` on an event list, parsed into the envelope;
   MPI segment parallelisation measured, not assumed.
4. **MaLTPyNT adapter.** NuSTAR cross-PDS with CALDB; the dead-time correction
   is the reason to include it.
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
9. **QPO frequency tracking.** A state-space/Kalman or wavelet ridge estimator
   for drifting QPOs, benchmarked against the dynamical PDS.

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

14. **Population mode.** Run the planner over the 30-source catalogue, store
    per-source envelopes, and produce a detection-rate/upper-limit table.
15. **ML baseline.** A small reproducible classifier trained on injections
    and evaluated on the noise control.  QPOML is not used (no licence/weights).
16. **GPU path.** Stingray's CUDA histogram for >10⁸ counts; a GPU Lomb-Scargle
    for long TESS baselines.
17. **Container registry.** Publish the heavy images with digests and SBOMs;
    the current release intentionally ships no unverified images.

## Known technical debt

- `Tools/wavelet_morlet` uses a conservative smooth-continuum null; a
  red-noise-calibrated version is needed before it can claim a detection.
- `Tools/gp_celerite` uses a fixed mean and no priors; a hierarchical version
  would be more honest for heterogeneous light curves.
- `Tools/bayes_lorentz` decimates the PDS for speed; the decimation is
  statistically valid (Gamma shape increases) but should be validated against
  the un-decimated fit.
- `pipeline/ingest.py` does not yet convert PI to energy without `EBOUNDS`;
  add mission adapters.
- `pipeline/fetch_data.py` automates only direct URLs; archive queries are
  recipes.

## What will not be added

- A claim that one tool is universally best.
- A QPO “detector” trained on labels without a noise control.
- A Docker image that is not pinned and tested.
- A number without a source manifest and a command.
