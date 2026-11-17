# QPO methods, 2021–2026

A read-only arXiv sweep (10 queries, 60 results each) produced **162 unique
titles** from 2021-01-01 onward.  This page records the method families that are
relevant to a production timing pipeline and what this repository does with
them.  Titles and years are from the API; no citation is invented.

## Method families and implementation status

| family | representative recent work | status here |
|---|---|---|
| Periodogram pitfalls | “Pitfalls of periodograms: The non-stationarity bias in the analysis of quasi-periodic oscillations” (2021) | **window test + stationarity caveat** in `astropy_lsp`; drifting-QPO tests are in the roadmap |
| Gaussian-process QPO search | “Searching for quasi-periodic oscillations in astrophysical transients using Gaussian processes” (2022); “Search for X-ray Quasi-periodicity of six AGNs using Gaussian Process method” (2023); “Modelling stochastic and quasi-periodic behaviour … GP regression versus PSD” (2024) | `gp_celerite` (DRW vs QPO kernel) is containerised; `QPOEstimation` is external (no licence) |
| Machine learning | “QPOML: A Machine Learning Approach to Detect and Characterize QPOs in X-ray Binaries” (2023) | `QPOML` documented external: no licence and no published weights in the snapshot |
| Wavelets | “Applying wavelet analysis to the X-ray light curves of AGN and quasi-periodic eruptions” (2023); blazar TESS QPO papers (2023–2024) | `wwz_libwwz`, `wavelet_morlet`; `QhX` external (heavy dashboard dependencies) |
| HHT / VMD | “Hilbert–Huang Transform analysis of QPOs in MAXI J1820+070” (2023); “Recovery of high-energy low-frequency QPOs from MAXI J1535-571” (2024); “Phase-resolved QPO Analysis of GX 339-4” (2026, improved VMD) | `emd_hht`, `vmd_qpo`; **`vmd4qpo` upstream containerised** (GPL, pinned commit) |
| Bayesian PSD | QPO evidence papers 2021–2026 | `bayes_lorentz` (dynesty); `BayesPSD` external (older API) |
| Phase-resolved spectroscopy | “Phase-resolved spectroscopy of a QPO in GRS 1915+105 with NICER” (2022); “A phase-resolved view of mHz QPOs in M51 ULX-7” (2025); GX 339-4 (2026) | **`phase_resolved` container**: soft/hard rates, hardness, lag |
| Cross-band / coherence | multi-wavelength blazar and ULX QPO papers; “Complex energy-dependent behaviour of a QPO in GRS 1915+105” (2026) | **`multiband_timing` container**: Welch coherence and lag |
| GRB QPOs | high-frequency QPOs in short GRBs (2025); QPOs in prompt GRB light curves (2025) | not implemented; transient WWZ/wavelet is the natural base |
| Upper limits | QPO searches with non-detections (2021–2026) | **`pipeline/upper_limits.py`** analytic 90% rms limits for PDS tools |

## What was added in this iteration

1. `vmd4qpo` (Qin et al. 2026) containerised at commit
   `b38e16f379ff0a9f79c66a246d604f3162a23934`.  The GPL code is cloned at
   build time, not vendored.
2. `phase_resolved`: phase-folded soft/hard rates, hardness, and lag from an
   event list.
3. `multiband_timing`: cross-band coherence and lag.
4. A spectral-window test in `astropy_lsp`; a window-contaminated peak is not
   counted as a detection.
5. Mission PI calibration and GTI-aware PDS.
6. Analytic upper limits for PDS non-detections.
7. Automated TESS/MAST and XMM-Newton downloads plus an autonomous
   fetch → prepare → plan → run → report loop.

## Gaps that remain

- QPOEstimation (no licence), QPOML (no licence/weights), QhX (heavy
  dependencies), BayesPSD (old API), MaLTPyNT (NuSTAR CALDB), XSPEC (HEASoft
  PHA path), GHATS (ESA download) are not in the runnable matrix.
- No transient/GRB-specific container yet.
- No full spectral-timing layer (covariance/rms spectra, energy-dependent lags
  beyond two bands).
- No real simultaneous multi-band dataset; the multiband layer is validated on
  a synthetic shared-QPO pair.
- Upper limits for uneven-data periodograms (LSP/WWZ) are not implemented.
