# Tool matrix

Every entry was checked against PyPI and/or the upstream repository on
**2026-11-17**.  Versions move; the links and licences are the durable part.
Status legend:

| status | meaning |
|---|---|
| `local` | adapter/source lives in this repo and runs in `qpo/<name>:latest` |
| `reference` | our implementation of a published method, also containerised |
| `docker` | containerised upstream code, image built from `Tools/<name>/` |
| `external` | documented/wired but not a light-curve detector (MaLTPyNT: image built and tested on NuSTAR event files) |
| `simulation` | generates light curves; never a detector in the comparison table |

## 1. Runnable Docker images

| tool | family | bands | sampling | significance | parallel | licence | upstream |
|---|---|---|---|---|---|---|---|
| `pds_lorentz` | Fourier PDS | all | regular | likelihood ratio + ΔBIC | threads | BSD-3 (this repo) | Leahy+1983; Belloni+2002 |
| `stingray_pds` | Fourier PDS | all | regular/events | likelihood ratio + ΔBIC | multiprocessing | MIT | [Stingray 2.3.2](https://github.com/StingraySoftware/stingray) |
| `stingray_dynamical` | time–frequency | X-ray, γ | regular/events | cell z-score (diagnostic) | none | MIT | Stingray 2.3.2 |
| `hendrics_pds` | HENfspec PDS | X-ray | regular/events | likelihood ratio + ΔBIC | none (adapter) | BSD-3 | [HENDRICS 8.5.1](https://github.com/StingraySoftware/HENDRICS) |
| `xronos_pds` | XRONOS powspec PDS | X-ray/γ | regular/events | likelihood ratio + ΔBIC | none (one powspec process) | HEASoft/XRONOS (NASA) | [XRONOS 6.0 / HEASoft 6.37.1](https://heasarc.gsfc.nasa.gov/docs/xanadu/xronos/) |
| `astropy_lsp` | Lomb-Scargle | all | uneven | Baluev FAP + bootstrap | threads | BSD-3 | [astropy 7.2.3](https://github.com/astropy/astropy) |
| `pyastronomy_glsp` | GLSP | optical/IR/radio/γ | uneven | analytic FAP | none | MIT | [PyAstronomy 0.25.0](https://github.com/sczesla/PyAstronomy) |
| `wwz_libwwz` | WWZ | optical/IR/radio/γ | uneven | χ² + trial factor | multiprocessing | Apache-2.0 | [libwwz 1.3.4](https://github.com/isla-uh/libwwz) |
| `wavelet_morlet` | Morlet CWT | all | both | smooth-PSD Monte Carlo | threads | MIT | [PyWavelets 1.10](https://pywavelets.readthedocs.io) |
| `pdm_phase` | PDM | optical/radio/X-ray | uneven | shuffle bootstrap | threads | BSD-3 (this repo) | Stellingwerf 1978 |
| `gp_celerite` | Gaussian process | all | uneven | ΔlnL + ΔBIC | threads | MIT | [celerite2 0.3.3](https://github.com/exoplanet-dev/celerite2) |
| `bayes_lorentz` | nested sampling | X-ray/γ/optical | regular | Bayes factor | multiprocessing | MIT | [dynesty 3.2](https://github.com/joshspeagle/dynesty) |
| `qpo_estimation` | Whittle + bilby | all | regular/events | nested-sampling Bayes factor | multiprocessing | MIT (setup.py) | [QPOEstimation](https://github.com/MoritzThomasHuebner/QPOEstimation) |
| `qpoml` | ML classifier | X-ray | regular/events | cross-validated probability/AUC | none | not declared | [QPOML](https://github.com/thissop/QPOML) |
| `emd_hht` | EMD/HHT | all | both | Monte Carlo IMF variance | threads | Apache-2.0 | [PyEMD 1.10](https://github.com/laszukdawid/PyEMD) |
| `vmd_qpo` | VMD | X-ray/γ/optical | both | Monte Carlo mode proximity | none | BSD-3 (this repo) | Dragomiretskiy & Zosso 2014 |
| `vmd4qpo` | improved VMD | X-ray/γ/optical | both | PDS prefit + IMF-variance Monte Carlo | none | GPL-3.0 upstream | [vmd4qpo](https://github.com/ChynJin/vmd4qpo) (Qin et al. 2026) |
| `phase_resolved` | phase-resolved | X-ray/γ | events | χ² sinusoid vs constant | threads | BSD-3 (this repo) | local phase folding |
| `multiband_timing` | coherence/lag | multi | both | Welch/gapped coherence + phase-randomised null | threads | BSD-3 (this repo) | local Welch CSD/coherence |
| `spectral_timing` | rms/covariance/lag | X-ray/γ | events | diagnostic | threads | BSD-3 (this repo) | local spectral timing |
| `spectral_fit` | RMF/ARF forward fit | X-ray/γ | events | phase-curve χ² | none | BSD-3 (this repo) | OGIP RMF/ARF + Cash 1979 |
| `xspec_fit` | XSPEC/PyXspec spectral fit | X-ray | events | C-statistic / χ² (fit, no detection claim) | none (one serial fit) | HEASoft/XSPEC (NASA) | [XSPEC 13.0.1 / HEASoft 6.37.1](https://heasarc.gsfc.nasa.gov/docs/xspec/) |
| `badmet` | black-hole mass | X-ray/optical/UV/radio | both | MCMC posterior | none | MIT (upstream) | [BADMET v1.0.0](https://github.com/xiaris/BADMET) |
| `archival_timing` | kHz-QPO explorer | X-ray/γ | events | multi-Lorentzian ΔBIC | threads | BSD-3 (this repo) | local + Stingray PDS |
| `maltpynt_pds` | Fourier cross-PDS | X-ray (NuSTAR) | events | dead-time-corrected CPDS + ΔBIC | none for one obs (`--nproc` is batch) | BSD-3 | [MaLTPyNT 2.0.1](https://bitbucket.org/mbachett/maltpynt) |
| `pylcsim` | simulation | X-ray | regular/events | n/a | none | MIT | [PyLCSIM 0.4.0](https://github.com/pabell/pylcsim) |

## 2. Documented literature recipes (not images)

| tool | family | bands | why it matters | install | licence |
|---|---|---|---|---|---|
| `eztao` | GP/DRW | optical/radio | AGN DRW + CARMA | `pip install eztao` (0.5.1) | MIT |
| `redfit` | bias-corrected PDS | radio/γ | uneven-sampling PDS | Fortran source | unclear |
| `pylag` | spectral timing | γ/X-ray | lags and covariance spectra | literature code | varies |

The install recipes are in [`HEAVY_TOOLS.md`](HEAVY_TOOLS.md).  MaLTPyNT **is**
shipped as `qpo/maltpynt_pds` (built by the default light stack and tested on a
NuSTAR event file, 60002046002), but its `MPfspec` does not accept the
canonical light curve; it is the only registered `external` code and is
excluded from the light-curve detector count so the planner never pretends it
ran.  XSPEC is a registry entry (`xspec_fit`) on the official image, not an
external recipe.  GHATS, QhX and BayesPSD were removed; QPOEstimation and QPOML
are containerised (section 1), while EzTao, REDFIT and pyLag are literature-only
entries and are not in the registry.  Every tool in section 1 is built by
`pipeline/runners/build_images.sh` and executed by `docker run --network none`;
the host venv has no analysis dependencies.  The build produces `qpo/base`, 24
light tool images (including `qpo/maltpynt_pds`) and, on demand from the
official `heasoft:v6.37.1` image (HEASoft 6.37.1, XRONOS 6.0, XSPEC 13.0.1),
the two heavy tool images `qpo/xronos_pds` and `qpo/xspec_fit` — 26 tool images
in total, including `qpo/hendrics_pds`, `qpo/vmd4qpo`, `qpo/phase_resolved`,
`qpo/multiband_timing`, `qpo/spectral_timing`, `qpo/spectral_fit` and
`qpo/badmet`.

`powspec` is an XRONOS task, not an XSPEC command; it is containerised as
`qpo/xronos_pds` (on the official `heasoft:v6.37.1` image) with the shared
Lorentzian fit.  XSPEC is a spectral fitter and cannot turn a light curve into a
PDS; `qpo/xspec_fit` now runs it on a PHA plus response in the same official
image, and `qpo/spectral_fit` supplies the RMF/ARF-aware phase-spectrum fit
without HEASoft.  The retired XSPEC periodogram placeholder is gone (U34).

## 3. Which tool for which band?

| band | first choice | cross-checks | avoid / caveat |
|---|---|---|---|
| **X-ray** (NICER, XMM, NuSTAR, RXTE, HXMT) | `stingray_pds`, `pds_lorentz`, `bayes_lorentz` | `gp_celerite`, `stingray_dynamical`, XSPEC | LSP/WWZ only after accounting for red noise; PDM needs a coherent signal |
| **gamma-ray** (Fermi-LAT, GRB) | `astropy_lsp`, `wwz_libwwz` | `gp_celerite`, `pyastronomy_glsp` | PDS only for continuous/regular data; LAT light curves are uneven |
| **optical/UV** (TESS, Kepler, ground) | `astropy_lsp`, `gp_celerite` | `wwz_libwwz`, `pyastronomy_glsp`, `pdm_phase` | red noise and window aliases dominate; use GP for DRW |
| **IR** (WISE, Spitzer) | `astropy_lsp`, `gp_celerite` | `wwz_libwwz` | sparse sampling; long baselines needed for mHz |
| **radio/sub-mm** (OVRO, Metsähovi, ALMA) | `astropy_lsp`, `wwz_libwwz` | `gp_celerite`, `pdm_phase` | uneven sampling; interstellar scintillation mimics QPOs |

No method is “best” in every band.  The planner encodes the sampling and
baseline constraints; the band table above encodes the community practice.

## 4. Which tool for which object class?

| class | typical QPO | recommended | notes |
|---|---|---|---|
| AGN (NLS1/Seyfert) | 10⁻⁵–10⁻³ Hz (X-ray), days–years (optical/radio) | PDS + Bayes for X-ray; LSP/WWZ/GP for optical/radio | red noise is the dominant systematic; a single epoch is not enough |
| stellar-mass BH LMXB | 0.1–30 Hz type-C, 0.01–1 Hz type-B/A | Stingray PDS, dynamical PDS, phase-resolved | QPO frequency tracks spectral state; use state-resolved segments |
| NS LMXB (atoll/Z) | 5–60 Hz (normal branch), 300–1200 Hz (kHz) | PDS with fine bins, XSPEC | kHz QPOs need sub-ms bins and barycentric correction |
| HMXB | 0.001–1 Hz, plus pulsations | PDS, GP | pulse periods can dominate; remove the pulse first |
| ULX | 0.01–0.2 Hz (mHz) | PDS on long XMM/NuSTAR exposures | low count rates; Poisson noise and background systematics |
| HLX | mHz, often undetected | Bayesian PDS/GP | sparse data; report upper limits, not only detections |
| GRB | 0.01–10 Hz in prompt/afterglow | time-localised WWZ/wavelet, LSP | short baselines; trial factor is severe |

## 5. Parallelisation, honestly

“Parallelisation” in the QPO literature usually means **batch** processing of
many observations, not speeding up one object.  The distinction matters for
benchmarks:

| tool | intra-object parallel? | mechanism | notes |
|---|---|---|---|
| `stingray_pds` | yes | multiprocessing over Bartlett segments | also a CUDA histogram path for huge event lists |
| `stingray_dynamical` | no | — | segment loop is serial in this adapter |
| `pds_lorentz` | no | NumPy/BLAS | 16 averaged segments, one fit |
| `bayes_lorentz` | yes (dynesty pool) | multiprocessing | the adapter uses a serial pool by default for reproducibility |
| `hendrics_pds` | no in this adapter | HENfspec serial; HENparfspec offers MPI | container |
| `xronos_pds` | no | one XRONOS `powspec` process; fit is the shared MLE | container (`heasoft:v6.37.1`) |
| `xspec_fit` | no | one serial PyXspec fit | container (`heasoft:v6.37.1`) |
| `maltpynt_pds` | no for one observation | `--nproc` is batch across files | container (event-only) |
| `wwz_libwwz` | yes | joblib over time shifts | `parallel: true` |
| `vmd4qpo` | no | PDS prefit + upstream VMD | container |
| `phase_resolved` | no | two-band phase folding | container |
| `multiband_timing` | no | Welch coherence | container |
| `spectral_timing` | no | rms/covariance/lag | container |
| `libwwz` / `wavelet_morlet` / `pdm_phase` | no/threads | NumPy | the adapter caps threads via `OMP_NUM_THREADS` |
| `gp_celerite` | no | celerite2 O(N) solver | no multi-core path in the adapter |
| `vmd_qpo` | no | NumPy ADMM | K modes, serial |

The runner records `threads`, `intra_object_parallel` and wall time, so a
runtime comparison is not confounded by a hidden thread budget.

## 6. Verification evidence

The metadata below was read from PyPI's JSON API and the GitHub repository
pages, not from memory:

- **QPOEstimation** pinned commit `ba3a75f`, MIT declared in `setup.py`.
- **QPOML** pinned commit `9331c5c`, no licence file; image is local research use.
- **Stingray** 2.3.2, MIT, `pip install stingray`, repository
  `StingraySoftware/stingray`.
- **HENDRICS** 8.5.1, BSD-3, `pip install hendrics`.
- **MaLTPyNT** 2.0.1, BSD, `pip install maltpynt`, Bitbucket `mbachett/maltpynt`.
  Image `qpo/maltpynt_pds` (Python 3.11) is built by the light stack; event-only.
- **astropy** 7.2.3, BSD-3; `astropy.timeseries.LombScargle`.
- **PyAstronomy** 0.25.0, MIT; `pyTiming.pyPeriod.Gls` requires a `TimeSeries`.
- **libwwz** 1.3.4, Apache-2.0; `wwt` returns `(tau, freq, wwz, amp, coef, neff)`.
- **celerite2** 0.3.3, MIT; `RealTerm` + `ComplexTerm` kernels.
- **dynesty** 3.2.0, MIT; `NestedSampler` API.
- **PyEMD (EMD-signal)** 1.10.0, Apache-2.0.
- **PyWavelets** 1.10.0, MIT.
- **PyLCSIM** 0.4.0, MIT.
- **vmd4qpo** GPL-3.0, `ChynJin/vmd4qpo`; the local `vmd_qpo` is an independent
  BSD implementation of the published algorithm, not a copy.
- **XRONOS 6.0** / **XSPEC 13.0.1**, HEASoft 6.37.1 official Docker kit from the
  HEASARC channel (no account); `powspec 1.0 (xronos6.0)` and
  `XSPEC version: 13.0.1` verified inside `heasoft:v6.37.1` at build time.
- **XSPEC** 13.0.1 (HEASoft 6.37.1), NASA.  `qpo/xspec_fit` on the net RXTE
  PCA spectrum of 3C 120 (`work/heasoft/3c120_net.pha`, s2-b2, 9,808 s) +
  `work/heasoft/stdprod.rsp`, `chi`, 3-10 keV: `tbabs*(powerlaw+gaussian)` at
  **18.47/21 dof (25 bins, chi-square p = 0.62)**, nH = 1.05e22 cm^-2,
  Gamma = 1.707, EW(Fe K-alpha) = 103 eV; 3-20 keV: 67.69/48 (p = 0.032).
  The statistically best empirical description of 3-20 keV is
  `tbabs*(cutoffpl+gaussian)` (38.86/47, p = 0.795, HighECut = 17.8 (+3.5/-2.8)
  keV, AIC/BIC 48.86/58.61); M2 remains the best of the physical
  absorbed-powerlaw set M0-M3 (AIC/BIC 75.69/83.49).  Compton reflection is
  excluded (profiled pexrav rel_refl = 0, 57.94/48, 90% upper limit 0.0560).
  The old "cstat 39,275.8 / PhoIndex 0.5160" was the PCA **background**
  (`b2.pha`) and an invalid statistic; the tool now auto-selects `chi` for
  `POISSERR = False` data.

If a URL or version moves, update this table and the registry together.

## 7. Acceptance rules for a new tool

A tool is added to the runnable matrix only if it has:

1. a public, verifiable source and licence;
2. a pinned install (venv or Docker) that actually runs on this repository's
   canonical light curve;
3. a real or synthetic test with a known injected QPO;
4. a filled `qpo_summary.json` envelope and a caveat entry;
5. a pure-noise control run showing what its false positives look like.

A tool that fails (3) or (5) is still useful as a documented comparison point,
but it is marked `external` or given a caveat that says so.
