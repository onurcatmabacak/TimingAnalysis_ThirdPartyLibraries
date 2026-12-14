# Unresolved items

Working list of problems that prevent the repository from being a fully
production-grade, containerised QPO framework.  Items close only with a command
and a result.

Status: **open**, **in progress**, **fixed**, **caveated** (documented method
limitation, not a container bug), **blocked** (upstream or access),
**archived** (closed for this round with a rationale; see the archive at the
end of this file).

| id | problem | impact | status |
|---|---|---|---|
| U1 | Tools ran in the host venv | results depended on the host | **fixed** |
| U2 | No base image or per-tool Dockerfiles | containerisation was a claim | **fixed** |
| U3 | Planner checked Python imports, not images | could recommend a tool that could not run | **fixed** |
| U4 | Heavy codes are external recipes | matrix narrower than literature | **in progress** (archived 2026-12-02) |
| U5 | Committed outputs came from the host venv | not reproducible | **fixed** |
| U6 | No image digest/provenance record | image drift invisible | **fixed** |
| U7 | Physics-intern used `deepseek-v4-pro` and stopped before `ANSWER.md` | no final method answer | **fixed** |
| U8 | `wavelet_morlet` does not detect the stationary broad QPO | one family missing | **fixed** |
| U9 | `emd_hht`, `vmd_qpo`, `pdm_phase` fail on the broad QPO | three non-detections | **partially fixed** (frequencies recovered; significance caveated; archived 2026-12-02) |
| U10 | `gp_celerite` peaks 0.005 Hz off | GP numbers caveated | **caveated** (0.3%, inside FWHM) (archived 2026-12-02) |
| U11 | `bayes_lorentz` rms posterior 0.066 vs injected 0.15 | amplitude not validated | **fixed** (MLE rms 0.132) |
| U12 | No upper limits | sparse-source results incomplete | **fixed** (PDS/LSP/WWZ/GP/Bayes, plus a fixed-frequency fallback for every detector) |
| U13 | PI→energy skipped without `EBOUNDS` | wrong photon selection | **fixed** |
| U14 | Archive downloads were recipes | no one-command real dataset | **fixed for TESS/XMM; HEASARC generic open** (archived 2026-12-02) |
| U15 | No CI builds/smoke tests | Docker regressions | **fixed** (`.github/workflows/ci.yml`) |
| U16 | No shared harness for external tools | adapters can drift | **fixed** (`run_tool_docker.sh`; only MaLTPyNT has a documented event-staging path) |
| U17 | Mixed host/container products | provenance ambiguous | **fixed** |
| U18 | Consensus mean vs reference frequency | can quote the wrong one | **fixed** (both are reported) |
| U19 | No phase-resolved/spectral timing | QPO physics stops at frequency | **fixed** (phase + spectral timing + RMF/ARF fit) |
| U20 | No multi-band layer | cross-band claims unsupported | **fixed** (coherence/lag + real PN/OM pair) |
| U21 | Build needs network, runtime `--network none` | build/run differ | **fixed** (documented) |
| U22 | `stingray_pds`/`pds_lorentz` share fitting code | not fully independent | **caveated** (archived 2026-12-02) |
| U23 | HENDRICS adapter only used the light-curve path | event-list/CALDB reductions missing | **fixed (event path); CALDB mount supported, not shipped** |
| U24 | Images 1.1–1.3 GB and local only | no registry pull | **fixed for push path** (`push_images.sh`; no public push without credentials) (archived 2026-12-02) |
| U25 | Absolute `--config` silently ignored | wrong defaults | **fixed** |
| U26 | HENDRICS uses pickle (no NetCDF) | product format differs | **caveated** (archived 2026-12-02) |
| U27 | Base tag not digest-pinned | rebuild drift | **fixed** (`python:3.12-slim-bookworm@sha256:935c…`) |
| U28 | TESS window/systematics mimic QPOs | false positives | **partially fixed** (window flag) |
| U29 | `bayes_lorentz` does not support gapped PDS | X-ray gapped evidence missing | **fixed** |
| U30 | `vmd4qpo` is a decomposition, not an independent detection | cannot create consensus alone | **caveated** (archived 2026-12-02) |
| U31 | Phase-bin exposure approximated as GTI/n_bins | biased phase rates for short/gappy data | **fixed** |
| U32 | Fixed-frequency upper limits for WWZ/GP | TESS/radio non-detections lack a fixed-frequency line limit | **fixed** (`pipeline/run_fixed_limits.py`; docs updated) |
| U33 | Multiband real test is same-instrument soft/hard | no multi-instrument simultaneous lag | **fixed as a capability**: gapped PN+OM-fast analysis of Mrk 766, 3C 120 and 1ES 1028+511 (34/211/151 segments) gives null results; RE J1034 is a labelled 99% candidate |
| U34 | The retired XSPEC placeholder targeted a non-existent XSPEC command | adapter cannot run as designed | **containerised** (2026-12-02): XSPEC 13.0.1 runs as `qpo/xspec_fit` on the official `heasoft:v6.37.1` image (PHA + response, real fit); XRONOS `powspec` is `qpo/xronos_pds`; `spectral_fit` is the no-HEASoft forward-folding alternative |
| U35 | BADMET had no timing-pipeline integration | AGN mass not available | **fixed** (`qpo/badmet` + 1000-row mock calibration) |
| U36 | No high-time-resolution archival event tool | kHz QPOs / RXTE PCA / NICER events unsupported | **fixed** (`qpo/archival_timing`, 600/900 Hz synthetic recovery, four real NS LMXBs) |
| U37 | Aql X-1 1997-03-01 burst QPO not reproduced | one paper result missing | **fixed** (recovered from public PPS: PRE 814.2 Hz ≈7σ, POST 772.6 Hz ≈4σ, drift 41.6±1.2 Hz; EDF not needed) (archived 2026-12-02) |
| U38 | 4U 1636-53 810 Hz candidate not confirmed at 1–128 s | circular fixed-frequency fit | **withdrawn (2026-12-03)** after the frequency-shift look-elsewhere: the 844–848 Hz excess is real in PHA>8 (6 episodes, coadded ΔBIC 909, Q=71, rms 9.7 %) but the corrected episode count is p=0.036 all-energy (2.1σ) / p=0.005 PHA>8 (2.8σ, 196-trial floor), below 3σ; the earlier p≈0.008 was a single-window surrogate. 810 Hz remains withdrawn (archived) |
| U39 | No shift-and-add / twin-Lorentzian stage | paper-style twin kHz peaks not fully reproduced | **fixed** (sign, equal weights, band-sliced likelihood, twin stage, `sigma_f` gate; 627 Hz artefact gone) |
| U40 | No enforced state selection (rate/hardness) | weak QPOs diluted by non-QPO states | **fixed** (rate/hardness metrics + `--min-rate`) |
| U41 | Multiscale rms overestimated by local continuum | scale table rms not publication-grade | **fixed** (canonical fitted-Lorentzian rms; `sqrt(k)` decimation, median continuum and ±1 % band corrected) |
| U42 | Full 1–8192 s multiscale run only on candidate observations for 1608/1636 | incomplete scale comparison | **fixed** (full 180-obs 4U 1728-34 run, 171 with scales, 0 errors; candidate long scales; comparison regenerated) |
| U43 | Parallel-track catalogue only 30 candidate windows | cannot map tracks yet | **fixed** (57-row catalogue, edge fits rejected, 4U1728 and 2 broad-line rows provisional, 3 vetted XRONOS survey rows added as `xronos_provisional`; tested track module finds no supported track — data-limited) (archived 2026-12-02) |
| U44 | Multiscale barycenter GTIs discarded; PPS survey used PCU4 only | binned rates/PDS biased; survey vs multiscale confounded | **fixed in code** (GTIs kept; `--event-bit` default 0); products re-run |
| U46 | Broad-line fit ΔBIC invalid for averaged PDS (m>1) | wrong ΔBIC in coadd fits | **fixed** (Gamma constants in `_fit_lorentzian`, 6 broad-line tests; m=1 scan unaffected) |
| U45 | Archival free scan blind to broad lines (single seed + 7-iteration `_fit`) | broad kHz QPOs undercounted | **fixed for the fitting; one new candidate in the full 4U1728 scan** (`pipeline/broadline.py` + `broadline_scan.py`; 180 obs/3,270 windows; 30042-03-02-00 711.27 Hz, 7/27 windows, dBIC 22, confirmed genuine (orbit dBIC +133; parameters band-edge-biased); the 871.9/871.3/739.7 rows de-duped as drift; one 4U1636 817 Hz provisional row; all 1,139 survey windows are now covered by the XRONOS 6.0 official-container survey, 2026-12-01 — 16 s windows, 17 recovered-known, 46 new candidates; 256 s seeding **fixed/validated on 2026-12-02** (`qpo_seeds` + `broad_excess` seeds for df<0.05 Hz; tests; 256 s validation 8/8 + 11/11; 16 s path bit-identical) |

## U38–U43 resolution (2026-11-29)

Five read-only reviews found that most of the remaining gaps were estimator or
bookkeeping defects, not missing data:

- **U38 (844 Hz, candidate).** The 810 Hz fit was circular (fixed band,
  seeded at 810 Hz; the two windows are 512 s apart) and is withdrawn.  The
  844.1 Hz candidate is **real but broad and transient**: with proper
  multi-seed fit gives **ΔBIC +42.74 at 846.88 Hz** (Q=51.7, rms 7.5 %),
  matching the 2 Hz f0 profile maximum (846 Hz, +40.9); the legacy `_fit`
  stops after 7 L-BFGS iterations (fixed in `pipeline/broadline.py`); 16/156
  256 s
  windows of 40028-01-09-00 exceed +15 with centres 840–852 Hz, and a
  Poisson null gives **p≈0.008** (null max −13.4 vs observed +45.5).  It is
  energy-dependent (PHA>8 +23.0, PHA≤8 −21.6), rms 6.5–7.6 %, Q≈50.
  60032-05-17-00 shows no 844 feature (max +4.1), so 871.5 Hz is rejected as
  weak.  The earlier "drop" came from a free scan whose single seed started
  32 Hz off the line with rms≈0.007 and converged to the parameter-penalty
  floor; the archival free scan needs multi-seed/broad-line initialization
  (follow-up).  The PCU caveat does not apply here: in 40028 the PCU4 bit is
  never set, so the fixed-844 ΔBIC 46 is already all-PCU.
- **U39 (627 Hz, fixed).** The shift sign was inverted (`2*f0 - ref`) and
  `np.nanmean([acc, p])` weighted the last segment at 50 %.  With equal weights
  and the correct sign the same 10 segments give 814.2 Hz.  More importantly,
  at per-segment S/N ~ 1 the shift-and-add is self-fulfilling (forcing any
  reference produces a line there), so the stage is gated on
  `sigma_f <= 0.25 FWHM`; 20083-01-04-00 reports `gated_off`.  The corrected
  short-scale coadd (barycentre/GTI bug fixed, U44) gives a coherent
  **841.0–843.6 Hz** line (1–8 s, Q≈20, ΔBIC 114–127), so the 842 Hz
  frequency is confirmed; the earlier 813.8 Hz "excess" was a binning
  artefact.  The twin stage now runs when the gate passes.
- **U41 (rms, fixed).** Decimation summed instead of averaged (rms `sqrt(k)`
  high, k = 3–52), the continuum was the window median and the integration
  band was ±1 % of `f0` (~28 % of a Q=23 line).  The canonical estimator is
  the fitted Lorentzian rms; 4U 1608-52 854 Hz is 7.0 ± 0.4 % (≈7.5 % after
  dead-time/background).
- **U42 (coverage).** The stored 512–8192 s comparison was derived-only and its
  source artifacts had been overwritten.  The runner now caches every orbit
  file, validates cached FITS, writes per-obsid checkpoints and merges
  atomically; `_bin` is O(live bins).  The corrected 512–8192 s 4U 1728-34
  run is complete (180 observations, all with scales, 0 errors): 512 s 1
  candidate (893 Hz), 1024 s 1 (745 Hz), 2048 s 2 (745–902 Hz), 4096/8192
  none.  The 4U 1608-52 / 4U 1636-53 candidate products are also corrected;
  their long-scale rows are in the scale table.
- **U43 (catalogue).** 30 → 57 rows: 2 Aql X-1 100 Hz boundary/pedestal fits
  rejected (rms pinned at 2.0), 4U 1728-34 841 Hz added as provisional,
  Aql coadded lines marked provisional, and the three vetted XRONOS survey
  features added as `xronos_provisional` (4U 1608-52 30062-02-01-00 658.52 Hz;
  4U 1636-53 60032-01-05-00 747.69 Hz and 60032-01-24-00 775.40 Hz; 16 s
  windows, `method = xronos_pds_survey`, host-side forced-seed/off-line/
  two-Lorentzian/energy-band vetting).  3 rows remain rejected.
  `pipeline/track_analysis.py` now fits the fixed-effects parallel-track
  model with a within-epoch block-permutation null: **no track is supported**
  (primary 1.85σ, drop-leverage 1.56σ, non-overlapping 2.41σ; the
  survey-only 3.08σ is driven by one epoch).  The power table needs ~19–21
  epochs at the 70 c/s survey lever (or ~3 epochs at the full 174 c/s lever)
  for a 0.10 Hz/(c/s) track.  U43 is data-limited, not code-limited.

## U44 — multiscale binning and PCU selection (fixed in code)

`pipeline/multiscale_survey.py` called `t, _, _ = barycenter_linear(...)`,
discarding the shifted GTIs, then binned the barycentred times against the
original GTIs.  The c0 offset (hundreds of seconds) put events outside the
GTIs and zero-filled bins; the 850–854 Hz Aql candidate moved by ~2 Hz and
its dBIC by 30.  Fixed by keeping the returned GTIs.

Separately, `pipeline/survey_rxte.py` defaulted `--event-bit 1`, which for
PPS `SE` files selects the PCU-field MSB (PCU4 only), while the multiscale
scan used bit 0 (good flag, all PCUs).  The survey default is now 0.  Existing
256 s products and the catalogue rows derived from them are PCU4-only; the
Aql short-segment numbers above use all PCUs.  The Aql and 4U 1728-34
products are re-run; the 4U 1608-52 / 4U 1636-53 products still need the
re-run.

## U45 — broad-line blindness in the archival free scan (fixed in module)

`_find_seeds` takes the 3-bin smoothed argmax, which for a broad line
(FWHM ≫ 3 bins) is a one-bin noise spike; the seed rms from the peak height
is ~30× too low, and the legacy `_fit` stops after 7 L-BFGS iterations
anyway.  For the 4U 1636-53 844 Hz window this gave ΔBIC −34.3 (legacy) vs
**+42.7** with `pipeline/broadline.py` (846.9 Hz, Q=51.7, rms 7.5 %).  On
98 survey windows the legacy scan found 0 lines, the new one 6 (3 broad, in
60032-01-12-00 at 810–840 Hz), with 0/25 false positives.  The all-PCU
re-run gives the same 6.  The bright-sample scan (`pipeline/broadline_scan.py`, 24 observations,
424 windows) confirms the known lines; the three apparent new 4U1728 rows are
**not independent**.  In 20083-01-04-02 the 871.9 Hz component drifts
842→872 Hz across the observation (r=0.83 with count rate) and a
two-Lorentzian fit at 256 s is rejected (ΔBIC −21.2; −11.9 with an
independent optimizer), so it is the high-frequency end of the known 853 Hz
line.  The 871.3 and 739.7 Hz rows are the same effect.  The catalogue
de-duplicates broad-line rows within 4 % and re-clusters them per
observation; the only survivor is one `broadline_provisional` row at
817.4 Hz in 60032-01-12-00, plus one from the full 180-observation
4U1728 scan (3 270 windows): 30042-03-02-00 at 711.27 Hz (7/27 windows,
ΔBIC 22.3, Q=55, rms 9.7 %, broad).  The 853 Hz row's Q=20 is seed-frozen;
the exact MLE gives Q≈35–40 / rms 7.0–7.5 % for the drift envelope.  The
multi-seed fix still matters: it recovers the 4U 1636-53 844 Hz line that
the legacy single seed missed (ΔBIC −34.3 → +42.7).

The 711.27 Hz row is **genuine**: a 4×256 s episode fit gives f0=710.4 Hz,
Q=76.9, rms 8.4 %, ΔBIC +128 (2L not preferred, −30.9); the whole-orbit
envelope gives f0=702.3 Hz, Q=24.8, rms 9.1 %, ΔBIC +132.9, surrogate FAP
<5×10⁻⁴, E(685–725)=13.4σ (100 surrogate orbits max 3.1σ).  It is present
in PHA 0–8 and 8–18 keV and all five PCUs, recurs in 10/173 4U1728
observations (this one strongest, 10.4σ), and drifts 678–713 Hz (r=0.61
with rate).  The catalogue 711.27/Q55/rms 9.7 % is band-edge-biased (scan
fmin=700 Hz); use f0≈702 Hz, Q≈25, rms≈9.1 %.  Coverage caveat: only
180/352 event files are cached, so the 3 270-window scan is one orbit per
observation.  The remaining 1 139 other-source survey windows still need
event files.

**Survey complete (2026-12-01).**  The missing event files are no longer a
blocker: `pipeline/xronos_survey.py` fetched the full cached event set and ran
XRONOS 6.0 `powspec` from the **official `heasoft:v6.37.1`** container once per
observation — 1,139 observations across the four sources (324 Aql X-1,
367 4U 1608-52, 268 4U 1636-53, 180 4U 1728-34), every envelope `status = ok`
and no error rows.  The survey ran with 16 s windows (`nbint = 32768`,
`dt = 1/2048` s) after a window-length scan showed the 256 s variant could not
pass the 838.8 Hz gateway before the seed patch (see below); `pipeline/xronos_survey_aggregate.py`
clusters the 63 single-epoch detections into 25 families no wider than 3 %,
recovers **17 of the 28** catalogue rows within 2 % at 0.00–0.57 % frequency
(8/8 for 4U 1728-34, 4/11 Aql X-1, 3/6 4U 1608-52, 2/3 4U 1636-53) and lists
46 new candidates; the detections that sit >3 % outside every known family were
vetted on the host (forced-seed Lorentzian, 25-trial off-line null,
two-Lorentzian vs the nearest known line, PHA 0–8/8–18/18–36 keV repeats) and the
verdicts are recorded in `outputs/xronos_survey/analysis.md`.

**256 s seeding fixed and validated (2026-12-02).**  `pipeline/statistics.fit_qpo_psd`
now accepts explicit `qpo_seeds` (f0, Q, rms) starting points appended after the
historical residual-bin seeds; `Tools/xronos_pds/run.py::analyse_pds` passes the
top `pipeline.broadline.broad_excess` seeds with SNR >= 5 when the PDS is fine
(`df = median(diff(freq)) < 0.05 Hz`).  Two synthetic regressions in
`tests/test_xronos_pds.py` cover the fine-df broad line (old seeds ΔBIC -33.7 /
not detected; new seeds detected at ΔBIC > 50) and the bit-identical coarse path.
Real 256 s smoke on 20083-01-04-00: **838.893 Hz, ΔBIC +166.9** (was -33.7);
16 s regression unchanged (838.801 Hz / ΔBIC +197.31).  256 s validation
(`configs/xronos_survey/256s/`, products `outputs/xronos_survey_256s/`):
4U 1728-34 **8/8** catalogue lines recovered (ΔBIC 45.9–261.4; 175/180 ok,
5 observations shorter than one 256 s window skipped) and **11/11** previously
unconfirmed catalogue rows confirmed at 256 s (ΔBIC 15.2–235.3).  The 16 s
survey remains the catalogue source; the 256 s pass is validation only and does
not change the catalogue.  Products:
`outputs/xronos_survey/<source>/survey.json`,
`outputs/xronos_survey/{analysis,comparison}.md`.

## U46 — broad-line ΔBIC invalid for m>1 (fixed)

`_fit_lorentzian` omitted the Gamma(shape=m) constants that
`statistics.psd_loglike` carries, so `fit_broad_line`'s ΔBIC was wrong for
coadded PDS (m>1; a spurious 2.19×10⁶ was reproduced).  The scan uses m=1,
which is unaffected.  Fixed by computing the nll with `psd_loglike`; test
`test_mle_nll_matches_gamma_loglike_for_averaged_segments`.

## U37 — Aql X-1 burst (recovered 2026-11-30)

The persistent 813→776 Hz QPO is **recovered from the public FS37/SE1 event
files**: PRE **814.24 ± 0.95 Hz** (~7σ after look-elsewhere), POST
**772.60 ± 0.69 Hz** (~4σ; marginal alone, accepted as the predicted
counterpart), drift **41.6 ± 1.2 Hz** vs the published 37 ± 5.  The earlier
null was a 1.7–2.0σ window/sensitivity limit (96–100 s windows), not
evidence of absence.  The EDF is not public and not needed: the peak-second
truncation was onboard (event-mode data exceeded the PCA–spacecraft
bandwidth).  The FS3f burst catcher also recovers the published 549 Hz NCO
(chirp 0.14 Hz/s), and its 549.5 Hz feature is not an alias.  See
[`EDF_ACCESS.md`](EDF_ACCESS.md) and [`AQL_BURST.md`](AQL_BURST.md).

## U4 / U34 — external codes and the XSPEC status

Containerised: **HENDRICS**, **vmd4qpo**, **QPOEstimation**, **QPOML**,
**MaLTPyNT** (event adapter) and now **BADMET**.

| tool | concrete status |
|---|---|
| MaLTPyNT | tested NuSTAR event adapter (60002046002: 5.0 Hz, ΔBIC 459); needs a CALDB mount and an event file |
| XSPEC | **containerised**: `powspec` is an XRONOS task, not XSPEC; the old `XSPEC> powspec` recipe was invalid. HEASoft is free (no membership) and ships XRONOS + XSPEC 13.0.1. `qpo/xspec_fit` runs a real PyXspec fit on a PHA plus RMF/ARF in the official `heasoft:v6.37.1` image, now with statistic auto-selection. 3C 120 (net s2-b2 spectrum): `tbabs*(powerlaw+gaussian)`, chi2/dof = 18.47/21, null 0.62 (3-10 keV), nH = 1.05e22, Gamma = 1.707, EW = 103 eV; 3-20 keV 67.69/48 (null 0.032). The earlier "cstat 39,275.8, PhoIndex 0.5160" was the PCA background (`b2.pha`) fitted with a statistic invalid for `POISSERR=False`; that diagnostic is retained in `configs/xspec_fit/diagnostic_background_b2.json`. `qpo/spectral_fit` remains the no-HEASoft RMF/ARF forward-folding alternative. No XSPEC number is fabricated. |

### Removed from the runnable matrix

| code | reason |
|---|---|
| GHATS | ESA registration, non-redistributable source; cannot be built reproducibly |
| QhX | heavy dashboard dependencies (panel/dask/hvplot); no stable single-light-curve API in the snapshot |
| BayesPSD | Python-2-era API; superseded by the tested `bayes_lorentz` |

The registry now has **26 tools**: 17 detectors + simulator + phase + multiband
+ spectral timing + RMF/ARF spectral fit + XSPEC spectral fit + BADMET +
archival timing, plus the
tested MaLTPyNT event adapter (the only registered external tool).
`plan_analysis` never recommends an external tool.

## U8 — wavelet (fixed)

The old Monte Carlo null generated surrogates from the *wavelet* global
spectrum and fed that into a Fourier amplitude, mixing two normalisations; the
surrogates were far too strong.  The detection statistic is now a quadratic
continuum + Gaussian-line fit to the global wavelet spectrum in the search band:

* `SYNTH_QPO_X-ray`: **1.556 Hz**, ΔBIC **9113**, 37σ;
* the Monte Carlo FAP is still written as `fap_mc` for cross-checking.

## U9 — EMD/VMD/PDM (partially fixed)

| tool | before | after |
|---|---|---|
| `emd_hht` | 3.421 Hz | **1.532 Hz** (IMF FFT peak + smooth-continuum EEMD null; ~2σ) |
| `vmd_qpo` | 0.148 Hz | **1.463 Hz** (in-band power ranking, K=6; ~1.3σ) |
| `pdm_phase` | 3.534 Hz | **1.475 Hz** (dip fit; the broad-QPO dip is still <3σ) |

The remaining issue is significance, not frequency: a Q≈8 QPO is only coherent
for ~2 s, so a 20 ks phase dispersion is diluted.  This is documented rather
than forced; PDS/LSP/Bayes remain the detection methods for broad QPOs.

## U11 — Bayes amplitude (fixed)

The old summary applied the log-uniform rms prior transform twice and measured
the line on a decimated PDS.  The reported rms is now the undecimated
maximum-likelihood value:

* `SYNTH_QPO_X-ray`: **rms 0.132** vs injected **0.15**, f0 1.515 Hz, Q 8.0,
  log BF 6419.

The posterior rms (0.58) is written separately as `rms_fraction_posterior`; the
line/continuum degeneracy still inflates it, so it is a diagnostic, not the
headline number.

## U19 / U23 — phase-resolved, spectral timing and responses

- `phase_resolved` folds an event list into phase bins and measures rates,
  hardness, rms and lag.  Per-bin exposure now comes from the GTI overlap
  (`phase_bin_exposure`) instead of `GTI / n_bins` (U31).
- `spectral_timing` writes one OGIP PHA per phase bin with `EXPOSURE`,
  `DETCHANS`, `BACKFILE`, `RESPFILE` and `ANCRFILE`.
- `spectral_fit` folds a broken power law through an RMF/ARF and fits each phase
  bin with a Poisson likelihood, then fits the fundamental to the soft/hard
  flux.  On `SYNTH_PHASE_X-ray`: soft rms **0.318** (injected 0.30), hard rms
  **0.099** (0.10), lag **0.084** cycle (0.10).
- The RMF reader was checked against a real Swift XRT RMF (1024×2400) and
  parsed its grouped response matrix correctly; the 9.5 MB calibration file is
  not redistributed.

## U20 / U33 — multiband

`multiband_timing` now bin-averages (instead of interpolating) the PN curve onto
the OM grid, uses non-overlapping contiguous chunks, linear detrending and a
phase-randomised/shift null.  It has a gapped-segmented mode for data with
observing gaps.

Real simultaneous datasets:

| target | OM fast coverage | segments | max coherence | 99.9% threshold | claim |
|---|---|---:|---:|---:|---|
| Mrk 766 | 5 x 4.0 ks | 34 | 0.088 | 0.189 | null |
| 3C 120 | 27 x 4.4 ks | 211 | 0.026 | 0.032 | null |
| 1ES 1028+511 | 19 x 4.4 ks | 151 | 0.022 | 0.045 | null |
| RE J1034+396 | 4.4 ks (OM image) | 3 | 0.909 | 0.968 | **99% candidate** |

The first three are production-grade null results with many independent
segments; RE J1034 is explicitly labelled `candidate_99pct` (coherence 0.909,
99% threshold 0.900, shift-null p 0.005), never a detection.  No multi-instrument
lag detection is claimed from these data; a brighter/longer campaign is still
needed for that astrophysical measurement.

## U24 / U27 — images

The base image is digest-pinned.  `pipeline/runners/push_images.sh` tags and
pushes `qpo/*` to `QPO_REGISTRY`, writes repo digests to
`docs/image_digests.json`, and was verified end-to-end against a local
`registry:2` (`qpo/base` → `localhost:5000/base@sha256:19a3…`).  Publishing to a
public registry is a release action that needs credentials and is not performed
by CI.

## U35 — BADMET

`qpo/badmet` wraps upstream BADMET v1.0.0 (commit `acb7c32`, MIT).  It supports
the paper tables and the canonical light curve (NXV; optional DRW timescale and
X-ray luminosity).  Verification:

* demo source IRAS 11119+3257: Timescale 9.30 (paper 9.14), Lx 8.21 (8.17),
  NXV 6.96 (6.92), Combination 7.53 (7.51); reference 7.92.
* 1000-row mock catalogue: combination bias **-0.01 dex**, scatter **0.41
  dex**, 53% within 0.3 dex.

## U36 — archival kHz-QPO explorer

`qpo/archival_timing` reads raw event lists from RXTE PCA (`XTE_SE`/`PHA`),
XMM EPIC and NICER, barycentres them, and runs a multi-Lorentzian PDS search
plus a 256 s segment scan, dynamic track, energy-resolved PDS and burst scan.

Validation:

* synthetic 600 Hz and 900 Hz QPOs are recovered to <2 Hz;
* four archival NS LMXB windows (Aql X-1, 4U 1608-52, 4U 1636-53,
  4U 1728-34) are processed end to end; these particular windows show no
  detectable kHz QPO and produce 90% rms limits (0.04-0.08).

## Verification loop

```bash
make images
make demo
make control
make phase
make spectral-fit
make multiband
make smoke-test
make test
python pipeline/validate_outputs.py
python pipeline/audit_repo.py
```

Current result: the strong-source demo runs the detector set (17 registered), the noise control
has no consensus, phase and spectral-timing rms/lags are recovered, the
RMF/ARF fit recovers 0.318/0.099, synthetic multiband coherence is 0.92, the
real PN/OM pair is not significant at 99.9%, BADMET reproduces the paper, and
the smoke test passes.

## Archived open items (2026-12-02)

These items are closed for this round.  Each is a documented caveat, a
data-limited candidate, an on-demand/manual operation, or a product that is
deliberately not committed — none is a regression or an untested claim.  The
one-line rationale and the condition that would revive it are given inline.

| item | rationale | what would revive it |
|---|---|---|
| U38 — 4U 1636-53 810/844 Hz candidate | 810 Hz was withdrawn; the 844–848 Hz excess is real in PHA>8 (6 episodes, coadded ΔBIC 909) but the frequency-shift-corrected episode count is only 1.8-2.6σ one-sided (2.1-2.8σ with the old two-sided conversion; the stored U38 report still quotes the old values), so the transient claim is withdrawn, not a catalogue line | a longer, barycentred, state-selected 4U 1636-53 dataset with a repeated ≥3σ corrected detection |
| `xronos_provisional` single-epoch rows: 4U 1608-52 658.52 Hz; 4U 1636-53 747.69/775.40 Hz | **demoted** by the pre-registered energy-coherence veto (`docs/VETTING.md`, re-run with the per-PCU dead-time floor; verdicts unchanged): at 256 s each row is detected in only one PHA band (4U 1608 658.52 in 0-8 only; its 8-18 fit has ΔBIC 9.9, below the threshold, and its f0 662.1 ± 0.9 Hz would be 3.4 combined σ from the 0-8 value, but only detected bands count; 4U 1636 747.69/775.40 in 8-18 only), so they return to the 46-candidate target list. A demotion is a status change, not a claim that the 16 s detections are false | an epoch-stacked or simultaneous multi-band detection that satisfies the pre-registered coherence criterion |
| 4U 1636-53 817.4 Hz `broadline_provisional` row | provisional free-scan row; the known 817.4 Hz line and the band-edge bias are not separable | a dedicated broad-line fit after masking the known 817.4 Hz line, with better statistics |
| 4U 1728-34 923.89/873.02 Hz weak features | **withdrawn**: at 256 s the 0-36 joint fits give ΔBIC -10.6 (923.89 Hz is pulled to the known 892.5 Hz line) and +1.7 (873.02 Hz), with no PHA band above ΔBIC 10; the 16 s rows were 5.6σ/5.5σ (one-sided) | a ≥10σ re-detection in an independent epoch |
| 46 single-epoch family detections | **partially fixed**: survey product (a target list), not catalogue claims. Headline multiplicity is derived per source, `N = 324x8000 + 367x6400 + 268x6400 + 180x4800 = 7.52e6`, applied **once**: **41/46** survive at >=3 sigma and the five weakest (5.34-5.99 sigma local, one-sided) drop to 0.53-2.42 sigma; the per-source-only multiplicity gives 1.42-2.92 sigma and changes no verdict. Per-source per-epoch N_ind is a diagnostic only (`docs/XRONOS_SURVEY_STATISTICS.md`). The survey-wide null (4/2,270, 0/1,135 high band) does not explain the 46 | epoch stacking plus two-Lorentzian/energy-resolved vetting turning them into validated rows |
| U43 parallel-track mapping | the track module finds no supported track; the 57-row catalogue is data-limited | more simultaneous, long, multi-epoch coverage of a source with two candidate tracks |
| U37 POST ~4σ / EDF caveat | the Aql X-1 burst POST line is recovered at ~4σ and the EDF correction is not needed; the caveat is the significance level | higher-count burst data or an independent instrument confirming the POST line |
| U9/U10/U22/U26/U30 caveats | documented method limitations (non-detections, GP offset, shared fitting code, pickle products, VMD decomposition); frequencies/amplitudes are valid where claimed | a new independent implementation or method that removes the shared assumption |
| manual `heasoft-image.yml` untested on GitHub | on-demand workflow only (12.5 GB, 45–120 min, no GitHub-hosted runner budget); the same steps are tested locally | a self-hosted runner with ≥30 GB disk and a manual dispatch |
| official image on-demand / size | 12.5 GB by the HEASARC figure (7.81 GB measured); never built on push | a registry-hosted image or a larger CI runner budget |
| `build_official.sh` no-tcsh | the official build kit runs without tcsh; the script does not install one | an official kit that requires tcsh, or a failure reproduced in a clean build |
| survey-wide null calibration | **fixed, re-run 2026-12-14 with the corrected per-window + per-PCU-dead-time floor**: `pipeline/xronos_survey_null.py` rebuilt the 16 s averaged PDS on the host for **all 1,139 cached observations** in 200-500 Hz (dt=1/2048) and 1100-1400 Hz (dt=1/4096), same statistic; 2,270/2,278 units analysable. **4 threshold crossings, all low-band** (0/1,135 in the clean high band): per-unit FAP 0.176% (95% upper 0.452%), expected 4.0 false positives per 2,278 units (95% upper 10.3); **neither the point estimates nor the 95% upper bounds meet the pre-registered FAP<0.17%, FP<3.8 claim**. The floor update moved AQLX1 20092-01-01-03 from dBIC -25.4 to +38.3 (per-window 2*<1/r> floor 1.275e-3 vs old 1.079e-3), adding the fourth crossing; a container re-run reproduces 2/4 crossings (the new 20092 and 60429 crossings do not reproduce). Per-PCU dead time is 0.2-1.2% at 0.5-3.07 kcts/s (5 PCUs), not the literal total-rate 1.0-6.1%. The 60-obs container null is re-run with the same floor as the equivalence check | a cleaner low-band null (no real low-frequency QPOs), a container-matched floor, or a full container re-run |
| 5 short 4U 1728-34 observations (<256 s) | their light curves cannot form one 256 s window (106k–259k bins < 524288); `validate_outputs.py` records these five `status=error` envelopes as known-skipped with their reason, while validating all 1,546 nested envelopes (1,541 validated, 0 errors) | shorter-window 256 s-compatible validation or longer exposures |
| partial 256 s validation | the 256 s products validate the seeding path only; the 16 s survey remains the catalogue source | a full 256 s survey re-run adopted as the catalogue product |
| gitignored survey products | `outputs/xronos_survey*` products are regenerated rather than committed, like all outputs | a release artifact bundle with checksums |
| U14 HEASARC generic | TESS/XMM have one-command datasets; the HEASARC archive path stays generic | a pinned HEASARC dataset recipe for one mission |
| U4 heavy codes | MaLTPyNT/HEASoft stay external recipes, not redistributed | a redistributable image licence and a CI disk budget |
| U24 public registry push | the push path exists but there are no public credentials or registry in this release | registry credentials and a release policy |
