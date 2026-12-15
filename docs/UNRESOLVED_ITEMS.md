# Unresolved items

Working list of problems that prevent the repository from being a fully
production-grade, containerised QPO framework.  Items close only with a command
and a result.

Status: **open**, **fixed**, **caveated** (documented method
limitation, not a container bug), **blocked** (upstream or access),
**archived** (closed for this round with a rationale; see the archive at the
end of this file).

| id | problem | impact | status |
|---|---|---|---|
| U1 | Tools ran in the host venv | results depended on the host | **fixed** |
| U2 | No base image or per-tool Dockerfiles | containerisation was a claim | **fixed** |
| U3 | Planner checked Python imports, not images | could recommend a tool that could not run | **fixed** |
| U4 | Heavy codes are external recipes | matrix narrower than literature | **fixed** (all heavy codes are containerised or removed with a documented rationale; MaLTPyNT is a tested event adapter; archived 2026-12-02) |
| U5 | Committed outputs came from the host venv | not reproducible | **fixed** |
| U6 | No image digest/provenance record | image drift invisible | **fixed** |
| U7 | Physics-intern used `deepseek-v4-pro` and stopped before `ANSWER.md` | no final method answer | **fixed** |
| U8 | `wavelet_morlet` does not detect the stationary broad QPO | one family missing | **fixed** |
| U9 | `emd_hht`, `vmd_qpo`, `pdm_phase` fail to detect the broad QPO | three non-detections | **partially fixed** (frequencies recovered at 1.532/1.463/1.475 Hz, but broad-QPO significance is only ~1.3–2σ; archived 2026-12-02) |
| U9b | `emd_hht`, `vmd_qpo` and `vmd4qpo` share VMD/EMD decomposition assumptions (U30), and `stingray_pds`/`pds_lorentz` share fitting code (U22) | recovered frequencies are not independent detections | **caveated** (use `pds_lorentz`/`stingray_pds` or Lomb-Scargle for broad-QPO detection; VMD is a decomposition, not an independent detector; archived 2026-12-02) |
| U11 | `bayes_lorentz` rms posterior 0.066 vs injected 0.15 | amplitude not validated | **fixed** (MLE rms 0.132) |
| U12 | No upper limits | sparse-source results incomplete | **fixed** (PDS/LSP/WWZ/GP/Bayes, plus a fixed-frequency fallback for every detector) |
| U13 | PI→energy skipped without `EBOUNDS` | wrong photon selection | **fixed** |
| U14 | Archive downloads were recipes | no one-command real dataset | **fixed** (TESS/XMM one-command datasets plus `pipeline/fetch_data.py --provider heasarc`; 1,139 RXTE PCA event files cached and used by the survey; archived 2026-12-02) |
| U15 | No CI builds/smoke tests | Docker regressions | **fixed** (`.github/workflows/ci.yml`) |
| U16 | No shared harness for external tools | adapters can drift | **fixed** (`run_tool_docker.sh`; only MaLTPyNT has a documented event-staging path) |
| U17 | Mixed host/container products | provenance ambiguous | **fixed** |
| U18 | Consensus mean vs reference frequency | can quote the wrong one | **fixed** (both are reported) |
| U19 | No phase-resolved/spectral timing | QPO physics stops at frequency | **fixed** (phase + spectral timing + RMF/ARF fit) |
| U20 | No multi-band layer | cross-band claims unsupported | **fixed** (coherence/lag + real PN/OM pair) |
| U21 | Build needs network, runtime `--network none` | build/run differ | **fixed** (documented) |
| U22 | `stingray_pds`/`pds_lorentz` share fitting code | not fully independent | **caveated** (archived 2026-12-02) |
| U23 | HENDRICS adapter only used the light-curve path | event-list/CALDB reductions missing | **fixed (event path); CALDB mount supported, not shipped** (CALDB not shipped; archived 2026-12-15) |
| U24 | Images 1.1–1.3 GB and local only | no registry pull | **fixed for push path** (`push_images.sh`; no public push without credentials) (archived 2026-12-02) |
| U25 | Absolute `--config` silently ignored | wrong defaults | **fixed** |
| U27 | Base tag not digest-pinned | rebuild drift | **fixed** (`python:3.12-slim-bookworm@sha256:935c…`) |
| U28 | TESS window/systematics mimic QPOs | false positives | **partially fixed** (window flag; archived 2026-12-15) |
| U29 | `bayes_lorentz` does not support gapped PDS | X-ray gapped evidence missing | **fixed** |
| U30 | `vmd4qpo` is a decomposition, not an independent detection | cannot create consensus alone | **caveated** (archived 2026-12-02) |
| U31 | Phase-bin exposure approximated as GTI/n_bins | biased phase rates for short/gappy data | **fixed** |
| U32 | Fixed-frequency upper limits for WWZ/GP | TESS/radio non-detections lack a fixed-frequency line limit | **fixed** (`pipeline/run_fixed_limits.py`; docs updated) |
| U33 | Multiband real test is same-instrument soft/hard | no multi-instrument simultaneous lag | **fixed as a capability**: gapped PN+OM-fast analysis of Mrk 766, 3C 120 and 1ES 1028+511 (34/211/151 segments) gives null results; RE J1034 is a labelled 99% candidate |
| U34 | The retired XSPEC placeholder targeted a non-existent XSPEC command | adapter cannot run as designed | **containerised** (2026-12-02): XSPEC 13.0.1 runs as `qpo/xspec_fit` on the official `heasoft:v6.37.1` image (PHA + response, real fit); XRONOS `powspec` is `qpo/xronos_pds`; `spectral_fit` is the no-HEASoft forward-folding alternative |
| U35 | BADMET had no timing-pipeline integration | AGN mass not available | **fixed** (`qpo/badmet` + 1000-row mock calibration) |
| U36 | No high-time-resolution archival event tool | kHz QPOs / RXTE PCA / NICER events unsupported | **fixed** (`qpo/archival_timing`, 600/900 Hz synthetic recovery, four real NS LMXBs) |
| U37 | Aql X-1 1997-03-01 burst QPO not reproduced | one paper result missing | **fixed** (recovered from public PPS: PRE 814.2 Hz ≈7σ, POST 772.6 Hz ≈4σ, drift 41.6±1.2 Hz; EDF not needed; FS3f 549 Hz NCO recovered; evidence product `outputs/aql_burst/`) (archived 2026-12-02) |
| U38 | 4U 1636-53 810 Hz candidate not confirmed at 1–128 s | circular fixed-frequency fit | **withdrawn (2026-12-14, scan-max re-analysis)** after the scan-max look-elsewhere: the 844–848 Hz excess is real in PHA>8 (6 episodes, coadded ΔBIC 909, Q=71, rms 9.7 %) but the episode-count scan-max probability is **p_scan = 0.646 all-energy** (p_trial 0.036, N_eff 28.7) and **p_scan = 0.135 hard band** (p_trial 0.0051, 0/196 trials, 95% upper 0.35; N_eff 28.4), so the pre-registered p_scan < 0.01 rule fails; the earlier p≈0.008 was a single-window surrogate and the previous 196-trial p=0.0051 was a per-trial grid floor. 810 Hz remains withdrawn; the 844.11 Hz catalogue row is `withdrawn` |
| U39 | No shift-and-add / twin-Lorentzian stage | paper-style twin kHz peaks not fully reproduced | **fixed** (sign, equal weights, band-sliced likelihood, twin stage, `sigma_f` gate; 627 Hz artefact gone) |
| U40 | No enforced state selection (rate/hardness) | weak QPOs diluted by non-QPO states | **fixed** (rate/hardness metrics + `--min-rate`) |
| U41 | Multiscale rms overestimated by local continuum | scale table rms not publication-grade | **fixed** (canonical fitted-Lorentzian rms; `sqrt(k)` decimation, median continuum and ±1 % band corrected) |
| U42 | Full 1–8192 s multiscale run only on candidate observations for 1608/1636 | incomplete scale comparison | **fixed** (full 180-obs 4U 1728-34 run, 171 with scales, 0 errors; candidate long scales; comparison regenerated) |
| U43 | Parallel-track catalogue only 30 candidate windows | cannot map tracks yet | **fixed** (catalogue rebuilt as **28 accepted line entries in 27 observations**, 7 confirmed 4U1608 survey lines in 6 epochs + 21 provisional; the pre-registered fixed-effect track test is not testable on 7 rows in 6 epochs; the 53 XRONOS detections give a **3.1σ between-epoch frequency–rate trend in 4U1636** (31 epochs, 0.0506 ± 0.0149 Hz/cps, permutation p = 0.0018, drop-highest-rate 3.3σ), pooled 2.75σ — a candidate trend, not a confirmed track; `outputs/track_analysis/track.json`) (archived 2026-12-14) |
| U44 | Multiscale barycenter GTIs discarded; PPS survey used PCU4 only | binned rates/PDS biased; survey vs multiscale confounded | **fixed** (GTIs kept; `--event-bit` default 0; the XRONOS 16 s survey, multiscale comparison and 256 s validation products were re-run for all four sources) |
| U46 | Broad-line fit ΔBIC invalid for averaged PDS (m>1) | wrong ΔBIC in coadd fits | **fixed** (Gamma constants in `_fit_lorentzian`, 6 broad-line tests; m=1 scan unaffected) |
| U45 | Archival free scan blind to broad lines (single seed + 7-iteration `_fit`) | broad kHz QPOs undercounted | **fixed for the fitting; one new candidate in the full 4U1728 scan** (`pipeline/broadline.py` + `broadline_scan.py`; 180 obs/3,270 windows; 30042-03-02-00 711.27 Hz, 7/27 windows, dBIC 22, confirmed genuine (orbit dBIC +133; parameters band-edge-biased) — **kept** as `broadline_provisional`; the 871.9/871.3/739.7 rows de-duped as drift; the 4U1636 817.4 Hz broadline row is **demoted** by the energy-coherence veto; all 1,139 survey windows are now covered by the XRONOS 6.0 official-container survey, 2026-12-01 — 16 s windows, **16 recovered-known / 47 new candidates** against the rebuilt catalogue; candidate funnel 46→41→38; 256 s seeding **fixed/validated on 2026-12-02** (`qpo_seeds` + `broad_excess` seeds for df<0.05 Hz; tests; 256 s validation 8/8 + 11/11; 16 s path bit-identical) |

## U38–U43 resolution (2026-11-29)

Five read-only reviews found that most of the remaining gaps were estimator or
bookkeeping defects, not missing data:

- **U38 (844 Hz, candidate).** The 810 Hz fit was circular (fixed band,
  seeded at 810 Hz; the two windows are 512 s apart) and is withdrawn.  The
  844 Hz feature was re-tested with the scan-max design in
  `pipeline/broad_transient.py` (regenerated 2026-12-14; `docs/U38_BROAD_TRANSIENT.md`):
  256 s windows on a 128 s grid, fixed-frequency template at 844.111 Hz with
  **Q = 50 fixed** (a fixed-width simplification of the stored scan's
  fixed-f0, free-Q template; the stored scan left Q free up to 100), 196 trial frequencies
  (605–995 Hz, 2 Hz step) with the identical episode selection, and the
  per-episode fits free in f0 and Q ≤ 100.  Observed: 6 episodes / 17 windows
  all-energy (ΔBIC sum 486.4; coadded 845.08 Hz, Q=87.3, rms 5.9 %, ΔBIC 889.5)
  and 6 episodes / 19 windows in PHA>8 (ΔBIC sum 453.8; coadded 844.52 Hz,
  Q=71.4, rms 9.7 %, ΔBIC 908.9); the soft band has 0 episodes.  The trial
  ensemble gives p_trial = 0.0355 all-energy (6/196 trials ≥6 episodes) and
  0.0051 hard band (0/196; 95% upper 0.0152).  Effective trials are
  N_eff = 28.7 (all) / 28.4 (hard), from the trial-series correlation
  (band/FWHM = 23.7; the larger value is adopted), so the scan-max
  probabilities are **p_scan = 0.646 all-energy** (95% upper 0.828) and
  **0.135 hard band** (95% upper 0.353).  A 1000-realisation permutation
  scan-max null (circular shifts and 2-window block resamples of the
  156-window sequence) gives p_scan = 1.00 / 0.988 all-energy and
  0.0539 / 0.986 hard-band episodes.  The earlier p≈0.008 was a single-window
  Poisson surrogate, and the previous 196-trial p=0.0051 was a per-trial grid
  floor, not a scan-max probability.  The pre-registered rule (all-energy
  p_scan < 0.01 AND ≥2 episodes AND a ≥3σ energy-split line; the hard-band
  coadd is 30.5σ) fails on the all-energy p_scan, so the transient is
  **withdrawn**; the 844.11 Hz catalogue row is `withdrawn`.  The PCU caveat
  does not apply here: in 40028 the PCU4 bit is never set, so the fixed-844
  ΔBIC 46 is already all-PCU.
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
  run is complete (180 observations, 171 with 512 s or longer scales, 0
  errors): 512 s 1
  candidate (893 Hz), 1024 s 1 (745 Hz), 2048 s 2 (745–902 Hz), 4096/8192
  none.  The 4U 1608-52 / 4U 1636-53 candidate products are also corrected;
  their long-scale rows are in the scale table.
- **U43 (catalogue).** The Wave-2 rebuild replaces per-window rows with
  **line entries**: components in the same (source, obsid) within an
  anchor-relative 3 % frequency cluster are collapsed into one line carrying
  window support (`n_windows`, `freq_min_hz`, `freq_max_hz`, `support`) and
  coadded support (`coadded_dbic`, `n_scales`, `f_scale_spread`).  The
  accepted catalogue is **28 lines in 27 observations**: 4U 1608-52 has 7
  confirmed `survey` lines in 6 observations (26 survey windows; five lines
  also carry coadded support) and no provisional lines; 4U 1636-53 has 2
  `coadded_provisional` lines (40028-01-09-00 855.24 Hz and 60032-05-17-00
  864.86 Hz); 4U 1728-34 has 8 lines (7 `coadded_provisional` + 30042-03-02-00
  711.27 Hz `broadline_provisional`); Aql X-1 has 11 `coadded_provisional`
  lines.  Admission uses a trials-corrected single-window threshold
  (per-source survey multiplicity 1.07–4.38e8; σ_trials ≥ 5 corresponds to
  ΔBIC ≈ 40 for the live windows) or **same-observation** corroboration
  (≥2 windows in the line, or a coadded line with ΔBIC ≥ 100 in the same
  line); cross-epoch 3 % promotion is removed (it had promoted 844.11 Hz via
  the 864.86 Hz line 2.6 yr later).  The energy-coherence veto demotes 4 rows
  out of the accepted table (30062-02-01-00 658.52; 60032-01-05-00 747.69;
  60032-01-24-00 775.40; 60032-01-12-00 817.45), U38 withdraws 844.11 Hz, and
  3 rows remain rejected (Aql X-1 100 Hz edge fits ×2, 4U 1636 871.49 Hz
  weak).  The track test is `pipeline/track_analysis.py --permutations 10000
  --bootstrap 1000 --out outputs/track_analysis/track.json`.  On the accepted
  catalogue it is **not testable**: the only confirmed group is 4U 1608-52
  lower (7 lines in 6 epochs → zero residual dof for the fixed-effect model),
  and the other 21 lines are provisional.  The extended sample of the **53
  XRONOS 16 s detections** in AQLX1/4U1608/4U1636 (4U 1728-34 excluded as
  separately audited; one detection per epoch) is tested with the
  between-epoch model `f = a + b*rate` (per-source intercepts for the pooled
  fit): **4U1636** (31 epochs) slope **0.0506 ± 0.0149 Hz/(c/s)**, t = 3.40,
  block-permutation p = 0.0018 (σ_perm = 3.12); drop-highest-rate epoch
  σ_perm = 3.29; leave-one-out t = 3.09–4.00.  4U1608 (14 epochs)
  0.0460 ± 0.0374 (t = 1.23, σ_perm = 1.17); AQLX1 (8 epochs)
  0.0389 ± 0.0532 (t = 0.73, σ_perm = 0.67); pooled source-fixed 53 detections
  slope 0.0472 ± 0.0154 (t = 3.06, σ_perm = 2.75).  The 4U1636 result is a
  **candidate** parallel-track trend — between-epoch, on single-epoch
  detections that are mostly new candidate target-list rows, with no
  within-epoch control — not the pre-registered fixed-effect detection.
  Power at the 4U1636 design: 3σ slope threshold **0.0447 Hz/(c/s)** at 31
  epochs (observed 0.0506); a 0.10 Hz/(c/s) track needs ~6 epochs, 0.05 needs
  ~25 and 0.02 needs ~155 at the observed rate dispersion (x_std = 460 c/s;
  lever 1,688 c/s); at 31 epochs a 0.10 Hz/(c/s) track needs x_std ≈ 206 c/s
  (observed 460).  A confirmed track still needs within-epoch rate coverage
  with more independent epochs.

## U44 — multiscale binning and PCU selection (fixed in code)

`pipeline/multiscale_survey.py` called `t, _, _ = barycenter_linear(...)`,
discarding the shifted GTIs, then binned the barycentred times against the
original GTIs.  The c0 offset (hundreds of seconds) put events outside the
GTIs and zero-filled bins; the 850–854 Hz Aql candidate moved by ~2 Hz and
its dBIC by 30.  Fixed by keeping the returned GTIs.

Separately, `pipeline/survey_rxte.py` defaulted `--event-bit 1`, which for
PPS `SE` files selects the PCU-field MSB (PCU4 only), while the multiscale
scan used bit 0 (good flag, all PCUs).  The survey default is now 0.  The
XRONOS 16 s survey (all 1,139 observations, all four sources), the multiscale
comparison (all four sources) and the 256 s validation products
(`outputs/xronos_survey_256s/`: 4U 1728-34 plus the unmatched rows of
4U 1608-52 / 4U 1636-53) were re-run with bit 0 / all PCUs; the old PCU4-only
256 s products are superseded and are not used as the catalogue source.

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
observation; the surviving broad-line row is the 30042-03-02-00 711.27 Hz
candidate from the full 180-observation 4U1728 scan (3 270 windows;
7/27 windows, ΔBIC 22.3, Q=55, rms 9.7 %, broad), kept as
`broadline_provisional` (genuine; see below).  The 4U 1636-53
60032-01-12-00 817.4 Hz broadline row is **demoted** out of the accepted
catalogue by the energy-coherence veto (one PHA band only; its inverse-variance
f0 disagrees with the 817.4 Hz survey frequency by 8.6 Hz).  The 853 Hz row's Q=20 is seed-frozen;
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
event files at that stage; they were fetched for the XRONOS survey below.

**Survey complete (2026-12-01).**  The missing event files are no longer a
blocker: `pipeline/xronos_survey.py` fetched the full cached event set and ran
XRONOS 6.0 `powspec` from the **official `heasoft:v6.37.1`** container once per
observation — 1,139 observations across the four sources (324 Aql X-1,
367 4U 1608-52, 268 4U 1636-53, 180 4U 1728-34), every envelope `status = ok`
and no error rows.  The survey ran with 16 s windows (`nbint = 32768`,
`dt = 1/2048` s) after a window-length scan showed the 256 s variant could not
pass the 838.8 Hz gateway before the seed patch (see below); `pipeline/xronos_survey_aggregate.py`
clusters the 63 single-epoch detections into 25 families no wider than 3 %,
recovers **16 of the 28** rebuilt-catalogue line entries within 2 % at
0.00–0.57 % frequency (8/8 for 4U 1728-34, 4/11 Aql X-1, 3/7 4U 1608-52,
1/2 4U 1636-53) and lists **47 new candidates** (the pre-veto target list had
17 recovered / 46 new; demoting 817.45 Hz turns the 60032-01-12-00 822.00 Hz
detection into a 47th unmatched candidate).  Twelve catalogue lines have no 2 %
16 s survey match, all in 12 observations.  Survey-origin catalogue rows are
excluded from known matches, so the comparison is no longer circular.
The detections that sit >3 % outside every known family were vetted on the host
(forced-seed Lorentzian, off-line null, two-Lorentzian vs the nearest known
line, PHA 0–8/8–18/18–36 keV repeats) and the verdicts are recorded in
`outputs/xronos_survey/analysis.md`; the 256 s energy-coherence veto
(`docs/VETTING.md`) demotes 4 candidates and gives the **46 -> 41 -> 38**
pre-veto funnel (47 -> 42 -> 38 against the rebuilt catalogue; both end at 38).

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
**772.61 ± 0.69 Hz** (~4σ; marginal alone, accepted as the predicted
counterpart), drift **41.6 ± 1.2 Hz** vs the published 37 ± 5.  The earlier
null was a 1.7–2.0σ window/sensitivity limit (96–100 s windows), not
evidence of absence.  The EDF is not public and not needed: the peak-second
truncation was onboard (event-mode data exceeded the PCA–spacecraft
bandwidth).  The FS3f burst catcher also recovers the published 549 Hz NCO
(chirp 0.14 Hz/s), and its 549.5 Hz feature is not an alias.  The reproducible
evidence product (scripts, JSON, PDS, README, commands) is
[`outputs/aql_burst/`](../outputs/aql_burst/README.md); see
[`EDF_ACCESS.md`](EDF_ACCESS.md) and [`AQL_BURST.md`](AQL_BURST.md).

## U34 — external codes and the XSPEC status (U4 closed)

Containerised: **HENDRICS**, **vmd4qpo**, **QPOEstimation**, **QPOML**,
**MaLTPyNT** (event adapter) and now **BADMET**.  U4 is closed: every heavy
code is containerised or removed with a documented rationale; the remaining
MaLTPyNT entry is a tested event adapter, not a missing image.

| tool | concrete status |
|---|---|
| MaLTPyNT | tested NuSTAR event adapter (60002046002: 5.0 Hz, ΔBIC 459); needs a CALDB mount and an event file |
| XSPEC | **containerised**: `powspec` is an XRONOS task, not XSPEC; the old `XSPEC> powspec` recipe was invalid. HEASoft is free (no membership) and ships XRONOS + XSPEC 13.0.1. `qpo/xspec_fit` runs a real PyXspec fit on a PHA plus RMF/ARF in the official `heasoft:v6.37.1` image, now with statistic auto-selection and a corrected nested F-test (`F = (dchi2/ddof)/(chi2_new/dof_new)` plus the chi-square p). 3C 120 (net s2-b2 spectrum): `tbabs*(powerlaw+gaussian)`, chi2/dof = 18.47/21 (25 bins), p = 0.62 (3-10 keV), nH = 1.05e22, Gamma = 1.707, EW = 103 eV; 3-20 keV 67.69/48 (p = 0.032). The 3-20 keV residual is a high-energy deficit; `tbabs*(cutoffpl+gaussian)` is the statistically best empirical description (38.86/47, p = 0.795, HighECut = 17.8 (+3.5/-2.8) keV, AIC/BIC 48.86/58.61), beating M2 (75.69/83.49) and pexrav (70.67/80.42 free; 65.94/73.74 profiled); M2 remains the best of the physical absorbed-powerlaw set M0-M3 but is no longer called preferred. Reflection is excluded: the profiled pexrav global fit is at rel_refl = 0 (57.94/48, 90% upper limit rel_refl < 0.0560) and `reflect` gives rel_refl = (1.0 +/- 3.0)e-4. The earlier "cstat 39,275.8, PhoIndex 0.5160" was the PCA background (`b2.pha`) fitted with a statistic invalid for `POISSERR=False`; that diagnostic is retained in `configs/xspec_fit/diagnostic_background_b2.json`. `qpo/spectral_fit` remains the no-HEASoft RMF/ARF forward-folding alternative. No XSPEC number is fabricated. |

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

**Split of the U9 caveats (2026-12-14).**  The *frequency* result
(1.532/1.463/1.475 Hz, recovered as ~1.3–2σ features) is one caveat; the
*shared-code/VMD* caveat is separate: `vmd_qpo` ranks in-band power from a VMD
decomposition (U30) and the PDS/LSP pair shares fitting code (U22), so a
VMD/EMD frequency is not an independent detection even when it lands on the
known line.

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

## Resolved in this round (2026-12-15)

- **Five short 4U 1728-34 observations** (10073-01-10-00, 40027-06-01-04,
  40033-06-02-02, 40033-06-03-00, 90406-01-01-00): the 256 s validation could
  not form a 256 s window (106k–295k bins).  `Tools/xronos_pds/run.py` now
  floors a fixed `nbint` to the largest power of two that fits, so they run at
  128 s (10073-01-10-00), 64 s (40027-06-01-04, 40033-06-03-00,
  90406-01-01-00) and 32 s (40033-06-02-02).  All 180 4U 1728-34 256 s
  validation envelopes are now `ok` (14 detections; the 128 s run of
  10073-01-10-00 adds a band-edge 990.34 Hz, ΔBIC 39.0, m=1 candidate, not one
  of the eight catalogue lines).  `validate_outputs.py` has no known skips:
  **1,556 envelopes validated, 0 errors**.  Tests:
  `test_choose_nbint_floors_to_fit_short_light_curves`.

## Archived open items (2026-12-02, updated 2026-12-15)

These items are closed for this round.  Each is a documented caveat, a
data-limited candidate, an on-demand/manual operation, or a product that is
deliberately not committed — none is a regression or an untested claim.  The
one-line rationale and the condition that would revive it are given inline.

| item | rationale | what would revive it |
|---|---|---|
| U38 — 4U 1636-53 810/844 Hz candidate | 810 Hz was withdrawn; the 844–848 Hz excess is real in PHA>8 (6 episodes / 19 windows, coadded ΔBIC 909, Q=71, rms 9.7 %) but the scan-max episode probability is **p_scan = 0.646 all-energy** (p_trial 0.036, N_eff 28.7) and **0.135 hard band** (p_trial 0.0051 = 0/196, 95% upper 0.35, N_eff 28.4), so the transient claim is withdrawn and the 844.11 Hz catalogue row is `withdrawn` | a longer, barycentred, state-selected 4U 1636-53 dataset with a repeated scan-max-corrected detection |
| `xronos_provisional` single-epoch rows: 4U 1608-52 658.52 Hz; 4U 1636-53 747.69/775.40 Hz | **demoted** by the pre-registered energy-coherence veto (`docs/VETTING.md`, re-run with the per-PCU dead-time floor; 0/6 keep): at 256 s each row is detected in only one PHA band (4U 1608 658.52 in 0-8 only; its 8-18 fit has ΔBIC 9.9, below the threshold; 4U 1636 747.69/775.40 in 8-18 only), so they return to the candidate target list and are `demoted` out of the accepted catalogue. A demotion is a status change, not a claim that the 16 s detections are false. Candidate funnel: **46 -> 41** (per-source trials) **-> 38** after the veto (pre-veto list; **47 -> 42 -> 38** against the rebuilt catalogue) | an epoch-stacked or simultaneous multi-band detection that satisfies the pre-registered coherence criterion |
| 4U 1636-53 817.4 Hz `broadline_provisional` row | **demoted** by the energy-coherence veto: at 256 s the 0-36 joint fit is 823.8 Hz (ΔBIC 87.9) and only the 8-18 band detects, while the inverse-variance band frequency disagrees with 817.4 Hz by 8.6 Hz; the row is removed from the accepted catalogue | a dedicated broad-line fit after masking the known 817.4 Hz line, with better statistics |
| 4U 1728-34 923.89/873.02 Hz weak features | **withdrawn**: at 256 s the 0-36 joint fits give ΔBIC -10.6 (923.89 Hz is pulled to the known 892.5 Hz line) and +1.7 (873.02 Hz), with no PHA band above ΔBIC 10; the 16 s rows were 5.6σ/5.5σ (one-sided) | a ≥10σ re-detection in an independent epoch |
| 46/47 single-epoch family detections | **partially fixed**: survey product (a target list), not catalogue claims. Headline multiplicity is derived per source, `N = 324x8000 + 367x6400 + 268x6400 + 180x4800 = 7.52e6`, applied **once**: **41/46** (pre-veto list; **42/47** against the rebuilt catalogue) survive at >=3 sigma and the five weakest (5.34-5.99 sigma local, one-sided) drop to 0.53-2.42 sigma; the per-source-only multiplicity gives 1.42-2.92 sigma and changes no verdict. The energy-coherence veto then demotes 3 of the 41 (4 of the 42), leaving **38** survivors. Per-source per-epoch N_ind is a diagnostic only (`docs/XRONOS_SURVEY_STATISTICS.md`). **Reconciliation with the empirical null**: 4/2,270 off-line units cross ΔBIC 10 → per-unit FAP 0.176% (95% upper 0.452%), expected 4.0 false positives per 2,278 units (95% upper 10.3); **2/4** of those empirical false positives would be **kept** by the Gaussian x N rule (AQLX1 60429-01-06-00 and 20092-01-01-03; local sigma 6.54/7.45 → trials sigma 3.50/4.96), so a Gaussian x N `keep` is a per-row candidate filter, not survey-wide false-positive control. The 38 survivors are a target list with a controlled but non-zero false-positive rate, not 38 confirmed QPOs; the 16 recovered-known lines are validated by catalogue matches | epoch stacking plus two-Lorentzian/energy-resolved vetting turning them into validated rows |
| U43 parallel-track mapping | the pre-registered fixed-effect track test is **not testable** on the accepted catalogue: only 7 confirmed lines in 6 epochs (all 4U 1608-52; 21 provisional lines outside), so the confirmed set has zero residual dof and no power table is defined.  The extended **53 XRONOS 16 s detections** (AQLX1/4U1608/4U1636; one per epoch) give a **candidate** between-epoch frequency–rate trend in 4U 1636 (31 epochs, 0.0506 ± 0.0149 Hz/(c/s), permutation p = 0.0018, σ_perm = 3.12, drop-highest-rate 3.29σ, leave-one-out t = 3.09–4.00); pooled source-fixed 53 detections 0.0472 ± 0.0154 (σ_perm = 2.75), 4U 1608 1.17σ, Aql X-1 0.67σ.  The 4U 1636 trend is between-epoch and rests on single-epoch detections (mostly new target-list rows), not a confirmed track.  Power: 3σ threshold 0.0447 Hz/(c/s) at 31 epochs; 0.10 Hz/(c/s) needs ~6 epochs, 0.05 ~25, 0.02 ~155 at the observed rate dispersion.  Product: `outputs/track_analysis/track.json` | more simultaneous, long, multi-epoch coverage with within-epoch rate lever and two candidate tracks |
| U37 POST ~4σ / EDF caveat | the Aql X-1 burst POST line is recovered at ~4σ and the EDF correction is not needed; the caveat is the significance level.  `outputs/aql_burst/qpo_measure.json` reports a signed integrated-power `significance_sigma` (a negative value means no positive integrated power, e.g. −0.8 for the noise window); it is not the one-sided QPO significance convention | higher-count burst data or an independent instrument confirming the POST line |
| U9/U9b/U22/U30 caveats | documented method limitations: EMD/VMD/PDM recover the broad-QPO frequency (1.532/1.463/1.475 Hz) but only at ~1.3–2σ; the VMD/EMD frequency ranking is a decomposition rather than an independent detection (U30); `stingray_pds`/`pds_lorentz` share fitting code (U22) | a new independent implementation or method that removes the shared assumption |
| in-band null calibration | the survey-wide null is measured in two off-line bands (200-500, 1100-1400 Hz; the 60-obs container equivalence check is 4U 1728-34 only), so it is a *bound* on the survey-band tail, not an in-band calibration; an in-band null on signal-free survey-band data has not been run.  The ~8–11x analytic-vs-empirical FAP difference and the Gaussian x N failure at threshold are documented in `docs/XRONOS_SURVEY_STATISTICS.md` | a signal-free in-band calibration sample or a full container re-run in the survey bands |
| manual `heasoft-image.yml` untested on GitHub | **dry-run preflight now tested on GitHub** (2026-12-14, run 49391953245: `RESULT: PASS`, 5 passed / 0 failed / 1 warning — tcsh absent, not required); the full 7.81 GB image build remains on-demand only (138.7 min, no GitHub-hosted runner budget) | a self-hosted runner with ≥30 GB disk and a manual full-build dispatch |
| official image on-demand / size | 12.5 GB by the HEASARC figure (7.81 GB measured); never built on push | a registry-hosted image or a larger CI runner budget |
| `build_official.sh` no-tcsh | the official build kit runs without tcsh; the script does not install one | an official kit that requires tcsh, or a failure reproduced in a clean build |
| survey-wide null calibration | **fixed, re-run 2026-12-14 with the corrected per-window + per-PCU-dead-time floor**: `pipeline/xronos_survey_null.py` rebuilt the 16 s averaged PDS on the host for **all 1,139 cached observations** in 200-500 Hz (dt=1/2048) and 1100-1400 Hz (dt=1/4096), same statistic; **2,270/2,278 units analysable** (4 observations = 8 units shorter than one 16 s window; 1,135 per band). **4 threshold crossings, all low-band** (0/1,135 in the clean high band: 95% upper 0.337% / 3.84 per 1,139 units, still above the pre-registered 0.17%/3.8): per-unit FAP 0.176% (95% upper 0.452%), expected 4.0 false positives per 2,278 units (95% upper 10.3); **neither the point estimates nor the 95% upper bounds meet the pre-registered FAP<0.17%, FP<3.8 claim**. The floor update moved AQLX1 20092-01-01-03 from dBIC -25.4 to +38.3 (per-window 2*<1/r> floor 1.275e-3 vs old 1.079e-3), adding the fourth crossing; a container re-run reproduces 2/4 crossings (the new 20092 and 60429 crossings do not reproduce). Per-PCU dead time is 0.2-1.2% at 0.5-3.07 kcts/s (5 PCUs), not the literal total-rate 1.0-6.1%. The 60-obs container null is re-run with the same floor as the equivalence check.  The null is an off-line-band bound (different red noise/bands; 60-obs check is 4U 1728-34 only); an in-band null is a documented limitation (see the row above) | a cleaner low-band null (no real low-frequency QPOs), a container-matched floor, or a full container re-run |
| partial 256 s validation | the 256 s products validate the seeding path only; the 16 s survey remains the catalogue source | a full 256 s survey re-run adopted as the catalogue product |
| gitignored survey products | `outputs/xronos_survey*` products are regenerated rather than committed, like all outputs; a deterministic release bundle (`make release-bundle`, `qpo-analysis-<sha>.tar.zst`, SHA256SUMS + manifest; verified clean at 3bc1bc7) now packages them with checksums | a registry/immutable release artifact (the bundle is host/CI-local) |
| 16 s survey and 256 s validation envelopes use the pre-per-PCU-floor code | the 1,139 16 s survey envelopes and the 175 long-window 256 s envelopes were produced before the per-PCU dead-time floor; their `significance_sigma`/`detected` were migrated to the one-sided convention.  The survey-wide null, the 60-obs container calibration, the energy-coherence veto and the five short 256 s observations were re-run with the corrected floor.  The per-PCU floor changes the white level by 0.2–1.2% for 5 PCUs (the measured 4U1608 floor matches 2/R), so the shift is small but the 63 survey detections and the 38-row target list were derived with the pre-fix floor | a full container refit of all 1,139 survey + 180 256 s observations with the corrected floor (≈5.5 h) cascading through the catalogue/comparison | 
| aggregate keeps coadded/broadline provisional lines | the XRONOS comparison excludes survey-origin rows and treats the 21 coadded/broadline provisional lines as independent archival knowledge, reporting **3 confirmed + 13 provisional = 16** recovered-known against the rebuilt catalogue; excluding all provisional lines would give 3 recovered / 60 new.  This matches the null calibration and the confirmed/provisional split is explicit | a policy decision to compare against confirmed-only lines |
| `docs/image_digests.json` is host-generated | image digests are build-local and git-ignored; the release manifest declares `image_digests` (27 entries) and its sha256 and the bundle records the digests, but the JSON itself is not bundled/committed | a registry-based immutable-image release |
| CALDB mount not shipped (U23) | the HENDRICS event path is fixed; CALDB is a user-supplied mount, not shipped with the images | a packaged CALDB or a supported fetch-and-mount workflow |
| TESS window/systematics (U28) | a window flag is available, but TESS systematics can still mimic QPOs; no full systematics model is applied | a TESS systematics model or a window-masked multi-sector analysis |
| U24 public registry push | the push path exists but there are no public credentials or registry in this release | registry credentials and a release policy |
