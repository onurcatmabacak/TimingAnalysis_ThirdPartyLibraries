# Archival RXTE survey of four NS LMXBs

## Correction: PDS normalisation bug

The first survey used

```text
P_frac = 2 |FFT|^2 / (N * mean_rate)
```

but the correct fractional PDS is

```text
P_frac = 2 |FFT|^2 / (N * mean_counts * mean_rate),   mean_counts = mean_rate * dt
```

The missing factor suppressed every real PDS by `mean_rate * dt` (about 17 for
240 c/s at 1/4096 s) and put the Poisson floor at `2*dt` instead of
`2/mean_rate`.  Synthetic tests still fitted because the model was scaled the
same way, but the recovered rms was wrong and real QPOs never crossed the
threshold.

After the fix, the 600 Hz injection recovers **rms 0.104 for an injected 0.10**.

## Corrected four-source coverage

| source | event observations | analysed | candidate observations | result |
|---|---:|---:|---:|---|
| Aql X-1 | 324 | 297 | 1 | rejected 100 Hz edge fit |
| 4U 1608-52 | 367 | 307 | 6 | **kHz QPOs, 702–871 Hz** |
| 4U 1636-53 | 268 | 234 | 2 | 844.1 Hz transient withdrawn (U38); 810 Hz withdrawn |
| 4U 1728-34 | 180 | 170 | 0 | null |

## Corrected 4U 1608-52 detections

4U 1608-52 shows several kHz QPOs in the corrected survey:

| obsid | date (UTC) | frequency | Q | rms (total) | strongest band | ΔBIC | windows |
|---|---|---:|---:|---:|---|---:|---:|
| 70058-01-37-00 | 2002-09-08 | **854 Hz** | ≥100 | **7.0 %** | mid 10.5 %, hard 13.8 % | **2472** | 10 |
| 70059-01-20-00 | 2002-09-07 | **715 Hz** | ~20–100 | **8.8 %** | mid 6.3 % | **377** | 6 |
| 70059-03-02-03 | 2002-09-14 | **776 Hz** | ≥100 | **9.1 %** | — | **274** | 2 |
| 70059-03-02-02 | 2002-09-14 | **842–848 Hz** | ≥100 | **7.7 %** | — | **144** | 5 |
| 90408-01-01-01 | 2004-03-21 | **865 Hz** | ≥100 | **7.6 %** | — | **228** | 2 |

The strongest case, 70058-01-37-00, has:

| quantity | value |
|---|---:|
| frequency | 854.0 Hz |
| quality factor | ≥100 (resolution limited) |
| total rms | 7.0 % |
| soft 0–8 keV rms | 4.4 % |
| mid 8–18 keV rms | 10.5 % |
| hard 18–36 keV rms | 13.8 % |
| ΔBIC (total) | 2472 |
| soft/hard coherence | 0.074 |
| soft/hard lag | −5.1° (0.014 cycle, not significant) |

The QPO is strongly energy-dependent: rms rises from 4 % in the soft band to
14 % in the hard band.  The soft/hard coherence is below the 10-window 99.9 %
threshold (0.54), so **no lag is claimed**.

Nominal significance for the 854 Hz QPO is √(2 × 2472) ≈ 70σ; for 715 Hz it is
√(2 × 377) ≈ 27σ.  These are per-observation values, not yet corrected for the
number of searched windows.

### Parallel tracks

The frequency is not a single number.  On 2002-09-07 the QPO is at 715 Hz,
one day later at 854 Hz, and on 2002-09-14 at 776 and 842 Hz — the same source
samples different “parallel tracks” at different epochs/count rates
(Mendez et al.; Jonker, Mendez & van der Klis 2000 for the multiple kHz peaks
and sidebands).  A survey therefore produces a *distribution* of frequencies,
not one value.  `pipeline/qpo_catalog.py` collapses all components in the same
(source, observation) within an anchor-relative 3 % line cluster into **one
line entry** with its date, count rate, strongest-window fit, window support,
coadded support, admission tier and status, written to
`outputs/archival_survey/qpo_frequency_catalog.csv`.  The rebuilt catalogue has
**28 accepted lines in 27 observations**: 7 confirmed 4U 1608-52 `survey`
lines (26 survey-256 windows collapsed into 7 entries in 6 observations, five
with coadded support), 2 4U 1636-53 coadded provisional lines, 8 4U 1728-34
lines (7 coadded + 711.27 Hz broadline provisional) and 11 Aql X-1 coadded
provisional lines.  Admission uses a trials-corrected single-window threshold
(σ_trials ≥ 5; ΔBIC ≈ 40 for the live windows) or **same-observation**
corroboration (≥ 2 windows in the line, or a coadded line with ΔBIC ≥ 100 in
the same line); **cross-epoch 3 % promotion is removed**.  Four rows are
`demoted` by the energy-coherence veto, one is `withdrawn` (U38), and 3 remain
rejected (two Aql X-1 100 Hz edge fits, 4U 1636 871.49 Hz weak).  The
per-window components are kept in `qpo_frequency_catalog_all.csv` and the
demoted/withdrawn rows in `qpo_frequency_catalog_demoted.csv`.

## 4U 1636-53 (810 Hz withdrawn; 844 Hz transient withdrawn)

Obsid **60032-01-10-00**, two adjacent 256 s windows:

| quantity | value |
|---|---:|
| date (UTC) | **2001-09-10** |
| frequency | ~~**810 Hz**~~ **withdrawn** (U38; circular fixed-frequency fit) |
| Q | ≥100 |
| total rms | 8.3 % |
| mid-band 8–18 keV rms | 11.5 % |
| ΔBIC (total) | 186 |
| soft/hard coherence | 0.33 |
| soft/hard lag | −178° (not significant) |

**Withdrawn (2026-11-29).** The 810 Hz number is a *circular* fixed-frequency
fit: `pipeline/analyze_qpo_windows.py` searched only `810 ± 40 Hz` and seeded
the line at 810 Hz, so the centroid and Q never left the seed.  Its ΔBIC 186 is
not reproducible from any stored survey output, and the two windows are 512 s
apart (a 256 s gap), not adjacent.  The survey itself finds only two candidates
in 2673 windows: **844.1 Hz (ΔBIC 46)** and **871.5 Hz (ΔBIC 11)**, both
single-window and uncorrected.  The 844 Hz candidate was then tested with a
scan-max look-elsewhere null (`pipeline/broad_transient.py`,
`docs/U38_BROAD_TRANSIENT.md`, regenerated 2026-12-14): the excess is **real in
the hard band** (6 episodes / 19 windows in PHA>8, episode `Delta BIC` 50-289,
a coadded line at 844.5 Hz / Q=71 / rms 9.7 % / `Delta BIC` 909) but the
episode count does not survive the look-elsewhere.  The fixed-frequency
template (Q = 50 fixed; the stored scan fixed f0 but left Q free up to 100)
was run at 196 trial
frequencies (605-995 Hz, 2 Hz step) with the identical episode selection.  The
all-energy observation is 6 episodes / 17 windows; p_trial = 0.0355 (6/196
trials reach it), N_eff = 28.7 (trial-series correlation; band/FWHM = 23.7),
**p_scan = 0.646** (95% upper 0.828).  The hard band gives p_trial = 0.0051
(0/196; 95% upper 0.0152), N_eff = 28.4, **p_scan = 0.135** (95% upper 0.353);
the 1000-realisation circular-shift / 2-window block-resample permutation
scan-max null gives p_scan = 1.00 / 0.988 all-energy and 0.054 / 0.986
hard-band episodes.  The pre-registered rule (all-energy p_scan < 0.01 AND
>= 2 episodes AND a >= 3 sigma energy-split line; the hard-band coadd is
30.5 sigma) fails on the all-energy p_scan, so the transient is **withdrawn**
and the 844.11 Hz catalogue row is `withdrawn`.  The earlier p≈0.008 was a
single-window Poisson surrogate, and the previous 196-trial p=0.0051 was a
per-trial grid floor, not a scan-max probability.  810 Hz is not claimed.

## Aql X-1 and 4U 1728-34 (corrected surveys complete)

| source | scanned | analysed | candidates | result |
|---|---:|---:|---:|---|
| Aql X-1 | 324 | 297 | 1 | 100 Hz edge fit, ΔBIC 4016, rms 2.0 % — rejected as a fit at the lower frequency bound |
| 4U 1728-34 | 180 | 170 | 0 | no QPO above ΔBIC 5 |

## Method

1. `pipeline/enumerate_rxte.py` builds the archive URL from `xtemaster`.
2. `pipeline/survey_rxte.py` downloads and scans every 256 s window with a
   thread pool + process pool.
3. `pipeline/analyze_qpo_windows.py` stacks candidate windows, fits the PDS in
   four PHA bands and measures the cross-spectrum.

## Raw data and processing

The HEASARC RXTE archive distributes **PPS standard event products**, not raw
telemetry.  Each `XTE_SE` file contains `TIME`, `PHA`, `Event`, `PCUID`,
`ANODEID` and a `GTI` extension.  Processing steps:

1. keep good PCUs (`PCUID` 0–4) and valid anode IDs;
2. select the science event-bit pattern (xenon/propane), not all bits;
3. apply GTIs;
4. select PHA channels and convert to energy with the PCA gain for the epoch;
5. barycentre the event times (Earth/Sun term);
6. bin at 1/4096 s (or at the event-mode `TIMEDEL`) and build the PDS.

Background is **not** subtracted for a frequency search; it only dilutes the
fractional rms.  Dead-time correction is not applied, which can bias rms but
not the QPO frequency at the 1 % level.

The data are public; the limitation is not proprietary access.  It is that
Aql X-1 is a transient and 4U 1728-34 has weak/transient kHz QPOs, so a
single-window ΔBIC threshold misses them.

## Multi-scale coadded search

`pipeline/multiscale_survey.py` replaces the single 256 s window with
512, 1024, 2048, 4096 and 8192 s segments.  For each scale it:

- clips the band to the event-mode Nyquist frequency instead of skipping
  coarse data (`0.45/TIMEDEL`);
- records count rate and hardness for state selection;
- fits local broad/twin Lorentzians (Q = 2–100) around every PDS peak;
- reports a model-independent peak/median statistic with a trials penalty.

### Scale comparison

Candidates found at each scale (Aql X-1 and 4U 1728-34: all observations;
4U 1608-52 and 4U 1636-53: the candidate observations only):

| source | 512 s | 1024 s | 2048 s | 4096 s | 8192 s |
|---|---:|---:|---:|---:|---:|
| Aql X-1 | 2 (834–843 Hz) | 1 (834 Hz) | 1 (836 Hz) | 0 | 0 |
| 4U 1608-52 | 1 (775 Hz) | 2 (701–855 Hz) | 1 (854 Hz) | 0 | 0 |
| 4U 1636-53 | 1 (869 Hz) | 1 (875 Hz) | 0 | 0 | 0 |
| 4U 1728-34 | 1 (893 Hz) | 1 (745 Hz) | 2 (745–902 Hz) | 0 | 0 |

### Small segments (1–128 s)

For the six 4U 1608-52 candidate observations, the same QPO frequencies are
recovered at every short scale:

| QPO | 1 s | 2 s | 4 s | 8 s | 16 s | 32 s | 64 s | 128 s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 854 Hz | 961 | 962 | 951 | 990 | 964 | 954 | 974 | 958 |
| 715 Hz | 250 | 258 | 263 | 251 | 260 | 257 | — | 284 |
| 778 Hz | 161 | 187 | 157 | 150 | 149 | 137 | 161 | 164 |
| 846 Hz | 148 | 148 | 149 | 150 | 92 | 151 | 155 | — |

(entries are ΔBIC).  The 1 s PDS has only 1 Hz resolution, yet the 854 Hz line
is detected with ΔBIC ≈ 960 because thousands of 1 s segments are averaged.
The old integrated-rms column grew with segment length because of the `sqrt(k)`
decimation bias, not because the line becomes resolved: at 854 Hz / Q=100 the
line is 8.5 bins wide already at 1 s.  Use the fitted Lorentzian rms, which is
scale-independent (U41).  This directly answers the “buried in the data” concern: the QPO is
present at 1 s and becomes stronger with coadding.

Regenerated 2026-11-30 with the U41 estimator and the U44 barycentre fix
(`pipeline/compare_scales.py`); the comparison covers all four sources.
Aql's long scales are weak (ΔBIC 20–25);
4U 1608-52's long scales are strong (854 Hz, ΔBIC 433 at 2048 s); 4U 1728's
512/1024/2048 lines (893/745/745–902 Hz) are strong; 4U 1636-53's 869/875 Hz
long-scale rows are weak (ΔBIC 31–39) and stay provisional.  4096/8192 s
have too few independent segments in these 1–5 ks exposures.
The old multiscale integrated rms was **not** a continuum effect: the fit
summed (instead of averaged) when decimating, so the rms scaled as `sqrt(k)`
(k = decimation factor, 3–52), and the ±1 % integration window captured only
~28 % of a Q=23 line.  The canonical estimator is now the fitted Lorentzian
rms (its analytic integral is `rms²`), with an integrated-excess cross-check;
for the 4U 1608-52 854 Hz line the defensible value is **7.0 ± 0.4 %**
(25 independent 256 s windows), ×1.02 dead-time ×1.04 background ≈ **7.5 %**.
The 512/1024 s entries below were regenerated with the U41/U42 fixes; the
earlier legacy values are superseded.

Pilot result (first 10 4U 1728-34 observations): a 512 s candidate at
**373.6 Hz** in obsid 10073-01-07-00 (1996-02-23), rms 5.7 %, ΔBIC 8.6,
peak/median 1.94.  This is weak but is exactly the lower-kHz region that the
256 s window missed.  The full 180-observation multi-scale run is complete
(U42: 180 observations, 0 errors; see the scale comparison and
`docs/UNRESOLVED_ITEMS.md`).

## Why Aql X-1 and 4U 1728-34 remain null

This is not a small-sample problem: 297/324 Aql X-1 and 170/180 4U 1728-34
event observations were analysed.  The limits come from sensitivity and state:

- the survey tests one 256 s window at a time with Delta-BIC > 5.  The kHz QPOs
  in these two sources are often weak (2–5 % rms) or transient, so a single
  window does not reach the threshold;
- Aql X-1 is a transient: most archival pointings are quiescence/low state,
  not the outburst intervals where the kHz QPO is strong;
- 4U 1728-34 shows 4–8× PDS peaks (e.g. 372 Hz and 669 Hz) in the coadded
  PDS, but the single-Lorentzian fit gives a negative Delta-BIC because the
  peaks are broad/single-bin at the available resolution;
- several event files have 0.5–1 ms time resolution (Nyquist 500–1000 Hz);
  those are skipped when the requested 1200 Hz band is not reachable.

The next pass must coadd the PDS over each observation (1024 s segments),
adapt the band to the Nyquist frequency instead of skipping, and trigger on
known outburst states.  The 4U 1608-52 and 4U 1636-53 detections show the
corrected pipeline works; Aql X-1 and 4U 1728-34 need that coadded stage.

### Aql X-1 short-segment scan (corrected 2026-11-30)

The 256 s survey found no Aql kHz QPO.  A 1–8192 s scan on all 324
observations (all PCUs, corrected GTIs) finds **23 pointings / 86 rows in
300–900 Hz**, 93 % of them with a <2 % frequency match at another scale.
The best are:

| obsid | frequency (coherent scales) | best ΔBIC | rms | rate (c/s) |
|---|---|---:|---:|---:|
| 30072-01-01-01 | 676.0–680.1 Hz (1–64 s) | 173 | 4.8–6.1 % | 1447 |
| 40047-02-05-00 | 851.9–853.5 Hz (1–16 s) | 61 | 3.9–4.8 % | 1074 |
| 50049-02-15-04 | 812.6–815.5 Hz (1–8 s) | 64 | 5.0–6.6 % | 833 |
| 50049-02-15-03 | 867.5–871.1 Hz (1–128 s) | 60 | 4.0–5.0 % | 1125 |
| 70069-03-03-14 | 759.8–768.0 Hz (1–64 s) | 83 | 6.9–7.6 % | 617 |

The best line (30072) survives the survey-wide `2 ln(705267)` trials penalty
(147) and a 3-peak × 13-scale penalty (139).  The other four survive
`2 ln(N_seg)` and the global 7.3 dB penalty (corrected ΔBIC 30–68).

**Why short segments help:** at 2 s there are 352,559 segment PDS (1671
independent PDS per observation on average) versus 13 at 256 s, so the
√m coadd gain is the mechanism — not that 256 s smears the QPO.  The
physical limit is source state/rate: every candidate is a bright pointing
(median 1033 c/s), and there is no low-state detection at any scale.

**The legacy 256 s survey missed them because it searched each window
separately (no coadd) and used `--event-bit 1` = PCU4 only.**  A 256 s
all-PCU re-check still finds 0/4 window-by-window, while a coadded 256 s
PDS detects 3/4.  So 256 s is not intrinsically too long; the missing coadd
and the PCU selection were.  Caveats: one event file per observation, so
512 s+ is underpowered and 4096/8192 s were not reached; fmax 921.6 Hz, so
upper-kHz QPOs >921.6 Hz were not searched; the top-3-peak preselection
undercounts; ΔBIC is seed-sensitive by ~2–3×; the 40047 line is
energy-concentrated (PHA 8–18) and PCU-dependent, so it needs a dedicated
check.

### Sub-second segments (1/2–1/1024 s)

A 1/2–1/1024 s scan on 20 bright pointings (6 Aql known-line targets,
10 bright Aql controls, 4 4U 1728-34) confirms the resolution argument:

| T | df | class | candidates | reliable |
|---|---:|---|---:|---:|
| 1/2 s | 2 Hz | resolved | 9 | 9 |
| 1/4 s | 4 Hz | resolved | 9 | 9 |
| 1/8 s | 8 Hz | resolved | 9 | 9 |
| 1/16 s | 16 Hz | resolved | 9 | 8 |
| 1/32 s | 32 Hz | marginal | 10 | 5 |
| 1/64 s | 64 Hz | marginal | 7 | 3 |
| 1/128 s | 128 Hz | unresolved | 5 | 4 |
| 1/256 s | 256 Hz | unresolved | 4 | 3 |
| 1/512 s | 512 Hz | unresolved | 3 | 3 |
| 1/1024 s | 1024 Hz | unresolved | 3 | 3 |

All resolved/marginal candidates are the known 1–128 s lines (Δf < half a
resolution element): 4U 1728-34 841 Hz (ΔBIC 548–572 at 1/2 s), 741 Hz
(854), 891 Hz (528–598); the Aql 677/718/764/812/853/870 Hz lines.  The one
no-counterpart candidate (10073-01-03-00, 1120 Hz at 1/32 s, 3.7σ trials) is
weak and absent at every other scale.  Below 1/64 s only unresolved excess
power is detectable (no frequency).  Injection recovery: 2 % rms recovered at
1/2–1/8 s (1/32 only in the brightest pointing), 10 % at every scale.  The
candidate count falls as √T exactly as predicted, so **sub-second segments do
not add real QPO candidates**; 1/64 s and below is the unresolved regime for
Γ≈40 Hz.  The 1–64 s scan remains the product.

**Adopted reliability limit: 1/8 s.**  The reliable-candidate count is 9 at
1/8 s, 8 at 1/16 s, 5 at 1/32 s and 3 at 1/64 s; below 1/8 s the line width is
no longer resolved well enough for a candidate claim, so 1/8 s is the
shortest scale used for QPO candidates.

### Broad-line multi-seed scan (U45)

The archival free scan used a single narrow-line seed; for broad lines that
seed is a noise spike (4U 1636 844 Hz: legacy ΔBIC −34.3 vs +42.7 with
`pipeline/broadline.py`).  The bright-sample scan
(`pipeline/broadline_scan.py`, 24 observations, 424 windows) confirms the
known lines.  The three apparent new 4U 1728-34 rows are **drift components,
not independent lines**: in 20083-01-04-02 the 871.9 Hz bump drifts
842→872 Hz across the observation (r=0.83 with count rate) and a 256 s
two-Lorentzian fit is rejected (ΔBIC −21.2; −11.9 with an independent
optimizer), so it is the high-frequency end of the known 853 Hz line.  The
871.3 and 739.7 Hz rows are the same effect and are de-duplicated.  The
817.4 Hz `broadline_provisional` row in 60032-01-12-00 (4U 1636-53) is
**demoted** by the energy-coherence veto (`docs/VETTING.md`): at 256 s only
the 8-18 PHA band detects it, the joint fit is 823.8 Hz, and the band
inverse-variance frequency differs from 817.4 Hz by 8.6 Hz.  The full
180-observation 4U 1728-34 scan (3,270 windows) adds one genuinely new row,
30042-03-02-00 at 711.27 Hz (7/27 windows, ΔBIC 22.3, Q=55, rms 9.7 %, broad),
which is **kept** as `broadline_provisional`; it is genuine
(episode ΔBIC +128, orbit +133, surrogate FAP <5×10⁻⁴, 13.4σ, all PCUs,
678–713 Hz drift, recurring in 10/173 observations), but the catalogue
parameters are band-edge-biased: use f0≈702 Hz, Q≈25, rms≈9.1 %.  Coverage:
180/352 event files cached, so the scan is one orbit per observation.  The
853 Hz row's catalogue Q=20 is seed-frozen from the
legacy fit; the exact-gradient MLE on the same coadd gives Q≈35–40 and
rms 7.0–7.5 %, and the underlying line drifts 842→872 Hz (intrinsic
Q≈120).  Quote the drift envelope, not Q=20.  The multi-seed module remains
valuable for the 844 Hz fit; the 256 s pass was run as validation only
(`outputs/xronos_survey_256s/`: 8/8 for 4U 1728-34 and 11/11 unmatched rows),
while the 16 s survey remains the catalogue source.

### XRONOS 6.0 official-container survey (2026-12-01)

The full 1,139-observation survey of the four LMXBs was re-run with the **official HEASoft 6.37.1 / XRONOS 6.0** image (`qpo/xronos_pds:latest`, `FROM heasoft:v6.37.1`; see [`HEASOFT_INSTALL.md`](HEASOFT_INSTALL.md#01-xronos-pds-through-the-adapter)).  `pipeline/xronos_survey.py` reads the cached PCA event files (`Event` bit 0 / all PCUs, PHA 0-36, `TIMEZERO` and FITS GTIs), builds a `dt = 1/2048 s` light curve with the gap bins dropped, runs the adapter **once per observation** through `pipeline/runners/run_tool_docker.sh` and keeps only the `qpo_summary.json` envelope.  The PDS uses `nbint = 32768` newbins per interval (**16 s windows**), fractional-rms normalisation (`normalization=2`, no SNR weighting) and the shared bent-null + Lorentzian fit; per-source fit bands are Aql X-1 500-1000 Hz, 4U 1608-52 / 4U 1636-53 600-1000 Hz, 4U 1728-34 700-1000 Hz.  Detection requires the **one-sided Gaussian-equivalent** `significance_sigma >= 3` (`p = 0.5*chi2.sf(2*dlnL, 3)`, `sigma = norm.isf(p)`; zero improvement gives 0, `p=0.05` gives 1.645 sigma) and `Delta BIC > 0` against the null.  The stored survey envelopes were produced before the one-sided/dead-time code changes; their `significance_sigma` and `detected` flags were migrated from the stored `delta_loglike` with `pipeline/recompute_significance.py` (1,471 envelopes, 0 detection-flag flips), and their deleted artefacts are recorded in `pruned_artifacts` so the stored envelopes validate.  The products are `outputs/xronos_survey/<source>/survey.json`, `outputs/xronos_survey/analysis.md` and `outputs/xronos_survey/comparison.md`; `pipeline/xronos_survey_aggregate.py` rebuilds them from the envelopes.

#### Coverage

| source | event observations | analysed (envelope ok) | detected | <=3% line families |
|---|---:|---:|---:|---:|
| AQLX1 | 324 | 324 | 8 | 5 |
| 4U1608 | 367 | 367 | 14 | 8 |
| 4U1636 | 268 | 268 | 31 | 6 |
| 4U1728 | 180 | 180 | 10 | 6 |
| **total** | **1139** | **1139** | **63** | **25** |

All 1,139 envelopes are `status = ok`; there are no failed observations.  This closes the "1,139 survey windows still need event files" caveat of U45.  Of the 1,139 observations, **63** yield a single-epoch line: **16 recovered-known catalogue lines** (within 2%, 0.00-0.57% in frequency; 3 confirmed `survey` lines and 13 `coadded_provisional`/`broadline_provisional` lines) and **47 new candidates** against the rebuilt catalogue.  The pre-veto target list had 17 recovered-known and 46 new; demoting the 817.45 Hz broadline row makes the 60032-01-12-00 822.00 Hz detection a 47th unmatched candidate.  Excluding the separately audited 4U 1728-34 sample (10 detections: 8 recovered-known + 2 new), the other three sources contribute **53** detections (8 recovered-known + 45 new).  **Twelve** catalogue lines in 12 observations have no 2% 16 s survey match (all survey `ok`); the 256 s validation had confirmed 11/11 unmatched rows of the pre-veto catalogue (ΔBIC 15.2–235.3), and the rebuilt catalogue adds one unmatched second line in 70059-01-20-00 (727.91 Hz) that was not part of that validation.

#### Recovered-known QPOs (within 2% of the catalogue)

| source | obsid | catalogue Hz | admission | XRONOS Hz | rel. diff | sigma | Delta BIC |
|---|---|---|---:|---:|---:|---:|---:|
| AQLX1 | 20098-03-07-00 | 766.23 | coadded_provisional | 763.27 | 0.39% | 7.4 | 36 |
| AQLX1 | 30072-01-01-01 | 676.00 | coadded_provisional | 677.33 | 0.20% | 14.8 | 204 |
| AQLX1 | 30072-01-01-03 | 841.00 | coadded_provisional | 839.23 | 0.21% | 13.7 | 170 |
| AQLX1 | 70069-03-02-01 | 772.87 | coadded_provisional | 769.44 | 0.44% | 12.3 | 134 |
| 4U1608 | 70058-01-37-00 | 854.27 | survey | 856.13 | 0.22% | 28.6 | 803 |
| 4U1608 | 70059-01-20-00 | 702.35 | survey | 705.02 | 0.38% | 19.3 | 357 |
| 4U1608 | 70059-03-02-02 | 842.10 | survey | 845.99 | 0.46% | 15.0 | 211 |
| 4U1636 | 60032-05-17-00 | 864.86 | coadded_provisional | 863.94 | 0.11% | 9.9 | 82 |
| 4U1728 | 10073-01-03-00 | 741.00 | coadded_provisional | 741.43 | 0.06% | 17.0 | 274 |
| 4U1728 | 20083-01-03-02 | 892.54 | coadded_provisional | 892.74 | 0.02% | 14.1 | 183 |
| 4U1728 | 20083-01-04-00 | 843.63 | coadded_provisional | 838.80 | 0.57% | 14.6 | 197 |
| 4U1728 | 20083-01-04-02 | 853.01 | coadded_provisional | 853.76 | 0.09% | 16.0 | 243 |
| 4U1728 | 30042-03-02-00 | 711.27 | broadline_provisional | 708.05 | 0.45% | 6.7 | 28 |
| 4U1728 | 50030-03-08-00 | 757.92 | coadded_provisional | 754.44 | 0.46% | 11.1 | 107 |
| 4U1728 | 50030-03-08-01 | 771.80 | coadded_provisional | 770.02 | 0.23% | 11.9 | 125 |
| 4U1728 | 50030-03-08-03 | 768.92 | coadded_provisional | 769.11 | 0.03% | 9.9 | 82 |

Recovery rate per source: AQLX1 4/11, 4U1608 3/7, 4U1636 1/2, 4U1728 8/8 — **16 of 28** catalogue lines are reproduced in frequency, all within 0.57 % and at the 2% tolerance; 3 matched lines are confirmed `survey` and 13 are provisional.  The 12 unmatched lines (in 12 observations) are listed in `outputs/xronos_survey/comparison.md`; the 256 s validation recovered 11/11 unmatched rows of the pre-veto catalogue, and the newly unmatched 727.91 Hz second line in 70059-01-20-00 was outside that validation.

#### Line families

Detected frequencies of each source are clustered into families no wider than 3% (anchor-relative); a family is matched to a catalogue family when the ranges overlap after the same widening.  `none` means the family exists in the survey but not in the catalogue (a genuinely new feature candidate).

| family | range (Hz) | detections | catalogue family |
|---|---:|---:|---|
| AQLX1-F1 | 648.71-648.71 | 1 | **none — new** |
| AQLX1-F2 | 677.33-677.33 | 1 | 676.0-676.0 Hz (1 line) |
| AQLX1-F3 | 701.84-701.84 | 1 | 717.0-717.0 Hz (1 line) |
| AQLX1-F4 | 763.27-777.45 | 3 | 764.0-772.9 Hz (3 lines) |
| AQLX1-F5 | 839.23-854.49 | 2 | 841.0-853.5 Hz (4 lines); 869.0-869.0 Hz (1 line) |
| 4U1608-F1 | 601.21-615.03 | 2 | **none — new** |
| 4U1608-F2 | 658.52-658.52 | 1 | **none — new** (the ex-`xronos_provisional` row was demoted) |
| 4U1608-F3 | 705.02-705.02 | 1 | 702.4-702.4 Hz (1 line) |
| 4U1608-F4 | 735.55-735.55 | 1 | 727.9-727.9 Hz (1 line; widened match) |
| 4U1608-F5 | 761.13-778.68 | 4 | 776.2-776.2 Hz (1 line) |
| 4U1608-F6 | 796.41-799.22 | 2 | 776.2-776.2 Hz (1 line; widened match) |
| 4U1608-F7 | 828.93-845.99 | 2 | 842.1-865.5 Hz (4 lines) |
| 4U1608-F8 | 856.13-856.13 | 1 | 842.1-865.5 Hz (4 lines) |
| 4U1636-F1 | 747.69-762.14 | 4 | **none — new** (747.69 was demoted) |
| 4U1636-F2 | 775.40-783.27 | 2 | **none — new** (775.40 was demoted) |
| 4U1636-F3 | 800.58-824.51 | 8 | **none — new** (817.4 was demoted; 822.00 is the freed 47th candidate) |
| 4U1636-F4 | 825.30-847.36 | 5 | 855.2-864.9 Hz (2 lines; widened match) |
| 4U1636-F5 | 857.92-879.43 | 9 | 855.2-864.9 Hz (2 lines) |
| 4U1636-F6 | 886.35-903.65 | 3 | 855.2-864.9 Hz (2 lines; widened match) |
| 4U1728-F1 | 708.05-708.05 | 1 | 711.3-711.3 Hz (1 line) |
| 4U1728-F2 | 741.43-754.44 | 2 | 741.0-757.9 Hz (2 lines); 768.9-771.8 Hz (2 lines) |
| 4U1728-F3 | 769.11-770.02 | 2 | 741.0-757.9 Hz (2 lines); 768.9-771.8 Hz (2 lines) |
| 4U1728-F4 | 838.80-853.76 | 2 | 843.6-853.0 Hz (2 lines) |
| 4U1728-F5 | 873.02-892.74 | 2 | 843.6-853.0 Hz (2 lines); 892.5-892.5 Hz (1 line) |
| 4U1728-F6 | 923.89-923.89 | 1 | **none — new** |

The families show the same parallel-track pattern as the earlier surveys: Aql X-1 677 Hz (known), 764-777 Hz (known 764-773 Hz family), 839-854 Hz (known 841-869 Hz family) and a single 648.7 Hz new feature; 4U 1608-52 the known 702-728 Hz, 776-781 Hz and 842-874 Hz families plus the new 601/615 Hz and 658 Hz features.  The rebuilt 4U 1636-53 catalogue holds only the two coadded lines at 855.24 Hz and 864.86 Hz, so the 748-783 Hz group and the 800-824/903 Hz regions are "new" relative to the accepted catalogue: they include the veto-demoted 747.69/775.40 Hz rows, the ex-catalogue 817.4 Hz row (demoted), and the now-freed 822.00 Hz detection.  4U 1728-34 shows the known 741, 758-772, 843-853 and 892 Hz families plus a weak 923.9 Hz candidate.

#### Detections >3% outside every known family

| source | obsid | f0 (Hz) | sigma | Delta BIC | nearest catalogue (Hz) | vetting verdict |
|---|---|---:|---:|---:|---:|---|
| 4U1608 | 30062-02-01-01 | 601.21 | 13.9 | 176.6 | 702.35 | drop: band-edge; absorbed by the 702.4 Hz line (2L vs 1L dBIC -26.3) |
| 4U1608 | 90408-01-01-03 | 615.03 | 7.8 | 43.2 | 702.35 | not vetted (<10 sigma) |
| 4U1608 | 30062-02-01-00 | 658.52 | 17.8 | 302.0 | 702.35 | demote: detected in only 1 PHA band(s) (0-8) |
| 4U1636 | 60032-01-05-00 | 747.69 | 10.4 | 90.9 | 855.24 | demote: detected in only 1 PHA band(s) (8-18) |
| 4U1636 | 60032-01-09-03 | 755.35 | 6.0 | 17.1 | 855.24 | not vetted (<10 sigma) |
| 4U1636 | 60032-01-20-01 | 756.24 | 15.5 | 226.1 | 855.24 | drop: absorbed by the known line (2L vs 1L dBIC -26.3) |
| 4U1636 | 50030-02-10-00 | 762.14 | 17.7 | 297.1 | 855.24 | drop: absorbed by the known line (2L vs 1L dBIC -26.3) |
| 4U1636 | 60032-01-24-00 | 775.40 | 10.8 | 99.5 | 855.24 | demote: detected in only 1 PHA band(s) (8-18) |
| 4U1636 | 60032-05-04-00 | 783.27 | 5.3 | 9.2 | 855.24 | not vetted (<10 sigma) |
| 4U1636 | 60032-01-24-01 | 800.58 | 12.6 | 143.5 | 855.24 | not vetted |
| 4U1636 | 60032-01-09-00 | 800.62 | 11.2 | 108.1 | 855.24 | not vetted |
| 4U1636 | 60032-01-10-01 | 816.37 | 15.7 | 230.5 | 855.24 | not vetted |
| 4U1636 | 60032-05-02-00 | 816.40 | 6.3 | 21.4 | 855.24 | not vetted (<10 sigma) |
| 4U1636 | 40028-01-18-00 | 820.60 | 23.4 | 531.9 | 855.24 | not vetted |
| 4U1636 | 60032-01-12-00 | 822.00 | 13.6 | 168.0 | 855.24 | demote: one PHA band (8-18); inverse-variance f0 differs from 817.40 Hz by 8.60 Hz |
| 4U1636 | 60032-01-10-00 | 823.23 | 8.4 | 52.8 | 855.24 | not vetted (<10 sigma) |
| 4U1636 | 30053-02-02-02 | 824.51 | 10.0 | 84.0 | 855.24 | not vetted |
| 4U1636 | 60032-01-10-04 | 825.30 | 9.6 | 74.7 | 855.24 | not vetted (<10 sigma) |
| 4U1636 | 50030-02-05-00 | 903.05 | 7.4 | 36.8 | 864.86 | not vetted (<10 sigma) |
| 4U1636 | 30053-02-01-01 | 903.65 | 9.9 | 80.4 | 864.86 | not vetted (<10 sigma) |
| 4U1728 | 20083-01-04-01 | 923.89 | 5.6 | 12.8 | 892.54 | demote: 0-36 joint dBIC < 10; no band detected |
| AQLX1 | 50049-02-15-05 | 648.71 | 7.7 | 41.3 | 676.00 | not vetted (<10 sigma) |

The original 16 s vetting (only the >=10 sigma rows; weaker rows stay listed but unvetted) re-derived the 16 s PDS on the host from the same events and checked (i) a forced-seed Lorentzian at the candidate frequency, (ii) 25 off-line forced fits at frequencies >=5% away, (iii) a two-Lorentzian fit against the nearest known catalogue line, and (iv) the fit in PHA 0-8, 8-18 and 18-36 keV.  In-family detections were not vetted, as instructed.  A later 256 s energy-coherence veto (`docs/VETTING.md`, re-run 2026-12-14, 0/6 keep) demotes the three `xronos_provisional` rows and the 817.40 Hz broadline row out of the accepted catalogue; 923.89/873.02 Hz were already trials-demoted and were never catalogue rows.

#### 256 s windows: fixed

The original specification asked for 256 s averaging windows (`nbint = 524288`).
`pipeline/statistics.fit_qpo_psd` seeded the QPO Lorentzian from the top residual
PDS bins; at `df = 1/256 Hz` a Q~59 line (FWHM ~14 Hz) spans thousands of bins and
its per-bin signal is below the noise, so the seeds landed on noise spikes and the
fit collapsed to Q=1 / rms=0.  Window scan on 20083-01-04-00 (same drop-mode
light curve, same adapter, before the fix):

| nbint | interval | m | tool detected 838.8 Hz | tool f0 (Hz) | tool dBIC | forced-seed at 838.8 Hz: dlnL |
|---:|---:|---:|---|---:|---:|---:|
| 8192 | 4 s | 923 | yes | 838.80 | +199.7 | - |
| 16384 | 8 s | 461 | yes | 838.77 | +196.4 | - |
| 32768 | 16 s | 231 | yes | 838.80 | +197.3 | - |
| 65536 | 32 s | 115 | **no** | 835.67 | -27.5 | 108.3 |
| 524288 | 256 s | 14 | **no** | 819.15 | -33.7 | 99.6 |

**Fix (2026-12-02).**  `fit_qpo_psd` now takes an optional
`qpo_seeds: list[(f0, Q, rms)]` that appends explicit starting points after the
historical residual-bin seeds; the default `None` leaves the historical start list
and results bit-identical.  `Tools/xronos_pds/run.py::analyse_pds` uses it only at
fine resolution (`df = median(diff(freq)) < 0.05 Hz`): it runs
`pipeline.broadline.broad_excess` and passes the top 3 seeds with SNR >= 5.
Regression tests in `tests/test_xronos_pds.py` cover a fine-df Gamma-noised PDS
with a broad Q~60 840 Hz line (old seeds: ΔBIC -33.7, not detected; new seeds:
detected, ΔBIC > 50) and the bit-identical coarse path.

Real 256 s smoke on 20083-01-04-00: **f0 = 838.893 Hz, Q = 70.0, rms = 4.10 %,
ΔBIC = +166.9** (previously 819.15 Hz / ΔBIC -33.7), ΔlnL = 100.3,
13.8σ, m = 14.  The 16 s path is unchanged: 838.801 Hz / ΔBIC +197.31,
the same values as before the patch.

**256 s validation** (`configs/xronos_survey/256s/*.json`, products in
`outputs/xronos_survey_256s/`; the 16 s survey products are untouched):

*4U 1728-34, all 180 observations* (`--jobs 4`): 175 at the 256 s window and
5 at a shorter window because their light curve cannot form one 256 s window
(106k–295k bins; a fixed `nbint` is now floored to the largest power of two
that fits): **128 s** for 10073-01-10-00, **64 s** for 40027-06-01-04,
40033-06-03-00 and 90406-01-01-00, and **32 s** for 40033-06-02-02.  All 180
envelopes are `ok`; **14** detections.  The 128 s run of 10073-01-10-00 adds a
band-edge 990.34 Hz candidate (ΔBIC 39.0, m=1), which is not one of the eight
catalogue lines below.
**8/8 catalogue lines recovered:**

| obsid | catalogue Hz | 256 s Hz | rel. diff | ΔBIC |
|---|---:|---:|---:|---:|
| 10073-01-03-00 | 741.00 | 741.38 | 0.05 % | 261.4 |
| 20083-01-03-02 | 892.54 | 892.71 | 0.02 % | 174.7 |
| 20083-01-04-00 | 843.63 | 838.89 | 0.56 % | 166.9 |
| 20083-01-04-02 | 853.01 | 853.86 | 0.10 % | 242.2 |
| 30042-03-02-00 | 711.27 | 708.04 | 0.45 % | 45.9 |
| 50030-03-08-00 | 757.92 | 755.35 | 0.34 % | 123.1 |
| 50030-03-08-01 | 771.80 | 769.72 | 0.27 % | 116.1 |
| 50030-03-08-03 | 768.92 | 768.90 | 0.00 % | 89.5 |

*The 11 catalogue lines of the pre-veto catalogue not detected at 16 s* —
**11/11 confirmed at 256 s** (2 % match; the other 256 s runs — Aql X-1 7/7,
4U 1608-52 3/3, 4U 1636-53 1/1 — are all `ok`; m = 3–80).  The rebuilt
catalogue has 12 unmatched lines in 12 observations; the extra one is the
727.91 Hz second line of 70059-01-20-00, which was not part of this validation:

| source | obsid | catalogue Hz | 256 s Hz | rel. diff | ΔBIC | m |
|---|---|---:|---:|---:|---:|---:|
| AQLX1 | 20092-01-02-03 | 848.4 | 848.62 | 0.02 % | 83.4 | 3 |
| AQLX1 | 40047-02-05-00 | 853.5 | 853.69 | 0.02 % | 36.8 | 13 |
| AQLX1 | 40047-03-03-00 | 845.0 | 844.83 | 0.02 % | 84.1 | 13 |
| AQLX1 | 50049-02-15-03 | 869.0 | 870.15 | 0.13 % | 56.5 | 9 |
| AQLX1 | 50049-02-15-04 | 812.6 | 811.92 | 0.08 % | 57.8 | 8 |
| AQLX1 | 50049-02-15-06 | 717.0 | 718.16 | 0.16 % | 111.8 | 8 |
| AQLX1 | 70069-03-03-14 | 764.0 | 764.50 | 0.07 % | 51.3 | 11 |
| 4U1608 | 70059-03-02-03 | 780.1 | 778.80 | 0.17 % | 217.8 | 7 |
| 4U1608 | 70059-03-02-07 | 861.8 | 872.51 | 1.24 % | 15.2 | 14 |
| 4U1608 | 90408-01-01-01 | 870.7 | 869.74 | 0.11 % | 192.7 | 10 |
| 4U1636 | 40028-01-09-00 | 855.2 | 849.89 | 0.63 % | 235.3 | 80 |

The 256 s pass is validation only; the catalogue rows are unchanged and the
16 s survey remains the catalogue source.

#### Survey-wide null calibration (re-run 2026-12-14 with the corrected floor)

`pipeline/xronos_survey_null.py` rebuilt the 16 s averaged PDS **on the host**
for every one of the 1,139 cached observations (no container per observation),
in two off-line bands: 200-500 Hz at `dt = 1/2048 s` and 1100-1400 Hz at
`dt = 1/4096 s` (`nbint = 65536`), both 300 Hz = 4,800 independent frequencies
at `df = 1/16 Hz`.  The identical survey statistic was applied (bent/power-law
null + one Lorentzian, `Delta BIC >= 10`).  Of the nominal 2,278
(observation, band) units, 2,270 are analysable: 4 observations (8 units;
1,139 - 1,135 per band) are shorter than one 16 s window and are excluded.

| band | units | dBIC >= 10 | FAP/unit | 95% Wilson | expected FP / 1,139 (band) or 2,278 (pooled) |
|---|---:|---:|---:|---|---:|
| low 200-500 Hz | 1,135 | 4 | 0.352% | [0.137%, 0.903%] | 4.0 (10.3) |
| high 1100-1400 Hz | 1,135 | 0 | 0.000% | [0.000%, 0.337%] | 0.0 (3.84) |
| pooled | 2,270 | 4 | 0.176% | [0.069%, 0.452%] | 4.0 (10.3) |

The re-run used the corrected floor (per-window `2*<1/r>` plus the per-PCU
dead-time factor; see below).  The pre-registered `0/2,278 -> FAP < 0.17%,
FP < 3.8` claim is now met by **neither** the point estimates (0.176% > 0.17%;
4.0 > 3.8) nor the 95% upper bounds (0.452%; 10.3).  All four crossings are in
the 200-500 Hz band; the clean 1100-1400 Hz band remains **0/1,135** (FAP <
0.337%, expected < 3.84 per 1,139 units — still above the pre-registered
0.17%/3.8) and is the defensible survey-wide bound.  The 200-500 Hz band is
not a clean null: 4U 1728-34 has a known ~363 Hz QPO and low-frequency red
noise is strong; the crossings are broad/low-frequency fits (host rms 2.6%,
3.0%, 19.5%, 37.1%), not kHz-QPO-like lines.

**What the null is and is not.**  The two off-line bands are a *bound* on the
survey-band tail, not an in-band calibration: their red-noise shape, dead time
and background differ from the 500-1000/600-1000/700-1000 Hz survey bands, and
the 60-observation container equivalence check is 4U 1728-34 only.  An in-band
null on signal-free survey-band data is a documented limitation
(`docs/XRONOS_SURVEY_STATISTICS.md`, `docs/UNRESOLVED_ITEMS.md`).  The
analytic single-trial x 4,800 estimate at the `Delta BIC = 10` threshold is
~1.6e-4 (local sigma ~5.4 -> one-sided p ~3.3e-8), 8-11x below the observed
0.132-0.176%: the 4,800 frequencies are correlated, the Delta-BIC cut is not a
fixed p-value, and the real floor/red noise differs from the white-noise null.
This is why the empirical null, not the Gaussian x N rule, is the calibrated
statement (2/4 of the empirical false positives would be kept by Gaussian x N).

The increase from the previous 3/2,270 came from the floor update: replacing
the old `2/mean_rate` floor with the per-window `2*<1/r>` convention (plus the
small per-PCU dead-time factor) moved **AQLX1 20092-01-01-03** from
`Delta BIC = -25.4` (16 s PDS floor 1.079e-3) to `+38.3` (floor 1.275e-3;
f0 = 228.0 Hz, Q = 100, rms = 3.0%); the dead-time factor alone changes the
floor by only 0.2-1.2%.  A container re-run reproduces **2/4** host crossings
(AQLX1 30188-03-11-00 exactly; 4U 1728-34 10073-01-04-00 within 0.3 dBIC) and
does not reproduce the other two (the new 20092 crossing is not detected by
the container; 60429-01-06-00 host f0 210.6 Hz vs container 454.2 Hz).  The
new crossing is therefore a host-rebuild/window-floor effect, not a robust
container detection; it is counted conservatively in the FAP above.

The 60-observation host/container cross-check (re-run with the corrected
floor) gives 0 false positives in each band and the same median `Delta BIC`
(-25.43, the zero-rms BIC floor); median offset 0.00.  55/60 low-band and 60/60
high-band values agree within 1 dBIC; the five low-band outliers (max abs
offset 19.09) are weak excesses below threshold that reflect the per-window
host floor vs the powspec frame rates and window alignment (details in
`docs/XRONOS_SURVEY_STATISTICS.md`).

#### Energy-coherence veto of the six candidate rows (2026-12-03)

`pipeline/xronos_band_vet.py` re-fitted the six flagged rows with 256 s
windows (`dt = 1/2048 s`, 600-1000 Hz) in PHA 0-8, 8-18, 18-36 and 0-36,
seeded at the survey frequency and with the `broad_excess` broad-line seeds.
The pre-registered criterion (stated before the fits in `docs/VETTING.md`):
keep-provisional only if the joint 0-36 fit is detected at `Delta BIC >= 10`,
at least two PHA bands detect at `Delta BIC >= 10` with finite `f0` errors, and
the detected-band frequencies agree within 2 combined standard errors and their
inverse-variance frequency (the overlapping 0-36 fit is not counted again)
agrees with the survey frequency.  A missing error fails closed.  Detection is
`Delta BIC >= 10` alone; the earlier post-hoc `significance_sigma >= 3` condition
was removed (every detected band here has one-sided sigma >= 7.3 anyway).  The
vetting was re-run with the per-PCU dead-time floor; the verdicts are unchanged.

**All six rows are demoted (0/6 keep).**

| source | obsid | survey Hz | 0-8 | 8-18 | 18-36 | 0-36 | verdict |
|---|---|---:|---|---|---|---|---|
| 4U1608 | 30062-02-01-00 | 658.52 | 658.4 (367) | 662.1 (9.9) | - | 659.1 (517) | demote |
| 4U1636 | 60032-01-05-00 | 747.69 | - | 739.6 (41) | - | 747.9 (77) | demote |
| 4U1636 | 60032-01-24-00 | 775.40 | - | 776.4 (27) | - | 774.9 (85) | demote |
| 4U1636 | 60032-01-12-00 | 817.40 | - | 826.0 (50) | - | 823.8 (88) | demote |
| 4U1728 | 20083-01-04-01 | 923.89 | - | - | - | 893.7 (-11) | demote |
| 4U1728 | 40033-06-03-05 | 873.02 | - | - | - | 873.4 (2) | demote |

Entries are fitted `f0` (Hz) and, in parentheses, `Delta BIC`; `-` means not
detected.  The three `xronos_provisional` rows are detected in one PHA band
only at 256 s (4U 1608 658.52 in 0-8; 4U 1636 747.69/775.40 in 8-18), so they
fail the two-band rule.  For 4U 1608 30062-02-01-00 the 8-18 fit sits 0.1
below the `Delta BIC` threshold (9.9); were it counted, its `f0` would differ
from 0-8 by 3.4 combined sigma, but the pre-registered rule does not apply that
comparison because 8-18 is not a detected band.  The 817.4 Hz row is not
reproduced: the 256 s joint fit finds 823.8 Hz (the XRONOS survey detection of
that obsid is 822.0 Hz) and its inverse-variance band frequency disagrees with
817.4 Hz by 8.6 Hz.  The two weak 4U 1728-34 rows are not confirmed at all
(joint `Delta BIC` -10.6 and +1.7; the 923.89 Hz fit is pulled to the known
892.5 Hz line), and their survey-frequency comparison fails closed because no
band is detected.  The 0-8/8-18/0-36 Poisson-floor guards are all below
their warning thresholds (e.g. 30062 0-36 floor/tail-mean = 0.996, no warning);
the 4U 1728 18-36 and 40033 0-36 fits triggered the null-fit retry with the
uncorrected floor and converged, leaving the verdicts unchanged.

A demotion is a **status** change, not evidence that the 16 s detections are
false; it means the pre-registered energy-coherence criterion is not met.  The
three `xronos_provisional` rows return to the candidate target list and, with
the 817.40 Hz broadline row, are written as `status = demoted` in
`qpo_frequency_catalog_demoted.csv` (not in the accepted catalogue).  The
candidate funnel is **46 -> 41** after the per-row Gaussian x N trials
correction, **-> 38** after this veto; against the rebuilt catalogue (which
frees the 60032-01-12-00 822.00 Hz detection) it is 47 -> 42 -> 38.  The
empirical survey-wide null (4/2,270 units ≥ ΔBIC 10; FAP 0.176%, expected
4.0 false positives per 2,278 units, 95% upper 10.3) is reconciled with the
Gaussian x N rule in `docs/XRONOS_SURVEY_STATISTICS.md`: the null's own false
positives would be kept by the Gaussian x N rule in 2/4 cases, so the 38
survivors are a target list with a non-zero false-positive rate, not 38
confirmed QPOs.

#### Superseded 60-observation null (2026-12-02)

The first null (`pipeline/xronos_null_calibration.py`) ran the container on 60
of the 180 4U 1728-34 observations in the same two off-line bands.  It found
**0/60** threshold crossings per band: every null fit returned the rms = 0
solution (`Delta BIC = -25.43`).  Re-running it with the corrected per-PCU /
per-window floor gives the same **0/60** in each band (median `Delta BIC`
-25.43; one low-band guard retry on the short observation 40033-06-02-02) and
the per-source per-epoch trials give 46 pre-veto new candidates, 0 demoted below 3
sigma and 40 at >=5 sigma.  This remains **superseded** by the survey-wide host
rebuild above: the 60-observation container products are retained only as the
equivalence check (0 host and 0 container false positives per band, same
median `Delta BIC`, 55/60 low-band and 60/60 high-band values within 1 dBIC).

**Dead time.**  The RXTE PCA has a non-paralyzable dead time `td ~ 10 us`
(Belloni's timing lectures).  The 63 detections have total all-PCU rates of
0.50-3.07 kcts/s; **per PCU** the rate is `R/N_pcu`, so the fractional-rms
white-noise level of the summed stream is suppressed by
`1 - 2*tau*(sum r_i^2 / R) ≈ 1 - 2*(R/N_pcu)*td = 0.2-1.2%` for five PCUs
(0.25-1.5% for four, 0.33-2.0% for three, up to 3.1% for two; the cached
products carry `n_pcu` 2-5, mostly 5), **not** the literal total-rate `1.0-6.1%` (which
over-corrects by the PCU count).  The measured 900-1000 Hz fractional-PDS mean
of 4U 1608-52 30062-02-01-00 (R = 1,598 cts/s; PCUID=255 all-PCU merged file,
`n_pcu=5`) is `1.250e-3`, matching `2/R = 1.252e-3`; the total-rate floor would
be `1.212e-3` (3.0% low) and indeed made that band's null fit fail (the
literal-formula rerun gave `dBIC = 31,132` instead of 497 with the old floor,
or 517 with the per-PCU floor, before the guard).
The adopted implementation therefore passes the per-PCU rate
(`statistics.poisson_floor(..., dead_time_s=10 us, n_pcu=N)`, with unique
PCUID 0-4 when present and `n_pcu=5` default for PCUID=255) through
`Tools/xronos_pds`, `xronos_band_vet`, `xronos_survey_null` and
`broad_transient`; the Python reference tools keep `dead_time_s=0`.  A guard
compares the floor with the measured band-PDS median and high-frequency mean
and warns/retries with the uncorrected floor if the floor is >2% below the
high-frequency mean or the null fit fails.  On 30062 0-36 the per-PCU floor is
`1.2437e-3` (floor/median = 1.033, floor/tail-mean = 0.996, no warning; null
converged); the 4U 1728-34 18-36 and 40033 0-36 fits needed the null-fit retry
and converged unchanged.

The bias of *omitting* the per-PCU correction is small: a 1.2% floor error at
3.07 kcts/s changes a Q~100, 6%-rms line's recovered rms by +0.1% (5.75% vs
5.74%, `m ~ 220`, 12/12 detections).  The literal total-rate 6.1% floor error
instead biases the same line low by 11-22% (4.5-5.1% vs 5.7%) and can collapse
short-coadd (`m ~ 14`) fits to rms = 0.  The dead-time notch at `1/td ~ 100 kHz`
is two orders of magnitude above the band and `sinc^2(pi nu td) > 0.999`
across 600-1000 Hz; only the brightest non-detections (~11 kcts/s) reach a
~10% dead-time fraction.  The stored 16 s survey envelopes predate this
change; their sigma/detected flags were migrated from stored `delta_loglike`,
while the host survey-wide null, the vetting and the 60-observation container
calibration were re-run with the per-PCU floor.

Reproduce the superseded 60-observation products with::

    .venv/bin/python pipeline/xronos_null_calibration.py --key 4U1728 \
        --n-obs 60 --jobs 8
    .venv/bin/python pipeline/xronos_null_calibration.py --report-only

and the survey-wide calibration with::

    .venv/bin/python pipeline/xronos_survey_null.py --jobs 8 --write-doc
    .venv/bin/python pipeline/xronos_survey_null.py --report-only --write-doc

#### Caveats

- One orbit event file per observation (the cached `url` product), so the 16 s PDS is per-orbit; multi-orbit coadds remain a follow-up.
- No barycentric correction; frequencies can differ from barycentred literature values at the <0.01 % level, far below the 2% catalogue match.
- `Delta BIC` is a single-epoch, single-trial value.  The survey-wide null
  (`docs/XRONOS_SURVEY_STATISTICS.md`, all 1,139 observations, two off-line
  bands, re-run with the corrected floor) gives **4/2,270** threshold
  crossings (0.176% per observation-band, 95% upper 0.452%; **0/1,135** in
  the clean 1100-1400 Hz band).  The survey multiplicity is derived per
  source: `N = 324x8000 + 367x6400 + 268x6400 + 180x4800 = 7,520,000`
  (AQLX1 2,592,000; 4U1608 2,348,800; 4U1636 1,715,200; 4U1728 864,000),
  applied **once** to each row's single-trial p.  It leaves **41/46** rows
  (pre-veto list; **42/47** against the rebuilt catalogue) at >=3 sigma and
  demotes the five weakest (5.34-5.99 sigma local, one-sided) to 0.53-2.42
  sigma; using only the per-source survey multiplicity gives 1.42-2.92 sigma
  and changes no verdict.  The per-source per-epoch N_ind and the
  per-source-only `sigma_trials` are diagnostics and are not chained into the
  headline p-value.  The energy-coherence veto then demotes 3 of the 41
  (4 of the 42, including the freed 822.00 Hz detection), leaving **38**
  survivors (funnel 46 -> 41 -> 38 / 47 -> 42 -> 38).  The empirical null's
  4 false positives would be kept by the Gaussian x N rule in 2/4 cases, so
  the 38 are a target list with a non-zero false-positive rate, not 38
  confirmed QPOs.
- The catalogue's confirmed (7) and provisional (21) lines are the accepted
  sample; the 16 recovered-known lines are validated by catalogue matches, and
  the 47 new candidates are a target list for epoch stacking and
  two-Lorentzian / energy-resolved vetting before any catalogue update.

- The 256 s validation products (`outputs/xronos_survey_256s/`) are validation only and do not change the catalogue.

- `pipeline/validate_outputs.py` now walks every nested envelope tree
  (`outputs/**/qpo_summary.json`, excluding the aggregate `comparison`/`scores`/
  `report` trees): **1,556** envelopes, **0** known skips, **1,556** validated,
  and **0** errors (the five short 4U 1728-34 observations now run at shorter
  128/64/32 s windows).  The XRONOS survey keeps only
  `qpo_summary.json`; the discarded artefact names are recorded in
  `pruned_artifacts` so the stored envelopes stay valid.

## Paper settings and reproduction

| paper | source | segments | energy | PDS band | fit |
|---|---|---:|---|---|---|
| Mendez et al. 1998/1999 | 4U 1608-52 | 64 s | 2–60 keV | 1/64–2048 Hz, fit 256–3000 Hz | per-segment Lorentzian, shift/add, twin Lorentzians |
| Mendez et al. 1999 (4U 1728) | 4U 1728-34 | 64 s | 2–60 keV | 100 Hz–Nyquist | per-segment Lorentzian, 8 averaged spectra |
| Zhang et al. 1998 | Aql X-1 | 64 s | 2–10 keV | 200–2000 Hz | constant + Lorentzian |
| Wijnands et al. 1997 | 4U 1636-53 | 64 s | 2–60 keV | 100 Hz–Nyquist | Lorentzian |

Reproduction with `pipeline/multiscale_survey.py --scales 64 --f-min 200 --f-max 2000`:

| source | obsid | date (UTC) | frequency | Q | rms | ΔBIC | paper range |
|---|---|---:|---:|---:|---:|---:|---|
| 4U 1728-34 | 20083-01-04-00 | 1997-09-26 | **841.0 Hz** (1–8 s; 847 Hz at 128 s) | ≈20 | 7.1 % | 118 | lower 615–895 Hz |
| 4U 1608-52 | 70058-01-37-00 | 2002-09-08 | **854 Hz** | ≥100 | 7.0 % | 2472 | lower 470–865 Hz |
| 4U 1608-52 | 70059-01-20-00 | 2002-09-07 | **715 Hz** | ~20–100 | 8.8 % | 377 | lower 470–865 Hz |
| 4U 1636-53 | 60032-01-10-00 | 2001-09-10 | ~~810 Hz~~ **withdrawn** (U38) | - | - | - | kHz range |

The 4U 1728-34 observation is the same 1997-09-26 pointing used by Mendez
et al.; after fixing the barycentre/GTI misalignment (U44) the 1–8 s coadd
gives 841.0–843.6 Hz (ΔBIC 114–127, Q≈20, rms 7.1 %), inside their
615–895 Hz band.  The old 842.1 Hz frequency is therefore confirmed; the
813.8 Hz "excess" was the binning artefact.

Aql X-1: the paper's 1997-03-01 burst observation (20098-03-08-00) was
recovered from the public PPS `FS37`/`SE1` event files with 64 s segments,
2–10 keV, all PCUs and the FITS GTIs: PRE **814.24 ± 0.95 Hz** (≈7σ after the
look-elsewhere correction), POST **772.61 ± 0.69 Hz** (≈4σ, marginal alone),
shift **41.6 ± 1.2 Hz** vs the published 37 ± 5 Hz.  The earlier 96 s / 100 s
null was a sensitivity limit, not evidence of absence; the EDF is not public
and not needed.  Evidence product:
[`outputs/aql_burst/`](../outputs/aql_burst/README.md); full analysis
[`EDF_ACCESS.md`](EDF_ACCESS.md).

The true RXTE `Event` layout was recovered from the SE1 file by requiring
100 % row-by-row equality with the independent `PCUID` and `PHA` columns:

| bits | field |
|---|---|
| 0 | good-event flag (always 1) |
| 1–3 | PCU ID (bit 3 = LSB) |
| 4–9 | PHA channel (bit 4 = MSB) |
| 10–15 | unused/toggle |

Decoded `FS37_5f3f6a0-5f40421.gz` (E_125us_64M) with this layout: the event
mode caps at **16,332 events/s** in the peak burst second (0.398 s live), while
the independent `FS3f` burst catcher records **41,975 c/s** and the live-time
geometry implies 41,087 c/s — the paper's >40,000 c/s.  No EDF/ODF product is
public for this obsid (15 subsystem directories, none `edf`/`odf`); the
truncation was onboard, so the missing 61 % of the peak second never reached
the ground.  The QPO analysis uses persistent photons only and recovers the
813→776 Hz pair; `FS3f` also recovers the published 549 Hz burst NCO.

## Multi-file observations

An RXTE observation is stored as several `pca/*.evt.gz` files (one per orbit).
The first survey version used only the first file, which is why 4U 1728-34
showed only a few 64 s segments.  `pipeline/paper_pipeline.py` now reads a
glob of all event files, concatenates the GTIs and applies the per-segment
fit/shift-add.  On 20083-01-04-00 the corrected short-scale coadd
gives **841.0–843.6 Hz** (1–8 s), inside the paper's 615–895 Hz band.

## What is claimed

- **Accepted catalogue (rebuilt 2026-12-14):** **28 lines in 27 observations** —
  7 confirmed 4U 1608-52 `survey` lines, 21 provisional lines (20
  `coadded_provisional` + 1 `broadline_provisional`), 4 veto-demoted, 1
  U38-withdrawn and 3 rejected (`outputs/archival_survey/qpo_frequency_catalog.csv`).
- **4U 1608-52:** several real kHz QPOs, strongest at 854 Hz (7 % rms,
  ΔBIC 2472); 715, 776, 842 and 865 Hz also detected.
- **4U 1636-53:** the single-window 844 Hz candidate (ΔBIC 46) is **withdrawn**
  after the scan-max look-elsewhere (2026-12-14): the excess is real in PHA>8
  (6 episodes / 19 windows, coadded ΔBIC 909, Q=71, rms 9.7 %) but the
  episode-count scan-max probability is p_scan = 0.646 all-energy (p_trial
  0.036, N_eff 28.7) and 0.135 hard band (p_trial 0.0051 = 0/196, 95% upper
  0.35, N_eff 28.4), so the pre-registered all-energy p_scan < 0.01 rule fails
  and the 844.11 Hz catalogue row is `withdrawn`.  The earlier 810 Hz claim was
  already withdrawn as a circular fixed-frequency fit; the accepted 4U 1636-53
  catalogue holds only the two coadded provisional lines at 855.24 and
  864.86 Hz.
- **4U 1728-34:** a real kHz QPO at **841.0–843.6 Hz** (1–8 s; Q≈20; rms
  7.1 %; ΔBIC 114–127), coherent at 128 s (847.4 Hz, ΔBIC 117), inside the
  paper's 615–895 Hz track.  The earlier 813.8 Hz "broad excess" was a
  barycentre/GTI binning artefact (U44), not a line; the old 842.1 Hz value
  is consistent in frequency.  The corrected full 512–8192 s run is complete
  (U42: 180 observations, 0 errors; 512/1024/2048 s candidates at
  893/745/745–902 Hz, 4096/8192 s none).
- **Aql X-1:** the 1,139-observation XRONOS 16 s survey yields 8 detections and
  the rebuilt catalogue has 11 `coadded_provisional` lines (no confirmed
  lines); the old 100 Hz lower-edge fit is rejected.  The 1997-03-01 burst
  QPO is recovered from public PPS data: PRE **814.2 Hz** (≈7σ), POST
  **772.6 Hz** (≈4σ), drift 41.6 ± 1.2 Hz
  ([`outputs/aql_burst/`](../outputs/aql_burst/README.md)).

No secure soft/hard lag is claimed for any source: the coherence is below the
99.9 % threshold in every case.
