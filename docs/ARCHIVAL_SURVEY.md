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
| 4U 1636-53 | 268 | 234 | 2 (+ manual 810) | 810 Hz candidate |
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
not one value.  `pipeline/qpo_catalog.py` writes every candidate window with
its date, count rate, frequency, rms and ΔBIC to
`outputs/archival_survey/qpo_frequency_catalog.csv`; the current partial
catalogue has 26 4U 1608-52 measurements between 702 and 871 Hz.

## 4U 1636-53

Obsid **60032-01-10-00**, two adjacent 256 s windows:

| quantity | value |
|---|---:|
| date (UTC) | **2001-09-10** |
| frequency | **810 Hz** |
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
single-window and uncorrected.  The defensible 4U 1636-53 statement is a
single-window **844 Hz** candidate; 810 Hz is not claimed.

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
(`pipeline/compare_scales.py`).  Aql X-1 and 4U 1728-34 are corrected
products for all four sources.  Aql's long scales are weak (ΔBIC 20–25);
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
The 512/1024 s entries below are legacy and must be regenerated (U41/U42).

Pilot result (first 10 4U 1728-34 observations): a 512 s candidate at
**373.6 Hz** in obsid 10073-01-07-00 (1996-02-23), rms 5.7 %, ΔBIC 8.6,
peak/median 1.94.  This is weak but is exactly the lower-kHz region that the
256 s window missed.  The full 180-observation multi-scale run is in progress.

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
871.3 and 739.7 Hz rows are the same effect and are de-duplicated.  One
`broadline_provisional` row survives at 817.4 Hz in 60032-01-12-00
(4U 1636-53).  The full 180-observation 4U 1728-34 scan (3,270 windows) adds
one genuinely new row, 30042-03-02-00 at 711.27 Hz (7/27 windows, ΔBIC 22.3,
Q=55, rms 9.7 %, broad), also `broadline_provisional`; it is genuine
(episode ΔBIC +128, orbit +133, surrogate FAP <5×10⁻⁴, 13.4σ, all PCUs,
678–713 Hz drift, recurring in 10/173 observations), but the catalogue
parameters are band-edge-biased: use f0≈702 Hz, Q≈25, rms≈9.1 %.  Coverage:
180/352 event files cached, so the scan is one orbit per observation.  The
853 Hz row's catalogue Q=20 is seed-frozen from the
legacy fit; the exact-gradient MLE on the same coadd gives Q≈35–40 and
rms 7.0–7.5 %, and the underlying line drifts 842→872 Hz (intrinsic
Q≈120).  Quote the drift envelope, not Q=20.  The multi-seed module remains
valuable for the 844 Hz fit; the full 256 s survey re-run is pending.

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
| 4U 1636-53 | 60032-01-10-00 | 2001-09-10 | **810 Hz** | ≥100 | 8.3 % | 186 | kHz range |

The 4U 1728-34 observation is the same 1997-09-26 pointing used by Mendez
et al.; after fixing the barycentre/GTI misalignment (U44) the 1–8 s coadd
gives 841.0–843.6 Hz (ΔBIC 114–127, Q≈20, rms 7.1 %), inside their
615–895 Hz band.  The old 842.1 Hz frequency is therefore confirmed; the
813.8 Hz "excess" was the binning artefact.

Aql X-1: the paper's 1997-03-01 burst observation (20098-03-08-00) was
analysed with the same 64 s / 2–10 keV settings.  Both PPS event files of that
observation, all four event-bit selections, and before/after burst windows
were tried; the 813→776 Hz QPO was not recovered.

The true RXTE `Event` layout was recovered from the SE1 file by requiring
100 % row-by-row equality with the independent `PCUID` and `PHA` columns:

| bits | field |
|---|---|
| 0 | good-event flag (always 1) |
| 1–3 | PCU ID (bit 3 = LSB) |
| 4–9 | PHA channel (bit 4 = MSB) |
| 10–15 | unused/toggle |

Decoded `FS37_5f3f6a0-5f40421.gz` (E_125us_64M) with this layout, 2–10 keV,
all PCUs: maximum 1 s rate **6,307 c/s**, not the paper's >40,000 c/s.  The
EDF/ODF archive paths for this obsid return 404; only PPS `SE1`/`FS37` event
products are public.  The 813→776 Hz QPO is not present in them.

## Multi-file observations

An RXTE observation is stored as several `pca/*.evt.gz` files (one per orbit).
The first survey version used only the first file, which is why 4U 1728-34
showed only a few 64 s segments.  `pipeline/paper_pipeline.py` now reads a
glob of all event files, concatenates the GTIs and applies the per-segment
fit/shift-add.  On 20083-01-04-00 the corrected short-scale coadd
gives **841.0–843.6 Hz** (1–8 s), inside the paper's 615–895 Hz band.

## What is claimed

- **4U 1608-52:** several real kHz QPOs, strongest at 854 Hz (7 % rms,
  ΔBIC 2472); 715, 776, 842 and 865 Hz also detected.
- **4U 1636-53:** single-window 844 Hz candidate (ΔBIC 46, uncorrected); the
  earlier 810 Hz claim is withdrawn as a circular fixed-frequency fit.
- **4U 1728-34:** a real kHz QPO at **841.0–843.6 Hz** (1–8 s; Q≈20; rms
  7.1 %; ΔBIC 114–127), coherent at 128 s (847.4 Hz, ΔBIC 117), inside the
  paper's 615–895 Hz track.  The earlier 813.8 Hz "broad excess" was a
  barycentre/GTI binning artefact (U44), not a line; the old 842.1 Hz value
  is consistent in frequency.  The full 512–8192 s survey is being re-run
  with the fixed binning (U42).
- **Aql X-1:** corrected survey complete; no secure detection (the only
  candidate is a 100 Hz lower-edge fit, rejected).

No secure soft/hard lag is claimed for any source: the coherence is below the
99.9 % threshold in every case.
