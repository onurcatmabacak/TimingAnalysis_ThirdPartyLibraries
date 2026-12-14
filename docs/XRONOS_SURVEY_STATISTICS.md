# XRONOS survey-wide statistics: null calibration and trials

Generated 2026-12-14T19:05:39 by `pipeline/xronos_survey_null.py`.
This is the survey-wide null calibration that replaces the 60-observation
4U 1728-34 subsample.  Every number below is reproducible with
`--report-only` from the checkpoints in
`work/xronos_survey_null_parts/`.

## Design

* **Data**: all 1,139 cached PCA event files of the four sources
  (`work/multiscale/<KEY>/<obsid>/*.evt.gz`), PHA 0-36, `Event` bit 0
  (all PCUs), `TIMEZERO` and the FITS GTIs applied, one orbit per
  observation.
* **PDS**: 16 s windows binned straight from the events (no zero-fill;
  only windows fully inside a GTI are used), fractional-rms
  normalisation (`leahy / mean_rate`), averaged over every full window
  of the observation with the Gamma likelihood for `m` averaged powers.
* **Poisson floor**: per-window `2*<1/r>` convention with the RXTE PCA
  dead-time factor `1 - 2*(r_mean/n_pcu)*tau` (`tau = 10 us`;
  the dead-time rate is the per-PCU rate, using PCUID 0-4 when present
  and default `n_pcu=5` for PCUID=255 all-PCU merged files).  This is
  0.2-1.2% at 0.5-3.07 kcts/s total, not the literal total-rate
  1.0-6.1%; the measured 900-1000 Hz floor of 4U 1608-52 30062-02-01-00
  (1.250e-3 vs 2/R=1.252e-3) confirms the per-PCU rate.  A guard
  compares the floor with the measured band PDS and warns/retries if the
  floor is below the white level or the null fit fails.
* **Two off-line bands**: low 200-500 Hz at `dt = 1/2048 s`,
  `nbint = 32768`; high 1100-1400 Hz at `dt = 1/4096 s`,
  `nbint = 65536`.  Both span 300 Hz = 4,800 independent frequencies at
  `df = 1/16 Hz`, the survey's windowing and averaging.
* **Detection statistic**: the identical survey machinery,
  `statistics.fit_qpo_psd` (bent-or-power-law null + one Lorentzian,
  multi-start) with the candidate threshold `Delta BIC >= 10`.
* **No container per observation**: the PDS is rebuilt on the host and
  cross-checked against the existing container calibration below.

## Units and multiplicity convention

* Units: 1139 observations x 2 off-line bands = **2278 (observation, band) units**.  Of these,
**2270** are analysable: 4 observations (8 units;
  1,139 - 1,135 per band) are shorter than one
  16 s window and are excluded (reported per band below).
* The empirical per-unit FAP is the fraction of those units whose
  *maximum* statistic crosses `Delta BIC = 10`.  Each unit is one test
  of a 300 Hz band, so this number already includes that band's 4,800
  independent frequencies.  It is **not** multiplied by 4,800 again.
* Per-row headline FAP: the single-trial Gaussian p from the row's
  `significance_sigma` is multiplied **once** by the survey-wide
  multiplicity `N = 7,520,000`, derived per source below.

| source | observations | survey band (Hz) | N_ind per epoch | survey trials N_source |
|---|---:|---|---:|---:|
| AQLX1 | 324 | 500-1000 | 8000 | 2,592,000 |
| 4U1608 | 367 | 600-1000 | 6400 | 2,348,800 |
| 4U1636 | 268 | 600-1000 | 6400 | 1,715,200 |
| 4U1728 | 180 | 700-1000 | 4800 | 864,000 |

Total: `324x8000 + 367x6400 + 268x6400 + 180x4800 = 7,520,000`.  The per-source per-epoch N_ind and the
per-source survey `sigma_trials (source)` in the trials table are
diagnostics; neither is chained into the headline p-value.

## Null calibration

| band | N units | dBIC >= 10 | FAP per unit | 95% Wilson | expected FP / 1,139 (band) or 2,278 (pooled) | 95% upper |
|---|---:|---:|---:|---|---:|---:|
| low 200-500 Hz | 1135 | 4 | 0.00352 | [0.00137, 0.00903] | 4.0 | 10.28 |
| high 1100-1400 Hz | 1135 | 0 | 0.00000 | [0.00000, 0.00337] | 0.0 | 3.84 |
| **pooled** | 2270 | 4 | 0.00176 | [0.00069, 0.00452] | 4.0 | 10.30 |

`expected FP` is per 1,139 units for a single band row and per 2,278
for the pooled row.  The clean high band (0/1,135) gives a 95% upper
limit of 0.337% and 3.84 expected false positives per 1,139 units,
which is still above the pre-registered 0.17% / 3.8.

<!-- PREDICTION-CHECK -->
**4/2270** off-line units
cross the threshold: per-unit FAP = 0.176% (95% Wilson [0.069%, 0.452%]).  Extrapolated to the
nominal 2,278 units this is 4.0 expected
false positives (95% upper 10.3).

The pre-registered claim was **0/2,278 → FAP < 0.17%, FP < 3.8**.
**Neither the point estimates nor the 95% upper bounds meet it** (point FAP 0.176% vs <0.17%, point expected FP 4.0 vs <3.8; 95% upper FAP 0.452%, expected 10.3).
All 4 crossings are in the **200-500 Hz** band
(the clean 1100-1400 Hz band gives **0/1135**, FAP < 0.337%, expected < 3.84 per 1,139 units — still above the pre-registered 0.17%/3.8).
The 200-500 Hz band is not a clean null: 4U 1728-34 has a known
~363 Hz QPO and the low-frequency red noise is strong; the
crossings are broad/low-frequency fits (host rms 2.6%, 3.0%, 19.5%, 37.1%) rather than
kHz-QPO-like lines.

### Container re-run of the crossings

| source | obsid | band | host f0 (Hz) | host dBIC | container f0 (Hz) | container dBIC | reproduced |
|---|---|---|---:|---:|---:|---:|---|
| AQLX1 | 60429-01-06-00 | low | 210.57 | 25.09 | 454.23 | -25.43 | no |
| AQLX1 | 30188-03-11-00 | low | 276.32 | 12.61 | 276.32 | 12.61 | yes |
| AQLX1 | 20092-01-01-03 | low | 228.04 | 38.32 | 400.98 | -25.43 | no |
| 4U1728 | 10073-01-04-00 | low | 466.82 | 19.23 | 468.30 | 19.49 | yes |

2/4 host crossings are reproduced by the
container re-run; crossings that are real in the data
reproduce, window-alignment fluctuations of the host rebuild
do not.

## Host/container equivalence (60 observations)

| band | N | container FP | host FP | median dBIC (container / host) | median offset | max abs offset | r |
|---|---:|---:|---:|---|---:|---:|---:|
| low | 60 | 0 | 0 | -25.43 / -25.43 | 0.00 | 19.09 | -0.033 |
| high | 60 | 0 | 0 | -25.43 / -25.43 | 0.00 | 0.00 | 0.185 |

The host rebuild reproduces the container null: both give **0 false positives** in each band; median dBIC (container / host) -25.43 / -25.43, -25.43 / -25.43.  low: 55/60 within 1 dBIC, max abs offset 19.09; high: 60/60 within 1 dBIC, max abs offset 0.00.
The dBIC correlation is not informative because almost every value sits on the floor.
Outliers (> 1 dBIC): 10073-01-06-00, 20083-01-01-01, 40019-03-01-01, 40019-03-01-02, 70028-01-01-00; weak excesses far below the threshold reflect the different window alignment of the two light-curve builders.

## Per-row FAP and trials (47 current candidates, 46 pre-veto; 3 provisional inside)

`N = 7,520,000` applied once to every row.  Verdict is
*demote* when the survey-wide `sigma_trials < 3`; the per-source survey
multiplicity `sigma_trials (source)` is a diagnostic and is reported
alongside.

| source | obsid | f0 (Hz) | dBIC | local sigma | N_ind/epoch | p_trials (7.52e6) | sigma_trials | sigma_trials (source) | verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 4U1636 | 60032-05-04-00 | 783.27 | 9 | 5.34 | 6400 | 2.98e-01 | 0.53 | 1.42 | **demote** |
| 4U1728 | 40033-06-03-05 | 873.02 | 12 | 5.51 | 4800 | 1.26e-01 | 1.15 | 2.16 | **demote** |
| 4U1728 | 20083-01-04-01 | 923.89 | 13 | 5.58 | 4800 | 8.86e-02 | 1.35 | 2.30 | **demote** |
| 4U1636 | 60032-05-09-01 | 886.35 | 15 | 5.83 | 6400 | 2.09e-02 | 2.04 | 2.59 | **demote** |
| 4U1636 | 60032-01-09-03 | 755.35 | 17 | 5.99 | 6400 | 7.67e-03 | 2.42 | 2.92 | **demote** |
| 4U1636 | 60032-05-02-00 | 816.40 | 21 | 6.33 | 6400 | 9.22e-04 | 3.11 | 3.53 | **keep** |
| AQLX1 | 60429-01-05-00 | 777.45 | 30 | 7.03 | 8000 | 7.78e-06 | 4.32 | 4.55 | **keep** |
| 4U1636 | 50030-02-05-00 | 903.05 | 37 | 7.41 | 6400 | 4.76e-07 | 4.90 | 5.18 | **keep** |
| AQLX1 | 50049-02-15-05 | 648.71 | 41 | 7.74 | 8000 | 3.73e-08 | 5.38 | 5.57 | **keep** |
| AQLX1 | 70069-03-03-09 | 701.84 | 41 | 7.74 | 8000 | 3.71e-08 | 5.38 | 5.57 | **keep** |
| 4U1608 | 90408-01-01-03 | 615.03 | 43 | 7.81 | 6400 | 2.11e-08 | 5.48 | 5.68 | **keep** |
| 4U1636 | 60032-01-10-00 | 823.23 | 53 | 8.39 | 6400 | 1.76e-10 | 6.27 | 6.50 | **keep** |
| 4U1608 | 70059-03-02-05 | 772.99 | 58 | 8.66 | 6400 | 1.70e-11 | 6.63 | 6.80 | **keep** |
| AQLX1 | 40047-03-02-00 | 854.49 | 58 | 8.72 | 8000 | 1.03e-11 | 6.70 | 6.86 | **keep** |
| 4U1636 | 60032-01-10-04 | 825.30 | 75 | 9.58 | 6400 | 3.65e-15 | 7.78 | 7.96 | **keep** |
| 4U1636 | 30053-02-01-01 | 903.65 | 80 | 9.87 | 6400 | 2.08e-16 | 8.13 | 8.31 | **keep** |
| 4U1636 | 30053-02-02-02 | 824.51 | 84 | 10.05 | 6400 | 3.59e-17 | 8.34 | 8.52 | **keep** |
| 4U1636 | 60032-01-05-00 | 747.69 | 91 | 10.38 | 6400 | 1.20e-18 | 8.74 | 8.90 | **keep** |
| 4U1636 | 60032-01-24-00 | 775.40 | 100 | 10.78 | 6400 | 1.60e-20 | 9.21 | 9.37 | **keep** |
| 4U1636 | 40028-01-05-00 | 835.59 | 101 | 10.84 | 6400 | 8.10e-21 | 9.28 | 9.44 | **keep** |
| 4U1636 | 60032-01-09-00 | 800.62 | 108 | 11.17 | 6400 | 2.27e-22 | 9.66 | 9.81 | **keep** |
| 4U1636 | 10088-01-06-07 | 879.43 | 126 | 11.93 | 6400 | 3.11e-26 | 10.53 | 10.67 | **keep** |
| 4U1636 | 60032-01-09-01 | 839.77 | 141 | 12.54 | 6400 | 1.69e-29 | 11.22 | 11.35 | **keep** |
| 4U1636 | 60032-01-24-01 | 800.58 | 144 | 12.63 | 6400 | 5.19e-30 | 11.32 | 11.45 | **keep** |
| 4U1636 | 40028-01-06-01 | 870.41 | 154 | 13.03 | 6400 | 3.17e-32 | 11.76 | 11.88 | **keep** |
| 4U1636 | 60032-01-12-00 | 822.00 | 168 | 13.56 | 6400 | 2.77e-35 | 12.34 | 12.46 | **keep** |
| 4U1636 | 50030-02-03-01 | 868.13 | 176 | 13.83 | 6400 | 6.29e-37 | 12.64 | 12.76 | **keep** |
| 4U1608 | 30062-02-01-01 | 601.21 | 177 | 13.87 | 6400 | 3.72e-37 | 12.68 | 12.77 | **keep** |
| 4U1636 | 60032-05-17-04 | 874.52 | 178 | 13.92 | 6400 | 1.69e-37 | 12.74 | 12.86 | **keep** |
| 4U1636 | 60032-05-17-03 | 847.36 | 208 | 14.94 | 6400 | 6.68e-44 | 13.85 | 13.95 | **keep** |
| 4U1636 | 60032-01-20-01 | 756.24 | 226 | 15.54 | 6400 | 7.29e-48 | 14.49 | 14.59 | **keep** |
| 4U1636 | 60032-01-10-01 | 816.37 | 230 | 15.67 | 6400 | 8.48e-49 | 14.63 | 14.73 | **keep** |
| 4U1608 | 70059-03-02-01 | 761.13 | 281 | 17.19 | 6400 | 1.17e-59 | 16.25 | 16.32 | **keep** |
| 4U1608 | 30062-01-01-01 | 774.05 | 284 | 17.29 | 6400 | 2.00e-60 | 16.36 | 16.43 | **keep** |
| 4U1608 | 30062-01-01-00 | 735.55 | 287 | 17.38 | 6400 | 4.35e-61 | 16.45 | 16.52 | **keep** |
| 4U1608 | 70059-03-01-01 | 799.22 | 296 | 17.62 | 6400 | 7.06e-63 | 16.70 | 16.76 | **keep** |
| 4U1636 | 50030-02-10-00 | 762.14 | 297 | 17.66 | 6400 | 3.17e-63 | 16.74 | 16.83 | **keep** |
| 4U1608 | 30062-02-01-00 | 658.52 | 302 | 17.80 | 6400 | 2.83e-64 | 16.89 | 16.95 | **keep** |
| 4U1636 | 50030-02-04-03 | 857.92 | 363 | 19.42 | 6400 | 1.80e-77 | 18.59 | 18.67 | **keep** |
| 4U1636 | 40031-01-01-06 | 876.24 | 363 | 19.44 | 6400 | 1.44e-77 | 18.61 | 18.68 | **keep** |
| 4U1608 | 70059-03-01-00 | 796.41 | 376 | 19.75 | 6400 | 2.99e-80 | 18.93 | 19.00 | **keep** |
| 4U1636 | 40028-01-19-00 | 877.78 | 420 | 20.83 | 6400 | 9.59e-90 | 20.05 | 20.13 | **keep** |
| 4U1636 | 10088-01-07-01 | 862.11 | 513 | 22.95 | 6400 | 6.01e-110 | 22.25 | 22.31 | **keep** |
| 4U1636 | 40028-01-18-00 | 820.60 | 532 | 23.36 | 6400 | 4.47e-114 | 22.67 | 22.73 | **keep** |
| 4U1636 | 10088-01-06-01 | 841.05 | 574 | 24.23 | 6400 | 3.86e-123 | 23.57 | 23.63 | **keep** |
| 4U1608 | 30062-02-01-02 | 778.68 | 671 | 26.16 | 6400 | 2.63e-144 | 25.55 | 25.60 | **keep** |
| 4U1608 | 10072-05-01-00 | 828.93 | 3540 | 37.05 | 6400 | 7.52e-294 | 36.62 | 36.65 | **keep** |

**42/47** rows survive at >= 3 sigma; **5** are demoted (local sigma 5.34-5.99).  The per-source survey multiplicity changes no verdict (0 disagreeing rows).  The three `xronos_provisional` rows
()
remain far above threshold.

## Candidate funnel: 46 -> 41 -> 38 (pre-veto list); 47 -> 42 -> 38 (rebuilt catalogue)

The XRONOS target list was **46** new candidates against the pre-veto catalogue (17 recovered-known).  Rebuilding the catalogue demotes the 817.45 Hz broad-line row, so the XRONOS detection of 60032-01-12-00 (822.00 Hz, 0.56% from 817.40 Hz) is no longer a *recovered-known* match and joins the unmatched list: the current target list is **47** candidates (16 recovered-known).  The same 60032-01-12-00 veto verdict covers 822.00 Hz, so both bookkeepings end at **38** survivors.

1. Against the current 47-candidate list, the per-row Gaussian x N rule (`N = 7,520,000`) keeps **42** and demotes **5** (local sigma 5.34-5.99, one-sided; trials-corrected sigma 0.53-2.42); the pre-veto list keeps 41 of 46:

| source | obsid | f0 (Hz) | local sigma | sigma_trials |
|---|---|---:|---:|---:|
| 4U1636 | 60032-05-04-00 | 783.27 | 5.34 | 0.53 |
| 4U1728 | 40033-06-03-05 | 873.02 | 5.51 | 1.15 |
| 4U1728 | 20083-01-04-01 | 923.89 | 5.58 | 1.35 |
| 4U1636 | 60032-05-09-01 | 886.35 | 5.83 | 2.04 |
| 4U1636 | 60032-01-09-03 | 755.35 | 5.99 | 2.42 |

2. The pre-registered energy-coherence veto (`docs/VETTING.md`) demotes **4** of the 42 survivors, leaving **38** (pre-veto bookkeeping: 3 of 41 demoted, leaving 38):

| source | obsid | vetted f0 (Hz) | XRONOS f0 (Hz) | reason |
|---|---|---:|---:|---|
| 4U1608 | 30062-02-01-00 | 658.52 | 658.52 | detected in only 1 PHA band(s) (0-8) |
| 4U1636 | 60032-01-05-00 | 747.69 | 747.69 | detected in only 1 PHA band(s) (8-18) |
| 4U1636 | 60032-01-12-00 | 817.40 | 822.00 | detected in only 1 PHA band(s) (8-18); inverse-variance f0 disagrees with the survey frequency by more than 2 combined sigma (8.60 Hz) |
| 4U1636 | 60032-01-24-00 | 775.40 | 775.40 | detected in only 1 PHA band(s) (8-18) |

The other vetting rows do not change the funnel: already demoted by the trials correction: 4U1728 20083-01-04-01 923.89 Hz, 4U1728 40033-06-03-05 873.02 Hz.

**Funnel: 46 -> 41 -> 38** on the pre-veto target list, and **47 -> 42 -> 38** on the rebuilt-catalogue list (the extra entry is 60032-01-12-00 822.00 Hz, vetoed with the same verdict).  A demotion is a status change, not a claim that the 16 s detection is false; the demoted rows return to the candidate target list.

## Gaussian x N vs the empirical null

Two different false-positive statements are made in this repository and they are not equivalent:

* **Gaussian x N per-row rule** (one-sided local p x N = 7,520,000; keep if sigma_trials >= 3): keeps 42/47 candidates and, after the veto, 38.  It is a per-row candidate filter.
* **Empirical off-line null**: 4/2,270 units cross `dBIC >= 10` (FAP 0.176%, 95% upper 0.452%; expected 4.0 false positives per 2,278 units, 95% upper 10.3; clean high band 0/1,135).  This measures the real scan-statistic tail, including the look-elsewhere within each 300 Hz band.

The null's own false positives show why the Gaussian x N rule is not a survey-wide false-positive control:

| source | obsid | band | dBIC | local sigma | sigma_trials (7.52e6) | Gaussian x N |
|---|---|---|---:|---:|---:|---|
| AQLX1 | 60429-01-06-00 | low | 25.1 | 6.54 | 3.50 | **keep** |
| AQLX1 | 30188-03-11-00 | low | 12.6 | 5.56 | 1.29 | **demote** |
| AQLX1 | 20092-01-01-03 | low | 38.3 | 7.45 | 4.96 | **keep** |
| 4U1728 | 10073-01-04-00 | low | 19.2 | 6.09 | 2.64 | **demote** |

**2/4** of the empirical null's false positives would be **kept** by the Gaussian x N rule, so a `keep` is not evidence that a line survives the survey-wide false-alarm rate.  Conversely, the empirical null's expected 4.0 false positives (95% upper 10.3) per 2,278 units is small compared with the 47 current candidates (46 pre-veto) but not zero.  The honest survey-level claim is therefore: the 38 survivors are a **target list with a controlled but non-zero false-positive rate**, not 38 confirmed QPOs; the 16 recovered-known lines are validated by external catalogue matches, and the new candidates need follow-up.

**Why the analytic and empirical FAPs differ.**  At the `Delta BIC = 10`
threshold the local Gaussian single-trial p is ~3.3e-8 (local sigma
~5.4), so a naive single-trial x 4,800 estimate predicts ~1.6e-4
(0.016%).  The observed per-unit FAP is 0.176% (4/2,270; 0.132% before
the floor update), a factor 8-11 larger.  The 4,800 frequencies are
correlated, the `Delta BIC = 10` cut is a model-comparison threshold
rather than a fixed p-value (the local sigma at the cut is ~5.3-6.0 and
depends on the line width), and the real PDS floor and red noise differ
from the idealised white-noise null.  The empirical FAP is therefore the
calibrated number, and the Gaussian x N rule is not a survey-wide
control: it would keep 2/4 of the empirical null's false positives.
The null is also an **off-line-band bound** (200-500 and 1100-1400 Hz,
not the survey bands; the 60-observation container calibration is
4U 1728-34 only), so an in-band null on signal-free survey-band data
remains a documented limitation.

## Caveats

* One orbit event file per observation: each 16 s PDS is single-orbit; multi-orbit coadds are not part of this null.
* The 46 pre-veto candidates (47 against the rebuilt catalogue) collapse into 25 families no wider than 3%; the reported multiplicity is per row, so families are not independent.
* The off-line bands are 300 Hz wide (4,800 independent frequencies). The survey bands are 400/400/400/300 Hz for AQLX1/4U1608/4U1636/4U1728 (8,000/6,400/6,400/4,800 independent frequencies at df=1/16 Hz), giving a survey total of 7,520,000 trials. The empirical per-unit FAP is band-matched to 4,800 frequencies and is not rescaled by the 4,800 per-band factor.
* Floor-update effect (2026-12-14): replacing the old 2/mean_rate floor with the per-window 2*<1/r> convention plus the per-PCU dead-time factor moved the low-band null from 3/2,270 to 4/2,270. The new crossing is AQLX1 20092-01-01-03 (16 s PDS floor 1.275e-3 vs the old 1.079e-3; dBIC -25.4 -> +38.3; f0 228.0 Hz, Q=100, rms 3.0%); the other three low-band crossings stayed above 10. The per-PCU dead-time factor alone changes the floor by 0.2-1.2%, whereas the per-window convention can be larger when window rates vary.  The pre-registered 0/2,278 -> FAP<0.17%, FP<3.8 claim is therefore not met by the point estimates either (0.176%, 4.0) or the 95% upper bounds (0.452%, 10.3).
* 4U 1728-34 has a literature ~363 Hz QPO, so the 200-500 Hz band can contain genuine signal; that makes its FAP conservative (more crossings than a pure-noise null would give).
* The null is an off-line-band bound, not an in-band calibration: the two bands (200-500 Hz and 1100-1400 Hz) have different red-noise shape, dead time and background from the survey bands (500-1000/600-1000/700-1000 Hz), so the FAP is an approximation to the survey-band tail rather than a direct measurement of it.  The 60-observation container cross-check is 4U 1728-34 only and cannot represent the other three sources; the survey-wide host null covers all four sources but is still off-line.  An in-band null (the same scan on signal-free survey-band data) is a documented limitation (UNRESOLVED_ITEMS).
* Analytic vs empirical FAP: at the Delta-BIC 10 threshold the local Gaussian single-trial p is ~3.3e-8 (local sigma ~5.4), so a naive single-trial x 4,800 estimate predicts ~1.6e-4 (0.016%), whereas the observed per-unit FAP is 0.176% (4/2,270; 0.132% before the floor update), 8-11x larger.  The 4,800 frequencies are correlated, the Delta-BIC cut is not a fixed p-value, and the real PDS floor/red noise differs from the idealised white-noise null.  The empirical FAP is the calibrated number; the Gaussian x N rule is not a substitute (2/4 empirical null false positives would be kept by it), so it is a per-row candidate filter, not survey-wide control.
* The high band needs dt=1/4096 s because 1100-1400 Hz is above the 1024 Hz Nyquist of the survey's 1/2048 s sampling; the 16 s window is preserved by doubling nbint.
* The fit uses the survey's own Gamma likelihood for m averaged windows; the PDS is rebuilt on the host and cross-checked against the container on 60 observations (see cross_check_60obs).
* Dead-time correction: the analysis path passes dead_time_s=10 us and the per-window rate samples to statistics.poisson_floor. The dead-time rate is the per-PCU rate R/n_pcu (PCUID 0-4 when present, else default n_pcu=5 for PCUID=255 merged files): for a summed stream of N PCUs the white level is suppressed by 1 - 2*(R/N)*tau (0.2-1.2% at 0.5-3.07 kcts/s total), not the literal total-rate 1.0-6.1%. On 4U 1608-52 30062-02-01-00 the measured 900-1000 Hz floor is 1.250e-3 vs 2/R=1.252e-3, confirming the per-PCU rate. The stored checkpoints include dead_time_s, so the null fits are dead-time corrected.
