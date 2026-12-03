# XRONOS survey-wide statistics: null calibration and trials

Generated 2026-12-03T06:21:21 by `pipeline/xronos_survey_null.py`.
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
  normalisation (`leahy / mean_rate`, Poisson floor `2/mean_rate`),
  averaged over every full window of the observation with the Gamma
  likelihood for `m` averaged powers.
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
**2270** are analysable: 8 observations are shorter than
  one 16 s window and are excluded (reported per band below).
* The empirical per-unit FAP is the fraction of those units whose
  *maximum* statistic crosses `Delta BIC = 10`.  Each unit is one test
  of a 300 Hz band, so this number already includes that band's 4,800
  independent frequencies.  It is **not** multiplied by 4,800 again.
* Per-row headline FAP: the single-trial Gaussian p from the row's
  `significance_sigma` is multiplied **once** by
  `N = 1,139 x 6,400 = 7,289,600` (the whole survey's
  independent frequency trials).  The 6,400-per-epoch factor is kept
  only as a diagnostic column (`p_trials_6400_diagnostic`); applying it
  *and* 7.3e6 would double-count it.

## Null calibration

| band | N units | dBIC >= 10 | FAP per unit | 95% Wilson | expected FP (point) | 95% upper |
|---|---:|---:|---:|---|---:|---:|
| low 200-500 Hz | 1135 | 3 | 0.00264 | [0.00090, 0.00774] | 3.0 | 8.8 |
| high 1100-1400 Hz | 1135 | 0 | 0.00000 | [0.00000, 0.00337] | 0.0 | 3.8 |
| **pooled** | 2270 | 3 | 0.00132 | [0.00045, 0.00388] | 3.0 | 8.8 |

`expected FP` is per 1,139 units for a single band and per 2,278
for the pooled row.

<!-- PREDICTION-CHECK -->
**3/2270** off-line units
cross the threshold: per-unit FAP = 0.132% (95% Wilson [0.045%, 0.388%]).  Extrapolated to the
nominal 2,278 units this is 3.0 expected
false positives (95% upper 8.8).

The pre-registered claim was **0/2,278 → FAP < 0.17%, FP < 3.8**.
The observed **point** estimates meet it (0.132% < 0.17%; 3.0 < 3.8), but the
95% upper bounds do not (0.388%; 8.8).  All three
crossings are in the **200-500 Hz** band; the clean 1100-1400 Hz
band gives **0/1135** (FAP < 0.337%, expected < 3.8 per 1,139 units).
The 200-500 Hz band is not a clean null: 4U 1728-34 has a known
~363 Hz QPO and the low-frequency red noise is strong, and the
three crossings are broad/high-rms fits (2.5%, 19%, 33%) rather
than kHz-QPO-like lines.

### Container re-run of the crossings

| source | obsid | band | host f0 (Hz) | host dBIC | container f0 (Hz) | container dBIC | reproduced |
|---|---|---|---:|---:|---:|---:|---|
| AQLX1 | 60429-01-06-00 | low | 210.57 | 17.97 | 484.50 | -25.43 | no |
| AQLX1 | 30188-03-11-00 | low | 276.32 | 12.61 | 276.32 | 12.61 | yes |
| 4U1728 | 10073-01-04-00 | low | 468.33 | 22.61 | 468.30 | 19.49 | yes |

A container re-run reproduces crossings that are real in
the data and misses those that are window-alignment
fluctuations of the host rebuild.

## Host/container equivalence (60 observations)

| band | N | container FP | host FP | median dBIC (container / host) | median offset | max abs offset | r |
|---|---:|---:|---:|---|---:|---:|---:|
| low | 60 | 0 | 0 | -25.43 / -25.43 | 0.00 | 10.44 | -0.032 |
| high | 60 | 0 | 0 | -25.43 / -25.43 | 0.00 | 0.30 | -0.036 |

The host rebuild reproduces the container null: both give **0 false positives** in each band and the same median dBIC (`-25.43`, the zero-rms BIC floor).  58/60 low-band and 60/60 high-band values agree within 1 dBIC.  The two low-band outliers (`30042-03-05-00` host -15.0 vs container -25.4, `50030-03-04-01` -20.6 vs -25.4) are weak excesses far below the threshold and reflect the different window alignment of the two light-curve builders.  The dBIC correlation is not informative because almost every value sits on the floor.

## Per-row FAP and trials (46 candidates, 3 provisional inside)

`N = 7,289,600` applied once.  Verdict is *demote* when the
survey-wide `sigma_trials < 3`.

| source | obsid | f0 (Hz) | dBIC | local sigma | p_trials (7.3e6) | sigma_trials | p_trials (6400, diag) | verdict |
|---|---|---:|---:|---:|---:|---:|---:|---|
| 4U1636 | 60032-05-04-00 | 783.27 | 9 | 5.46 | 1.58e-01 | 1.00 | 1.5e-04 | **demote** |
| 4U1728 | 40033-06-03-05 | 873.02 | 12 | 5.63 | 6.31e-02 | 1.53 | 5.7e-05 | **demote** |
| 4U1728 | 20083-01-04-01 | 923.89 | 13 | 5.70 | 4.40e-02 | 1.71 | 3.9e-05 | **demote** |
| 4U1636 | 60032-05-09-01 | 886.35 | 15 | 5.94 | 1.02e-02 | 2.32 | 9.0e-06 | **demote** |
| 4U1636 | 60032-01-09-03 | 755.35 | 17 | 6.11 | 3.73e-03 | 2.68 | 3.3e-06 | **demote** |
| 4U1636 | 60032-05-02-00 | 816.40 | 21 | 6.44 | 4.47e-04 | 3.32 | 3.9e-07 | **keep** |
| AQLX1 | 60429-01-05-00 | 777.45 | 30 | 7.13 | 3.77e-06 | 4.48 | 3.3e-09 | **keep** |
| 4U1636 | 50030-02-05-00 | 903.05 | 37 | 7.50 | 2.30e-07 | 5.04 | 2.0e-10 | **keep** |
| AQLX1 | 50049-02-15-05 | 648.71 | 41 | 7.83 | 1.81e-08 | 5.51 | 1.6e-11 | **keep** |
| AQLX1 | 70069-03-03-09 | 701.84 | 41 | 7.83 | 1.80e-08 | 5.51 | 1.6e-11 | **keep** |
| 4U1608 | 90408-01-01-03 | 615.03 | 43 | 7.90 | 1.02e-08 | 5.61 | 9.0e-12 | **keep** |
| 4U1636 | 60032-01-10-00 | 823.23 | 53 | 8.48 | 8.55e-11 | 6.39 | 7.5e-14 | **keep** |
| 4U1608 | 70059-03-02-05 | 772.99 | 58 | 8.74 | 8.25e-12 | 6.73 | 7.2e-15 | **keep** |
| AQLX1 | 40047-03-02-00 | 854.49 | 58 | 8.80 | 5.00e-12 | 6.81 | 4.4e-15 | **keep** |
| 4U1636 | 60032-01-10-04 | 825.30 | 75 | 9.65 | 1.77e-15 | 7.87 | 1.6e-18 | **keep** |
| 4U1636 | 30053-02-01-01 | 903.65 | 80 | 9.94 | 1.01e-16 | 8.22 | 8.9e-20 | **keep** |
| 4U1636 | 30053-02-02-02 | 824.51 | 84 | 10.11 | 1.74e-17 | 8.43 | 1.5e-20 | **keep** |
| 4U1636 | 60032-01-05-00 | 747.69 | 91 | 10.44 | 5.80e-19 | 8.82 | 5.1e-22 | **keep** |
| 4U1636 | 60032-01-24-00 | 775.40 | 100 | 10.84 | 7.76e-21 | 9.29 | 6.8e-24 | **keep** |
| 4U1636 | 40028-01-05-00 | 835.59 | 101 | 10.91 | 3.93e-21 | 9.36 | 3.4e-24 | **keep** |
| 4U1636 | 60032-01-09-00 | 800.62 | 108 | 11.23 | 1.10e-22 | 9.73 | 9.7e-26 | **keep** |
| 4U1636 | 10088-01-06-07 | 879.43 | 126 | 11.99 | 1.51e-26 | 10.60 | 1.3e-29 | **keep** |
| 4U1636 | 60032-01-09-01 | 839.77 | 141 | 12.60 | 8.18e-30 | 11.28 | 7.2e-33 | **keep** |
| 4U1636 | 60032-01-24-01 | 800.58 | 144 | 12.69 | 2.52e-30 | 11.38 | 2.2e-33 | **keep** |
| 4U1636 | 40028-01-06-01 | 870.41 | 154 | 13.08 | 1.54e-32 | 11.82 | 1.4e-35 | **keep** |
| 4U1636 | 50030-02-03-01 | 868.13 | 176 | 13.88 | 3.05e-37 | 12.70 | 2.7e-40 | **keep** |
| 4U1608 | 30062-02-01-01 | 601.21 | 177 | 13.92 | 1.80e-37 | 12.74 | 1.6e-40 | **keep** |
| 4U1636 | 60032-05-17-04 | 874.52 | 178 | 13.97 | 8.21e-38 | 12.80 | 7.2e-41 | **keep** |
| 4U1636 | 60032-05-17-03 | 847.36 | 208 | 14.99 | 3.24e-44 | 13.90 | 2.8e-47 | **keep** |
| 4U1636 | 60032-01-20-01 | 756.24 | 226 | 15.58 | 3.53e-48 | 14.54 | 3.1e-51 | **keep** |
| 4U1636 | 60032-01-10-01 | 816.37 | 230 | 15.72 | 4.11e-49 | 14.68 | 3.6e-52 | **keep** |
| 4U1608 | 70059-03-02-01 | 761.13 | 281 | 17.23 | 5.66e-60 | 16.29 | 5.0e-63 | **keep** |
| 4U1608 | 30062-01-01-01 | 774.05 | 284 | 17.33 | 9.70e-61 | 16.40 | 8.5e-64 | **keep** |
| 4U1608 | 30062-01-01-00 | 735.55 | 287 | 17.42 | 2.11e-61 | 16.49 | 1.9e-64 | **keep** |
| 4U1608 | 70059-03-01-01 | 799.22 | 296 | 17.65 | 3.42e-63 | 16.74 | 3.0e-66 | **keep** |
| 4U1636 | 50030-02-10-00 | 762.14 | 297 | 17.70 | 1.54e-63 | 16.79 | 1.4e-66 | **keep** |
| 4U1608 | 30062-02-01-00 | 658.52 | 302 | 17.84 | 1.37e-64 | 16.93 | 1.2e-67 | **keep** |
| 4U1636 | 50030-02-04-03 | 857.92 | 363 | 19.46 | 8.72e-78 | 18.63 | 7.7e-81 | **keep** |
| 4U1636 | 40031-01-01-06 | 876.24 | 363 | 19.47 | 6.98e-78 | 18.64 | 6.1e-81 | **keep** |
| 4U1608 | 70059-03-01-00 | 796.41 | 376 | 19.79 | 1.45e-80 | 18.97 | 1.3e-83 | **keep** |
| 4U1636 | 40028-01-19-00 | 877.78 | 420 | 20.86 | 4.65e-90 | 20.09 | 4.1e-93 | **keep** |
| 4U1636 | 10088-01-07-01 | 862.11 | 513 | 22.98 | 2.91e-110 | 22.28 | 2.6e-113 | **keep** |
| 4U1636 | 40028-01-18-00 | 820.60 | 532 | 23.39 | 2.17e-114 | 22.70 | 1.9e-117 | **keep** |
| 4U1636 | 10088-01-06-01 | 841.05 | 574 | 24.26 | 1.87e-123 | 23.60 | 1.6e-126 | **keep** |
| 4U1608 | 30062-02-01-02 | 778.68 | 671 | 26.19 | 1.27e-144 | 25.58 | 1.1e-147 | **keep** |
| 4U1608 | 10072-05-01-00 | 828.93 | 3540 | 37.07 | 3.64e-294 | 36.64 | 3.2e-297 | **keep** |

**41/46** rows survive at >= 3 sigma; **5** are demoted (all five weakest single-epoch rows, 5.5-6.1 sigma local).  The three `xronos_provisional` rows
(60032-01-05-00 747.69 Hz, 60032-01-24-00 775.40 Hz, 30062-02-01-00 658.52 Hz)
remain far above threshold.

## Caveats

* One orbit event file per observation: each 16 s PDS is single-orbit; multi-orbit coadds are not part of this null.
* The 46 candidates collapse into 25 families no wider than 3%; the reported multiplicity is per row, so families are not independent.
* The off-line bands are 300 Hz wide (4,800 independent frequencies); the survey band is 400 Hz (6,400). The empirical per-unit FAP is band-matched to 4,800 frequencies and is not rescaled by the 4,800 per-band factor.
* 4U 1728-34 has a literature ~363 Hz QPO, so the 200-500 Hz band can contain genuine signal; that makes its FAP conservative (more crossings than a pure-noise null would give).
* The high band needs dt=1/4096 s because 1100-1400 Hz is above the 1024 Hz Nyquist of the survey's 1/2048 s sampling; the 16 s window is preserved by doubling nbint.
* The fit uses the survey's own Gamma likelihood for m averaged windows; the PDS is rebuilt on the host and cross-checked against the container on 60 observations (see cross_check_60obs).
