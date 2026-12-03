# U38: 4U 1636-53 844 Hz broad transient — falsification

Generated 2026-12-03T06:47:35 by `pipeline/broad_transient.py` from `work/u38_844/` (RXTE PCA, observation 40028-01-09-00).

## What was tested

* 256 s windows, `dt = 1/4096 s`, 600-1000 Hz, fixed-844 Hz template
  (f0 = 844.111 Hz, Q <= 100, rms free), identical to the stored scan.
* Episode selection **fixed before the null**: adjacent windows with
  fixed-844 `Delta-BIC >= 15`, at least two windows per episode.
* Null: shift the same template across 600-1000 Hz in 2 Hz steps and
  re-run the **identical** episode selection at every trial frequency.

## Observed

* **6 episodes, 17/156 windows** (duty cycle 10.9%); sum of fixed-844 `Delta-BIC` in the episodes = 486.4.
* Episodes (window indices): [8, 9, 10], [23, 24, 25, 26], [29, 30], [33, 34, 35], [64, 65, 66], [79, 80].

| episode | windows | f0 (Hz) | Q | rms | Delta-BIC |
|---|---|---:|---:|---:|---:|
| 8-10 | 3 | 848.10 | 97.9 | 0.0580 | 139.5 |
| 23-26 | 4 | 840.77 | 100.0 | 0.0596 | 234.6 |
| 29-30 | 2 | 847.40 | 100.0 | 0.0609 | 113.6 |
| 33-35 | 3 | 848.45 | 93.4 | 0.0622 | 192.3 |
| 64-66 | 3 | 844.43 | 100.0 | 0.0596 | 152.8 |
| 79-80 | 2 | 844.24 | 100.0 | 0.0566 | 68.3 |
| **all 17** | 17 | 845.08 | 87.3 | 0.0589 | 889.5 |

## Look-elsewhere correction

| statistic | observed | null median | null p95 | null max | p |
|---|---:|---:|---:|---:|---:|
| episodes | 6 | 0 | 1 | 8 | 0.0355 |
| windows in episodes | 17 | 0 | 3 | 23 | 0.0254 |
| sum Delta-BIC | 486.4 | 0.0 | 103.7 | 676.0 | n.s. |

**196 trial frequencies**; **6** have >= 6 episodes.  Corrected episode probability **p = 0.0355** (2.10 sigma).

## Energy split

| split | episodes | windows | f0 (Hz) | Q | rms | Delta-BIC (all) | p_corrected |
|---|---:|---:|---:|---:|---:|---:|---:|
| PHA <= 8 | 0 | 0 | - | - | - | - | - |
| PHA > 8 | 6 | 19 | 844.52 | 71.4 | 0.0967 | 908.9 | 0.0051 |

## Interpretation

The transient lives in the **hard band (PHA > 8)**: 6 episodes, 19 windows, shift-null p = 0.0051 (2.80 sigma; 0/196 trials reach the observed episode count, so the 196-trial grid cannot resolve below p = 0.005).
The soft band (PHA <= 8) has **0 episodes / 0 windows**, i.e. no transient.
The all-energy series is diluted by the soft band: its count statistic is p = 0.0355 (2.10 sigma).  The observed episode sums (486.4 all, 453.8 PHA > 8) do not exceed the shift-null maxima (676.0 all, 514.8 PHA > 8), so the episode *pattern* is not significant on its own; the hard-band episode count is the strongest statistic.  The earlier p ~ 0.008 was a single-window Poisson surrogate and did not pay the 600-1000 Hz look-elsewhere; this scan does.

## Recurrence

5 independent 4U 1636-53 survey epochs lie in 825-852 Hz (4 within 2% of 844.1 Hz):

| obsid | f0 (Hz) | Delta-BIC | sigma | rel. offset |
|---|---:|---:|---:|---:|
| 60032-01-10-04 | 825.30 | 74.7 | 9.7 | 2.23% |
| 40028-01-05-00 | 835.59 | 100.9 | 10.9 | 1.01% |
| 60032-01-09-01 | 839.77 | 141.2 | 12.6 | 0.51% |
| 10088-01-06-01 | 841.05 | 573.7 | 24.3 | 0.36% |
| 60032-05-17-03 | 847.36 | 207.8 | 15.0 | 0.38% |

## Verdict

**WITHDRAWN** — all-energy p=0.0355 (2.10 sigma); PHA>8 p=0.0051 (2.80 sigma, 0/196 trials, the grid resolution floor).  6/6 episodes are detected at Delta-BIC 50-289 and the PHA>8 coadded line is Delta-BIC 908.9 (f0=844.5 Hz, Q=71, rms=9.7%), but the observed episode sums (486.4 all, 453.8 PHA>8) do not exceed the shift-null maxima (676.0, 514.8), so the episode pattern is not significant at 3 sigma.

## Caveats

* One orbit per observation; the 256 s windows overlap by 128 s, so adjacent windows and adjacent episodes are not independent.
* The shift null scans 600-1000 Hz at 2 Hz steps (~24 independent resolution elements); it measures the frequency look-elsewhere of the identical episode selection, not an independent instrument.
* The PHA split is the PCA channel/PHA axis (0-36), not a calibrated energy in keV.
* The episode selection threshold and minimum length were fixed by the stored U38 scan before this null was run.
* The stored scan lists 16 windows in six episodes; the exact-gradient fixed-template fit recovers a 17th (window 35, in episode 33-35), where the legacy `_fit` stopped short (stored Delta-BIC 10.9 vs 27.3 for the converged fit).  The episode structure is otherwise identical.
* The per-episode Q is at the 100 upper bound in 4/6 episodes (and 94-98 in the other two), so it is a lower limit (Q >= 93), not a measurement; the rms values (5.7-6.2% all-energy, 9.2-10.1% PHA>8) are the fitted Lorentzian integrals.
