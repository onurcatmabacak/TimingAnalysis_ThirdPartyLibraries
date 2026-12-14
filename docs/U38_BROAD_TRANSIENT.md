# U38: 4U 1636-53 844 Hz broad transient — falsification

Generated 2026-12-14T17:29:48 by `pipeline/broad_transient.py` from the cached RXTE PCA events of observation 40028-01-09-00 (`work/u38_844/raw`, `work/u38_844/cache`).

## What was tested

* 256 s windows on a 128 s grid, `dt = 1/4096 s`, 600-1000 Hz, **fixed-frequency template** at f0 = 844.111 Hz with **Q = 50 fixed** (FWHM = 16.9 Hz), free amplitude and rms.  The stored scan fixed f0 but left Q free up to 100; Q = 50 fixed is a deliberate fixed-width simplification.  The per-episode fits below free f0 and allow Q <= 100.
* Poisson floor: RXTE PCA dead-time corrected (`tau = 10 us`, per-window `2*<1/r>`, per-PCU rate); the fits use a free continuum constant, which absorbs the dead-time floor shift.
* Episode selection **fixed before the null**: adjacent windows with fixed-844 `Delta-BIC >= 15`, at least 2 windows per episode.
* Trial grid: **196 trial frequencies** (605-995 Hz, 2 Hz step); the identical episode selection is re-run at every trial frequency.
* Scan-max null: `p_trial` is the fraction of trial frequencies at least as extreme as the fixed-844 observation; the effective number of independent trials is **N_eff = 28.7** (`N_eff = ` max of band/FWHM = 23.7 and the trial-series correlation estimate 28.7), and `p_scan = 1 - (1 - p_trial)^N_eff` (one-sided).  The 0/196 per-trial floor is converted to a Clopper-Pearson 95% upper bound.
* Permutation scan-max null: 1000 circular shifts and 1000 2-window block resamples of the 156-window sequence, re-running the identical episode selection over all trial frequencies and taking the maximum episode statistic (also the episode-sum statistic).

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

## Scan-max look-elsewhere correction

| statistic | observed | null median | null p95 | null max | trials >= obs | p_trial | 95% upper | N_eff | p_scan | sigma_scan |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| episodes | 6.0 | 0.0 | 1.0 | 8.0 | 6/196 | 0.0355 | 0.0595 | 28.7 | 0.6458 | 0.00 |
| windows in episodes | 17.0 | 0.0 | 3.2 | 23.0 | 4/196 | 0.0254 | 0.0461 | 28.7 | 0.5217 | 0.00 |
| sum Delta-BIC | 486.4 | 0.0 | 103.7 | 676.0 | 4/196 | 0.0254 | 0.0461 | 28.7 | 0.5217 | 0.00 |

`N_eff` estimates: band/FWHM = 23.69; trial-series correlation `N^2/sum rho_ij` = 28.68 (adopted 28.68); integral correlation length estimate = 15.91; lag-1 trial correlation = 0.967.

`sigma_scan` is reported as 0 when `p_scan >= 0.5` (the observed statistic is less extreme than the median trial; significance is never negative under the one-sided convention).

The **per-trial** probability is not the scan-max probability: the 196 trial frequencies are strongly correlated, and treating them as independent would understate the look-elsewhere.  In particular, the all-energy per-trial probability 0.0355 (95% upper 0.0595) implies a scan-max probability of 0.6458 (95% upper 0.828); for the hard band the 0/196 per-trial floor (p_trial = 0.00508, 95% upper 0.0152) implies p_scan = 0.1347 (95% upper 0.353), not 0.005.

## Permutation scan-max null

The 156-window sequence is reordered (circular shifts, or 2-window block resampling) and the identical 196-trial scan is re-run; the table gives the probability that the permutation scan maximum is at least the observed fixed-844 statistic.

| permutation | p_scan episodes | p_scan windows | p_scan sum | null max episodes (median / max) |
|---|---:|---:|---:|---|
| circular shift | 1.0000 | 1.0000 | 1.0000 | 8 / 9 |
| 2-window block resample | 0.9880 | 0.5544 | 0.7013 | 7 / 10 |

These permutations preserve the local time ordering (and hence the shared-data correlation of overlapping windows), so the 844 Hz episode cluster mostly rides with the reordered windows; they test whether the scan maximum is special under reordering, not a signal-free null.  The signal-free look-elsewhere statement is the `p_scan` above.

## Energy split

| split | episodes | windows | f0 (Hz) | Q | rms | Delta-BIC (all) | p_trial | p_scan | 95% upper p_scan |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PHA <= 8 | 0 | 0 | - | - | - | - | - | - | - |
| PHA > 8 | 6 | 19 | 844.52 | 71.4 | 0.0967 | 908.9 | 0.0051 | 0.1347 | 0.353 |

## Interpretation

The transient lives in the **hard band (PHA > 8)**: 6 episodes, 19 windows, p_trial = 0.0051, N_eff = 28.4, **p_scan = 0.1347** (95% upper 0.353; 0/196 trials reach the observed episode count).  The earlier 0/196 floor was a per-trial bound and is not a 3 sigma detection once the correlated trials are accounted for.
The soft band (PHA <= 8) has **0 episodes / 0 windows**, i.e. no transient.
The all-energy series is diluted by the soft band: p_trial = 0.0355, N_eff = 28.7, **p_scan = 0.6458** (0.00 sigma one-sided), well above the pre-registered 0.01.  The episode sums (486.4 all, 453.8 PHA > 8) do not exceed the trial-null maxima (676.0 all, 514.8 PHA > 8), and the smallest all-energy `p_scan` is 0.5217 (episode count 0.6458); none meets the pre-registered 1% level.  The earlier p ~ 0.008 was a single-window Poisson surrogate and did not pay the look-elsewhere; the previous 196-trial p = 0.0051 in the hard band was the per-trial grid floor, not a scan-max probability.

## Recurrence

5 independent 4U 1636-53 survey epochs lie in 825-852 Hz (4 within 2% of 844.1 Hz):

| obsid | f0 (Hz) | Delta-BIC | sigma | rel. offset |
|---|---:|---:|---:|---:|
| 60032-01-10-04 | 825.30 | 74.7 | 9.6 | 2.23% |
| 40028-01-05-00 | 835.59 | 100.9 | 10.8 | 1.01% |
| 60032-01-09-01 | 839.77 | 141.2 | 12.5 | 0.51% |
| 10088-01-06-01 | 841.05 | 573.7 | 24.2 | 0.36% |
| 60032-05-17-03 | 847.36 | 207.8 | 14.9 | 0.38% |

## Verdict

**WITHDRAWN** — all-energy p_trial=0.0355, N_eff=28.7, p_scan=0.6458 — not significant (p > 0.5); 6/6 episodes at Delta-BIC >= 10; energy-split line 30.49 sigma.

The pre-registered rule is evaluated consistently: confirmed iff all-energy `p_scan < 0.01` AND >= 2 episodes at `Delta-BIC >= 10` AND an energy split shows a >= 3 sigma line.  The hard band is reported separately; its coadded line is strong, but its episode count does not survive the scan-max correction.

## Caveats

* One orbit per observation; the 256 s windows overlap by 128 s, so adjacent windows and adjacent episodes are not independent.  The block-resampling permutation uses 2-window blocks to preserve that correlation; an iid permutation would understate the null.
* The scan-max correction assumes the trial statistic is exchangeable with the 196 trial-frequency values; N_eff is measured from the correlation of the trial Delta-BIC series (28.7 all-energy, 28.4 hard-band) and from band/FWHM (23.7), and the larger value is used.
* The fixed-frequency template is Q = 50 fixed, while the stored scan's fixed-f0 fit left Q free up to 100; the fixed-844 series therefore differs slightly from the stored scan (window 35 is recovered, 17 vs 16 windows above 15, the six episodes are unchanged).  The per-episode/coadded fits free f0 and Q <= 100.  The episode Q is at the 100 upper bound in 4/6 episodes, so it is a lower limit (Q >= 93); the rms values are fitted Lorentzian integrals.
* The shift/permutation nulls test the frequency and time-order look-elsewhere of the identical episode selection on this observation; they are not an independent instrument or a state-selected repeat observation.
* The PHA split is the PCA channel/PHA axis (0-36), not a calibrated energy in keV.
* The episode selection threshold and minimum length were fixed by the stored U38 scan before this null was run.
* The stored scan lists 16 windows in six episodes; the exact-gradient fixed-template fit recovers a 17th (window 35, in episode 33-35), where the legacy `_fit` stopped short (stored Delta-BIC 10.9 vs 27.3 for the converged fit).  The episode structure is otherwise identical.
