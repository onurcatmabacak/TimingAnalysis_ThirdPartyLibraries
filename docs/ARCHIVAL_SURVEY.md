# Archival RXTE survey of four NS LMXBs

Four neutron-star low-mass X-ray binaries were surveyed for kHz QPOs in the
public RXTE PCA event archive:

| source | observations with PCA event files | analysed | candidates (ΔBIC > 5) | robust detections |
|---|---:|---:|---:|---:|
| Aql X-1 | 324 | 297 | 1 | 0 |
| 4U 1608-52 | 367 | 307 | 4 | **1 candidate** |
| 4U 1636-53 | 268 | 232 | 4 | 0 |
| 4U 1728-34 | 180 | 170 | 0 | 0 |

**1139 observations enumerated, 1006 analysed.**  A candidate is a single
256 s window with a Lorentzian ΔBIC > 5; it must then pass a stacked-PDS
recheck over nearby windows.  No source has a secure kHz QPO detection.

## Method

1. `pipeline/enumerate_rxte.py` builds the archive URL from `xtemaster`
   (proposal + obsid) and checks the `pca/` directory in parallel.
2. `pipeline/survey_rxte.py` downloads event files with a thread pool and
   analyses them with a process pool.  Each worker scans every 256 s window
   (step 128 s), fits a constant + Lorentzian, and records ΔBIC.
3. `pipeline/analyze_qpo_windows.py` re-analyses candidate windows: stacked
   PDS in soft (0–8), mid (8–18), hard (18–36) and total (0–36) PHA channels,
   plus a soft/hard cross-spectrum.

Barycentric correction is applied before the window times are compared.

## 4U 1608-52 candidate

Obsid **70059-03-02-03** (1743 s), two adjacent 256 s windows at barycentric
times 274627183.6 and 274627695.6:

| quantity | value |
|---|---:|
| frequency | **776–779 Hz** (fitted 778.7 Hz) |
| quality factor | **≥ 100** (line unresolved at 1/256 s) |
| total rms | **4.95 %** |
| mid-band (8–18 keV) rms | **4.77 %** |
| total ΔBIC | **402** |
| mid-band ΔBIC | **343** |
| soft-band ΔBIC | −6 |
| hard-band ΔBIC | −22 |
| soft/hard coherence at 778.7 Hz | 0.0097 |
| soft/hard lag | −138° (not significant) |

The QPO is carried by the 8–18 keV band.  The soft/hard coherence is
consistent with zero, so **no lag can be quoted**; the lag value is
unconstrained.  The nominal significance from ΔBIC is
√(2 × 402) ≈ 28σ, but this is a two-window transient and a trial factor over
the 1006 analysed observations is not negligible.  It is reported as a
**candidate**, not a discovery.

## Other candidates

| source | obsid | frequency | rms | ΔBIC | reason rejected |
|---|---|---:|---:|---:|---|
| Aql X-1 | 30073-06-01-00 | 101.4 Hz | 7.3 % | 645 | single window at the noisy end of the GTI, only 2773 events |
| 4U 1608-52 | 70059-01-20-00 | 702 / 728 Hz | 7.0 % | 210 | two windows 1117 s apart and 25 Hz apart; not the same feature |
| 4U 1608-52 | 70058-01-37-00 | 856 Hz | 5.7 % | 61 | single window |
| 4U 1608-52 | 70059-03-02-02 | 847–848 Hz | 5.2 % | 40 | two adjacent windows but weak; below the ΔBIC > 20 requirement |
| 4U 1636-53 | 60032-01-10-00 | 809–813 Hz | 4.0 % | 90 | stacked PDS at 810 Hz has no local peak |
| 4U 1636-53 | 60032-05-17-04 | 878 Hz | 4.4 % | 87 | stacked PDS check fails |
| 4U 1636-53 | 50030-02-09-00 | 810 Hz | 4.2 % | 78 | stacked PDS check fails (stacked ΔBIC −35) |
| 4U 1636-53 | 40031-01-01-06 | 880 Hz | 4.1 % | 61 | single window |

## Limits

Representative 90 % fractional-rms limits from the single-observation
`archival_timing` runs:

| source | limit |
|---|---:|
| Aql X-1 | 0.044 |
| 4U 1608-52 | 0.052 |
| 4U 1636-53 | 0.075 |
| 4U 1728-34 | 0.076 |

These are limits at the strongest candidate frequency; they are not
detections.

## What this does and does not establish

- **Establishes:** the four archive samples, the search method, the candidate
  list and the null/limit results.
- **Does not establish:** a secure kHz QPO in any of the four sources.  The
  only surviving candidate is 4U 1608-52 at 776–779 Hz, and it rests on two
  256 s windows with no measurable soft/hard coherence.

A real discovery needs an independent observation or instrument (XMM/NICER)
confirming the same frequency, and a coherent multi-band signal.
