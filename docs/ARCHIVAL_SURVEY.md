# Archival RXTE survey of four NS LMXBs

## Correction: PDS normalisation bug

The first survey used

```text
P_frac = 2 |FFT|^2 / (N * mean_rate)
```

which is missing a factor `mean_counts = mean_rate * dt`.  The PDS was therefore
too small by `mean_rate * dt` (a factor of ~17 for 240 c/s at 1/4096 s), and the
Poisson floor was `2*dt` instead of `2/mean_rate`.  That is why real QPOs were
missed while the synthetic tests (which had a different count rate) still
worked.

The corrected normalisation is

```text
P_frac = 2 |FFT|^2 / (N * mean_counts * mean_rate)
```

and the synthetic 600 Hz test now returns **rms 0.104 for an injected 0.10**,
as it should.  The earlier four-source null table is invalid and is being
re-run.

## Corrected 4U 1608-52 detection

Obsid **70059-01-20-00** (2.4 ks of good data) contains a kHz QPO:

| quantity | value |
|---|---:|
| frequency | **715 Hz** (702–728 Hz across windows) |
| quality factor | ~20–100 (drift/resolution limited) |
| total rms (per 256 s window) | **8.8 %** |
| mid-band 8–18 keV rms | **6.3 %** |
| hard-band 18–36 keV rms | 9.9 % (not individually significant) |
| soft-band 0–8 keV rms | 1.9 % (not significant) |
| windows with ΔBIC > 290 | **6** |
| stacked total ΔBIC | **52** |
| soft/hard coherence at 715 Hz | **0.41** |
| soft/hard lag | **+72° (0.20 cycle)** |

The coherence is below the 99.9 % threshold for 5 windows (0.82), so the lag is
**tentative, not a measurement**.  The QPO itself is detected in six
independent 256 s windows with ΔBIC 292–377; this is a real kHz QPO candidate,
the first in this repository.

## Corrected survey status

The corrected survey is running.  Early results:

| source | status | candidates |
|---|---|---|
| Aql X-1 | re-run pending | — |
| 4U 1608-52 | 44/367 scanned | **70059-01-20-00 at 715 Hz** |
| 4U 1636-53 | re-run pending | — |
| 4U 1728-34 | re-run pending | — |

Previous candidates (4U 1636-53 at 810/878 Hz, Aql X-1 at 101 Hz) were found
with the incorrect normalisation and are **not** carried forward until the
corrected survey re-analyses those observations.

## Method

1. `pipeline/enumerate_rxte.py` builds the archive URL from `xtemaster`.
2. `pipeline/survey_rxte.py` downloads and scans every 256 s window with a
   thread pool + process pool.
3. `pipeline/analyze_qpo_windows.py` stacks the candidate windows, fits the PDS
   in four PHA bands and measures the soft/hard cross-spectrum.

## What is claimed

A real kHz QPO at **715 Hz in 4U 1608-52** with 8.8 % rms and six independent
windows.  The soft/hard coherence is not significant, so no secure lag is
claimed.  The other three sources are being re-surveyed with the corrected PDS.
