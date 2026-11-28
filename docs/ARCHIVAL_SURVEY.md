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

This is a candidate; the 99.9 % coherence threshold for 2 windows is 0.968, so
the lag is unconstrained.  The corrected survey also finds weaker candidates
at 844 Hz (1999-08-08, ΔBIC 46) and 871 Hz (2002-03-25, ΔBIC 11).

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
| Aql X-1 | 12 (306–870 Hz) | 10 (335–852 Hz) | 1 (850 Hz) | 0 | 0 |
| 4U 1608-52 | 2 (779–847 Hz) | 2 (847–855 Hz) | 0 | 0 | 0 |
| 4U 1636-53 | 4 (831–876 Hz) | 2 (834–877 Hz) | 0 | 1 (856 Hz) | 0 |
| 4U 1728-34 | 13 (147–874 Hz) | 7 (166–874 Hz) | 6 (363–786 Hz) | 0 | 0 |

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
The integrated rms grows from ~1 % at 1 s to ~8 % at 128 s as the line becomes
resolved.  This directly answers the “buried in the data” concern: the QPO is
present at 1 s and becomes stronger with coadding.

512 s and 1024 s are also productive; 2048 s loses the weaker transients;
4096/8192 s have too few independent segments in these 1–5 ks exposures.
The multiscale integrated rms is larger than the 256 s Lorentzian rms because
it includes the local continuum around the peak; use the 256 s fit for the
quoted rms.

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
| 4U 1728-34 | 20083-01-04-00 | 1997-09-26 | **842.1 Hz** | 23 | 4.3 % | 111 | lower 615–895 Hz |
| 4U 1608-52 | 70058-01-37-00 | 2002-09-08 | **854 Hz** | ≥100 | 7.0 % | 2472 | lower 470–865 Hz |
| 4U 1608-52 | 70059-01-20-00 | 2002-09-07 | **715 Hz** | ~20–100 | 8.8 % | 377 | lower 470–865 Hz |
| 4U 1636-53 | 60032-01-10-00 | 2001-09-10 | **810 Hz** | ≥100 | 8.3 % | 186 | kHz range |

The 4U 1728-34 observation is the same 1997-09-26 pointing used by Mendez
et al.; the 842 Hz lower-QPO detection confirms their 615–895 Hz track.  The
1–64 s scales give 839–842 Hz with ΔBIC 102–160, so the detection is not
specific to 64 s.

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
fit/shift-add.  On 20083-01-04-00 (six files) it recovers **813.8 and 839 Hz**,
inside the paper's 615–895 Hz band.

## What is claimed

- **4U 1608-52:** several real kHz QPOs, strongest at 854 Hz (7 % rms,
  ΔBIC 2472); 715, 776, 842 and 865 Hz also detected.
- **4U 1636-53:** 810 Hz candidate.
- **Aql X-1 / 4U 1728-34:** corrected survey in progress; no secure detection
  yet.

No secure soft/hard lag is claimed for any source: the coherence is below the
99.9 % threshold in every case.
