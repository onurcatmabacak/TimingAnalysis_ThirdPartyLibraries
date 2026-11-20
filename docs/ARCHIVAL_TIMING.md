# Archival timing explorer

`archival_timing` is the high-time-resolution counterpart to the light-curve
detectors.  It is built for neutron-star kHz QPOs, where the relevant
timescales are 0.1-3 ms and a coarse light curve is useless.

## Supported event lists

| mission | extension | time | channel | notes |
|---|---|---|---|---|
| RXTE PCA | `XTE_SE` | `TIME` (s, MET) | `PHA` 0-255 | event bitmask filtered; `*.evt.gz` from the HEASARC archive |
| XMM EPIC | `EVENTS`/`EVENLI` | `TIME` (s, MET) | `PI` | PPS event lists |
| NICER | `EVENTS` | `TIME` (s, MET) | `PI` | 0.01 keV PI scale |
| generic | any table | `TIME` | `PI`/`PHA` | manifest must name the event file |

The reader applies a linear barycentric correction over the selected chunk
(Earth/Sun term; the spacecraft orbit is not modelled, ~3e-5 at 1 kHz).

## Search

1. Select a contiguous chunk (default 2000 s) with the most events.
2. Bin at 1/2048 or 1/4096 s; average 256 s segments.
3. Fractional-rms PDS; Poisson floor `2/mean_rate`.
4. Greedy 0-3 Lorentzian fit with `scipy.optimize`.
5. Delta-BIC against the continuum; also a 256 s segment scan for transient
   QPOs.
6. Report frequency, Q, rms, Delta-BIC, dynamic track, energy-resolved peaks,
   lag and bursts.

When nothing is detected, the strongest candidate gets a 90% integrated-excess
rms limit.

## Sources

| source | obsid | exposure | result |
|---|---|---:|---|
| Aql X-1 | 20092-01-05-03 | 19.5 ks | null, 90% limit |
| 4U 1608-52 | 60052-03-03-00 | 30.1 ks | null, 90% limit |
| 4U 1636-53 | 30053-02-01-00 | 50.0 ks | null, 90% limit |
| 4U 1728-34 | 70028-01-01-00 | 30.6 ks | null, 90% limit |

These particular archival windows do not contain a detectable kHz QPO; the tool
still validates the I/O, barycentring, PDS and limit machinery on real data.
The synthetic 600/900 Hz tests validate the detection path.

### Bulk survey

`pipeline/scan_archival.py` downloads and analyses many observations in
parallel (`ThreadPoolExecutor` for downloads, `ProcessPoolExecutor` for
analysis):

```bash
python pipeline/scan_archival.py --name "4U 1636-53" --key 4U1636   --max-obs 24 --workers 6
```

It slides a 256 s window across every GTI, fits a Lorentzian per window and
keeps the largest Delta-BIC.  All **268** 4U 1636-53 observations with PCA event files were scanned.  Four
single-window candidates with Delta-BIC > 5 were found
(60032-01-10-00, 60032-05-17-04, 50030-02-09-00, 40031-01-01-06); every one
failed the stacked-PDS/coherence check (stacked Delta-BIC <= -34).  No real
kHz QPO is claimed.  The same is true for the
Aql X-1, 4U 1608-52 and 4U 1728-34 windows tested.  Finding a real QPO needs a
wider survey (more observations/known QPO states); the scanner is built for
that, not for forcing a detection from a null window.

### Coincidence and false-positive control

A single 256 s window with Delta-BIC > 20 is not accepted.  The tool now
recomputes the candidate after **stacking the PDS of all nearby windows**
(same frequency within 3%, time within 3 segments) and requires the stacked
Delta-BIC to be > 10.  This rejected all four positive single-window candidates in the 4U 1636-53
survey, e.g. obsid 50030-02-09-00, a 810 Hz spike with single-window Delta-BIC
80 that vanished when the windows were stacked (stacked Delta-BIC = -34.6).

### Full four-source survey

See [`ARCHIVAL_SURVEY.md`](ARCHIVAL_SURVEY.md) for the 1139-observation survey
of Aql X-1, 4U 1608-52, 4U 1636-53 and 4U 1728-34.  The only surviving
candidate is 4U 1608-52 at 776–779 Hz, based on two 256 s windows.

## PDS normalisation correction (2026-11)

The fractional PDS was missing the mean counts per bin, suppressing every real
QPO by `mean_rate * dt`.  After the fix, 4U 1608-52 shows kHz QPOs at 715, 776, 842, 854 and 865 Hz;
the strongest is 854 Hz with 7 % rms and ΔBIC 2472.  See
`ARCHIVAL_SURVEY.md`.

## What is not claimed

No real kHz QPO is claimed in this repository yet.  The only detections are
synthetic injections at 600 and 900 Hz.  For the real windows the output is a
90% rms limit (0.04-0.08), not a Q, lag or coherence measurement.

## Run

```bash
python pipeline/fetch_rxte.py --name "4U 1636-53" --key 4U1636_X-ray
python pipeline/run_tools.py --source 4U1636_X-ray --tools archival_timing
python pipeline/verify_archival.py
```
