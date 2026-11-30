# RXTE kHz-QPO data and Event layout

## Correct event product

For obsid 20098-03-08-00 the archive has PPS `pca/SE1_*.evt.gz` and
`pca/FS37_*.gz` (E_125us_64M_0_1s).  EDF and ODF paths return 404.

## Verified `Event` layout

Round-trip against the independent `PCUID` and `PHA` columns of SE1
(2,066,718 events, 100 % equality):

| bits | field |
|---|---|
| 0 | good-event flag |
| 1–3 | PCU ID (bit 3 = LSB) |
| 4–9 | PHA channel (bit 4 = MSB) |
| 10–15 | unused/toggle |

The proposed layouts

- PCU 0–2, anode 3–5, PHA 6–13, propane 14, xenon 15
- PCU 0–2, anode 3–5, PHA 6–11, propane 12, xenon 13
- PCU 0–4, propane 5, xenon 6–10

all fail: they select only 17k–34k of 3.5M FS37 events and do not reproduce
the SE1 PHA/PCU columns.

## Burst rate

The burst is public and reaches the published rate; the event buffer
overflows, so the raw count per calendar second is capped and the earlier
"6.3 kc/s" was not live-time corrected:

- FS37, 2–10 keV, all PCUs: 16,332 recorded events in the peak second with
  0.398 s live time → **41,087 c/s**;
- the independent FS3f burst catcher (`CB_125us`, 125 µs) counts **41,975**
  in its peak 1 s;
- both agree with the paper's >40,000 c/s; the event mode records only 39 %
  of the peak-second photons.

The persistent 813→776 Hz QPO **is recovered** from the public event mode
(64 s segments, 2–10 keV, all PCUs): PRE **814.2 ± 1.0 Hz** (~7σ
look-elsewhere-corrected), POST **772.6 ± 0.7 Hz** (~4σ), drift
**41.6 ± 1.2 Hz** vs the published 37 ± 5.  The earlier null was a
1.7–2.0σ window-sensitivity limit.  The FS3f burst catcher independently
recovers the published 549 Hz NCO.  See [`EDF_ACCESS.md`](EDF_ACCESS.md) and
[`AQL_BURST.md`](AQL_BURST.md).

## Multi-file

`pipeline/paper_pipeline.py` shifts each orbit by its `TIMEZERO` before
concatenating, merges and sorts the GTIs and drops exact duplicate times.  For
4U 1728-34 this gives 10 analysable 64 s segments with per-segment QPO
detections at 791–864 Hz.  The old shift-and-add returned 627 Hz because the
shift sign was inverted (a line at `f0` moved to `2*f0 - ref`, i.e.
`2×720.66 − 814.17 = 627.14`) and the accumulator weighted the last segment at
50 %.  Both are fixed, and the stage is now gated on `sigma_f <= 0.25 FWHM`:
at per-segment S/N ~ 1 the shift-and-add is self-fulfilling (forcing any
reference produces a line at that reference), so for 20083-01-04-00 it reports
`gated_off`; the corrected short-scale coadd gives 841.0–843.6 Hz (1–8 s,
ΔBIC 114–127), so the 842 Hz frequency is confirmed (the earlier 813.8 Hz
value was a barycentre/GTI binning artefact, U44).
The twin-Lorentzian stage now actually runs (`--ncomp 2`) when the gate passes.
