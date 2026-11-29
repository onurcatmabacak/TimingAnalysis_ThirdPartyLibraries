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

FS37 decoded with the verified layout, 2–10 keV, all PCUs:

- total rate 438 c/s
- maximum 1 s rate **6,307 c/s**
- paper peak **>40,000 c/s**

The burst is present at the same time but at 6.3 kc/s.  No 813→776 Hz QPO is
found in 64 s PDS before/after.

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
`gated_off`; the short-scale coadd gives 813.8–814.0 Hz (1–32 s, ΔBIC 69–71)
and the older 842.1 Hz / 64 s value is not reproduced with GTIs dropped.
The twin-Lorentzian stage now actually runs (`--ncomp 2`) when the gate passes.
