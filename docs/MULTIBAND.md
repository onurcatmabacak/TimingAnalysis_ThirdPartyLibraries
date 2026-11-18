# Cross-band timing

`multiband_timing` aligns two prepared light curves on a common time grid and
computes the Welch coherence and cross-spectral phase/lag.  It is a diagnostic
layer: high coherence at a frequency shared by two bands is much stronger
evidence than a single-band peak.

## Method

1. Resample both light curves onto a common grid with
   `dt = max(dt1, dt2)` over the overlapping time range.
2. Subtract the mean; compute `scipy.signal.coherence` and `csd` with
   overlapping segments (`nperseg` adapts to the aligned length, 50% overlap).
3. Find the peak coherence in the search band, or evaluate a specified
   frequency.
4. Shift one series by random fractions of a segment and recompute the
   coherence at the same frequency: the empirical shift-null p-value checks
   whether zero-lag coherence is special (interpolation and slow trends survive
   a shift, so this is conservative).
5. Report coherence, lag in seconds/degrees, segment count, both p-values,
   grid size and bandwidth.

The lag sign follows the CSD convention: positive means source 2 lags source 1.

## Synthetic validation

`SYNTH_MB_X-ray` and `SYNTH_MB_optical` share the same 0.5 Hz QPO realisation
(seed 5) but have independent Poisson noise streams (`noise_seed` 51/52):

| quantity | value |
|---|---:|
| peak coherence | **0.920** |
| frequency | **0.5078 Hz** |
| lag | **−3.0°** (−0.016 s) |

## Real simultaneous data

The XMM-Newton PN light curve of RE J1034+396 has energy-resolved
`RATE1..RATE5` columns from the same observation.  Running the tool on the soft
(0.2–0.5 keV) and hard (2–4.5 keV) bands gives:

| quantity | value |
|---|---:|
| peak coherence | 0.0148 |
| 99.9% threshold | 0.0192 |
| p-value at peak | 0.0049 |
| detected | **no** |

The reason is physical/instrumental: this 2010 PN light curve has ~6 count s⁻¹
and no strong QPO; the soft/hard bands are Poisson-dominated.  The tool
correctly refuses to claim coherence.

### Real XMM-Newton EPIC-pn + Optical Monitor (obs 0865010101)

The 10 s OM time series overlaps the PN light curve for 4.39 ks (439 aligned
samples).  The PN curve is **bin-averaged** onto the OM grid (not interpolated),
segments are non-overlapping and linearly detrended:

| quantity | value |
|---|---:|
| peak coherence | 0.909 at 0.0486 Hz |
| 99.9% threshold (3 segments) | 0.968 |
| Beta p-value | 0.0084 |
| shift-null p-value | 0.0050 |
| shift-null median coherence | 0.297 |
| detected | **no** (below 99.9%) |

The earlier 0.932 was partly produced by interpolating the 0.12 s PN data and by
a shared slow trend; bin-averaging and linear detrending reduce it to 0.91.
With three independent segments the 99.9% threshold is 0.968, so this pair
cannot support a 99.9% claim.  A longer simultaneous dataset (or a different
instrument pair) is needed (U33).

## Run

```bash
make multiband
# or
python pipeline/run_multiband.py --source1 SYNTH_MB_X-ray --source2 SYNTH_MB_optical
```

Products: `outputs/multiband/<s1>__<s2>/multiband.{json,png}` and
`coherence.csv`.

## Caveats

- Coherence is not a QPO detection; it tests whether two time series share
  power at a frequency.
- Interpolation onto a common grid can create artificial coherence at high
  frequencies; the default grid uses the coarser sampling.
- A real simultaneous observation is required for a physical lag; two
  non-simultaneous monitoring light curves cannot be aligned this way.
