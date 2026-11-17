# Cross-band timing

`multiband_timing` aligns two prepared light curves on a common time grid and
computes the Welch coherence and cross-spectral phase/lag.  It is a diagnostic
layer: high coherence at a frequency shared by two bands is much stronger
evidence than a single-band peak.

## Method

1. Resample both light curves onto a common grid with
   `dt = max(dt1, dt2)` over the overlapping time range.
2. Subtract the mean; compute `scipy.signal.coherence` and `csd` with
   `nperseg` (default 2048).
3. Find the peak coherence in the search band, or evaluate a specified
   frequency.
4. Report coherence, lag in seconds/degrees, grid size and bandwidth.

The lag sign follows the CSD convention: positive means source 2 lags source 1.

## Synthetic validation

`SYNTH_MB_X-ray` and `SYNTH_MB_optical` share the same 0.5 Hz QPO realisation
(seed 5) but have independent Poisson noise streams (`noise_seed` 51/52):

| quantity | value |
|---|---:|
| peak coherence | **0.867** |
| frequency | **0.5029 Hz** |
| lag | **−4.3°** (−0.024 s) |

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
