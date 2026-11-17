# Upper limits for non-detections

A non-detection is a measurement: the data exclude a QPO above some amplitude.
`pipeline/upper_limits.py` converts a fractional-rms PDS into a 90% upper limit
on the integrated rms of a line at a chosen frequency.

## Method

For a line template of HWHM `f0/(2Q)` (at least one resolution element):

```
I        = sum (P_i - model_i) df          # integrated excess = rms^2
sigma_I  = sqrt(sum (model_i^2 / m) df^2)  # Gamma noise, m averaged segments
rms_90   = sqrt(max(I + 1.282 sigma_I, 0))  # one-sided 90% confidence
```

`model` is the local median in an annulus around the line, so a steep red-noise
continuum does not bias the limit.  The calculation is analytic and fast; it is
not an injection-recovery limit (see the roadmap).

## Usage

```bash
# one frequency
python pipeline/upper_limits.py --source SYNTH_NOQPO_X-ray --frequencies 1.5

# a grid over the PDS band
python pipeline/upper_limits.py --source OJ287_optical

# a specific tool set
python pipeline/upper_limits.py --source SYNTH_QPO_X-ray \
  --tools pds_lorentz,stingray_pds,hendrics_pds --frequencies 1.5
```

Products: `outputs/upper_limits/<source>/upper_limits.{json,csv}`.  The report
shows a table under “90% upper limits”.

## Result on the committed benchmark

| source | tool | f [Hz] | rms90 |
|---|---|---:|---:|
| `SYNTH_QPO_X-ray` (injected 0.15) | pds_lorentz | 1.5 | 0.1289 |
| `SYNTH_QPO_X-ray` | stingray_pds | 1.5 | 0.1289 |
| `SYNTH_QPO_X-ray` | hendrics_pds | 1.5 | 0.1287 |
| `SYNTH_NOQPO_X-ray` | pds_lorentz | 1.5 | 0.00859 |
| `SYNTH_NOQPO_X-ray` | stingray_pds | 1.5 | 0.00861 |
| `SYNTH_NOQPO_X-ray` | hendrics_pds | 1.5 | 0.01219 |

On pure Poisson noise the 90% limit is ~0.9% rms; on the injected QPO it is
~13%, close to the true 15%.  The slight difference is the line-template
integral and the local-continuum estimate.

## Caveats

- The limit is analytic and assumes a line template with a known Q; it is not a
  full injection-recovery limit.
- The local continuum is a median annulus; a strong red-noise feature inside the
  annulus can bias the limit.
- HENDRICS writes `normalization='rms'`; both `rms` and `fractional rms` are
  accepted.
- For a **detection**, the upper limit is not the scientific quantity; quote
  the fitted rms and its error instead.
