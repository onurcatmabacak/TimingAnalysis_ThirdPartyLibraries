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

On pure Poisson noise the PDS 90% limit is ~0.9% rms; on the injected QPO it
is ~13%, close to the true 15%.

## LSP, WWZ and GP limits

Each non-PDS tool now writes `qpo.best.upper_limit`:

- **LSP** (`astropy_lsp`, `pyastronomy_glsp`): weighted linear sinusoid fit at a
  fixed frequency; 90% one-sided covariance limit.  This is a **coherent
  sinusoid** limit, not a broad-line integrated rms.  Strong synthetic at 1.5 Hz:
  0.0028; pure noise: 0.0015.
- **WWZ**: 90th percentile of the WWZ amplitude over time (strong: 0.149;
  noise candidate at 3.94 Hz: 0.131).
- **GP**: Gaussian covariance of the QPO kernel amplitude, 90% one-sided
  (strong: 0.188; noise candidate: 0.171).
- **Bayes**: one-sided 90% limit from the maximum-likelihood rms and its error
  (strong: 0.134; the posterior quantile is kept as a diagnostic).
- **Every other detector**: a fixed-frequency sinusoid sensitivity from the
  canonical light curve (`lsp_sinusoid_limit`), so no tool is left with a blank
  limit.  This is a **coherent-line** limit and is much deeper than the
  integrated broad-line PDS limit — do not compare the two numbers directly.

The aggregate `pipeline/upper_limits.py` reports tool-level limits at their
candidate frequency and computes fixed-frequency LSP/PDS limits when
`--frequencies` is supplied.  Fixed-frequency WWZ/GP limits are produced by
`pipeline/run_fixed_limits.py`, which re-runs both tools with a frozen
`frequency_hz` (noise control: WWZ 0.077, GP 0.089 at 1.5 Hz).

## Caveats

- The limit is analytic and assumes a line template with a known Q; it is not a
  full injection-recovery limit.
- The local continuum is a median annulus; a strong red-noise feature inside the
  annulus can bias the limit.
- HENDRICS writes `normalization='rms'`; both `rms` and `fractional rms` are
  accepted.
- For a **detection**, the upper limit is not the scientific quantity; quote
  the fitted rms and its error instead.
