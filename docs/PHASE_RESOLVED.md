# Phase-resolved QPO analysis

`phase_resolved` is the first spectral-timing layer.  It takes an **event list**
and a known QPO frequency, folds the events into phase bins in two energy
bands, and measures:

- phase-resolved count rates in the soft and hard bands;
- fractional rms of the fundamental in each band;
- the hardness-ratio phase curve;
- the soft/hard phase lag (degrees and cycles);
- the chi-square significance of the soft-band modulation.

It is a follow-up, not a blind search: the frequency must come from a detection
or a prior expectation (`expected_qpo_hz` in the manifest, or
`--frequency_hz` in the config).

## Synthetic validation

`pipeline/simulate_events.py` generates a NICER-like event list with:

- 1.5 Hz QPO;
- soft band 0.5–2 keV, rms 30%;
- hard band 2–10 keV, rms 10%;
- hard band lagging by 0.10 cycles.

Container run on `SYNTH_PHASE_X-ray`:

| quantity | injected | recovered |
|---|---:|---:|
| soft-band rms | 0.30 | **0.289** |
| hard-band rms | 0.10 | **0.096** |
| soft/hard lag | +36° (0.10 cycle) | **+31.3°** (0.087 cycle) |
| soft-band significance | — | 37σ |

The lag sign depends on the Fourier convention (which band is taken as
reference); the magnitude is recovered.  The phase curves and hardness curve are
in `outputs/phase_resolved/SYNTH_PHASE_X-ray/phase_resolved.png`.

## Run

```bash
python pipeline/simulate_events.py --key SYNTH_PHASE_X-ray
python pipeline/prepare_inputs.py --source SYNTH_PHASE_X-ray --force
python pipeline/run_tools.py --source SYNTH_PHASE_X-ray --tools phase_resolved --force
```

The adapter reads `raw_events` from `product.json`; the event file is mounted
with the repository.  PI calibration uses `pipeline/missions.py` (NICER/XMM/
NuSTAR/Swift) and refuses to guess.

## Caveats

- The phase is computed from the event time modulo `1/f0`; a drifting QPO
  smears the curve.  Use a short segment or a time-dependent frequency.
- The exposure per phase bin is computed from the GTI overlap with each phase
  interval (`phase_bin_exposure`), not `GTI/n_bins`; short or gappy observations
  no longer bias the phase-resolved rates.
- The hard-band lag is a phase difference of the fundamental, not a
  reverberation lag; it is a model-independent number only for a single QPO.
