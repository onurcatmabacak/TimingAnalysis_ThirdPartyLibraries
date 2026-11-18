# Spectral timing: rms, covariance and lags

`spectral_timing` is the energy-resolved companion to `phase_resolved`.  Given
an event list and a known QPO frequency it bins several energy bands, measures
the fractional rms in each band, and computes the coherence, covariance and
phase lag of every band relative to a reference band.

It also writes phase-resolved PHA spectra (`phase_spectra/phase_XX.pha`) with
`CHANNEL`, `COUNTS`, `STAT_ERR`, `EXPOSURE` and `BACKSCAL`.  A physically
meaningful XSPEC fit needs the instrument RMF/ARF; the PHA files are the input
to that step, not a substitute for it.

## Synthetic validation

`SYNTH_PHASE_X-ray` (NICER-like, soft rms 0.30, hard rms 0.10, 0.10-cycle lag),
bands 0.5–1, 1–2, 2–4, 4–10 keV, reference 0.5–1 keV:

| band [keV] | rms | coherence vs ref | lag [deg] |
|---|---:|---:|---:|
| 0.5–1 | 0.277 | 1.00 | 0.0 |
| 1–2 | 0.287 | 0.990 | −0.8 |
| 2–4 | 0.103 | 0.843 | −26.8 |
| 4–10 | 0.107 | 0.930 | −32.8 |

The rms drop and the increasing lag are the injected energy dependence.

## Run

```bash
python pipeline/simulate_events.py --key SYNTH_PHASE_X-ray
python pipeline/prepare_inputs.py --source SYNTH_PHASE_X-ray --force
python pipeline/run_tools.py --source SYNTH_PHASE_X-ray \
  --tools phase_resolved,spectral_timing --force
```

Products: `outputs/spectral_timing/<source>/spectral_timing.json`,
`spectral_timing.png`, `phase_spectra/`.

## Caveats

- Diagnostic, not a QPO search.
- The phase-bin exposure comes from the GTI overlap with each phase interval;
  short or gappy observations no longer use `GTI/n_phase`.
- PHA model fitting uses `qpo/spectral_fit` (OGIP RMF/ARF forward folding); an
  XSPEC/HEASoft container is not required.  The
  extraction is implemented, the response-aware fit is the next layer.
- Bins outside the GTIs are zero-filled for the coherence calculation; a
  GTI-segment version is the next improvement.
