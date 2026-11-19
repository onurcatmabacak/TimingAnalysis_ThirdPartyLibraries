# Configs

One directory per tool, with `default.json`.  Keys use units in their names:

| key | meaning |
|---|---|
| `f_min_hz`, `f_max_hz` | search band; `null` uses the data's natural band |
| `n_segments` | number of averaged PDS segments |
| `n_bootstrap` | Monte Carlo / bootstrap realisations (0 disables) |
| `n_frequencies` | periodogram grid size |
| `null_model` | `auto`, `powerlaw`, `bent` |
| `max_points` | contiguous segment length for O(N²) methods |

A config is passed with `--config configs/<tool>/default.json`.  Missing keys
fall back to the defaults in the adapter.

Tool-specific blocks:

* `badmet`: `mode` (`catalog` or `lightcurve`), `catalog_source`,
  `catalog_obsid`, `methods`, `nwalkers`, `nsteps`, `redshift`,
  `log_luminosity_erg_s`, `fit_drw_tau`.
* `spectral_fit`: `phase_spectra_dir` (or `phase_spectra_glob`), `rmf`, `arf`,
  `break_kev`, `n_channels`, `area_cm2`.

* `multiband_timing`: `nperseg`, `detrend`, `n_shift`; use `gapped.json` for
  observations with gaps (512 s chunks, 200 phase-randomised surrogates).

* `archival_timing`: `dt_s`, `segment_s`, `f_min_hz`, `f_max_hz`,
  `max_components`, `max_duration_s`, `bands_pha`, `scan_segments`.
