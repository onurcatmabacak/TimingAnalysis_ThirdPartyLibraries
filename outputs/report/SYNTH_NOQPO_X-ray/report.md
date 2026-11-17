# Timing report: SYNTH_NOQPO_X-ray

- **object**: SYNTH_NOQPO_X-ray (bh_lmxb)
- **band / instrument**: X-ray / synthetic
- **data**: 200000 points, 2e+04 s, regular=True
- **frequency resolution 1/T**: 5e-05 Hz
- **tools**: 5, **detected**: 1 (20%)
- **consensus**: NO — weighted mean 4.38532 Hz, spread 0 Hz, from 1 independent families (periodogram)
- **best fit**: 4.38532 Hz from **astropy_lsp** (highest evidence in the cluster)
- **injected truth**: 1.5 Hz, rms=0, Q=8

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | astropy_lsp | periodogram | yes | 4.38532 | 3.4 | — | 4e+01 |
| 2 | gp_celerite | gp | no | 2.35719 | 0.68 | -3e+01 | 1e+01 |
| 3 | pds_lorentz | fourier | no | 0.0338654 | 3.1 | -1e+01 | 4 |
| 4 | stingray_pds | fourier | no | 0.0338629 | 3.1 | -1e+01 | 4 |
| 5 | hendrics_pds | fourier | no | 0.0078125 | 1.3 | -2e+01 | 8 |

## Injection-recovery score

| rank | tool | matched | f [Hz] | |Δf|/(1/T) | |Δrms| | time [s] |
|---|---|---|---|---|---|---|
| 1 | pds_lorentz | yes | 0.0338654 | — | 0.00634 | 4 |
| 2 | stingray_pds | yes | 0.0338629 | — | 0.00627 | 4 |
| 3 | hendrics_pds | yes | 0.0078125 | — | 0.00315 | 8 |
| 4 | gp_celerite | yes | 2.35719 | — | 0.171 | 1e+01 |
| 5 | astropy_lsp | no | 4.38532 | — | 0.00641 | 4e+01 |

## Caveats

- **astropy_lsp**: Assumes white noise; red-noise false positives require the GP or WWZ cross-check.
- **gp_celerite**: Kernel choice is a model assumption; a QPO kernel can absorb red noise.
- **pds_lorentz**: Needs regular sampling (or GTIs). For uneven sampling use a periodogram tool.
- **stingray_pds**: Default PDS normalisation is Leahy; rms is computed from the fit.
- **hendrics_pds**: Event-list path expects HEASoft/CALDB mission files; light-curve path needs no CALDB.

![comparison](comparison.png)

