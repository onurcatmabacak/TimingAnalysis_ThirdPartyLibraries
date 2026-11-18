# Timing report: S5_0716_optical

- **object**: S5 0716+714 (agn)
- **band / instrument**: optical / TESS
- **data**: 17626 points, 2.274e+06 s, regular=False
- **frequency resolution 1/T**: 4.4e-07 Hz
- **tools**: 4, **detected**: 1 (25%)
- **consensus**: NO — weighted mean 4.3978e-07 Hz, spread 0 Hz, from 1 independent families (wavelet)
- **best fit**: 4.3978e-07 Hz from **wwz_libwwz** (highest evidence in the cluster)
- **supporting (not counted)**: pdm_phase

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | wwz_libwwz | wavelet | yes | 4.3978e-07 | 4.2 | — | 2e+01 |
| 2 | pdm_phase | periodogram | no | 4.3978e-07 | 2.3 | — | 4e+01 |
| 3 | gp_celerite | gp | no | 1.82069e-06 | 0.67 | -9e+03 | 7 |
| 4 | astropy_lsp | periodogram | no | 2.04469e-06 | 0 | — | 5 |

## 90% upper limits (fractional rms)

| tool | f [Hz] | rms90 | FWHM [Hz] | detected |
|---|---|---|---|---|
| astropy_lsp | 2.0447e-06 | 0.000432 | — | no |
| gp_celerite | 1.8207e-06 | 2.888e-12 | — | no |
| wwz_libwwz | 4.3978e-07 | 4.097e-05 | — | yes |

## Caveats

- **wwz_libwwz**: Trial factor is large; report the time-frequency maximum, not a single cell.
- **pdm_phase**: Less powerful than Lomb-Scargle for pure sinusoids; robust to shape.
- **gp_celerite**: Kernel choice is a model assumption; a QPO kernel can absorb red noise.
- **astropy_lsp**: Assumes white noise; red-noise false positives require the GP or WWZ cross-check.

![comparison](comparison.png)

