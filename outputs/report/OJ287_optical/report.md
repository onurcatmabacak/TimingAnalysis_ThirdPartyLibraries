# Timing report: OJ287_optical

- **object**: OJ 287 (agn)
- **band / instrument**: optical / TESS
- **data**: 15279 points, 2.08e+06 s, regular=False
- **frequency resolution 1/T**: 4.81e-07 Hz
- **tools**: 4, **detected**: 1 (25%)
- **consensus**: NO — weighted mean 4.80704e-07 Hz, spread 0 Hz, from 1 independent families (wavelet)
- **best fit**: 4.80704e-07 Hz from **wwz_libwwz** (highest evidence in the cluster)

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | wwz_libwwz | wavelet | yes | 4.80704e-07 | 9.4 | — | 2e+01 |
| 2 | pdm_phase | periodogram | no | 1.86709e-06 | 2.3 | — | 4e+01 |
| 3 | astropy_lsp | periodogram | no | 3.04497e-06 | 0 | — | 5 |
| 4 | gp_celerite | gp | no | 3.38415e-06 | 0.67 | -3e+01 | 1e+01 |

## Caveats

- **wwz_libwwz**: Trial factor is large; report the time-frequency maximum, not a single cell.
- **pdm_phase**: Less powerful than Lomb-Scargle for pure sinusoids; robust to shape.
- **astropy_lsp**: Assumes white noise; red-noise false positives require the GP or WWZ cross-check.
- **gp_celerite**: Kernel choice is a model assumption; a QPO kernel can absorb red noise.

![comparison](comparison.png)

