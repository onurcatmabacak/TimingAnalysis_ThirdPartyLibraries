# Timing report: SYNTH_NOQPO_X-ray

- **object**: SYNTH_NOQPO_X-ray (bh_lmxb)
- **band / instrument**: X-ray / synthetic
- **data**: 200000 points, 2e+04 s, regular=True
- **frequency resolution 1/T**: 5e-05 Hz
- **tools**: 14, **detected**: 3 (21%)
- **consensus**: NO — weighted mean 2.66751 Hz, spread 0 Hz, from 1 independent families (fourier)
- **best fit**: 2.66751 Hz from **stingray_dynamical** (highest evidence in the cluster)
- **supporting (not counted)**: vmd4qpo
- **injected truth**: 1.5 Hz, rms=0, Q=8

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | stingray_dynamical | fourier | yes | 2.66751 | 5.3 | — | 5 |
| 2 | astropy_lsp | periodogram | yes | 4.38532 | 3.4 | — | 6e+01 |
| 3 | pyastronomy_glsp | periodogram | yes | 2.22897 | 3.3 | — | 2e+01 |
| 4 | wwz_libwwz | wavelet | no | 3.94473 | 2 | — | 8e+01 |
| 5 | vmd_qpo | decomposition | no | 0.41421 | 2 | — | 5e+01 |
| 6 | pdm_phase | periodogram | no | 1.58658 | 1.4 | — | 8e+01 |
| 7 | vmd4qpo | decomposition | no | 2.788 | 0 | — | 1e+01 |
| 8 | gp_celerite | gp | no | 2.35719 | 0.68 | -3e+01 | 1e+01 |
| 9 | emd_hht | decomposition | no | 3.51151 | 0 | — | 2e+01 |
| 10 | wavelet_morlet | wavelet | no | 3.63155 | 0 | — | 6e+01 |
| 11 | pds_lorentz | fourier | no | 0.0338654 | 3.1 | -1e+01 | 4 |
| 12 | stingray_pds | fourier | no | 0.0338629 | 3.1 | -1e+01 | 4 |
| 13 | hendrics_pds | fourier | no | 0.0078125 | 1.3 | -2e+01 | 9 |
| 14 | bayes_lorentz | bayes | no | 2.99013 | 0 | — | 5e+01 |

## Injection-recovery score

| rank | tool | matched | f [Hz] | |Δf|/(1/T) | |Δrms| | time [s] |
|---|---|---|---|---|---|---|
| 1 | pds_lorentz | yes | 0.0338654 | — | 0.00634 | 4 |
| 2 | stingray_pds | yes | 0.0338629 | — | 0.00627 | 4 |
| 3 | wwz_libwwz | yes | 3.94473 | — | — | 8e+01 |
| 4 | vmd_qpo | yes | 0.41421 | — | — | 5e+01 |
| 5 | pdm_phase | yes | 1.58658 | — | — | 8e+01 |
| 6 | hendrics_pds | yes | 0.0078125 | — | 0.00315 | 9 |
| 7 | gp_celerite | yes | 2.35719 | — | 0.171 | 1e+01 |
| 8 | vmd4qpo | yes | 2.788 | — | 0.114 | 1e+01 |
| 9 | emd_hht | yes | 3.51151 | — | — | 2e+01 |
| 10 | bayes_lorentz | yes | 2.99013 | — | 0.00107 | 5e+01 |
| 11 | wavelet_morlet | yes | 3.63155 | — | — | 6e+01 |
| 12 | stingray_dynamical | no | 2.66751 | — | — | 5 |
| 13 | astropy_lsp | no | 4.38532 | — | 0.00453 | 6e+01 |
| 14 | pyastronomy_glsp | no | 2.22897 | — | — | 2e+01 |

## 90% upper limits (fractional rms)

| tool | f [Hz] | rms90 | FWHM [Hz] | detected |
|---|---|---|---|---|
| astropy_lsp | 1.5 | 0.001474 | — | yes |
| hendrics_pds | 1.5 | 0.01219 | 0.201 | no |
| pds_lorentz | 1.5 | 0.008588 | 0.015 | no |
| pyastronomy_glsp | 1.5 | 0.001474 | — | yes |
| stingray_pds | 1.5 | 0.008607 | 0.015 | no |

## Disagreements

- 4.3853 Hz: astropy_lsp — independent frequency cluster not supported by a second method family
- 2.229 Hz: pyastronomy_glsp — independent frequency cluster not supported by a second method family

## Caveats

- **stingray_dynamical**: Best for transient QPOs; not a substitute for a time-integrated significance test.
- **astropy_lsp**: Assumes white noise; red-noise false positives require the GP or WWZ cross-check.
- **pyastronomy_glsp**: O(N*Nf) slower than astropy fast method; use for cross-checks.
- **wwz_libwwz**: Trial factor is large; report the time-frequency maximum, not a single cell.
- **vmd_qpo**: Mode number K must be chosen; not a statistical detection by itself.
- **pdm_phase**: Less powerful than Lomb-Scargle for pure sinusoids; robust to shape.
- **vmd4qpo**: Needs a target frequency from a PDS prefit or expected_qpo_hz; decomposition is not a blind detection test.
- **gp_celerite**: Kernel choice is a model assumption; a QPO kernel can absorb red noise.
- **emd_hht**: Mode mixing; results depend on EEMD noise realisations.
- **wavelet_morlet**: Uses an ML red-noise estimate; not a full Bayesian model.
- **pds_lorentz**: Needs regular sampling (or GTIs). For uneven sampling use a periodogram tool.
- **stingray_pds**: Default PDS normalisation is Leahy; rms is computed from the fit.
- **hendrics_pds**: Event-list path expects HEASoft/CALDB mission files; light-curve path needs no CALDB.
- **bayes_lorentz**: Slow; run after the frequentist pass. Evidence is prior-sensitive.

![comparison](comparison.png)

