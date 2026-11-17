# Timing report: SYNTH_QPO_X-ray

- **object**: SYNTH_QPO_X-ray (bh_lmxb)
- **band / instrument**: X-ray / synthetic
- **data**: 200000 points, 2e+04 s, regular=True
- **frequency resolution 1/T**: 5e-05 Hz
- **tools**: 12, **detected**: 8 (67%)
- **consensus**: YES — weighted mean 1.54705 Hz, spread 0.102 Hz, from 5 independent families (bayes, fourier, gp, periodogram, wavelet)
- **best fit**: 1.49796 Hz from **bayes_lorentz** (highest evidence in the cluster)
- **injected truth**: 1.5 Hz, rms=0.15, Q=8

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | bayes_lorentz | bayes | yes | 1.49796 | 1.1e+02 | — | 4e+01 |
| 2 | stingray_pds | fourier | yes | 1.49837 | 37 | 1e+04 | 3 |
| 3 | pds_lorentz | fourier | yes | 1.49837 | 37 | 1e+04 | 3 |
| 4 | gp_celerite | gp | yes | 1.49467 | 34 | 1e+03 | 1e+01 |
| 5 | stingray_dynamical | fourier | yes | 1.51002 | 9 | — | 4 |
| 6 | astropy_lsp | periodogram | yes | 1.45823 | 6.6 | — | 4e+01 |
| 7 | pyastronomy_glsp | periodogram | yes | 1.56017 | 5.7 | — | 2e+01 |
| 8 | wwz_libwwz | wavelet | yes | 1.48245 | 3.5 | — | 7e+01 |
| 9 | vmd_qpo | decomposition | no | 0.14796 | 2 | — | 5e+01 |
| 10 | pdm_phase | periodogram | no | 3.53408 | 1.9 | — | 6e+01 |
| 11 | wavelet_morlet | wavelet | no | 1.63266 | 0 | — | 4e+01 |
| 12 | emd_hht | decomposition | no | 3.42546 | 0 | — | 1e+01 |

## Injection-recovery score

| rank | tool | matched | f [Hz] | |Δf|/(1/T) | |Δrms| | time [s] |
|---|---|---|---|---|---|---|
| 1 | stingray_pds | yes | 1.49837 | 33 | 0.0177 | 3 |
| 2 | pds_lorentz | yes | 1.49837 | 33 | 0.0177 | 3 |
| 3 | bayes_lorentz | yes | 1.49796 | 41 | 0.402 | 4e+01 |
| 4 | gp_celerite | yes | 1.49467 | 1.1e+02 | 0.0313 | 1e+01 |
| 5 | stingray_dynamical | yes | 1.51002 | 2e+02 | — | 4 |
| 6 | wwz_libwwz | yes | 1.48245 | 3.5e+02 | — | 7e+01 |
| 7 | astropy_lsp | yes | 1.45823 | 8.4e+02 | 0.14 | 4e+01 |
| 8 | pyastronomy_glsp | yes | 1.56017 | 1.2e+03 | — | 2e+01 |
| 9 | wavelet_morlet | no | 1.63266 | 2.7e+03 | — | 4e+01 |
| 10 | vmd_qpo | no | 0.14796 | 2.7e+04 | — | 5e+01 |
| 11 | emd_hht | no | 3.42546 | 3.9e+04 | — | 1e+01 |
| 12 | pdm_phase | no | 3.53408 | 4.1e+04 | — | 6e+01 |

## Caveats

- **bayes_lorentz**: Slow; run after the frequentist pass. Evidence is prior-sensitive.
- **stingray_pds**: Default PDS normalisation is Leahy; rms is computed from the fit.
- **pds_lorentz**: Needs regular sampling (or GTIs). For uneven sampling use a periodogram tool.
- **gp_celerite**: Kernel choice is a model assumption; a QPO kernel can absorb red noise.
- **stingray_dynamical**: Best for transient QPOs; not a substitute for a time-integrated significance test.
- **astropy_lsp**: Assumes white noise; red-noise false positives require the GP or WWZ cross-check.
- **pyastronomy_glsp**: O(N*Nf) slower than astropy fast method; use for cross-checks.
- **wwz_libwwz**: Trial factor is large; report the time-frequency maximum, not a single cell.
- **vmd_qpo**: Mode number K must be chosen; not a statistical detection by itself.
- **pdm_phase**: Less powerful than Lomb-Scargle for pure sinusoids; robust to shape.
- **wavelet_morlet**: Uses an ML red-noise estimate; not a full Bayesian model.
- **emd_hht**: Mode mixing; results depend on EEMD noise realisations.

![comparison](comparison.png)

