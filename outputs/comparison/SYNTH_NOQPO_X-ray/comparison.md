# Cross-tool QPO comparison: SYNTH_NOQPO_X-ray

- tools: **13**, detected: **3** (23%)
- consensus: **False** at **2.66751 Hz** (1 families, 1 tools)
- frequency resolution 1/T: 0.0 Hz
- injected truth: **1.5 Hz**

| rank | tool | family | detected | f [Hz] | sigma | dBIC | time [s] |
|---:|---|---|:--:|---:|---:|---:|---:|
| 1 | stingray_dynamical | fourier | yes | 2.667514 | 5.25 | - | 4.4 |
| 2 | astropy_lsp | periodogram | yes | 4.385324 | 3.37 | - | 50.0 |
| 3 | pyastronomy_glsp | periodogram | yes | 2.228972 | 3.28 | - | 17.0 |
| 4 | wwz_libwwz | wavelet | no | 3.944734 | 2.04 | - | 76.2 |
| 5 | vmd_qpo | decomposition | no | 0.41421 | 1.98 | - | 49.8 |
| 6 | pdm_phase | periodogram | no | 1.586578 | 1.42 | - | 80.0 |
| 7 | gp_celerite | gp | no | 2.357194 | 0.68 | -29.6 | 10.7 |
| 8 | emd_hht | decomposition | no | 3.511512 | - | - | 16.9 |
| 9 | wavelet_morlet | wavelet | no | 3.631548 | - | - | 55.6 |
| 10 | pds_lorentz | fourier | no | 0.033865 | 3.12 | -12.7 | 3.9 |
| 11 | stingray_pds | fourier | no | 0.033863 | 3.06 | -13.1 | 4.2 |
| 12 | hendrics_pds | fourier | no | 0.007812 | 1.29 | -20.6 | 8.4 |
| 13 | bayes_lorentz | bayes | no | 2.990126 | - | - | 45.6 |

## Disagreements

- 4.38532 Hz: astropy_lsp (independent frequency cluster not supported by a second method family)
- 2.22897 Hz: pyastronomy_glsp (independent frequency cluster not supported by a second method family)
