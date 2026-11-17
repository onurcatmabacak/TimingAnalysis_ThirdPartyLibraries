# Cross-tool QPO comparison: SYNTH_NOQPO_X-ray

- tools: **14**, detected: **3** (21%)
- consensus: **False** at **2.66751 Hz** (1 families, 1 tools)
- frequency resolution 1/T: 0.0 Hz
- injected truth: **1.5 Hz**

| rank | tool | family | detected | f [Hz] | sigma | dBIC | time [s] |
|---:|---|---|:--:|---:|---:|---:|---:|
| 1 | stingray_dynamical | fourier | yes | 2.667514 | 5.25 | - | 4.6 |
| 2 | astropy_lsp | periodogram | yes | 4.385324 | 3.37 | - | 60.0 |
| 3 | pyastronomy_glsp | periodogram | yes | 2.228972 | 3.28 | - | 17.1 |
| 4 | wwz_libwwz | wavelet | no | 3.944734 | 2.04 | - | 75.6 |
| 5 | vmd_qpo | decomposition | no | 0.41421 | 1.98 | - | 50.7 |
| 6 | pdm_phase | periodogram | no | 1.586578 | 1.42 | - | 78.8 |
| 7 | vmd4qpo | decomposition | no | 2.788 | - | - | 9.0 |
| 8 | gp_celerite | gp | no | 2.357194 | 0.68 | -29.6 | 10.9 |
| 9 | emd_hht | decomposition | no | 3.511512 | - | - | 17.0 |
| 10 | wavelet_morlet | wavelet | no | 3.631548 | - | - | 57.7 |
| 11 | pds_lorentz | fourier | no | 0.033865 | 3.12 | -12.7 | 4.2 |
| 12 | stingray_pds | fourier | no | 0.033863 | 3.06 | -13.1 | 4.7 |
| 13 | hendrics_pds | fourier | no | 0.007812 | 1.29 | -20.6 | 8.5 |
| 14 | bayes_lorentz | bayes | no | 2.990126 | - | - | 50.5 |

## Disagreements

- 4.38532 Hz: astropy_lsp (independent frequency cluster not supported by a second method family)
- 2.22897 Hz: pyastronomy_glsp (independent frequency cluster not supported by a second method family)
