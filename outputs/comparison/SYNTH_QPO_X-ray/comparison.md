# Cross-tool QPO comparison: SYNTH_QPO_X-ray

- tools: **14**, detected: **9** (64%)
- consensus: **True** at **1.53777 Hz** (5 families, 9 tools)
- frequency resolution 1/T: 0.0 Hz
- injected truth: **1.5 Hz**

| rank | tool | family | detected | f [Hz] | sigma | dBIC | time [s] |
|---:|---|---|:--:|---:|---:|---:|---:|
| 1 | bayes_lorentz | bayes | yes | 1.50625 | 113.17 | - | 28.7 |
| 2 | stingray_pds | fourier | yes | 1.498366 | 37.07 | 10174.7 | 4.3 |
| 3 | pds_lorentz | fourier | yes | 1.498366 | 37.07 | 10174.6 | 4.4 |
| 4 | hendrics_pds | fourier | yes | 1.498243 | 37.07 | 10129.3 | 8.3 |
| 5 | gp_celerite | gp | yes | 1.494666 | 34.01 | 1139.7 | 11.4 |
| 6 | stingray_dynamical | fourier | yes | 1.510018 | 8.98 | - | 4.2 |
| 7 | astropy_lsp | periodogram | yes | 1.458228 | 6.56 | - | 57.3 |
| 8 | pyastronomy_glsp | periodogram | yes | 1.560169 | 5.67 | - | 16.9 |
| 9 | wwz_libwwz | wavelet | yes | 1.482447 | 3.51 | - | 75.3 |
| 10 | vmd4qpo | decomposition | no | 1.498366 | 2.14 | 10174.6 | 10.0 |
| 11 | vmd_qpo | decomposition | no | 0.14796 | 1.98 | - | 49.5 |
| 12 | pdm_phase | periodogram | no | 3.534076 | 1.89 | - | 79.5 |
| 13 | wavelet_morlet | wavelet | no | 1.632662 | 0.76 | - | 55.6 |
| 14 | emd_hht | decomposition | no | 3.421183 | - | - | 16.6 |

Supporting (not counted as independent evidence): `vmd4qpo`
