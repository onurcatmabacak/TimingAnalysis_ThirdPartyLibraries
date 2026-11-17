# Cross-tool QPO comparison: SYNTH_QPO_X-ray

- tools: **13**, detected: **9** (69%)
- consensus: **True** at **1.54704 Hz** (5 families, 9 tools)
- frequency resolution 1/T: 0.0 Hz
- injected truth: **1.5 Hz**

| rank | tool | family | detected | f [Hz] | sigma | dBIC | time [s] |
|---:|---|---|:--:|---:|---:|---:|---:|
| 1 | bayes_lorentz | bayes | yes | 1.498034 | 114.23 | - | 58.4 |
| 2 | stingray_pds | fourier | yes | 1.498366 | 37.07 | 10174.7 | 4.4 |
| 3 | pds_lorentz | fourier | yes | 1.498366 | 37.07 | 10174.6 | 4.1 |
| 4 | hendrics_pds | fourier | yes | 1.498243 | 37.07 | 10129.3 | 8.4 |
| 5 | gp_celerite | gp | yes | 1.494666 | 34.01 | 1139.7 | 11.1 |
| 6 | stingray_dynamical | fourier | yes | 1.510018 | 8.98 | - | 4.1 |
| 7 | astropy_lsp | periodogram | yes | 1.458228 | 6.56 | - | 50.0 |
| 8 | pyastronomy_glsp | periodogram | yes | 1.560169 | 5.67 | - | 17.1 |
| 9 | wwz_libwwz | wavelet | yes | 1.482447 | 3.51 | - | 75.3 |
| 10 | vmd_qpo | decomposition | no | 0.14796 | 1.98 | - | 50.0 |
| 11 | pdm_phase | periodogram | no | 3.534076 | 1.89 | - | 80.9 |
| 12 | wavelet_morlet | wavelet | no | 1.632662 | 0.76 | - | 55.7 |
| 13 | emd_hht | decomposition | no | 3.421183 | - | - | 16.5 |
