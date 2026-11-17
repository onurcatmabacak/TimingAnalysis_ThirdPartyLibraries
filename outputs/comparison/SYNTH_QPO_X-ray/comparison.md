# Cross-tool QPO comparison: SYNTH_QPO_X-ray

- tools: **12**, detected: **8** (67%)
- consensus: **True** at **1.54705 Hz** (5 families, 8 tools)
- frequency resolution 1/T: 0.0 Hz
- injected truth: **1.5 Hz**

| rank | tool | family | detected | f [Hz] | sigma | dBIC | time [s] |
|---:|---|---|:--:|---:|---:|---:|---:|
| 1 | bayes_lorentz | bayes | yes | 1.497962 | 114.24 | - | 44.4 |
| 2 | stingray_pds | fourier | yes | 1.498366 | 37.07 | 10174.7 | 3.5 |
| 3 | pds_lorentz | fourier | yes | 1.498366 | 37.07 | 10174.6 | 3.3 |
| 4 | gp_celerite | gp | yes | 1.494666 | 34.01 | 1139.7 | 10.4 |
| 5 | stingray_dynamical | fourier | yes | 1.510018 | 8.98 | - | 3.8 |
| 6 | astropy_lsp | periodogram | yes | 1.458228 | 6.56 | - | 42.0 |
| 7 | pyastronomy_glsp | periodogram | yes | 1.560169 | 5.67 | - | 15.2 |
| 8 | wwz_libwwz | wavelet | yes | 1.482447 | 3.51 | - | 65.6 |
| 9 | vmd_qpo | decomposition | no | 0.14796 | 1.98 | - | 52.6 |
| 10 | pdm_phase | periodogram | no | 3.534076 | 1.89 | - | 63.5 |
| 11 | wavelet_morlet | wavelet | no | 1.632662 | - | - | 36.5 |
| 12 | emd_hht | decomposition | no | 3.425457 | - | - | 14.4 |
