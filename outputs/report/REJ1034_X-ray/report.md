# Timing report: REJ1034_X-ray

- **object**: RE J1034+396 (agn)
- **band / instrument**: X-ray / XMM-Newton EPIC-pn
- **data**: 734044 points, 8.814e+04 s, regular=False
- **frequency resolution 1/T**: 1.13e-05 Hz
- **tools**: 3, **detected**: 0 (0%)
- **consensus**: NO — weighted mean — Hz, spread — Hz, from 0 independent families (—)
- **best fit**: — Hz from **None** (highest evidence in the cluster)
- **supporting (not counted)**: —

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | bayes_lorentz | bayes | no | 0.00736367 | 1.9 | — | 9e+01 |
| 2 | pds_lorentz | fourier | no | 0.00702112 | 2.2 | -5 | 3 |
| 3 | stingray_pds | fourier | no | 0.00690103 | 2.5 | -2 | 3 |

## 90% upper limits (fractional rms)

| tool | f [Hz] | rms90 | FWHM [Hz] | detected |
|---|---|---|---|---|
| pds_lorentz | 0.00027 | 0.06272 | 0.000333 | no |
| stingray_pds | 0.00027 | 0.06362 | 0.000363 | no |

## Caveats

- **bayes_lorentz**: Slow; run after the frequentist pass. Evidence is prior-sensitive.
- **pds_lorentz**: Needs regular sampling (or GTIs). For uneven sampling use a periodogram tool.
- **stingray_pds**: Default PDS normalisation is Leahy; rms is computed from the fit.

![comparison](comparison.png)

