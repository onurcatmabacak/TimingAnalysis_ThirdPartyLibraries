# Timing report: SYNTH_EVENT_X-ray

- **object**: SYNTH_EVENT (bh_lmxb)
- **band / instrument**: X-ray / NICER-like synthetic
- **data**: 10000 points, 999.9 s, regular=True
- **frequency resolution 1/T**: 0.001 Hz
- **tools**: 1, **detected**: 1 (100%)
- **consensus**: NO — weighted mean 1.50002 Hz, spread 0 Hz, from 1 independent families (fourier)
- **best fit**: 1.50002 Hz from **hendrics_pds** (highest evidence in the cluster)
- **supporting (not counted)**: —
- **injected truth**: 1.5 Hz, rms=0.2, Q=10

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | hendrics_pds | fourier | yes | 1.50002 | 37 | 2e+03 | 2e+01 |

## Injection-recovery score

| rank | tool | matched | f [Hz] | |Δf|/(1/T) | |Δrms| | time [s] |
|---|---|---|---|---|---|---|
| 1 | hendrics_pds | yes | 1.50002 | 0.019 | 0.0967 | 2e+01 |

## Caveats

- **hendrics_pds**: Event-list path expects HEASoft/CALDB mission files; light-curve path needs no CALDB.

![comparison](comparison.png)

