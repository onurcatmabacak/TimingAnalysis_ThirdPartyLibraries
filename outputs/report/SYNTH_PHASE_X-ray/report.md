# Timing report: SYNTH_PHASE_X-ray

- **object**: SYNTH_PHASE (bh_lmxb)
- **band / instrument**: X-ray / NICER-like synthetic
- **data**: 20000 points, 2000 s, regular=True
- **frequency resolution 1/T**: 0.0005 Hz
- **tools**: 1, **detected**: 1 (100%)
- **consensus**: NO — weighted mean 1.5 Hz, spread 0 Hz, from 1 independent families (phase)
- **best fit**: 1.5 Hz from **phase_resolved** (highest evidence in the cluster)
- **supporting (not counted)**: —
- **injected truth**: 1.5 Hz, rms=—, Q=—

## Tool comparison

| rank | tool | family | detected | f [Hz] | sigma | ΔBIC | time [s] |
|---|---|---|---|---|---|---|---|
| 1 | phase_resolved | phase | yes | 1.5 | 37 | — | 2 |

## Injection-recovery score

| rank | tool | matched | f [Hz] | |Δf|/(1/T) | |Δrms| | time [s] |
|---|---|---|---|---|---|---|
| 1 | phase_resolved | yes | 1.5 | 0 | — | 2 |
| 2 | spectral_timing | no | — | — | — | 2 |

## Caveats

- **phase_resolved**: Requires an event list and a known QPO frequency; it is a follow-up, not a blind search.

![comparison](comparison.png)

