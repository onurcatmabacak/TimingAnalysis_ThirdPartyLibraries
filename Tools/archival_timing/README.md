# archival_timing

A kHz-QPO explorer for archival event lists: **RXTE PCA** (`XTE_SE`),
**XMM-Newton EPIC** (`EVENLI`) and **NICER** (`EVENTS`), plus any FITS event
table with `TIME` and `PI`/`PHA`.

## What it does

- reads the raw event list (not the coarse canonical light curve);
- barycentres with astropy (Earth/Sun term; spacecraft orbit not modelled);
- bins at 1/2048-1/4096 s and builds a fractional-rms PDS with GTI-aware
  segment averaging;
- fits 0-3 Lorentzians with a Poisson/Gamma likelihood and reports Delta-BIC;
- scans 256 s segments for transient kHz QPOs;
- tracks the strongest peak in a dynamical PDS;
- computes energy-resolved PDS and a soft/hard lag at the best frequency;
- scans for bursts at >6 sigma;
- returns a 90% rms upper limit when no QPO is found.

## Tests

Synthetic injections at 600 and 900 Hz are recovered to <2 Hz
(`tests/test_archival_timing.py`).  The four NS LMXB archival sources are run by
`pipeline/verify_archival.py`; a null result is reported with a 90% limit.

## Fetch data

```bash
python pipeline/fetch_rxte.py --name "4U 1636-53" --key 4U1636_X-ray \
  --obsid 30053-02-01-00
python pipeline/verify_archival.py
```

The RXTE event file is ~50 MB and stays in the git-ignored `inputs/*/raw/`.
