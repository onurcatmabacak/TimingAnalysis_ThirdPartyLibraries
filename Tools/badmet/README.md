# badmet

Containerised [BADMET v1.0.0](https://github.com/xiaris/BADMET) (Xia et al.),
which estimates the black-hole mass of an AGN by combining three empirical
indicators in one Gaussian likelihood:

* the DRW variability timescale,
* the X-ray luminosity,
* the normalized excess variance (NXV).

`emcee` samples the 1-D posterior in `log10 M_BH`; `autograd` differentiates the
mass relations.

## Modes

| mode | input | use |
|---|---|---|
| `catalog` | the BADMET paper tables shipped in `data/` | reproduce the paper's real-source estimates; the default row is IRAS 11119+3257 (obsid 0881350101) |
| `lightcurve` | the prepared canonical light curve | measure NXV from the data; optionally fit a DRW timescale (structure function) and add an X-ray luminosity from the config |

```bash
# real BADMET source, all four methods (default)
python pipeline/run_tools.py --source REJ1034_X-ray --tools badmet

# NXV from the light curve
python pipeline/run_tools.py --source REJ1034_X-ray --tools badmet \
  --config configs/badmet/lightcurve.json
```

## Verification

`data/badmet_real.csv` and `data/badmet_mock1000.csv` are derived from
`Paper/data/*.pkl` at tag `v1.0.0` (commit `acb7c32`), keeping only the columns
the adapter uses.  The mock catalogue has 1000 rows with true masses; running
the estimator's posterior mode on every row gives:

| method | bias [dex] | scatter [dex] | within 0.3 dex |
|---|---:|---:|---:|
| Timescale | — | broad / weakly constrained | — |
| X-ray luminosity | 0.00 | 0.80 | 30% |
| Excess variance | -0.03 | 0.70 | 34% |
| **Combination** | **-0.01** | **0.41** | **53%** |

Run it yourself:

```bash
docker run --rm --network none -v "$PWD:/work" -w /work \
  --entrypoint python qpo/badmet:latest -m Tools.badmet.verify \
  --out outputs/badmet_verification
```

The demo source reproduces BADMET's own `LOGMBH_*` columns to <0.1 dex:
Timescale 9.30 (paper 9.14), Lx 8.21 (8.17), NXV 6.96 (6.92),
Combination 7.53 (7.51), against reference 7.92.

## Caveat

This is a mass estimator, not a QPO detector.  The NXV relation is calibrated
for XMM-like 0.5-10 keV sampling; optical/radio NXV is not the same quantity.
The timescale relation is broad and can leave the posterior prior-dominated.
