# stingray_dynamical

Stingray DynamicalPowerspectrum: tracks a transient QPO in time and frequency

| field | value |
|---|---|
| family | `fourier` |
| bands | X-ray, gamma-ray, multi |
| sampling | regular, events, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Power excess per time-frequency cell vs the median dynamical PDS |
| uncertainty | Time-frequency resolution trade-off; no single error bar |
| parallel | none (intra-object: False) |
| licence | MIT |
| upstream | https://github.com/StingraySoftware/stingray |
| extra dependency | stingray==2.3.2 |
| caveat | Best for transient QPOs; not a substitute for a time-integrated significance test. |

## Build

```bash
bash pipeline/runners/build_images.sh stingray_dynamical
```

## Run

```bash
bash pipeline/runners/run_stingray_dynamical_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/stingray_dynamical/KEY \
  --config configs/stingray_dynamical/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools stingray_dynamical
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
