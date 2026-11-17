# pylcsim

Simulate X-ray light curves from PSD models (power law + Lorentzian QPOs) for injection/recovery

| field | value |
|---|---|
| family | `simulation` |
| bands | X-ray, multi |
| sampling | regular, events |
| object classes | bh_lmxb, ns_lmxb, agn, any |
| significance | N/A |
| uncertainty | N/A (simulation) |
| parallel | none (intra-object: False) |
| licence | MIT |
| upstream | https://github.com/pabell/pylcsim |
| extra dependency | none (qpo/base only) |
| caveat | Simulation engine, never a detector in the comparison table. |

## Build

```bash
bash pipeline/runners/build_images.sh pylcsim
```

## Run

```bash
bash pipeline/runners/run_pylcsim_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/pylcsim/KEY \
  --config configs/pylcsim/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools pylcsim
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
