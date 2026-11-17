# vmd_qpo

Variational Mode Decomposition (own implementation) for phase-resolved QPO tracking

| field | value |
|---|---|
| family | `decomposition` |
| bands | X-ray, gamma-ray, optical, multi |
| sampling | regular, uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Energy ratio of the QPO mode vs residual modes |
| uncertainty | Mode centre frequency and bandwidth |
| parallel | none (intra-object: False) |
| licence | BSD-3-Clause (this repository; method: Dragomiretskiy & Zosso 2014) |
| upstream | https://github.com/ChynJin/vmd4qpo (upstream GPL-3.0, documented only) |
| extra dependency | none (qpo/base only) |
| caveat | Mode number K must be chosen; not a statistical detection by itself. |

## Build

```bash
bash pipeline/runners/build_images.sh vmd_qpo
```

## Run

```bash
bash pipeline/runners/run_vmd_qpo_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/vmd_qpo/KEY \
  --config configs/vmd_qpo/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools vmd_qpo
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
