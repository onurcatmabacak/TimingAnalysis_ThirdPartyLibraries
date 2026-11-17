# wwz_libwwz

Weighted Wavelet Z-transform (Foster 1996) for time-dependent QPOs

| field | value |
|---|---|
| family | `wavelet` |
| bands | optical, IR, radio, gamma-ray, multi |
| sampling | uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | WWZ power chi-square tail with effective dof; Monte Carlo calibrated |
| uncertainty | Effective sample number per time-frequency cell |
| parallel | multiprocessing (intra-object: True) |
| licence | Apache-2.0 |
| upstream | https://github.com/isla-uh/libwwz |
| extra dependency | libwwz==1.3.4 |
| caveat | Trial factor is large; report the time-frequency maximum, not a single cell. |

## Build

```bash
bash pipeline/runners/build_images.sh wwz_libwwz
```

## Run

```bash
bash pipeline/runners/run_wwz_libwwz_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/wwz_libwwz/KEY \
  --config configs/wwz_libwwz/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools wwz_libwwz
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
