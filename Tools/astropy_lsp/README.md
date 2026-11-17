# astropy_lsp

Lomb-Scargle periodogram (fast/chi2) with analytic Baluev FAP and bootstrap calibration

| field | value |
|---|---|
| family | `periodogram` |
| bands | optical, IR, radio, gamma-ray, X-ray, multi |
| sampling | uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Baluev (2008) FAP plus bootstrap FAP |
| uncertainty | Analytic Baluev false-alarm probability; frequency resolution 1/T |
| parallel | threads (intra-object: False) |
| licence | BSD-3-Clause |
| upstream | https://github.com/astropy/astropy |
| extra dependency | none (qpo/base only) |
| caveat | Assumes white noise; red-noise false positives require the GP or WWZ cross-check. |

## Build

```bash
bash pipeline/runners/build_images.sh astropy_lsp
```

## Run

```bash
bash pipeline/runners/run_astropy_lsp_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/astropy_lsp/KEY \
  --config configs/astropy_lsp/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools astropy_lsp
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
