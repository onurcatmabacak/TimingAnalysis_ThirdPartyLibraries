# gp_celerite

Gaussian-process red-noise null (DRW) versus a quasi-periodic kernel; the modern standard for uneven AGN/optical data

| field | value |
|---|---|
| family | `gp` |
| bands | optical, IR, radio, gamma-ray, X-ray, multi |
| sampling | uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Delta ln L / Delta BIC between DRW and DRW+QPO kernels |
| uncertainty | GP marginal likelihood covariance (celerite2 solver) |
| parallel | threads (intra-object: False) |
| licence | MIT |
| upstream | https://github.com/exoplanet-dev/celerite2 |
| extra dependency | celerite2==0.3.3 |
| caveat | Kernel choice is a model assumption; a QPO kernel can absorb red noise. |

## Build

```bash
bash pipeline/runners/build_images.sh gp_celerite
```

## Run

```bash
bash pipeline/runners/run_gp_celerite_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/gp_celerite/KEY \
  --config configs/gp_celerite/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools gp_celerite
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
