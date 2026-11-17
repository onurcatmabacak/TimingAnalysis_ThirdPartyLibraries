# pyastronomy_glsp

Generalized Lomb-Scargle (Zechmeister & Kuerster 2009) as an independent periodogram implementation

| field | value |
|---|---|
| family | `periodogram` |
| bands | optical, IR, radio, gamma-ray, multi |
| sampling | uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | FAP(P_n) with the number of independent frequencies |
| uncertainty | Zechmeister & Kuerster normalisation; analytic FAP |
| parallel | none (intra-object: False) |
| licence | MIT |
| upstream | https://github.com/sczesla/PyAstronomy |
| extra dependency | PyAstronomy==0.25.0 |
| caveat | O(N*Nf) slower than astropy fast method; use for cross-checks. |

## Build

```bash
bash pipeline/runners/build_images.sh pyastronomy_glsp
```

## Run

```bash
bash pipeline/runners/run_pyastronomy_glsp_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/pyastronomy_glsp/KEY \
  --config configs/pyastronomy_glsp/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools pyastronomy_glsp
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
