# emd_hht

Empirical Mode Decomposition + Hilbert-Huang transform for non-stationary QPOs

| field | value |
|---|---|
| family | `decomposition` |
| bands | X-ray, gamma-ray, optical, radio, multi |
| sampling | regular, uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Variance ratio of the QPO IMF vs surrogate components |
| uncertainty | Instantaneous frequency from the Hilbert transform |
| parallel | threads (intra-object: False) |
| licence | Apache-2.0 |
| upstream | https://github.com/laszukdawid/PyEMD |
| extra dependency | EMD-signal==1.10.0 |
| caveat | Mode mixing; results depend on EEMD noise realisations. |

## Build

```bash
bash pipeline/runners/build_images.sh emd_hht
```

## Run

```bash
bash pipeline/runners/run_emd_hht_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/emd_hht/KEY \
  --config configs/emd_hht/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools emd_hht
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
