# pds_lorentz

Binned/averaged Leahy PDS plus multi-Lorentzian maximum-likelihood fit and red-noise null comparison

| field | value |
|---|---|
| family | `fourier` |
| bands | X-ray, gamma-ray, optical, radio, multi |
| sampling | regular, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Delta BIC / Delta AIC against a red-noise null; chi-square tail |
| uncertainty | MLE covariance (Fisher) and 1/T frequency resolution |
| parallel | threads (intra-object: False) |
| licence | BSD-3-Clause (this repository) |
| upstream | local reference implementation (Leahy+1983; Belloni+2002) |
| extra dependency | none (qpo/base only) |
| caveat | Needs regular sampling (or GTIs). For uneven sampling use a periodogram tool. |

## Build

```bash
bash pipeline/runners/build_images.sh pds_lorentz
```

## Run

```bash
bash pipeline/runners/run_pds_lorentz_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/pds_lorentz/KEY \
  --config configs/pds_lorentz/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools pds_lorentz
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
