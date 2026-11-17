# pdm_phase

Phase Dispersion Minimization for non-sinusoidal, sparse signals

| field | value |
|---|---|
| family | `periodogram` |
| bands | optical, IR, radio, X-ray, multi |
| sampling | uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Bootstrap FAP against shuffling / red-noise surrogates |
| uncertainty | Bootstrap period error |
| parallel | threads (intra-object: False) |
| licence | BSD-3-Clause (this repository) |
| upstream | local reference implementation (Stellingwerf 1978) |
| extra dependency | none (qpo/base only) |
| caveat | Less powerful than Lomb-Scargle for pure sinusoids; robust to shape. |

## Build

```bash
bash pipeline/runners/build_images.sh pdm_phase
```

## Run

```bash
bash pipeline/runners/run_pdm_phase_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/pdm_phase/KEY \
  --config configs/pdm_phase/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools pdm_phase
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
