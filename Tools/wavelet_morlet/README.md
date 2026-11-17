# wavelet_morlet

Morlet continuous wavelet transform with red-noise Monte Carlo significance

| field | value |
|---|---|
| family | `wavelet` |
| bands | X-ray, gamma-ray, optical, radio, multi |
| sampling | regular, uneven, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Monte Carlo against a red-noise light curve |
| uncertainty | Scale-dependent wavelet power; MC noise model |
| parallel | threads (intra-object: False) |
| licence | MIT (PyWavelets) |
| upstream | https://pywavelets.readthedocs.io |
| extra dependency | PyWavelets==1.10.0 |
| caveat | Uses an ML red-noise estimate; not a full Bayesian model. |

## Build

```bash
bash pipeline/runners/build_images.sh wavelet_morlet
```

## Run

```bash
bash pipeline/runners/run_wavelet_morlet_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/wavelet_morlet/KEY \
  --config configs/wavelet_morlet/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools wavelet_morlet
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
