# stingray_pds

Stingray AveragedPowerspectrum (MIT, Huppenkothen+2019) with Lorentzian fitting; native multiprocessing for Bartlett segments

| field | value |
|---|---|
| family | `fourier` |
| bands | X-ray, gamma-ray, optical, radio, multi |
| sampling | regular, events, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Delta BIC against a power-law/bending null; chi-square tail with 2M dof |
| uncertainty | Averaged PDS; Poisson noise subtracted; MLE fit errors |
| parallel | multiprocessing (intra-object: True) |
| licence | MIT |
| upstream | https://github.com/StingraySoftware/stingray |
| extra dependency | stingray==2.3.2 |
| caveat | Default PDS normalisation is Leahy; rms is computed from the fit. |

## Build

```bash
bash pipeline/runners/build_images.sh stingray_pds
```

## Run

```bash
bash pipeline/runners/run_stingray_pds_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/stingray_pds/KEY \
  --config configs/stingray_pds/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools stingray_pds
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
