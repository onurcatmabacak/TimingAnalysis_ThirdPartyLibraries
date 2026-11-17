# bayes_lorentz

Nested-sampling evidence for a Lorentzian QPO on top of a bending power law

| field | value |
|---|---|
| family | `bayes` |
| bands | X-ray, gamma-ray, optical, radio, multi |
| sampling | regular, both |
| object classes | agn, bh_lmxb, ns_lmxb, hmxb, ulx, hlx, grb, any |
| significance | Bayes factor Z(QPO+red noise)/Z(red noise) |
| uncertainty | Posterior samples (nested sampling) |
| parallel | multiprocessing (intra-object: True) |
| licence | MIT (dynesty) / BSD-3-Clause (this repository) |
| upstream | https://github.com/joshspeagle/dynesty |
| extra dependency | dynesty==3.2.0 |
| caveat | Slow; run after the frequentist pass. Evidence is prior-sensitive. |

## Build

```bash
bash pipeline/runners/build_images.sh bayes_lorentz
```

## Run

```bash
bash pipeline/runners/run_bayes_lorentz_docker.sh \
  --lc work/prepared/KEY/lightcurve.fits \
  --product work/prepared/KEY/product.json \
  --out outputs/bayes_lorentz/KEY \
  --config configs/bayes_lorentz/default.json
```

Or through the orchestrator:

```bash
python pipeline/run_tools.py --source KEY --tools bayes_lorentz
```

## Inputs and outputs

Input: the canonical `lightcurve.fits` from `pipeline/prepare_inputs.py`.
Output: `qpo_summary.json` (schema `schemas/qpo_summary.schema.json`), plus the
tool-specific tables/figures listed in its `artifacts` block.
