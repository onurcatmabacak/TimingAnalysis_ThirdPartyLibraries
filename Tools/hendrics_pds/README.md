# hendrics_pds

HENDRICS 8.5.1 `HENfspec` PDS on the canonical light curve, fitted with the
shared maximum-likelihood Lorentzian model.

| field | value |
|---|---|
| family | `fourier` |
| bands | X-ray |
| sampling | regular/events |
| significance | likelihood ratio + ΔBIC |
| licence | BSD-3-Clause |
| image | `qpo/hendrics_pds:latest` |
| caveat | event-list path needs HEASoft/CALDB; this adapter uses the light-curve path |

Build: `bash pipeline/runners/build_images.sh hendrics_pds`

Run: `bash pipeline/runners/run_hendrics_pds_docker.sh --lc work/prepared/KEY/lightcurve.fits --product work/prepared/KEY/product.json --out outputs/hendrics_pds/KEY --config configs/hendrics_pds/default.json`
