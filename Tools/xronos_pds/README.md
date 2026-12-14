# xronos_pds

XRONOS 6.0 `powspec` (HEASoft 6.37.1) PDS on the canonical light curve, fitted
with the shared maximum-likelihood bent-null + Lorentzian model.

| field | value |
|---|---|
| family | `fourier` |
| bands | X-ray, gamma-ray |
| sampling | regular/events (the adapter bins to the prepared light curve) |
| significance | one-sided Gaussian-equivalent LRT (boundary-corrected p=0.5·χ².sf(2ΔlnL, k); σ=norm.isf(p)) + ΔBIC |
| licence | HEASoft/XRONOS (NASA/GSFC; freely redistributable) |
| image | `qpo/xronos_pds:latest` (from the official `heasoft:v6.37.1` image) |
| caveat | the PDS is XRONOS, the fit is the shared `pipeline.statistics` model; XSPEC runs separately as `qpo/xspec_fit` on the same official image |

## What the adapter does

1. writes an XRONOS-compatible `TIME`/`RATE`/`ERROR` FITS light curve from the
   canonical product (`pipeline/ingest.py` output; nothing else is read);
2. runs the XRONOS task inside the image —

   ```bash
   powspec cfile1=_xronos_input.fits dtnb=<dt> nbint=<power of 2> nintfm=1 \
           rebin=0 window=- plot=no outfile=_xronos_powspec.fits clobber=yes \
           normalization=2
   ```

3. averages every `RESULTS` extension (one per interval) into one PDS;
4. fits the shared model and writes the standard `qpo_summary.json` envelope,
   `periodogram.csv`, `psd_model.csv`, a figure and `xronos_powspec.json`.

`normalization=2` is the fractional-rms PDS (power in (rms/mean)²/Hz).  XRONOS
has **no** `norm` parameter — that spelling is from the old XSPEC command; the
hidden parameter is `normalization`, and only `2` reproduces the repository's
canonical fractional-rms convention (white-noise floor `2/mean_rate`).  The
`norm: "leahy"` branch runs `normalization=1` and converts by the mean rate, with
a warning, because that flag is scaled by the input ERROR column.

## Build and run

```bash
bash Tools/heasoft/build_official.sh                  # first: official heasoft:v6.37.1
bash pipeline/runners/build_images.sh xronos_pds     # then qpo/xronos_pds
bash pipeline/runners/run_xronos_pds_docker.sh \
  --lc work/heasoft/real_lc.fits \
  --out outputs/xronos_pds/TEST \
  --config configs/xronos_pds/default.json
```

The official HEASoft image is large (~12.5 GB) and takes ~1.5-2 h to build
from the pinned HEASARC kit, so it is built on demand
(`bash Tools/heasoft/build_official.sh`).  `qpo/xronos_pds` inherits the
HEASoft environment from `heasoft:v6.37.1`; it adds only the Python
dependencies.

## Config keys

| key | meaning |
|---|---|
| `dtnb` | XRONOS newbin time in seconds (null → the light-curve bin time) |
| `nbint` | newbins per interval, power of two (null → derived from `n_segments`) |
| `nintfm` | intervals averaged per XRONOS frame |
| `n_segments` | target number of averaged spectra when `nbint` is null |
| `norm` | `"frac"` (default, `normalization=2`) or `"leahy"` (converted by the mean rate) |
| `f_min_hz`, `f_max_hz` | fit band (aliases `fmin`, `fmax` are accepted) |
| `null_model`, `n_starts`, `n_candidates` | shared PDS fit controls |

## Verified evidence

`qpo/xronos_pds:latest` on the real 4U 1728-34 light curve
(`work/heasoft/real_lc.fits`, 7,555,072 bins at 1/2048 s, `dtnb=1/2048`,
`nbint=8192`, 923 averaged intervals) recovers the known kHz QPO at
**838.8 Hz** with ΔBIC = 252 and rms ≈ 4.6 %.  The build itself fails unless the
image reports `XSPEC version` and `powspec 1.0 (xronos6.0)`.

Pure-noise control: the same adapter on `SYNTH_NOQPO_X-ray` (20 ks at 0.1 s)
returns `detected: false` with ΔBIC = −24.9 (0.7σ), so the shared 3σ/ΔBIC
threshold does not manufacture a line from noise.
