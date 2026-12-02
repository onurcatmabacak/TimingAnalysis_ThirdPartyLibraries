# Getting started

This guide takes you from a clean clone to a reported QPO comparison in about
ten minutes.  No data are downloaded.  Docker is required: every analysis tool
runs in its own image; the host venv only orchestrates.

## 0. Install

```bash
uv venv .venv
uv pip install --python .venv/bin/python -r requirements.txt
make images        # qpo/base + 24 light tool images; HEASoft is on demand (make heasoft-official)
```

Python 3.12 and Docker are required.  The host environment has no Stingray,
celerite2, dynesty or HENDRICS: those live in the images.  XSPEC and MaLTPyNT have their own images (`qpo/xspec_fit` on the official
HEASoft image; MaLTPyNT needs a CALDB mount); removed codes are listed in
[`UNRESOLVED_ITEMS.md`](UNRESOLVED_ITEMS.md).

## 1. The 2-minute tour: a synthetic QPO

```bash
# 20 ks, 0.1 s bins, a 1.5 Hz QPO with 15 per cent rms and Q=8, no red noise
python pipeline/simulate.py --key SYNTH_QPO_X-ray --duration 20000 --dt 0.1 \
    --qpo-freq 1.5 --qpo-rms 0.15 --qpo-q 8 --red-rms 0.0 --seed 7

python pipeline/prepare_inputs.py --source SYNTH_QPO_X-ray --force
python pipeline/plan_analysis.py --source SYNTH_QPO_X-ray
```

The planner prints the data properties and a recommended set.  A typical
output:

```text
source: SYNTH_QPO_X-ray  class=bh_lmxb  band=X-ray
data: n=200000 duration=2e+04 s dt=0.1 s regular=True f=5e-05..5 Hz
recommended:
  stingray_pds             fourier        conf=0.70 image qpo/stingray_pds:latest
  astropy_lsp              periodogram    conf=0.35 image qpo/astropy_lsp:latest
  bayes_lorentz            bayes          conf=0.50 image qpo/bayes_lorentz:latest
  ...
```

`--json` prints the same plan as machine-readable JSON, including every
excluded tool and the reason.

## 2. Run, compare, report

```bash
python pipeline/run_tools.py --source SYNTH_QPO_X-ray --auto --jobs 2
python pipeline/collect_results.py
python pipeline/compare_qpo_tools.py --source SYNTH_QPO_X-ray
python pipeline/score_fits.py --source SYNTH_QPO_X-ray
python pipeline/make_report.py --source SYNTH_QPO_X-ray
python pipeline/validate_outputs.py
```

Outputs:

- `outputs/<tool>/SYNTH_QPO_X-ray/qpo_summary.json` — one envelope per tool;
- `outputs/comparison/SYNTH_QPO_X-ray/comparison.{json,csv,md,png}`;
- `outputs/scores/SYNTH_QPO_X-ray/scores.{json,csv}`;
- `outputs/report/SYNTH_QPO_X-ray/report.{html,md}`.

`make demo` runs the whole sequence.

## 2b. If you only have a FITS file

```bash
python pipeline/analyze.py --fits /path/to/product.fits
```

The entry point infers the data kind, band, mission and time scale from the
FITS header, writes the manifest, prepares, plans, runs, compares, computes
upper limits and reports.  Use `--dry-run` to inspect the inference first; use
`--class`/`--band` if the header is ambiguous.

## 3. Run one tool by hand

```bash
python -m Tools.pds_lorentz.run \
  --lc work/prepared/SYNTH_QPO_X-ray/lightcurve.fits \
  --product work/prepared/SYNTH_QPO_X-ray/product.json \
  --out outputs/pds_lorentz/SYNTH_QPO_X-ray \
  --config configs/pds_lorentz/default.json
```

Every tool accepts the same four arguments.  `--config` is a JSON file; the
defaults live in `configs/<tool>/default.json`.

## 4. Analyse a real FITS file

### 4a. Register the source

Create `inputs/MY_SOURCE/source.json`:

```json
{
  "key": "MY_SOURCE",
  "name": "MAXI J1820+070",
  "class": "bh_lmxb",
  "band": "X-ray",
  "instrument": "NICER",
  "obs_id": "1200120101",
  "files": {"events": "raw/ni1200120101_0mpu7_cl.evt.gz"},
  "ingest": {
    "kind": "events",
    "energy_min_kev": 0.5,
    "energy_max_kev": 10.0,
    "bin_time_s": 0.05,
    "barycenter": false
  },
  "expected_qpo_hz": 1.0
}
```

Put the product in `inputs/MY_SOURCE/raw/`.  `files` may name an `events` or a
`lightcurve` role; `ingest.kind` overrides the automatic detection.

### 4b. Prepare and inspect

```bash
python pipeline/prepare_inputs.py --source MY_SOURCE --force
python -c "import json;print(json.dumps(json.load(open('work/prepared/MY_SOURCE/product.json')),indent=2))"
```

Check four numbers before trusting anything:

- `regular` and `regularity_fraction` — Fourier methods need regular bins;
- `gap_fraction` — large gaps invalidate a single PDS;
- `dt_median_s` and `f_max_hz` — the Nyquist frequency must exceed the QPO;
- `counts_total` and `rate_mean` — a QPO fit on 200 counts is not a detection.

### 4c. Plan and run

```bash
python pipeline/plan_analysis.py --source MY_SOURCE --include-expensive
python pipeline/run_tools.py --source MY_SOURCE --auto --jobs 2
```

If the planner excludes a method you want, read the reason.  Common cases:

| exclusion | fix |
|---|---|
| “band X not supported” | the tool is not validated for that band; use a periodogram/GP |
| “requires uneven, data are regular” | use the Fourier branch, or bin/resample deliberately |
| “fewer than 256 bins” | longer baseline or coarser binning |
| “image not built” | build the Docker image or leave the tool as external |
| “long run” | pass `--include-expensive` |

## 5. Ingesting different data products

### X-ray event lists

The ingester looks for an `EVENTS` extension (or the first table with `TIME`
and `PI`/`ENERGY`), applies the `GTI` extension, selects an energy band, and
bins to `bin_time_s`.  If the file has `PI` but no `EBOUNDS`, the energy filter
is skipped and a warning is recorded.  Add `pi_scale_kev` in `ingest` if the
mission's PI unit is known (e.g. NICER is 0.01 keV/channel).

### X-ray light curves

The ingester finds `TIME`/`MJD` and `RATE`/`COUNTS`/`FLUX` columns by name.
Counts are converted to rates with the bin width; missing errors are filled with
Poisson errors and flagged.

### Optical / radio / gamma-ray tables

The same column matching applies.  For a two-column CSV, either convert it to
FITS or add a `lightcurve_hdu`/column mapping to `ingest` (the current release
auto-detects common names; see `pipeline/ingest.py`).

### Barycentric correction

Set `"barycenter": true` and provide `ra_deg`/`dec_deg` and `t0_mjd`.  Astropy's
`light_travel_time` is used; if the coordinates are missing the correction is
skipped with a warning.  For high-frequency QPOs (kHz), a barycentric correction
is mandatory; for mHz AGN QPOs it is negligible.

## 6. Adding a tool

1. Add an entry to `pipeline/tool_registry.py` (family, wave, sampling,
   significance, licence, status, config, runner).
2. Put the adapter in `Tools/<name>/run.py`; use `Tools.common` for the light
   curve, the envelope, timing and artefact writing.
3. Add `configs/<name>/default.json`.
4. Add a caveat and a row to `docs/TOOL_MATRIX.md`.
5. Run it on `SYNTH_QPO_X-ray` and `SYNTH_NOQPO_X-ray`; a tool that cannot
   recover a strong injected QPO or that fires on pure noise needs a caveat, not
   a headline.

## 7. Troubleshooting

| symptom | cause / fix |
|---|---|
| `ModuleNotFoundError: pipeline` | run from the repository root, or use `python -m pipeline...` |
| `no source manifest` | `inputs/<KEY>/source.json` is missing |
| `raw product not found` | put the file in `inputs/<KEY>/raw/` or set `files` |
| `invalid frequency range` | the baseline or bin width is wrong; inspect `product.json` |
| tool times out | raise `--timeout`, reduce `n_segments`/`n_bootstrap`, or use `--goal quick` |
| `image qpo/<tool>:latest is not built` | run `bash pipeline/runners/build_images.sh <tool>` or `make images` |
| validation error “missing artifact” | the tool crashed before writing its figure/table; read `work/logs/<KEY>/<tool>.log` |
| all tools report different frequencies | expected for a broad QPO; inspect the spread in `comparison.json` before believing the weighted mean |

## 8. What to read next

- [`QPO_METHODS.md`](QPO_METHODS.md) — why a method is valid for a dataset.
- [`CAVEAT_MATRIX.md`](CAVEAT_MATRIX.md) — what each number may and may not mean.
- [`DATASETS.md`](DATASETS.md) — where to get real QPO data.
