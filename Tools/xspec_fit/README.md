# xspec_fit

XSPEC is the reference X-ray spectral-fitting package, and it now runs as a
containerised pipeline tool.  `xspec_fit` loads a real OGIP PHA spectrum and its
response with **PyXspec**, applies the configured energy filter, builds the
XSPEC model, fits it and records the statistic, the degrees of freedom and every
parameter value with its 1-sigma error.

This replaces the retired XSPEC periodogram placeholder (which targeted a
non-existent XSPEC command: `powspec` is an XRONOS task) and the old "XSPEC is
external" status.  XSPEC is used for what it is: a spectral fitter, not a
periodogram tool.

## Runtime

The image is built **on top of the official NASA/HEASARC image**:

```text
heasoft:v6.37.1   HEASoft 6.37.1, XSPEC 13.0.1, PyXspec 2.2.0, python 3.14
```

The official image is 7.81 GB measured (12.5 GB by the HEASARC figure) and
takes 45-120 min to build, so it is built **on demand** by
`Tools/heasoft/build_official.sh` and is deliberately **not** built by push CI.
`qpo/xspec_fit` inherits that policy: `pipeline/runners/build_images.sh` skips
it in the default loop when `heasoft:v6.37.1` is absent, and CI asserts that
`qpo/xspec_fit:latest` does not exist.

Useful fact for anyone extending this image: the official image already sets
`HEADAS=/opt/heasoft`, puts `/opt/heasoft/lib/python` on `PYTHONPATH` and
`/opt/heasoft/lib` on `LD_LIBRARY_PATH`, so

```bash
docker run --rm heasoft:v6.37.1 python3 -c \
  'import xspec; print(xspec.Xset.version)'
# ('2.2.0', '13.0.1')
```

works without sourcing `headas-init.sh`.  A writable `HOME` is required because
PyXspec creates `$HOME/.xspec`; the runner sets `HOME=/tmp`.

## Config

```json
{
  "pha": "work/heasoft/b2.pha",
  "rsp": "work/heasoft/stdprod.rsp",
  "model": "powerlaw",
  "stat": "cstat",
  "ignore": "**-3.0 20.0-**",
  "param_defaults": {}
}
```

* `pha` / `rsp` — repository-relative paths (the repo is mounted at `/work`).
  A missing file is reported as such, not as a PyXspec stack trace.
* `model` — any XSPEC expression (`powerlaw`, `tbabs*powerlaw`, ...).  The
  official image ships **no model data**; `powerlaw` and `tbabs` are analytic,
  while e.g. `apec` needs `Tools/heasoft/fetch_model_data.sh` first.
* `stat` — `cstat` (Poisson/Cash), `chi` (binned chi-square) or `pgstat`.
* `ignore` — one XSPEC filter string, a list of ranges, or `null`.  The string
  form may use spaces or commas: `"**-3.0 20.0-**"`.
* `param_defaults` — optional starting values keyed by name (`"PhoIndex"`),
  component-qualified name (`"powerlaw.PhoIndex"`) or 1-based index (`"1"`).

## Run

```bash
# once, on a host that can build the official image (~45-120 min, 7.81 GB)
bash Tools/heasoft/build_official.sh

# then build this thin layer and run it on the real RXTE PHA
bash pipeline/runners/build_images.sh xspec_fit
bash pipeline/runners/run_tool_docker.sh xspec_fit \
    --out outputs/xspec_fit/TEST --config configs/xspec_fit/default.json --name TEST
```

The adapter needs no light curve (`--lc` is optional); it is a spectrum fitter,
not a timing tool.

## Validation (real data, 2026-12-02)

`work/heasoft/b2.pha` is a real RXTE PCA spectrum of **3C 120**
(obs 10339-02-01, 9,808 s, 129 channels).  The matching standard response
`work/heasoft/stdprod.rsp` is the HEASARC stdprod product
`xp103390201010.rsp.gz` (45 KB, 129 channels, 0.13-74 keV); both files live in
gitignored `work/heasoft/`.  The fit is `powerlaw`, `cstat`, 3-20 keV:

| quantity | native PyXspec in `heasoft:v6.37.1` | `qpo/xspec_fit` |
|---|---:|---:|
| C-statistic / dof | 39,275.79 / 50 | 39,275.79 / 50 |
| PhoIndex | 0.5160 ± 0.0028 | 0.5160 ± 0.0028 |
| norm (photons keV⁻¹ cm⁻² s⁻¹) | 1.8482e-3 ± 1.21e-5 | 1.8482e-3 ± 1.21e-5 |

The native reference was produced with the same PyXspec module in the same
image, so the table isolates the adapter (not XSPEC).  `tbabs*powerlaw` also
runs in this image (nH → 0 and PhoIndex 0.519, cstat 39,282.1 / 49 dof).

## Caveat

XSPEC does not search for QPOs, and this adapter does not either: it fits a
spectrum and reports a fit statistic.  It cannot ingest a light curve or a PDS.
