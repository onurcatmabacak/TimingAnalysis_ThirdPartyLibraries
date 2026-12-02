# xspec_fit

XSPEC is the reference X-ray spectral-fitting package, and it now runs as a
containerised pipeline tool.  `xspec_fit` loads a real OGIP PHA spectrum and its
response with **PyXspec**, applies the configured energy filter, builds the
XSPEC model, fits it and records the statistic, the degrees of freedom, every
parameter value with its 1-sigma error and 90% confidence interval, the
null-hypothesis probability and (optionally) model fluxes.

The fit **statistic is chosen from the data**.  `cstat` (Poisson/Cash) is only
valid for Poisson counts.  It is *not* valid for a background-subtracted,
dead-time-corrected or otherwise fractional spectrum, where the errors are not
sqrt(counts).  When the config has no `stat` key the adapter reads the PHA
header:

* `POISSERR = False`, or a non-integer `COUNTS` column → `chi` with `STAT_ERR`;
* otherwise → `cstat`.

The chosen statistic, its reason and a warning are written to the output.  For
`chi` the null-hypothesis probability is the chi-square survival function with
the fit degrees of freedom; for `cstat` it is XSPEC's `Fit.nullhyp`.

This replaces the retired XSPEC periodogram placeholder (which targeted a
non-existent XSPEC command: `powspec` is an XRONOS task) and the old "XSPEC is
external" status.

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

A writable `HOME` is required because PyXspec creates `$HOME/.xspec`; the
runner sets `HOME=/tmp`.

## Config

```json
{
  "pha": "work/heasoft/3c120_net.pha",
  "rsp": "work/heasoft/stdprod.rsp",
  "model": "powerlaw",
  "ignore": "**-3.0 20.0-**",
  "param_defaults": {"PhoIndex": 1.8}
}
```

* `pha` / `rsp` — repository-relative paths (the repo is mounted at `/work`).
  A missing file is reported as such, not as a PyXspec stack trace.  The
  default points at the **net source spectrum** (see below), not at the
  background.
* `model` — any XSPEC expression (`powerlaw`, `tbabs*powerlaw`, ...).  The
  official image ships **no model data**; `powerlaw` and `tbabs` are analytic,
  while e.g. `apec` needs `Tools/heasoft/fetch_model_data.sh` first.
* `stat` — optional.  `cstat` (Poisson/Cash), `chi` (binned chi-square) or
  `pgstat`.  Omit it to let the tool choose from `POISSERR`/`COUNTS`; an
  explicit value is always honoured (and a warning is added if it is `cstat`
  on a `POISSERR=False` spectrum).
* `ignore` — one XSPEC filter string, a list of ranges, or `null`.  The string
  form may use spaces or commas: `"**-3.0 20.0-**"` keeps 3-20 keV.
* `param_defaults` — optional starting values keyed by name (`"PhoIndex"`),
  component-qualified name (`"powerlaw.PhoIndex"`) or 1-based index (`"1"`).
* `freeze` — optional `{name: true}` map, e.g. to fix a Gaussian to
  `LineE = 6.4`, `Sigma = 0.1` keV.
* `systematic` — optional fractional model systematic error added in
  quadrature by XSPEC (default `0.0`; useful for PCA continuum fits).
* `flux_ranges` — optional list of XSPEC energy ranges for `AllModels.calcFlux`
  (default `["3.0 10.0"]`).

## Run

```bash
# once, on a host that can build the official image (~45-120 min, 7.81 GB)
bash Tools/heasoft/build_official.sh

# then build this thin layer and run it on the real net RXTE spectrum
bash pipeline/runners/build_images.sh xspec_fit
bash pipeline/runners/run_tool_docker.sh xspec_fit \
    --out outputs/xspec_fit/TEST --config configs/xspec_fit/default.json --name TEST
```

The adapter needs no light curve (`--lc` is optional); it is a spectrum fitter,
not a timing tool.

## Data: `b2` is the background, not the source

The HEASARC RXTE standard-product guide names the products by a single letter:
**s = source**, **b = background**, **n = net** (light curves only).  The file
`work/heasoft/b2.pha` used by the previous check is
`xp10339020101_b2.pha` — the **PCA background spectrum** of 3C 120 (143.65
cts/s over 9,808 s).  It is byte-identical to the archive product (all 129
channels match to 1e-9), and fitting it with an AGN model is meaningless: that
is the origin of the old "cstat 39,275.8 / PhoIndex 0.516" result, which is a
background spectrum, not 3C 120.

The source spectrum of the same observation is `xp10339020101_s2.pha`
(173.67 cts/s).  The scientifically valid net spectrum is

```text
net_counts = s2 - b2                      (same 9,808 s exposure, BACKSCAL = 1)
net_error  = sqrt(STAT_ERR(s2)^2 + STAT_ERR(b2)^2)
```

and is built reproducibly by

```bash
.venv/bin/python Tools/heasoft/make_net_spectrum.py --fetch   # downloads + builds
# -> work/heasoft/3c120_s2.pha, 3c120_b2.pha, 3c120_stdprod.rsp, 3c120_net.pha
```

The net spectrum has 30.02 cts/s, `HDUCLAS2 = BKG_SUB`, fractional counts and
`POISSERR = False`, which is exactly the case where the adapter must use
`chi + STAT_ERR`.  The archived products are:

| product | URL |
|---|---|
| `xp10339020101_s2.pha` | `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10339/10339-02-01-01/stdprod/xp10339020101_s2.pha.gz` |
| `xp10339020101_b2.pha` | `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10339/10339-02-01-01/stdprod/xp10339020101_b2.pha.gz` |
| `xp10339020101.rsp` | `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10339/10339-02-01-01/stdprod/xp10339020101.rsp.gz` |

`work/heasoft/stdprod.rsp` is the stdprod response (`HDUCLAS3 = FULL`, RMF+ARF);
it differs from the archive copy only by ~1e-3 keV in the EBOUNDS edges.
`configs/xspec_fit/diagnostic_background_b2.json` keeps the raw-`b2` fit as a
diagnostic: it auto-selects `chi` and reports the warning.

## Validation (real data, 2026-12-02)

`work/heasoft/3c120_net.pha` (RXTE PCA, 3C 120, obs 10339-02-01-01, 9,808 s,
129 channels, 52 bins in 3-20 keV), `work/heasoft/stdprod.rsp`, statistic
`chi`, no systematic error.  Logs and JSON: gitignored
`outputs/xspec_fit/SCIENCE_3C120*`.  Reproduce with
`pipeline/runners/run_tool_docker.sh xspec_fit --config configs/xspec_fit/science_3c120*.json`.
90% intervals are `XSPEC error 2.706` (one interesting parameter).

### 3-20 keV (52 bins)

| model | chi2/dof | reduced | null prob. | parameters | AIC | BIC |
|---|---:|---:|---:|---|---:|---:|
| M0 `powerlaw` | 199.71/50 | 3.99 | 8.8e-20 | Gamma = 1.684 +/- 0.010 | 203.7 | 207.6 |
| M1 `tbabs*powerlaw` | 91.02/49 | 1.86 | 2.5e-4 | nH = 2.78e22 (90%: 2.33-3.23); Gamma = 1.866 (1.833-1.900) | 97.0 | 102.9 |
| M2 `tbabs*(powerlaw+gaussian)` | 67.69/48 | 1.41 | 0.032 | nH = 1.94e22 (1.42-2.47); Gamma = 1.815 (1.778-1.853); line norm = 5.31e-5 (3.52-7.08)e-5 | 75.7 | 83.5 |
| M3 `tbabs*(diskbb+powerlaw)` | 67.01/47 | 1.43 | 0.029 | nH < 2.19 (90% upper); Tin = 3.59 keV (2.80-5.38); Gamma = 1.739 (1.50-2.35) | 77.0 | 86.8 |

M2 uses a narrow Fe K-alpha core: `LineE = 6.4` keV and `Sigma = 0.1` keV are
frozen, so the line has one free parameter (its normalisation).

### 3-10 keV check (26 bins)

| model | chi2/dof | reduced | null prob. | parameters |
|---|---:|---:|---:|---|
| M0 `powerlaw` | 70.45/23 | 3.06 | 1.0e-6 | Gamma = 1.588 +/- 0.014 |
| M1 `tbabs*powerlaw` | 41.69/22 | 1.90 | 6.8e-3 | nH = 1.81e22 (1.25-2.37); Gamma = 1.747 (1.693-1.801) |
| M2 `tbabs*(powerlaw+gaussian)` | 18.47/21 | 0.88 | 0.62 | nH = 1.05e22 (0.43-1.66); Gamma = 1.707 (1.651-1.764); EW(Fe K-alpha) = 103 eV (90%: 68-137) |

### Model comparison (nested F-tests, AIC, BIC)

* M1 vs M0: dchi2 = 108.69 for 1 dof, F-test p = 5.0e-14.
* M2 vs M1: dchi2 = 23.34 for 1 dof, F-test p = 1.4e-5 (the Fe K-alpha line,
  ~4.3 sigma); AIC 75.7 vs 97.0, BIC 83.5 vs 102.9.
* M2 vs M0 (3-20 keV): dchi2 = 132.02 for 2 dof, p = 1.7e-14.
* M3 vs M1: dchi2 = 24.01 for 2 dof, p = 6.1e-5; AIC 77.0, BIC 86.8.
* M3 is not nested with M2 (a soft excess replaces the line), so AIC/BIC decide:
  **M2 has the lowest AIC and BIC** in both bands.

**Preferred model: M2**, an absorbed powerlaw plus a narrow 6.4 keV Fe K-alpha
line.  In 3-10 keV it is statistically acceptable (chi2/dof = 0.88, null
probability 0.62) and decisively better than M1 (dchi2 = 23.2 for one extra
parameter).  In 3-20 keV it remains the best of the set by AIC/BIC but is only
marginally acceptable (null probability 0.032): the 10-20 keV bins show a hard
excess over the extrapolated powerlaw that neither the line (M2) nor a soft
excess (M3) removes.  That is a known AGN signature (Compton reflection / hard
tail) and also the energy range where residual PCA background systematics
matter; a physical treatment needs a reflection model and HEXTE data above
20 keV, which this check does not have.

### Numbers

* 3-10 keV absorbed flux (M2): 3.78e-11 erg cm^-2 s^-1; intrinsic powerlaw
  component 4.06e-11 erg cm^-2 s^-1.
* 3C 120 literature: photon index 1.7-2.2, nH ~ 1e21-1e22 cm^-2, Fe K-alpha
  EW ~ 50-150 eV.  The net-spectrum fit reproduces Gamma = 1.71-1.82,
  nH = (1.0-1.9)e22 cm^-2 and EW = 103 eV; the earlier "Gamma = 0.516" was the
  PCA background, not the source.

### Why cstat was wrong

`cstat` treats every stored count as a Poisson variate.  A background-subtracted
spectrum has fractional, correlated counts whose variance is not the count
itself: `cstat` then reports a statistic that is not a goodness-of-fit measure
and drives the fit to nonsense.  The old check reported cstat 39,275.8/50 dof
(PhoIndex 0.516) on `b2.pha`; with `chi + STAT_ERR` the same file gives
chi2/dof = 683 and still refuses a physical model, which is the diagnostic value
of keeping the `b2` config: the file is the background.  On the net spectrum
`chi` gives chi2/dof = 1.4 and Gamma = 1.8.

## Caveat

XSPEC does not search for QPOs, and this adapter does not either: it fits a
spectrum and reports a fit statistic.  It cannot ingest a light curve or a PDS.
