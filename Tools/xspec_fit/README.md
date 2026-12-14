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
  official image ships **no model data**; `powerlaw`, `tbabs`, `cutoffpl`,
  `pexrav` and `reflect` are analytic, while e.g. `apec` needs
  `Tools/heasoft/fetch_model_data.sh` first.
* `stat` — optional.  `cstat` (Poisson/Cash), `chi` (binned chi-square) or
  `pgstat`.  Omit it to let the tool choose from `POISSERR`/`COUNTS`; an
  explicit value is always honoured (and a warning is added if it is `cstat`
  on a `POISSERR=False` spectrum).
* `ignore` — one XSPEC filter string, a list of ranges, or `null`.  The string
  form may use spaces or commas: `"**-3.0 20.0-**"` keeps 3-20 keV.
* `param_defaults` — optional starting values keyed by name (`"PhoIndex"`),
  component-qualified name (`"powerlaw.PhoIndex"`, `"pexrav.rel_refl"`) or
  1-based index (`"1"`).  A component-qualified name is matched against the
  component names PyXspec reports and disambiguates repeated names
  (`pexrav.norm` vs `gaussian.norm`); a bare name still resolves to the first
  parameter with that name.
* `freeze` — optional `{name: true}` map, e.g. to fix a Gaussian to
  `LineE = 6.4`, `Sigma = 0.1` keV.  A frozen `pexrav.rel_refl` turns the
  reflection fit into a fixed-reflection-fraction scan (see the profile below).
* `systematic` — optional fractional model systematic error added in
  quadrature by XSPEC (default `0.0`; useful for PCA continuum fits).
* `confidence` — optional.  `false` skips the 90% XSPEC error search (the
  covariance 1-sigma errors are still reported).  Useful for expensive
  convolution models such as `reflect`, where the full error scan is very
  slow; the free-parameter list is otherwise scanned, not the frozen ones.
* `flux_ranges` — optional list of XSPEC energy ranges for `AllModels.calcFlux`
  (default `["3.0 10.0"]`).

The analytic `unabsorbed_powerlaw_flux` field is only filled when the model has
a **pure `powerlaw` component**; its normalisation is read from that
component's own `norm` parameter.  For `cutoffpl` and `pexrav` the continuum is
an exponentially cut-off powerlaw, so the analytic powerlaw integral does not
apply and the field is `null` (the old code read the parameter after the first
`PhoIndex` — `HighECut` for `cutoffpl`, `foldE` for `pexrav` — and reported a
flux ~1e4 times too large).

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

## Model comparison

`Tools/xspec_fit/model_comparison.py` is the auditable comparison step.  For
each fit it reports the chi-square goodness-of-fit p-value (the chi-square
survival function with the fit dof), AIC = chi2 + 2k and BIC = chi2 + k ln N
(N = fitted bins, k = free parameters), plus for **nested** models the F-test

```text
F = (delta_chi2 / delta_dof) / (chi2_new / dof_new)
p = P(F > f; delta_dof, dof_new)
```

where `chi2_new` and `dof_new` belong to the model with more parameters.
The reduced-chi-square denominator of the *new* fit is essential.  The old
implementation divided only by `delta_dof`; that is not an F statistic and gave
p-values far too small.  Corrected values for the 3-20 keV Fe K-alpha line
(M2 vs M1) are **p = 1.76e-4 (~3.8 sigma, two-sided Gaussian equivalent)**
instead of the previously quoted 1.4e-5 (~4.3 sigma).  The F-test is only
valid for nested models: for the non-nested reflection/cutoffpl comparison,
pass `--no-f-test` and use AIC/BIC.

For a fixed-parameter scan (the `pexrav` reflection fraction below),
`--profile PARAM` computes the profile chi-square `chi2(value) - chi2_min`
and the 90% upper limit where it reaches `delta_chi2 = 2.706` (one interesting
parameter, XSPEC `error 2.706`), by linear interpolation between the
bracketing grid points.

```bash
# 3-20 keV M1/M2/M3 vs M0
.venv/bin/python Tools/xspec_fit/model_comparison.py \
    outputs/xspec_fit/SCIENCE_3C120/M0_powerlaw \
    outputs/xspec_fit/SCIENCE_3C120/M1_tbabs_powerlaw \
    outputs/xspec_fit/SCIENCE_3C120/M2_tbabs_powerlaw_gaussian \
    outputs/xspec_fit/SCIENCE_3C120/M3_tbabs_diskbb_powerlaw \
    --base M0_powerlaw --json outputs/xspec_fit/SCIENCE_3C120/model_comparison.json
# 3-20 keV M2/M3 vs M1 (Fe-line and diskbb tests)
.venv/bin/python Tools/xspec_fit/model_comparison.py \
    outputs/xspec_fit/SCIENCE_3C120/M1_tbabs_powerlaw \
    outputs/xspec_fit/SCIENCE_3C120/M2_tbabs_powerlaw_gaussian \
    outputs/xspec_fit/SCIENCE_3C120/M3_tbabs_diskbb_powerlaw \
    --base M1_tbabs_powerlaw \
    --json outputs/xspec_fit/SCIENCE_3C120/model_comparison_base_M1.json
# 3-10 keV
.venv/bin/python Tools/xspec_fit/model_comparison.py \
    outputs/xspec_fit/SCIENCE_3C120_3_10/M0_powerlaw \
    outputs/xspec_fit/SCIENCE_3C120_3_10/M1_tbabs_powerlaw \
    outputs/xspec_fit/SCIENCE_3C120_3_10/M2_tbabs_powerlaw_gaussian \
    --base M0_powerlaw --json outputs/xspec_fit/SCIENCE_3C120_3_10/model_comparison.json
# 3-10 keV M2 vs M1
.venv/bin/python Tools/xspec_fit/model_comparison.py \
    outputs/xspec_fit/SCIENCE_3C120_3_10/M1_tbabs_powerlaw \
    outputs/xspec_fit/SCIENCE_3C120_3_10/M2_tbabs_powerlaw_gaussian \
    --base M1_tbabs_powerlaw \
    --json outputs/xspec_fit/SCIENCE_3C120_3_10/model_comparison_base_M1.json
# non-nested reflection/cutoffpl comparison (AIC/BIC, no F-test)
.venv/bin/python Tools/xspec_fit/model_comparison.py \
    outputs/xspec_fit/SCIENCE_3C120/M2_tbabs_powerlaw_gaussian \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr000 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_REFLECT \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_ADDITIVE \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/CUTOFFPL \
    --base M2_tbabs_powerlaw_gaussian --no-f-test \
    --json outputs/xspec_fit/SCIENCE_3C120_REFLECTION/model_comparison_reflection.json
# pexrav rel_refl profile and 90% upper limit
.venv/bin/python Tools/xspec_fit/model_comparison.py \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr000 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr005 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr020 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr040 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr055 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr060 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr080 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr100 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr150 \
    outputs/xspec_fit/SCIENCE_3C120_REFLECTION/REFL_PEXRAV_rr200 \
    --base REFL_PEXRAV_rr000 --no-f-test --profile rel_refl \
    --profile-json outputs/xspec_fit/SCIENCE_3C120_REFLECTION/pexrav_profile.json
```

## Validation (real data, 2026-12-14)

`work/heasoft/3c120_net.pha` (RXTE PCA, 3C 120, obs 10339-02-01-01, 9,808 s,
129 channels), `work/heasoft/stdprod.rsp`, statistic `chi`, no systematic error
unless stated.  Logs and JSON: gitignored `outputs/xspec_fit/SCIENCE_3C120*`.
Reproduce the fits with
`pipeline/runners/run_tool_docker.sh xspec_fit --out <dir> --config configs/xspec_fit/<config>.json`.
90% intervals are `XSPEC error 2.706` (one interesting parameter).

### 3-20 keV (52 bins)

| model | config | chi2/dof | reduced | chi2 p | parameters | AIC | BIC |
|---|---|---:|---:|---:|---|---:|---:|
| M0 `powerlaw` | `science_3c120.json` | 199.71/50 | 3.99 | 8.8e-20 | Gamma = 1.684 +/- 0.010 | 203.71 | 207.61 |
| M1 `tbabs*powerlaw` | `science_3c120_m1_tbabs_powerlaw.json` | 91.02/49 | 1.86 | 2.5e-4 | nH = 2.78e22 (90%: 2.33-3.23); Gamma = 1.866 (1.833-1.900) | 97.02 | 102.88 |
| M2 `tbabs*(powerlaw+gaussian)` | `science_3c120_m2_tbabs_powerlaw_gaussian.json` | 67.69/48 | 1.41 | 0.0320 | nH = 1.94e22 (1.42-2.47); Gamma = 1.815 (1.778-1.853); line norm = 5.31e-5 (3.52-7.08)e-5; EW = 103 eV | 75.69 | 83.49 |
| M3 `tbabs*(diskbb+powerlaw)` | `science_3c120_m3_tbabs_diskbb_powerlaw.json` | 67.01/47 | 1.43 | 0.0291 | nH < 2.19 (90% upper); Tin = 3.59 keV (2.80-5.38); Gamma = 1.739 (1.50-2.35) | 77.01 | 86.77 |
| `tbabs*(pexrav+gaussian)`, free rel_refl | `science_3c120_reflection_pexrav.json` | 60.67/47 | 1.29 | 0.0870 | nH = 1.59e22 (1.33-1.89); Gamma = 1.718 (1.682-1.738); rel_refl = 7e-9 +/- 0.18 (90% upper 0.056) | 70.67 | 80.42 |
| `tbabs*(pexrav+gaussian)`, rel_refl = 0 (profile global fit) | `science_3c120_reflection_pexrav_rr000.json` | 57.94/48 | 1.21 | 0.154 | nH = 1.59e22 (1.07-2.12); Gamma = 1.718 (1.680-1.756); rel_refl fixed 0 | 65.94 | 73.74 |
| `tbabs*(reflect*powerlaw+gaussian)` | `science_3c120_reflection_reflect.json` | 67.85/47 | 1.44 | 0.0249 | rel_refl = 1.0e-4 +/- 0.30 | 77.85 | 87.60 |
| `tbabs*(powerlaw+gaussian+pexrav)` | `science_3c120_reflection_pexrav_additive.json` | 67.16/45 | 1.49 | 0.0178 | rel_refl = 1.3e-4 +/- 19 (degenerate) | 81.16 | 94.81 |
| `tbabs*(cutoffpl+gaussian)` | `science_3c120_cutoffpl.json` | 38.86/47 | 0.83 | 0.795 | nH = 0.09e22 (0-0.87); Gamma = 1.286 (1.228-1.455); HighECut = 17.81 keV (90%: 15.00-26.07); EW = 90.6 eV | 48.86 | 58.61 |

M2 and all other `+gaussian` fits use a narrow Fe K-alpha core: `LineE = 6.4`
keV and `Sigma = 0.1` keV are frozen, so the line has one free parameter (its
normalisation).  `pexrav` freezes `foldE = 100` keV and the geometry/abundance
parameters; the profile fixes `rel_refl` at a grid of values from 0 to 0.20
(`science_3c120_reflection_pexrav_rr*.json`).

### 3-10 keV check (25 bins)

| model | chi2/dof | reduced | chi2 p | parameters | AIC | BIC |
|---|---:|---:|---:|---|---:|---:|
| M0 `powerlaw` | 70.45/23 | 3.06 | 1.0e-6 | Gamma = 1.588 +/- 0.014 | 74.45 | 76.89 |
| M1 `tbabs*powerlaw` | 41.69/22 | 1.90 | 6.8e-3 | nH = 1.81e22 (1.25-2.37); Gamma = 1.747 (1.693-1.801) | 47.69 | 51.35 |
| M2 `tbabs*(powerlaw+gaussian)` | 18.47/21 | 0.88 | 0.619 | nH = 1.05e22 (0.43-1.66); Gamma = 1.707 (1.651-1.764); line norm = 5.29e-5 (3.50-7.06)e-5; EW = 103 eV (90%: 68-137) | 26.47 | 31.34 |

The 3-10 keV filter keeps **25** bins (not 26: the earlier table's "26 bins"
was a miscount; `n_points = 25` in every 3-10 keV fit JSON).

### Nested F-tests (corrected) and AIC/BIC

3-20 keV (base M0 unless stated):

| comparison | dchi2 | ddof | F | F-test p | Gaussian equiv. |
|---|---:|---:|---:|---:|---:|
| M1 vs M0 | 108.69 | 1 | 58.51 | 6.6e-10 | ~6.2 sigma |
| M2 vs M1 | 23.34 | 1 | 16.55 | 1.76e-4 | ~3.8 sigma |
| M2 vs M0 | 132.02 | 2 | 46.81 | 5.3e-12 | ~6.9 sigma |
| M3 vs M1 | 24.01 | 2 | 8.42 | 7.5e-4 | ~3.4 sigma |
| M3 vs M0 | 132.70 | 3 | 31.02 | 3.3e-11 | - |

3-10 keV (base M0):

| comparison | dchi2 | ddof | F | F-test p | Gaussian equiv. |
|---|---:|---:|---:|---:|---:|
| M1 vs M0 | 28.76 | 1 | 15.17 | 7.8e-4 | ~3.4 sigma |
| M2 vs M1 | 23.23 | 1 | 26.41 | 4.3e-5 | ~4.1 sigma |
| M2 vs M0 | 51.98 | 2 | 29.56 | 7.8e-7 | ~4.9 sigma |

The Gaussian equivalents are two-sided (the 1-dof F tail is the two-sided
chi-square tail for the added parameter).  AIC/BIC are in the tables above;
among the standard absorbed-continuum set M0-M3, **M2 has the lowest AIC and
BIC** (75.69/83.49) in 3-20 keV, and M2 is the best of that physical baseline
set in both bands.

### What the data prefer: cutoffpl, not M2

**M2 is no longer called the preferred model.**  The 3-20 keV comparison shows
that the data prefer a downward-curving continuum:

* `tbabs*(cutoffpl+gaussian)` has the **lowest AIC and BIC of every model
  tested** (38.86/47, chi2 p = 0.795, AIC 48.86, BIC 58.61).  It beats M2 by
  dAIC = 26.8 and dBIC = 24.9, and the free-pexrav fit (AIC 70.67) and its
  profiled global fit (AIC 65.94) as well.  Fitted HighECut = 17.8 (+3.5/-2.8)
  keV (90% 15.0-26.1), Gamma = 1.29, nH = 0.09e22 cm^-2, EW(Fe K-alpha) = 91 eV.
  This is the statistically best **empirical description** of the 3-20 keV
  continuum, not a claim of a physical 18 keV corona: an 18-24 keV cutoff with
  nH ~ 0 is not a credible AGN corona, and the PCA background above 10 keV is
  the competing explanation.
* **M2 as best among the physical set.**  M2 remains the best of the
  standard absorbed-powerlaw models M0-M3 and the baseline physical model
  (absorbed powerlaw + narrow Fe K-alpha) when no ad hoc high-energy curvature
  is allowed.  It is well acceptable in 3-10 keV (chi2/dof = 0.88, p = 0.62)
  and still has the Fe line (provisional under the correct F-test: M2 vs M1 in
  3-20 keV is p = 1.76e-4, ~3.8 sigma, not ~4.3 sigma).
* The 3-20 keV M2 residual is a high-energy *deficit*: folding M2 through the
  response gives data/model = 1.00 (10-15 keV) and 0.87 (15-20 keV), i.e. the
  data lie *below* the model above ~15 keV (chi2(10-20) = 38.5/27; the 15-20
  keV bins alone contribute 22.2/8).  That is the opposite sign to a
  Compton-reflection hump and is consistent with the ~1-2% PCA background
  systematic (the 15-20 keV net rate is 1.29 cts/s against an 11.0 cts/s
  background).  The cutoffpl fit captures that curvature; the 1/2/3%
  systematic scan below shows the same residual is absorbed by a systematic.

### Reflection test: rel_refl = 0

`configs/xspec_fit/science_3c120_reflection_*.json`, same net spectrum,
response, 3-20 keV filter and `chi` statistic as M2.  The two physically
distinct implementations are `pexrav` (an exponentially cut-off powerlaw plus
its Compton reflection) and `reflect` (the Magdziarz & Zdziarski convolution).
Both already contain the direct powerlaw, so `powerlaw + pexrav` (or
`powerlaw + reflect*powerlaw`) double-counts the continuum; `reflect` is a
convolution model in XSPEC 13, not an additive one, so
`tbabs*(powerlaw+gaussian+reflect)` is not valid syntax.  The last row is the
literal requested additive form, kept as a diagnostic of that degeneracy.

**Compton reflection is not detected.**  Both reflection fractions are zero
within errors: the `reflect` convolution gives (1.0e-4 +/- 0.30) and does not
improve the fit (67.85/47 vs 67.69/48; AIC/BIC worse than M2); the additive
`powerlaw+gaussian+pexrav` fit is degenerate (rel_refl = 1.3e-4 +/- 19) and
worse by AIC/BIC.

**The free `pexrav` fit is not the global MLE.**  It ends at 60.67/47 with
rel_refl = 7e-9 +/- 0.18 and a XSPEC 90% upper limit of 0.056.  Fixing
rel_refl = 0 gives **57.94/48** (a lower chi2 with one fewer free parameter:
AIC 65.94, BIC 73.74), so the fit surface is fragile at the boundary and the
free optimiser did not reach the global minimum.  Profiling rel_refl from 0 to
0.20 in fixed-parameter steps (`REFL_PEXRAV_rr000` ... `REFL_PEXRAV_rr200`,
`pexrav_profile.json`) gives:

| rel_refl | chi2/48 | dchi2 vs min | AIC | BIC |
|---:|---:|---:|---:|---:|
| 0.00 (global) | 57.94 | 0.000 | 65.94 | 73.74 |
| 0.02 | 58.89 | 0.955 | 66.89 | 74.70 |
| 0.04 | 59.86 | 1.923 | 67.86 | 75.67 |
| 0.05 | 60.35 | 2.412 | 68.35 | 76.15 |
| 0.055 | 60.60 | 2.658 | 68.60 | 76.40 |
| 0.06 | 60.84 | 2.904 | 68.84 | 76.65 |
| 0.08 | 61.84 | 3.897 | 69.84 | 77.64 |
| 0.10 | 62.84 | 4.902 | 70.84 | 78.65 |
| 0.15 | 65.40 | 7.461 | 73.40 | 81.20 |
| 0.20 | 68.02 | 10.080 | 76.02 | 83.82 |

The profile minimum is rel_refl = 0 (the pexrav improvement is entirely from
its frozen 100 keV cutoff, not from reflection).  The 90% upper limit is
**rel_refl < 0.0560** (delta chi2 = 2.706, interpolated between 0.055 and
0.06).  The profile global fit is an absorbed cut-off powerlaw with
foldE = 100 keV frozen: it has AIC/BIC 65.94/73.74, better than M2 because it
is the same high-energy curvature that cutoffpl captures better (38.86/47,
AIC 48.86/BIC 58.61) — a curvature preference, not evidence for reflection.

10-20 keV residuals (data/model from the folded model):

| model | 10-15 keV | 15-20 keV | chi2(10-20) |
|---|---:|---:|---:|
| M2 | 0.995 | 0.874 | 38.5/27 |
| `pexrav` | 0.999 | 0.904 | 30.0/27 |
| `reflect` | 0.994 | 0.871 | 39.4/27 |
| `powerlaw+gaussian+pexrav` | - | - | 37.6/27 |

The earlier description of the 3-20 keV residual as a "hard excess" is not
reproduced by this residual analysis and is corrected here.

### Systematic-error scan of the 3-20 keV M2 residual (2026-12-03, re-run 2026-12-14)

The 3-20 keV M2 residual had chi2 p = 0.032 and the high-energy deficit is
consistent with the ~1-2% PCA background systematic.
`configs/xspec_fit/science_3c120_m2_sys{1,2,3}.json` re-run the same
`tbabs*(powerlaw+gaussian)` fit (3-20 keV, `chi`, narrow 6.4 keV line frozen)
with `systematic = 0.01`, `0.02` and `0.03`.  XSPEC's `systematic` is a
**global** fractional model error added in quadrature at every energy; the
adapter does not implement a >10 keV-only systematic, so this test is
conservative (it also relaxes the well-fitting 3-10 keV bins).

| systematic | chi2/dof | reduced | chi2 p | nH (1e22) | Gamma | EW (eV) |
|---|---:|---:|---:|---:|---:|---:|
| 0% (M2) | 67.69/48 | 1.41 | 0.032 | 1.94 | 1.815 | 103 |
| 1% | 61.67/48 | 1.285 | 0.089 | 2.05 +/- 0.36 | 1.824 +/- 0.025 | 99 |
| 2% | 50.63/48 | 1.055 | 0.370 | 2.29 +/- 0.44 | 1.844 +/- 0.030 | 89 |
| 3% | 40.86/48 | 0.851 | 0.758 | 2.56 +/- 0.56 | 1.866 +/- 0.037 | 77 |

The chi2 p rises monotonically to 0.089-0.758, i.e. the 3-20 keV M2 residual
is absorbed by a 1-3% model systematic and is not evidence for an extra
spectral component.  nH moves from 1.94e22 to 2.05-2.56e22 cm^-2 (+0.11 to
+0.62e22) and Gamma from 1.815 to 1.824-1.866 (+0.01 to +0.05); the 1-2%
points stay inside the 90% intervals of the no-systematic fit, the 3% point
moves slightly above the nH and Gamma 90% upper bounds (2.47e22 and 1.853).
The Fe K-alpha equivalent width stays at 77-103 eV.  Logs/JSON: gitignored
`outputs/xspec_fit/SCIENCE_3C120_SYS{1,2,3}`.  Reproduce with
`pipeline/runners/run_tool_docker.sh xspec_fit --out outputs/xspec_fit/SCIENCE_3C120_SYS1 --config configs/xspec_fit/science_3c120_m2_sys1.json`.

### Numbers

* 3-10 keV M2 (3-10 keV fit): absorbed flux 3.80e-11 erg cm^-2 s^-1; intrinsic
  powerlaw component 3.92e-11 erg cm^-2 s^-1.
* 3-20 keV M2 folded flux in 3-10 keV: 3.78e-11 erg cm^-2 s^-1; intrinsic
  powerlaw component 4.06e-11 erg cm^-2 s^-1.
* 3-20 keV cutoffpl folded flux: 3-10 keV 3.82e-11, 10-20 keV 2.62e-11
  erg cm^-2 s^-1.  The analytic "unabsorbed powerlaw" field is `null` for
  cutoffpl/pexrav (no pure powerlaw component).
* 3C 120 literature: photon index 1.7-2.2, nH ~ 1e21-1e22 cm^-2, Fe K-alpha
  EW ~ 50-150 eV.  The 3-10 keV net-spectrum fit reproduces Gamma = 1.71,
  nH = 1.05e22 cm^-2 and EW = 103 eV; the earlier "Gamma = 0.516" was the
  PCA background, not the source.

### Summary of corrections (2026-12-14)

1. **F-test normalisation.**  `model_comparison.py` now uses
   `F = (dchi2/ddof)/(chi2_new/dof_new)`; the old formula omitted the
   reduced-chi2 denominator and reported p-values that were too small.  The
   chi-square goodness-of-fit p-value is also reported for every fit.
   M2-vs-M1 (3-20 keV) is p = 1.76e-4 (~3.8 sigma), not p = 1.4e-5 (~4.3
   sigma); M1-vs-M0 is p = 6.6e-10; M3-vs-M1 is p = 7.5e-4.
2. **M2 is not the preferred model.**  `cutoffpl` is the statistically best
   empirical description (38.86/47, p = 0.795, AIC 48.86, BIC 58.61); M2 is
   the best of the absorbed-powerlaw physical baseline set (M0-M3) and the
   best model without high-energy curvature.
3. **pexrav global fit and upper limit.**  The profiled global fit is
   57.94/48 at rel_refl = 0 (AIC 65.94, BIC 73.74), not the free fit's
   60.67/47; the 90% profile upper limit is rel_refl < 0.0560.  Reflection is
   excluded.
4. **3-10 keV bin count.**  25 bins, not 26.
5. **Unabsorbed flux bug.**  The analytic powerlaw flux is now read only from
   a pure `powerlaw` component (`powerlaw.norm`); it is `null` for
   `cutoffpl`/`pexrav`, where the old lookup returned a value ~1e4 too large.

## Why cstat was wrong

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
