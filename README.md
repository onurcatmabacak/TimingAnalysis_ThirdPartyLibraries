# QPO timing analysis: a third-party tool matrix and autonomous comparison pipeline

A source-keyed framework for **quasi-periodic oscillation (QPO) searches in
astrophysical light curves**, across radio, IR, optical, UV, X-ray and
gamma-ray data.  It is the timing analogue of
[AGNEmissionLines_ThirdPartyLibraries](https://github.com/onurcatmabacak/AGNEmissionLines_ThirdPartyLibraries):
one raw FITS product in, many independent methods out, one auditable comparison.

> **New here?** Read [`docs/GETTING_STARTED.md`](docs/GETTING_STARTED.md).  It has
> a 2-minute no-download tour and a 10-minute first analysis.

## What this repository is

- **A containerised tool matrix, not a single pipeline.** 17 detectors run in
  Docker images today: FFT power spectra (reference implementation + Stingray +
  the HEASoft/XRONOS `powspec` task), HENDRICS,
  Lomb-Scargle (astropy + PyAstronomy), WWZ (libwwz), Morlet wavelets,
  phase-dispersion minimisation, Gaussian processes (celerite2),
  nested-sampling evidence (dynesty), EMD/HHT (PyEMD), VMD and the upstream
  vmd4qpo implementation (Qin et al. 2026), QPOEstimation and QPOML.  A
  phase-resolved spectral-timing layer, an RMF/ARF-aware phase-spectrum fit and
  a cross-band coherence/lag layer are also containers, and `badmet` estimates
  black-hole masses from variability indicators.  The host Python environment
  only orchestrates; no analysis tool runs on the host.  Three codes (GHATS,
  QhX, BayesPSD) were deliberately removed after review: unavailable,
  unlicensed/unmaintained, or not a stable single-light-curve API.  One more
  (MaLTPyNT) is registered as `external` because it needs a NuSTAR CALDB mount
  and event files: its image `qpo/maltpynt_pds` **is** built and tested on a
  NuSTAR event file, but it never runs on the canonical light curve.  XSPEC is
  no longer external: the XRONOS `powspec` PDS runs in
  the official `heasoft:v6.37.1` image as `xronos_pds`, and the same image runs
  the `xspec_fit` spectral fitter (PyXspec, XSPEC 13.0.1).
- **A data-aware planner.** It refuses Fourier methods on unevenly sampled
  data, refuses Bayesian evidence on 200 bins, handles gapped regular X-ray
  light curves through GTIs, and reports every exclusion with a reason.
- **Production ingestion.** Mission PI→keV calibration (NICER/XMM/NuSTAR/Swift),
  correct TESS BTJD / XMM MET time units, and GTI-aware PDS.
- **Upper limits.** Non-detections get 90% fractional-rms limits, not just
  `detected: false`.
- **Real-data automation.** `pipeline/autonomous.py` downloads TESS (MAST) or
  XMM-Newton (XSA) data, prepares, plans, runs, compares and reports.
- **A common result contract.** Every tool writes `qpo_summary.json` with the
  same frequency, uncertainty, significance, model-comparison and runtime
  fields, so a comparison is a table, not a literature review.
- **An injection/recovery benchmark.** Synthetic light curves with a known QPO
  (and a pure-noise control) are first-class sources: "best fit" is measured
  against truth, and false positives are counted.
- **Generated results, not a results archive.** The repository carries the
  code, manifests, configs and tests; `make demo`/`make control` write the
  reports under `outputs/`, which is git-ignored.

It is **not** a claim that every QPO candidate is real, an automatic
discovery engine, or a substitute for a publication-grade timing analysis.
Read [`docs/CAVEAT_MATRIX.md`](docs/CAVEAT_MATRIX.md) before quoting a number.

## Quick start (no downloads)

```bash
git clone https://github.com/onurcatmabacak/TimingAnalysis_ThirdPartyLibraries.git
cd TimingAnalysis_ThirdPartyLibraries

uv venv .venv
uv pip install --python .venv/bin/python -r requirements.txt

# 0. build the light container images (qpo/base + 24 tool images);
#    the official HEASoft image (~12.5 GB) is on-demand only (docs/CI.md)
make images

# 1. simulate a 20 ks X-ray light curve with a 1.5 Hz QPO (rms 15%, Q=8)
python pipeline/simulate.py --key SYNTH_QPO_X-ray --duration 20000 --dt 0.1 \
    --qpo-freq 1.5 --qpo-rms 0.15 --qpo-q 8 --red-rms 0.0 --seed 7

# 2. turn it into the canonical product and ask which methods are valid
python pipeline/prepare_inputs.py --source SYNTH_QPO_X-ray --force
python pipeline/plan_analysis.py --source SYNTH_QPO_X-ray

# 3. run the planner's choice, compare, score and report
python pipeline/run_tools.py --source SYNTH_QPO_X-ray --auto --jobs 2
python pipeline/collect_results.py
python pipeline/compare_qpo_tools.py --source SYNTH_QPO_X-ray
python pipeline/score_fits.py --source SYNTH_QPO_X-ray
python pipeline/make_report.py --source SYNTH_QPO_X-ray
```

Open `outputs/report/SYNTH_QPO_X-ray/report.html`.

The same sequence is `make images && make demo`.  Docker is required.

## If you only have a FITS file

```bash
python pipeline/analyze.py --fits /path/to/product.fits --jobs 2
```

It inspects the file (event list vs light curve, band, mission, time unit),
writes the source manifest, prepares the canonical product, asks the planner
which methods are valid, runs them in Docker, compares, computes upper limits
and writes `outputs/report/<key>/report.html`.  Use `--dry-run` to see the
inferred manifest without running anything.

## How it works

```text
raw FITS (event list or light curve)
        │
        ▼
pipeline/ingest.py        GTIs, energy band, binning, barycentre (optional)
        │
        ▼
work/prepared/<key>/      lightcurve.fits + product.json (sampling, gaps, band)
        │
        ▼
pipeline/plan_analysis.py band × sampling × object class × availability
        │
        ├── Fourier PDS ............ pds_lorentz, stingray_pds, stingray_dynamical
        ├── Periodograms ........... astropy_lsp, pyastronomy_glsp, pdm_phase
        ├── Wavelets ............... wwz_libwwz, wavelet_morlet
        ├── GP ..................... gp_celerite
        ├── Bayesian evidence ...... bayes_lorentz
        └── Decomposition .......... emd_hht, vmd_qpo
        │
        ▼
outputs/<tool>/<key>/qpo_summary.json   (one schema for every method)
        │
        ▼
collect → compare → score → report
```

The canonical data layout is deliberately boring:

```text
inputs/<source_key>/source.json     # metadata, file roles, ingest options
inputs/<source_key>/raw/            # one unmodified raw product (not committed)
work/prepared/<source_key>/         # generated lightcurve.fits + product.json
outputs/<tool>/<source_key>/        # qpo_summary.json, tables, figures, run.json
outputs/comparison/<source_key>/    # cross-tool consensus and disagreements
outputs/scores/<source_key>/        # injection-recovery scores
outputs/report/<source_key>/        # HTML + Markdown report
```

## Tool matrix

### Runnable Docker images

| tool | family | bands | sampling | significance | licence |
|---|---|---|---|---|---|
| `pds_lorentz` | Fourier PDS | all | regular | likelihood ratio + ΔBIC | BSD-3 (this repo) |
| `stingray_pds` | Fourier PDS | all | regular/events | likelihood ratio + ΔBIC | MIT |
| `stingray_dynamical` | time–frequency | X-ray/γ | regular/events | cell z-score (diagnostic) | MIT |
| `hendrics_pds` | HENfspec PDS | X-ray | regular/events | likelihood ratio + ΔBIC | BSD-3 |
| `xronos_pds` | XRONOS powspec PDS | X-ray/γ | regular/events | likelihood ratio + ΔBIC | HEASoft/XRONOS (NASA) |
| `astropy_lsp` | Lomb-Scargle | all | uneven | Baluev FAP + bootstrap | BSD-3 |
| `pyastronomy_glsp` | GLSP | optical/radio/γ | uneven | analytic FAP | MIT |
| `wwz_libwwz` | WWZ | optical/radio/γ | uneven | χ² + trial factor | Apache-2.0 |
| `wavelet_morlet` | Morlet CWT | all | both | smooth-PSD Monte Carlo | MIT |
| `pdm_phase` | PDM | optical/radio/X-ray | uneven | shuffle bootstrap | BSD-3 (this repo) |
| `gp_celerite` | Gaussian process | all | uneven | ΔlnL + ΔBIC | MIT |
| `bayes_lorentz` | nested sampling | X-ray/γ/optical | regular | Bayes factor | MIT |
| `emd_hht` | EMD/HHT | all | both | Monte Carlo IMF variance | Apache-2.0 |
| `vmd_qpo` | VMD | X-ray/γ/optical | both | Monte Carlo mode proximity | BSD-3 (this repo) |
| `vmd4qpo` | improved VMD | X-ray/γ/optical | both | PDS-prefit + IMF variance | GPL-3.0 upstream |
| `phase_resolved` | phase-resolved | X-ray/γ | events | χ² sinusoid vs constant | BSD-3 (this repo) |
| `multiband_timing` | coherence/lag | multi | both | Welch coherence + shift null | BSD-3 (this repo) |
| `spectral_timing` | rms/covariance/lag | X-ray/γ | events | diagnostic | BSD-3 (this repo) |
| `spectral_fit` | RMF/ARF forward fit | X-ray/γ | events | phase-curve χ² | BSD-3 (this repo) |
| `xspec_fit` | XSPEC spectral fit | X-ray | events | C-statistic / χ² (fit only) | HEASoft/XSPEC (NASA) |
| `badmet` | black-hole mass | X-ray/optical/radio | both | MCMC posterior | MIT (upstream) |
| `archival_timing` | kHz-QPO explorer | X-ray/γ | events | multi-Lorentzian ΔBIC | BSD-3 (this repo) |
| `qpo_estimation` | Whittle + bilby | all | regular/events | Bayes factor | MIT |
| `qpoml` | ML classifier | X-ray | regular/events | classifier probability | not declared |
| `pylcsim` | simulation | X-ray | regular/events | n/a | MIT |

### Built but not run on light curves

`maltpynt_pds` (MaLTPyNT 2.0.1) **is** built as `qpo/maltpynt_pds` and was
tested on a NuSTAR event file (60002046002: 5.0 Hz, ΔBIC 459); it needs a
NuSTAR CALDB mount and an event file, so it never runs on a light curve.
`powspec` is the XRONOS PDS task (containerised as `qpo/xronos_pds` on the
official `heasoft:v6.37.1` image, not an XSPEC command); the response-aware
alternative is `qpo/spectral_fit`, and `qpo/xspec_fit` runs the real XSPEC
fitter (PyXspec) on a PHA plus response in the same official image, so it never
runs on a light curve.  The retired XSPEC periodogram placeholder has been
removed (U34 records the resolution).  Every registry entry now has a
`Tools/<name>/Dockerfile`.
Removed codes are
listed in [`docs/UNRESOLVED_ITEMS.md`](docs/UNRESOLVED_ITEMS.md).  See
[`docs/TOOL_MATRIX.md`](docs/TOOL_MATRIX.md) and
[`docs/HEAVY_TOOLS.md`](docs/HEAVY_TOOLS.md).

## What "best fit" means here

The comparator does not average tool outputs into a false precision.  It:

1. applies the same detection threshold (3σ or log Bayes factor ≥ 5) to every
   tool, while respecting each tool's own model comparison;
2. clusters reported frequencies in units of the resolution `1/T`;
3. requires **at least two independent method families** before calling a
   consensus;
4. reports the **highest-evidence member** of that cluster as the best fit, and
   the spread across tools as a systematic uncertainty;
5. lists every tool that disagrees, with its frequency and method family.

The demo injects a 1.500 Hz QPO and compares all valid methods; run
`make demo` to generate the report and `make control` for the pure-noise
control.  Results are generated locally and are not committed to the
repository.

## Supported bands and objects

| band | typical data | methods that are valid |
|---|---|---|
| X-ray | NICER/XMM/NuSTAR/RXTE event lists or light curves | PDS (reference, Stingray, XRONOS), dynamical PDS, Bayes, GP, XSPEC |
| gamma-ray | Fermi-LAT weekly/monthly light curves, GRB prompt | LSP, WWZ, GP, PDS for continuous data |
| optical/UV | TESS/Kepler, ground-based monitoring | LSP, WWZ, GP, PDM |
| IR | WISE/Spitzer monitoring | LSP, WWZ, GP |
| radio/sub-mm | OVRO/Metsähovi/ALMA light curves | LSP, WWZ, GP, PDS for regular sampling |

Object classes in the planner and catalogue: `agn`, `bh_lmxb`, `ns_lmxb`,
`hmxb`, `ulx`, `hlx`, `grb`.  See
[`docs/OBJECT_CLASSES.md`](docs/OBJECT_CLASSES.md) for expected timescales and
per-class caveats.

## Optional research sidecar

The deterministic pipeline is the authority for measurements.  For method
derivations, literature audits and adversarial review, the repository includes
an optional [physics-intern](research/README.md) wrapper.  It runs in its own
workspace and never writes into `outputs/`; the committed
[`docs/research/physics_intern_audit.md`](docs/research/physics_intern_audit.md)
is a research plan, and the final deepseek-flash answer is
[`docs/research/physics_intern_production_answer.md`](docs/research/physics_intern_production_answer.md).
The earlier [`docs/research/physics_intern_answer.md`](docs/research/physics_intern_answer.md)
and [`docs/PHYSICS_INTERN.md`](docs/PHYSICS_INTERN.md) /
[`docs/PHYSICS_INTERN_MERGED.md`](docs/PHYSICS_INTERN_MERGED.md) notes are
archived alongside them.  All are labelled as research notes, not results.

## Data policy

No observations are shipped.  `inputs/` contains only source manifests and a
public-source catalogue; `outputs/` contains the analysis products.  Raw and
generated products are git-ignored.  The synthetic sources are reproducible
from `pipeline/simulate.py` with a fixed seed.

## Documentation

| document | contents |
|---|---|
| [`GETTING_STARTED.md`](docs/GETTING_STARTED.md) | 2-minute tour, first real FITS file, troubleshooting |
| [`TOOL_MATRIX.md`](docs/TOOL_MATRIX.md) | every tool, band suitability, licences, parallelisation, evidence |
| [`DATASETS.md`](docs/DATASETS.md) | archives, 29-source catalogue, ingestion recipes |
| [`QPO_METHODS.md`](docs/QPO_METHODS.md) | method families, significance, red noise, stationarity |
| [`OBJECT_CLASSES.md`](docs/OBJECT_CLASSES.md) | AGN/BH/NS/HMXB/ULX/HLX/GRB expectations |
| [`OUTPUT_SCHEMA.md`](docs/OUTPUT_SCHEMA.md) | the `qpo_summary.json` contract |
| [`REPO_LAYOUT.md`](docs/REPO_LAYOUT.md) | directories and file roles |
| [`CAVEAT_MATRIX.md`](docs/CAVEAT_MATRIX.md) | per-tool and global limitations |
| [`LITERATURE_COVERAGE.md`](docs/LITERATURE_COVERAGE.md) | what is covered, what is missing |
| [`ARCHIVAL_SURVEY.md`](docs/ARCHIVAL_SURVEY.md) | RXTE archival survey, rebuilt catalogue and XRONOS survey |
| [`ARCHIVAL_TIMING.md`](docs/ARCHIVAL_TIMING.md) | archival event-list timing (kHz-QPO explorer) |
| [`XRONOS_SURVEY_STATISTICS.md`](docs/XRONOS_SURVEY_STATISTICS.md) | XRONOS survey trials, scan-max null and funnel |
| [`VETTING.md`](docs/VETTING.md) | energy-coherence vetting of survey detections |
| [`PAPER_METHODS.md`](docs/PAPER_METHODS.md) | methods mapped to the literature papers they follow |
| [`U38_BROAD_TRANSIENT.md`](docs/U38_BROAD_TRANSIENT.md) | U38 4U 1636-53 844 Hz candidate: scan-max re-analysis and withdrawal |
| [`HEAVY_TOOLS.md`](docs/HEAVY_TOOLS.md) | HENDRICS/XSPEC/MaLTPyNT recipes and removed codes |
| [`UPPER_LIMITS.md`](docs/UPPER_LIMITS.md) | 90% limits for non-detections |
| [`ENERGY_CALIBRATION.md`](docs/ENERGY_CALIBRATION.md) | PI→keV, time units, GTIs |
| [`PHASE_RESOLVED.md`](docs/PHASE_RESOLVED.md) | phase-resolved spectral timing |
| [`MULTIBAND.md`](docs/MULTIBAND.md) | cross-band coherence and lag |
| [`SPECTRAL_TIMING.md`](docs/SPECTRAL_TIMING.md) | rms/covariance/lag and phase-resolved PHA |
| [`LITERATURE_2021_2026.md`](docs/LITERATURE_2021_2026.md) | recent methods and what is implemented |
| [`BAND_METHODS.md`](docs/BAND_METHODS.md) | Lomb-Scargle vs PDS, window systematics, real TESS cases |
| [`ROADMAP.md`](docs/ROADMAP.md) | next tools, data and validation work |
| [`UNRESOLVED_ITEMS.md`](docs/UNRESOLVED_ITEMS.md) | open problems, removed codes, and the container acceptance test |
| [`AQL_BURST.md`](docs/AQL_BURST.md) | Aql X-1 1997-03-01 burst QPO: public-data recovery (U37) and the `outputs/aql_burst/` evidence product |
| [`EDF_ACCESS.md`](docs/EDF_ACCESS.md) | U37: FS3f decode, 549 Hz NCO, EDF availability, 813→776 Hz recovery (PRE ≈7σ, POST ≈4σ) |
| [`HEASOFT_INSTALL.md`](docs/HEASOFT_INSTALL.md) | HEASoft 6.37.1 / XRONOS 6.0 / XSPEC 13.0.1: container image, verification, native install |
| [`DOCKER_ARCHITECTURE.md`](docs/DOCKER_ARCHITECTURE.md) | base → HEASoft → per-tool layers, PHA/CALDB definitions |
| [`CI.md`](docs/CI.md) | push CI policy, docker acceptance sequence, on-demand HEASoft image, troubleshooting |
| [`RELEASING.md`](docs/RELEASING.md) | deterministic text-only release bundle, manifest and checksums |
| [`PHYSICS_INTERN.md`](docs/PHYSICS_INTERN.md) | optional physics-intern sidecar notes |
| [`PHYSICS_INTERN_MERGED.md`](docs/PHYSICS_INTERN_MERGED.md) | merged physics-intern transcript (research note) |
| [`research/README.md`](research/README.md) | optional physics-intern sidecar for method audits |

## Tests and validation

```bash
python -m pytest -q                     # unit + end-to-end smoke tests
python pipeline/validate_outputs.py    # JSON-schema + physics sanity
python pipeline/audit_repo.py          # layout, registry wiring, data hygiene
python pipeline/build_output_manifest.py
```

## Continuous integration

GitHub Actions (`.github/workflows/ci.yml`) runs on every push and pull
request:

- **quality** — ruff, `compileall`, pytest + coverage (`--cov-fail-under=40`;
  clean-checkout floor 41.4 % on 2026-12-14), repository audit,
  docs/registry drift check and output-schema validation;
- **docker** — builds `qpo/base` plus the 24 **light** tool images and runs the
  full synthetic acceptance sequence (`smoke_test.py`, `demo`, `control`,
  `phase`, `spectral-fit`, `verify-badmet`, `verify-archival`, `multiband`,
  `verify-multiband`, `validate_outputs.py`, image digests).

Push CI deliberately **does not build the HEASoft layer**: the canonical image
is the official NASA/HEASARC build (`heasoft:v6.37.1`, official figure
~12.5 GB / 7.81 GB measured, 45-140 min - 138.7 min observed on the final
rebuild, 118 min on the earlier one,
`Tools/heasoft/build_official.sh`), which exceeds a GitHub-hosted runner's
disk/time budget.  `qpo/xronos_pds` and `qpo/xspec_fit` are skipped accordingly
and the acceptance sequence above does not need them.  Build the official image
on demand with the manual *HEASoft official image (on demand)* workflow
(`.github/workflows/heasoft-image.yml`), `make heasoft-official`, or
`bash Tools/heasoft/build_official.sh`; then
`bash pipeline/runners/build_images.sh xronos_pds xspec_fit`.

See [`docs/CI.md`](docs/CI.md) for the exact step list, local reproduction
commands and the failure history (runner disk exhaustion and the `make phase`
rebuild bug).

**What CI cannot test:** Docker-dependent tool adapters run only in the
`docker` job (light images; the HEASoft children `qpo/xronos_pds`/`qpo/xspec_fit`
are never built on push), and the real archival data (`work/multiscale/` events
and the 1,556 `outputs/` envelopes) are git-ignored and absent from a clean
checkout.  On CI `validate_outputs.py` validates only the synthetic products it
creates, and the product-consistency checks in `check_docs.py` are conditional
on `outputs/` existing.  The science path is exercised without Docker by
`tests/test_science_integration.py`; see [`docs/CI.md`](docs/CI.md).

## Licence and citation

Code in this repository is BSD-3-Clause.  Third-party tools keep their own
licences; see [`docs/TOOL_MATRIX.md`](docs/TOOL_MATRIX.md) and `CITATION.cff`.
