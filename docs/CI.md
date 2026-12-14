# Continuous integration

The default CI is **`.github/workflows/ci.yml`**, triggered on every push and
pull request (and manually via *Run workflow*).  It has two jobs and must stay
green on `master`:

| job | runs on | what it does |
|---|---|---|
| `quality` | ubuntu-latest | ruff, compileall, pytest + coverage, audit_repo, check_docs, validate_outputs; uploads `coverage.xml` |
| `docker` | ubuntu-latest, after `quality` | builds the **light** image stack, then runs the full synthetic acceptance sequence: `smoke_test.py`, `demo`, `control`, `phase`, `spectral-fit`, `verify-badmet`, `verify-archival`, `multiband`, `verify-multiband`, `validate_outputs.py`, `record_image_digests.sh`; finally builds and uploads the text-only release bundle (`qpo-analysis-release`) |

### Coverage gate and what push CI cannot test

The `quality` job enforces `pytest --cov=pipeline --cov=Tools --cov-fail-under=40`.
On a clean CI-like checkout (no `outputs/`, `work/`, `dist/`, or image digests;
325 passing tests, 2 output-dependent skips) the measured floor on 2026-12-14
was **41.4 %** statement coverage, up from **37.9 %** before the Wave-4
synthetic science-path test (`tests/test_science_integration.py`); the gate is
set at 40 %, just below the measured floor.  The Wave-4 additions cover the
`check_docs` enforcement (link resolution, digest sets, banned stale strings,
product numbers), the release-bundle determinism/dirty-flag logic, the XRONOS
resume provenance and container cleanup, and the synthetic events -> GTI
binning -> PDS -> fit -> vetting -> null arithmetic path without Docker.

**What push CI cannot test, and why:**

1. **Docker-dependent code.**  Every tool adapter runs only inside
   `qpo/<tool>:latest`; the `quality` job imports the host-side helpers but
   never executes a container.  The separate `docker` job builds the 24 light
   images and runs the synthetic acceptance sequence (`demo`, `control`,
   `phase`, `spectral-fit`, `verify-*`, `multiband`).  The two HEASoft children
   (`qpo/xronos_pds`, `qpo/xspec_fit`) and the official `heasoft:v6.37.1` image
   are never built in push CI (12.5 GB / 7.81 GB measured, 138.7 min observed;
   see below); they are exercised by the manual `heasoft-image.yml` workflow
   or locally.
2. **Real archival data.**  The 1,139 RXTE event files under `work/multiscale/`
   and the 1,556 generated `qpo_summary.json` envelopes under `outputs/` are
   git-ignored and absent from a clean checkout.  Consequently
   `pipeline/validate_outputs.py` has 0 results to validate on CI (the
   `docker` job creates synthetic ones), `tests/test_schema.py` skips the
   existing-envelope check, and the product-consistency checks in
   `pipeline/check_docs.py` (catalogue, XRONOS comparison, null, vetting,
   track, U38 numbers) are skipped.  The archival survey, null calibration,
   vetting, track and U38 products are therefore validated on the machine that
   produced them, not by push CI.
3. **Heavy real-data fits.**  The 3C 120 XSPEC analysis, the U38 scan-max
   permutation null and the full survey null need the generated products and
   the HEASoft image; CI only checks the code paths and documentation that
   quote them.

## Policy: push CI builds the light stack only

The `docker` job sets **`SKIP_HEASOFT=1`**.  Consequently:

- it builds `qpo/base` plus the 24 **light** tool images (25 `qpo/*` images in total);
- it **never** builds the HEASoft-backed layers: not the custom `qpo/heasoft`
  layer (superseded by the official image), not `qpo/xronos_pds` and not
  `qpo/xspec_fit`;
- the HEASoft image is not requested by the acceptance sequence: `smoke_test.py`
  has its own image list (no XRONOS), `demo` uses the planner (which excludes
  tools whose image is missing, with a reason), `control` and `phase` pass
  explicit tool lists that do not contain `xronos_pds`;
- a guard step asserts that `qpo/xronos_pds:latest`, `qpo/xspec_fit:latest` and
  `heasoft:v6.37.1` are absent, so the policy cannot silently regress.

### Why the HEASoft layer is not in push CI

The canonical HEASoft image is the **official NASA/HEASARC build**,
`heasoft:v6.37.1`, produced by `Tools/heasoft/build_official.sh`: it compiles
HEASoft 6.37.1 (XRONOS 6.0 + XSPEC 13.0.1) from the pinned upstream source and
is **~12.5 GB** by the official HEASARC figure (7.81 GB measured on Docker 29
for the 2026-12-01 build); the build takes **45-140 min** (138.7 min observed;
an earlier build took 118 min) and
needs ~25 GB free disk (the ~12.5 GB image plus a build cache that peaks at
~25 GB) plus network access to `heasarc.gsfc.nasa.gov`.  A GitHub-hosted runner has neither
the disk nor the time budget.  `qpo/xronos_pds` and `qpo/xspec_fit` are thin
child images of it, so they are equally impossible on push.

This was not theoretical.  Evidence from the Actions history:

- runs **46536986509**, **46537637182**, **46537748283** and **46539473164**
  (the four runs after the custom `qpo/heasoft` layer was added) failed in the
  `docker` job at the `make ... images` step; the job annotations are
  `System.IO.IOException: No space left on device` from the runner itself, the
  step is left `in_progress`, and no step logs were uploaded (`gh run view
  --job <id> --log` → `log not found`).  The runner died from disk exhaustion.
- run **46378633023** failed at `make phase` (docker job step 10) even though
  `images`, `smoke_test`, `demo` and `control` had passed.  Two causes were
  found and fixed:
  1. the `images` recipe in the `Makefile` used bash-only `[[ ... ]]`, but make
     runs recipes through `/bin/sh` (dash on Ubuntu): every invocation printed
     `/bin/sh: 1: [[: not found`, the "images already present" guard never
     fired, and **every** target that depends on `images` (`demo`, `control`,
     `phase`, `spectral-fit`, the verify targets, `multiband`, ...) re-ran the
     whole build.  Under disk pressure the build cache was evicted and the
     rebuilds re-downloaded packages until the runner hit
     `ERROR: Could not install packages due to an OSError: [Errno 28] No space
     left on device` in `make: *** [Makefile:36: images] Error 1`;
  2. the guard is now POSIX (`[ ... ]`), so later targets reuse the images
     built by the first step instead of rebuilding all 25 of them.

### Building the official HEASoft image on demand

Manual GitHub workflow: **`.github/workflows/heasoft-image.yml`**
(*Actions → HEASoft official image (on demand) → Run workflow*).  It removes
unused preinstalled SDKs, runs `bash Tools/heasoft/build_official.sh` with a
240-minute timeout, verifies `heasoft:v6.37.1`, and optionally builds
`qpo/xronos_pds:latest`.  It is deliberately `workflow_dispatch`-only: it is
**never** part of push CI.

Dispatch it with **`dry_run: true`** to test the manual path in under five
minutes: the workflow then runs only
`bash Tools/heasoft/build_official.sh --preflight`, which checks Docker, free
disk (>= 25 GB), `HEAD` and the sha256 of the pinned build-kit URL, tcsh
detection and the assertion that the official `make -e SHELL=/bin/sh -n image`
recipe equals the explicit `docker build` argv.  It builds no image and
therefore exercises the same checks a real dispatch would hit before the
138.7-minute compile.

Local equivalent (the canonical path; the script is idempotent and cached):

```bash
bash Tools/heasoft/build_official.sh        # heasoft:v6.37.1 (~12.5 GB official / 7.81 GB measured; 138.7 min observed)
bash pipeline/runners/build_images.sh xronos_pds xspec_fit
# optional end-to-end check on a real light curve
bash pipeline/runners/run_tool_docker.sh xronos_pds \
  --lc work/heasoft/real_lc.fits --out outputs/xronos_pds/TEST_OFFICIAL \
  --config configs/xronos_pds/default.json
```

`bash pipeline/runners/build_images.sh heasoft` also calls the official script
(kept for the manual path); the default `build_images.sh` invocation never does.

Measured reference build (2026-12-01, Docker 29.10.1):

- `heasoft:v6.37.1` id `sha256:d5d5862a...`, `docker image inspect .Size`
  7,807,335,653 B (7.81 GB; the HEASARC page quotes ~12.5 GB, so size any disk
  guard on the larger figure);
- build wall time **138.7 min** on the final rebuild (earlier build 118 min;
  the 960,412,389 B source download alone took 13.6-30 min), which is why the
  manual workflow uses `timeout-minutes: 240`;
- `qpo/xronos_pds:latest` rebuilt FROM it (id `sha256:af771e7a...`,
  7,807,388,930 B) and `qpo/xspec_fit:latest` (id `sha256:2344d523...`,
  7,807,958,387 B); the XRONOS
  e2e on `work/heasoft/real_lc.fits` under `--network none` returns
  f0 = 838.799 ± 0.613 Hz, Q ≈ 59.2, rms 4.60 %, ΔBIC = 252.13 (16.35σ).

### Release bundle from CI

The last steps of the `docker` job (after `record_image_digests.sh`) build the
text-only release bundle:

```bash
make PYTHON=python RUFF=ruff release-bundle
```

`make release-bundle` calls `pipeline/runners/make_release_bundle.sh`; it runs
only when `outputs/*/*/qpo_summary.json` exists (`find … -print -quit`), writes
`MANIFEST.json` + `SHA256SUMS` inside a deterministic archive, verifies the
checksums and the archive listing itself, and fails the step on a mismatch.
The `qpo-analysis-release` artifact is uploaded with `if: always()`, so a run
whose earlier acceptance step failed still publishes the products it produced.
Building and verifying a bundle by hand, and creating a GitHub release with
`gh release create`, are documented in [`RELEASING.md`](RELEASING.md).

## Reproducing the CI `docker` job locally

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# 1. light image stack, exactly as CI builds it
SKIP_HEASOFT=1 make PYTHON=python RUFF=ruff images
docker images --format '{{.Repository}}:{{.Tag}} {{.Size}}' | grep '^qpo/'
#    expected: qpo/base + 24 light tool images, no qpo/xronos_pds and no qpo/xspec_fit

# 2. the acceptance sequence, in the same order CI runs it
python pipeline/smoke_test.py
make PYTHON=python RUFF=ruff demo
make PYTHON=python RUFF=ruff control
make PYTHON=python RUFF=ruff phase
make PYTHON=python RUFF=ruff spectral-fit
make PYTHON=python RUFF=ruff verify-badmet
make PYTHON=python RUFF=ruff verify-archival
make PYTHON=python RUFF=ruff multiband
make PYTHON=python RUFF=ruff verify-multiband
python pipeline/validate_outputs.py
bash pipeline/runners/record_image_digests.sh
```

The `quality` job is reproduced with:

```bash
pip install -r requirements.txt -r requirements-dev.txt
ruff check pipeline Tools tests
python -m compileall -q pipeline Tools
python -m pytest --cov=pipeline --cov=Tools --cov-report=term
python pipeline/audit_repo.py
python pipeline/check_docs.py
python pipeline/validate_outputs.py
```

## Troubleshooting

| symptom | cause / fix |
|---|---|
| `docker` job dies with `No space left on device`, step stays `in_progress`, `gh run view --job <id> --log` says `log not found` | runner disk exhausted (classic sign: `##[warning]`/annotations on the job, no step log). Check whether a heavy image slipped into push CI: `grep -n SKIP_HEASOFT .github/workflows/ci.yml`; the guard step should fail before the acceptance sequence. |
| `/bin/sh: 1: [[: not found` in `make images` / `make phase` | a Makefile recipe used bash-only syntax; keep recipes POSIX-sh or set `SHELL := /bin/bash` at the top of the Makefile. |
| `make phase` fails inside the `images` prerequisite | the guard did not recognise the already-built images and rebuilt the stack; confirm `[ "${FORCE_IMAGES:-0}" != "1" ]` (POSIX) in the `images` recipe. |
| `qpo/xronos_pds:latest` or `qpo/xspec_fit:latest` is not built locally | expected outside push CI: run `bash Tools/heasoft/build_official.sh` then `bash pipeline/runners/build_images.sh xronos_pds xspec_fit`. |
| `make images` wants to rebuild although images exist | `FORCE_IMAGES=0` (default) and `qpo/base`, `qpo/badmet`, `qpo/spectral_fit` must exist; use `FORCE_IMAGES=1 make images` to force a rebuild. |
