# Docker architecture: base image, tool images, HEASoft, PHA and CALDB

## Why one base image?

The code is identical for every tool: `Tools/`, `pipeline/`, `configs/`,
`schemas/`.  Copying it into 26 child images would duplicate layers and force a
full rebuild for every source change.  The layout is therefore:

```text
qpo/base:latest
  python:3.12-slim-bookworm
  numpy, scipy, astropy, matplotlib, build-essential
  COPY Tools pipeline configs schemas
  ENV PYTHONPATH=/work QPO_IN_CONTAINER=1
        │
        ├── qpo/pds_lorentz   (+ nothing)
        ├── qpo/stingray_pds  (+ stingray)
        ├── qpo/gp_celerite   (+ celerite2)
        ├── qpo/bayes_lorentz (+ dynesty)
        ├── qpo/hendrics_pds  (+ hendrics)
        ├── qpo/vmd4qpo       (+ upstream clone at pinned commit)
        └── ... one child per tool

heasoft:v6.37.1                        ← the OFFICIAL NASA/HEASARC image (12.5 GB)
  ubuntu:26.04 + HEASoft 6.37.1 / XRONOS 6.0 / XSPEC compiled from source
  HEADAS=/opt/heasoft; python3 + numpy/scipy/astropy from Ubuntu packages
  built on demand by Tools/heasoft/build_official.sh — NOT in the default CI
        │
        ├── qpo/xronos_pds  (FROM heasoft:v6.37.1; + entry point, Python deps)
        └── qpo/xspec_fit   (FROM heasoft:v6.37.1; + entry point, Python deps)
```

A `qpo/base` child Dockerfile is only:

```dockerfile
FROM qpo/base:latest
RUN pip install --no-cache-dir <tool dependency>
ENTRYPOINT ["python", "-m", "Tools.<tool>.run"]
```

`MaLTPyNT is the one deliberate exception`: its pinned 2.0.1 release cannot
build on Python 3.12, so `Tools/maltpynt_pds/Dockerfile` uses Python 3.11 and
installs the upstream package directly; it is event-only and is not part of the
regular light-curve orchestrator.

`pipeline/runners/build_images.sh` builds base first, then every child.  The
common code lives in one shared layer; a code change rebuilds base once, and the
children only re-use it.  The heavy HEASoft image is **not** part of that default
path (see below).

### The official `heasoft:v6.37.1` image

HEASoft (XRONOS 6.0 and XSPEC) is **not** rebuilt from a repository Dockerfile.
The supported runtime is the image NASA/GSFC/HEASARC publish themselves, built
from their pinned Docker build kit:

| | value |
|---|---|
| instructions | <https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/docker.html> |
| build kit (pinned) | `https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/heasoft-6.37.1docker1.05.tar` |
| build-kit sha256 | `1f7c2ca3c791e60c890037ce6443870c63b640fa6fd65c89cb82ce77abe5ccd0` |
| source fetched by the official Dockerfile | `.../lheasoft/lheasoft6.37.1/heasoft-6.37.1src.tar.gz` (960,412,389 B; upstream md5 `b012d7b5ee7604ed712eca8d5d146f47`) |
| base image inside the build | `ubuntu:26.04` |
| install | HEASARC's own `Dockerfile`: `./configure --prefix=/opt/heasoft … && make && make install` (compiled from source) |
| `HEADAS` | `/opt/heasoft` |
| image | `heasoft:v6.37.1`, **12.5 GB** on the image store by the official HEASARC figure; **7,807,335,653 B (7.81 GB)** measured with Docker 29.10.1 (content size 2.57 GB); **138.7 min** build wall on 8 cores (earlier build 118 min), 13.6-30 min of it the 960 MB source download |
| image id | `sha256:d5d5862a7c32c99aeccc5251aae3ae2db2cd973de619455483f6ab62d8c6d2a4` (built locally; no registry push) |
| verified inside | `fversion` 02Sep2026_V6.37.1; `XSPEC version: 13.0.1`; `powspec 1.0 (xronos6.0)`; Python 3.14.4 / numpy 2.3.5 / scipy 1.16.3 / astropy 7.2.0 |
| extra Python | Ubuntu `python3` with `numpy`, `scipy`, `astropy`, `matplotlib` (the official Dockerfile installs the `python3-*` packages) |

The pinned build is wrapped by [`Tools/heasoft/build_official.sh`](../Tools/heasoft/build_official.sh):

```bash
bash Tools/heasoft/build_official.sh                  # download + verify sha256 + docker build
bash pipeline/runners/build_images.sh xronos_pds      # child FROM heasoft:v6.37.1
```

The script is idempotent (an existing image is left alone unless `FORCE=1`),
downloads the 30 kB kit into the gitignored `work/heasoft_official/`, verifies
the pinned sha256, runs the official `docker build --network=host --build-arg
version=6.37.1 -t heasoft:v6.37.1`, and records the local image digest and size
in `work/heasoft_official/official_image_info.txt` (a generated artefact, not
committed).  No HEASoft binary is committed to the repository.

Because of the size and build time the official image is **built on demand
only**.  The default image job (and GitHub Actions CI) builds `qpo/base` and the
light tool images and **skips** `heasoft:v6.37.1`, `qpo/xronos_pds` and
`qpo/xspec_fit`; a manual
heavier job calls `Tools/heasoft/build_official.sh` when that tool is needed.
Upgrading HEASoft means bumping the pinned build-kit URL + sha256 (and the
`version` build-arg) in the script and the `FROM` tag of the child — there is no
conda/micromamba step anywhere in this path.

The official image has two children.  `qpo/xronos_pds` verifies the scientific
Python stack, adds a writable `PFILES` directory, sets
`ENV PYTHONPATH=/work`, `WORKDIR /work` and
`ENTRYPOINT ["python", "-m", "Tools.xronos_pds.run"]`, and runs the XRONOS
`powspec` task as a subprocess inside the image; the QPO fit is the repository's
Python code, not an XSPEC model.  Its image is `qpo/xronos_pds:latest` (id
`sha256:af771e7a701d34746da2e1bc793140751b295c32d927396c1f4505b2b4c2673a`,
7,807,388,930 B); the real-light-curve e2e recovers 838.799 ± 0.613 Hz with
ΔBIC 252.13 under `--network none` (`outputs/xronos_pds/TEST_OFFICIAL`).
`qpo/xspec_fit` is the second child (id
`sha256:2344d5239599e6ffba3888c26bdec6f4079c2e65419f1de01555f13f3571e783`,
7,807,958,387 B) and runs PyXspec/XSPEC on a PHA spectrum plus response; it is
not a light-curve tool.

> History: an earlier iteration packaged HEASoft from the HEASARC **conda**
> channel with micromamba into a custom `qpo/heasoft:latest` (6.18 GB).  That
> image (and the `qpo/xronos_pds:latest` built on it) has been removed: the
> official image is the reproducible, NASA-supported runtime and has no custom
> build logic to maintain.  docs/HEASOFT_INSTALL.md keeps the native-install
> notes as a historical local convenience only.

## What is a PHA?

A **PHA** is a *Pulse Height Analyser* spectrum: an OGIP FITS table with columns
such as `CHANNEL`, `COUNTS` or `RATE`, `STAT_ERR`, `EXPOSURE`, plus a response
(`RMF`/`ARF`).  It is a spectrum file, **not** an authentication or login.

`powspec` is the XRONOS task, now containerised as `qpo/xronos_pds` on the
official `heasoft:v6.37.1` image.  **XSPEC** is containerised too
(`qpo/xspec_fit`): it is a spectral fitter, so it needs a PHA spectrum plus an
RMF/ARF response, and converting an arbitrary light curve or PDS into a
physically meaningful PHA is not possible without an instrument response.
`qpo/xspec_fit` fits a real PHA on the same official image, `qpo/spectral_fit`
covers the response-aware phase-spectrum capability without HEASoft, and
`qpo/xronos_pds` covers the XRONOS PDS, so no XSPEC number is fabricated.

## What is CALDB?

CALDB is the **calibration database**: a public tree of FITS files (gain,
response, effective area, alignment) used by HEASoft/NuSTAR/HENDRICS
reductions.  It is not an API and needs no login.

The event-list path in `qpo/hendrics_pds` accepts a mounted CALDB:

```bash
export QPO_CALDB=/path/to/caldb
python pipeline/run_tools.py --source NUSTAR-x --tools hendrics_pds
```

`run_tool_docker.sh` adds `-v $QPO_CALDB:/caldb:ro -e CALDB=/caldb`.  CALDB is
not shipped because it is a multi-GB, versioned external dataset; the mount is
the reproducible contract.  (The official HEASoft image defaults `CALDB` to the
HEASARC remote URL, which `xronos_pds` never touches and which is unreachable
under `--network none`.)

## Image policy

- Images are local (`qpo/*:latest`); no registry push.
- Image IDs are recorded locally by `pipeline/runners/record_image_digests.sh`;
  they are generated artefacts and are not committed.
- The base tag is not digest-pinned (accepted limitation).
- `heasoft:v6.37.1` is the official NASA/HEASARC image, pinned by the build-kit
  URL + sha256 in `Tools/heasoft/build_official.sh`; it is 12.5 GB and built on
  demand only, never by the default CI image job.
- `qpo/xronos_pds` and `qpo/xspec_fit` are built only where `heasoft:v6.37.1` exists; the default
  loop reports it as skipped otherwise rather than pulling 12.5 GB implicitly.
- Runtime is `--network none`; builds need network for the official HEASoft
  source, pip and git.
