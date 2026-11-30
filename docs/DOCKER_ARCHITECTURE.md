# Docker architecture: base image, tool images, PHA and CALDB

## Why one base image?

The code is identical for every tool: `Tools/`, `pipeline/`, `configs/`,
`schemas/`.  Copying it into 25 child images would duplicate layers and force a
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

qpo/heasoft:latest                     ← the large, rarely changing layer
  HEASoft 6.37.1 / XRONOS 6.0 / XSPEC 13.0.1
  micromamba env in /opt/henv from the HEASARC conda channel
        │
        └── qpo/xronos_pds  (XRONOS powspec PDS adapter, shared Lorentzian fit)
```

A child Dockerfile is only:

```dockerfile
FROM qpo/base:latest
RUN pip install --no-cache-dir <tool dependency>
ENTRYPOINT ["python", "-m", "Tools.<tool>.run"]
```

`MaLTPyNT is the one deliberate exception`: its pinned 2.0.1 release cannot
build on Python 3.12, so `Tools/maltpynt_pds/Dockerfile` uses Python 3.11 and
installs the upstream package directly; it is event-only and is not part of the
regular light-curve orchestrator.

`pipeline/runners/build_images.sh` builds base first, then the HEASoft layer,
then every child.  The common code lives in one shared layer; a code change
rebuilds base once, and the children only re-use it.

### The `qpo/heasoft` layer

HEASoft (XRONOS 6.0 and XSPEC 13.0.1) lives in its own image because it is two
orders of magnitude larger than any pip dependency and changes only when the
upstream release does:

```dockerfile
FROM qpo/base:latest
ARG HEASOFT_VERSION=6.37.1
# micromamba + micromamba create -y -p /opt/henv \
#   -c https://heasarc.gsfc.nasa.gov/FTP/software/conda/ -c conda-forge \
#   heasoft=${HEASOFT_VERSION}
ENV HEADAS=/opt/henv/heasoft ...
```

- build is ~10 min and network-bound (~950 MB from HEASARC + conda-forge);
- 6.18 GB on the image store (3.5 GB of that is the HEASoft environment);
- the build runs the in-image verification (`XSPEC version`,
  `powspec 1.0 (xronos6.0)`) and fails otherwise;
- `bash pipeline/runners/build_images.sh heasoft` builds just this layer and
  `SKIP_HEASOFT=1` skips it for tool-only rebuilds.  Changing `qpo/base`
  invalidates the layer, so rebuild the base rarely and the tools often.

`qpo/xronos_pds` is the first child: it adds only
`ENTRYPOINT ["python", "-m", "Tools.xronos_pds.run"]` and runs the XRONOS
`powspec` task as a subprocess inside the image; the QPO fit is the
repository's Python code, not an XSPEC model.

## What is a PHA?

A **PHA** is a *Pulse Height Analyser* spectrum: an OGIP FITS table with columns
such as `CHANNEL`, `COUNTS` or `RATE`, `STAT_ERR`, `EXPOSURE`, plus a response
(`RMF`/`ARF`).  It is a spectrum file, **not an authentication or login**.

`powspec` is the XRONOS task, now containerised as `qpo/xronos_pds` on the
`qpo/heasoft` layer.  **XSPEC** stays external: it is a spectral fitter, so it
needs a PHA spectrum plus an RMF/ARF response, and converting an arbitrary light
curve or PDS into a physically meaningful PHA is not possible without an
instrument response.  `qpo/spectral_fit` covers the response-aware phase-spectrum
capability and `qpo/xronos_pds` covers the XRONOS PDS, so no XSPEC number is
fabricated.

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
the reproducible contract.

## Image policy

- Images are local (`qpo/*:latest`); no registry push.
- Image IDs are recorded locally by `pipeline/runners/record_image_digests.sh`;
  they are generated artefacts and are not committed.
- The base tag is not digest-pinned (accepted limitation).
- `qpo/heasoft` is rebuilt only through `Tools/heasoft/Dockerfile` (pinned by
  `ARG HEASOFT_VERSION`); it is large and network-bound, so the plain
  `build_images.sh` path caches it and `SKIP_HEASOFT=1` is the tool-only path.
- Runtime is `--network none`; builds need network for pip/git.
