# Docker architecture: base image, tool images, PHA and CALDB

## Why one base image?

The code is identical for every tool: `Tools/`, `pipeline/`, `configs/`,
`schemas/`.  Copying it into 21 child images would duplicate layers and force a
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

`pipeline/runners/build_images.sh` builds base first, then every child.  The
common code lives in one shared layer; a code change rebuilds base once, and the
children only re-use it.

## What is a PHA?

A **PHA** is a *Pulse Height Analyser* spectrum: an OGIP FITS table with columns
such as `CHANNEL`, `COUNTS` or `RATE`, `STAT_ERR`, `EXPOSURE`, plus a response
(`RMF`/`ARF`).  It is a spectrum file, **not an authentication or login**.

XSPEC's `powspec` command needs a validated PHA/response pair.  The available
PyXspec build has no `Powerspectrum` class, and converting an arbitrary light
curve into a physically meaningful PHA is not possible without an instrument
response.  That is why XSPEC remains external rather than being wired to a
fake single-channel spectrum.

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
- Runtime is `--network none`; builds need network for pip/git.
