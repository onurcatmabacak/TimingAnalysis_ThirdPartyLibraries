# HEASoft 6.37.1 — the OFFICIAL NASA/HEASARC Docker image (built on demand)

Status: **official image, built on demand, not part of the default CI image job.**
There is no HEASoft Dockerfile in this repository and no HEASoft binary/archive
is committed: [HEASARC](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/)
publish the Docker build kit and the source, and
[`build_official.sh`](build_official.sh) pins both and runs their build.

## What the image is

`heasoft:v6.37.1` is the **official** HEASoft Docker image documented at
<https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/docker.html>:
the complete HEASoft distribution (XRONOS 6.0, XSPEC, FTOOLS, …) compiled from
source inside `ubuntu:26.04` and installed under `/opt/heasoft`.

| | value |
|---|---|
| image | `heasoft:v6.37.1` |
| size | **7.81 GB** measured (7,807,335,653 B; 12.5 GB official HEASARC figure); recorded in `work/heasoft_official/official_image_info.txt` |
| build time | **138.7 min** measured (earlier build 118 min): source download (13.6-30 min depending on mirror) + serial `make` on 8 cores |
| `HEADAS` | `/opt/heasoft` |
| task binaries | `/opt/heasoft/bin/{powspec,xspec,fversion,…}` |
| Python | Ubuntu `python3` + `numpy`, `scipy`, `astropy`, `matplotlib` (installed by the official Dockerfile) |
| default CMD | `fversion` |
| user in the image | `heasoft` (system user created by the official Dockerfile) |

## Provenance (pinned)

| | value |
|---|---|
| instructions | <https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/docker.html> |
| pinned build kit | `https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/heasoft-6.37.1docker1.05.tar` |
| build-kit sha256 | `1f7c2ca3c791e60c890037ce6443870c63b640fa6fd65c89cb82ce77abe5ccd0` |
| source fetched by the official Dockerfile | `https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/lheasoft6.37.1/heasoft-6.37.1src.tar.gz` |
| source size / upstream md5 | 960,412,389 B / `b012d7b5ee7604ed712eca8d5d146f47` |

The 30 kB build kit contains HEASARC's own `Dockerfile`, `Makefile`, `README`
and `ChangeLog`.  Its `Dockerfile` downloads the source tarball above, then runs
`./configure --prefix=/opt/heasoft … && make && make install`; the kit's
`Makefile` target `image` is exactly

```text
docker build --network=host --build-arg version=6.37.1 -t heasoft:v6.37.1 .
```

## Build

Requirements: Docker usable as the current user (no sudo needed), network access
to `heasarc.gsfc.nasa.gov`, **≥ 25 GB free disk** (12.5 GB official figure /
7.81 GB measured image + build cache peaking at ~25 GB).

```bash
bash Tools/heasoft/build_official.sh          # idempotent: skips if the image exists
FORCE=1 bash Tools/heasoft/build_official.sh  # rebuild from scratch
```

The script downloads + sha256-verifies the pinned kit into the gitignored
`work/heasoft_official/`, unpacks it, runs the official `docker build`
detached-friendly with a log (`work/heasoft_official/build.log`), then verifies
`$HEADAS`, `powspec`, `xspec` and the Python stack inside the image and records
the image digest/size in `work/heasoft_official/official_image_info.txt`.

⚠️ The official build runs `make` **serially** — budget 45–140 min (118 and
138.7 min observed).  A finished
build keeps the raw log (the build itself may print a "log limit of 2 MiB has
been reached" notice; that is normal and not an error).

Children ([`Tools/xronos_pds/Dockerfile`](../xronos_pds/Dockerfile) and
[`Tools/xspec_fit/Dockerfile`](../xspec_fit/Dockerfile)) are
`FROM heasoft:v6.37.1` and add no HEASoft reinstall:

```bash
bash pipeline/runners/build_images.sh xronos_pds   # needs heasoft:v6.37.1 to exist
# or: docker build -f Tools/xronos_pds/Dockerfile -t qpo/xronos_pds:latest .
```

## Verification

```bash
docker run --rm heasoft:v6.37.1 bash -lc '
  echo "$HEADAS"; command -v powspec xspec; python3 --version; pip --version
  printf "exit\n" | xspec 2>&1 | grep -m1 "XSPEC version"
  printf "\n" | powspec 2>&1 | grep -m1 powspec
'
docker image inspect heasoft:v6.37.1 --format 'id={{.Id}} size={{.Size}}'
```

The XRONOS PDS path is exercised end-to-end by the repository's
`qpo/xronos_pds` image (see [`Tools/xronos_pds/README.md`](../xronos_pds/README.md)
and docs/HEASOFT_INSTALL.md): on `work/heasoft/real_lc.fits` it recovers the
known 4U 1728-34 QPO at ~838.8 Hz with ΔBIC > 250 under `--network none`.

## CI policy

The 12.5 GB image and the `qpo/xronos_pds` and `qpo/xspec_fit` children are **not** built by the
default image job or by push CI: downloading ~1 GB from HEASARC plus a
source compile is neither fast nor reliable on a shared runner.  Default CI
builds `qpo/base` and the light tool images only.  The image is built:

* locally on demand (`Tools/heasoft/build_official.sh`), or
* by the manual `workflow_dispatch` GitHub Actions job
  (`.github/workflows/heasoft-image.yml`, 240 min timeout, disk cleanup).

## Upgrading HEASoft

1. Fetch the new official kit URL from the HEASARC Docker page / release
   directory and its sha256.
2. Update `HEASOFT_DOCKER_TARBALL_URL`, `HEASOFT_DOCKER_TARBALL_SHA256` and
   `VERSION` in `build_official.sh`, plus the expected `FROM` tag in
   `Tools/xronos_pds/Dockerfile` (the official image tag is `heasoft:v<version>`,
   e.g. `heasoft:v6.38`).
3. `FORCE=1 bash Tools/heasoft/build_official.sh` and rebuild
   `qpo/xronos_pds`; re-run the adapter e2e.

## History / removed paths

An earlier iteration installed HEASoft from the HEASARC **conda** channel with
micromamba and packaged it as a custom `qpo/heasoft:latest` (6.18 GB).  That
Dockerfile and image have been removed; the official image above replaces them,
with no conda/micromamba step anywhere.  The native micromamba install recorded
in docs/HEASOFT_INSTALL.md is kept only as a historical local convenience for
interactive XSPEC work and is not used by the pipeline or the images.
