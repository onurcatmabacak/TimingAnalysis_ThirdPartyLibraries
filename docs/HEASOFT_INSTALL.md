# HEASoft 6.37.1 / XRONOS 6.0 / XSPEC 13.0.1 — container-first install and verification

Status: **containerised and verified with the OFFICIAL NASA/HEASARC image**.
The supported, reproducible path is `heasoft:v6.37.1` (§0): the image NASA/GSFC/
HEASARC publish themselves, built on demand from their pinned Docker build kit by
[`Tools/heasoft/build_official.sh`](../Tools/heasoft/build_official.sh) — no
sudo, no system-wide install, no conda.  It is **12.5 GB** by the official size
figure (7.81 GB measured here, see §0), so it is **not** built by the default CI
image job.  The earlier custom `qpo/heasoft` micromamba image has been
**removed**.  A user-level micromamba environment (§1–§12) is kept as a
**historical local convenience only** (that env and `~/bin/micromamba` have since
been deleted from this host); no pipeline result depends on it.  The important
correction stands: **`powspec` is the XRONOS task, not an XSPEC command**.

The container evidence is quoted in §0.  Historical raw evidence for the native
environment is in [`work/heasoft/logs/`](../work/heasoft/logs/).

## 0. Container-first: the OFFICIAL HEASoft image

The supported, reproducible path is the **official NASA/GSFC/HEASARC HEASoft
Docker image** `heasoft:v6.37.1`, built on demand from the pinned HEASARC Docker
build kit by [`Tools/heasoft/build_official.sh`](../Tools/heasoft/build_official.sh)
— no sudo, no system-wide install, no conda.  The image is built in `ubuntu:26.04`
by HEASARC's own `Dockerfile`, which compiles the complete HEASoft source
distribution (XRONOS 6.0, XSPEC 13.0.1, FTOOLS, …) and installs it under
`/opt/heasoft`.  It is **12.5 GB** on the image store by the official HEASARC
figure (Docker 29.10.1 reports 7.81 GB here; budget 12.5 GB plus build cache), so
it is **built on demand** and is **not** part of the default CI image job or the
`build_images.sh` default loop.  The previous custom micromamba image
(`qpo/heasoft:latest`, 6.18 GB) has been **removed**.

```bash
bash Tools/heasoft/build_official.sh                  # pinned download + sha256 + official build (45–120 min)
bash pipeline/runners/build_images.sh xronos_pds      # needs heasoft:v6.37.1; instant child
# or directly:
docker build -f Tools/xronos_pds/Dockerfile -t qpo/xronos_pds:latest .
```

| | value |
|---|---|
| provenance | <https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/docker.html> |
| pinned build kit | `https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/heasoft-6.37.1docker1.05.tar` (30,720 B) |
| build-kit sha256 | `1f7c2ca3c791e60c890037ce6443870c63b640fa6fd65c89cb82ce77abe5ccd0` |
| source fetched by the official Dockerfile | `.../lheasoft/lheasoft6.37.1/heasoft-6.37.1src.tar.gz` (960,412,389 B; upstream md5 `b012d7b5ee7604ed712eca8d5d146f47`) |
| base image inside the build | `ubuntu:26.04` |
| install | HEASARC's own `Dockerfile`: `./configure --prefix=/opt/heasoft … && make && make install`, then `make clean` |
| `HEADAS` | `/opt/heasoft` |
| image | `heasoft:v6.37.1`; 12.5 GB official figure / **7,807,335,653 B (7.81 GB)** measured with Docker 29.10.1, content size 2.57 GB |
| image id | `sha256:d5d5862a7c32c99aeccc5251aae3ae2db2cd973de619455483f6ab62d8c6d2a4` (built locally; no registry push) |
| build time measured | **138.7 min** wall on 8 cores (earlier build 118 min): source download (13.6-30 min depending on mirror) + serial compile/install/clean |
| versions inside | `fversion` → `02Sep2026_V6.37.1`; `XSPEC version: 13.0.1`; `powspec 1.0 (xronos6.0)`; Python 3.14.4 / pip 25.1.1 / numpy 2.3.5 / scipy 1.16.3 / astropy 7.2.0 |
| child images | `qpo/xronos_pds:latest`, `FROM heasoft:v6.37.1`, id `sha256:af771e7a701d34746da2e1bc793140751b295c32d927396c1f4505b2b4c2673a` (7,807,388,930 B); `qpo/xspec_fit:latest`, same base, id `sha256:2344d5239599e6ffba3888c26bdec6f4079c2e65419f1de01555f13f3571e783` (7,807,958,387 B) |

`build_official.sh` is idempotent (an existing `heasoft:v6.37.1` is left alone
unless `FORCE=1`), verifies the pinned sha256, and records the result in the
gitignored `work/heasoft_official/official_image_info.txt`.  No HEASoft archive
or binary is committed to the repository.

The Python dependencies of the adapter (numpy / scipy / astropy / matplotlib)
are the Ubuntu `python3-*` packages that the official Dockerfile already
installs; the child image verifies the imports at build time and only falls back
to `pip install --break-system-packages` if a future official image drops one
(PEP 668: Ubuntu marks the system Python externally managed).

Verified inside the image:

```text
$ docker run --rm heasoft:v6.37.1 bash -lc 'echo $HEADAS; which powspec xspec; python3 --version'
/opt/heasoft
/opt/heasoft/bin/powspec
/opt/heasoft/bin/xspec
Python 3.14.4

$ docker run --rm heasoft:v6.37.1                          # official default CMD
02Sep2026_V6.37.1

$ printf 'exit\n' | xspec 2>&1 | head -2
		XSPEC version: 13.0.1
	Build Date/Time: Tue Dec  1 02:00:28 2026

$ printf '\n' | powspec 2>&1 | head -2
powspec 1.0 (xronos6.0)
```

Upgrade path: take the new URL + sha256 from the HEASARC Docker page / release
directory, bump `HEASOFT_DOCKER_TARBALL_URL`, `HEASOFT_DOCKER_TARBALL_SHA256` and
`VERSION` in `Tools/heasoft/build_official.sh` and the `FROM` tag in
`Tools/xronos_pds/Dockerfile`, then `FORCE=1 bash Tools/heasoft/build_official.sh`
and rebuild `qpo/xronos_pds`.  No conda/micromamba step is involved.

### 0.1 XRONOS PDS through the adapter

`Tools/xronos_pds/run.py` runs `powspec` inside the image, averages the
per-interval `RESULTS` extensions and fits the shared bent-null + Lorentzian
model.  The adapter uses `normalization=2` (the fractional-rms PDS).  XRONOS has
no `norm` parameter — that is the old XSPEC spelling — and its
`normalization=1` is scaled by the input ERROR column, so the `norm: "leahy"`
fallback converts by the mean count rate and records a warning.

```bash
bash pipeline/runners/run_tool_docker.sh xronos_pds \
  --lc work/heasoft/real_lc.fits \
  --out outputs/xronos_pds/TEST_OFFICIAL \
  --config configs/xronos_pds/default.json
```

Real 4U 1728-34 light curve (7,555,072 bins at 1/2048 s, `dtnb=1/2048`,
`nbint=8192`, 923 averaged intervals, `--network none`, image
`qpo/xronos_pds:latest` on `heasoft:v6.37.1`):

```text
frequency_hz        = 838.799 ± 0.613     (previous custom image: 838.803 ± 0.615)
quality_factor      ≈ 59.2
rms_fraction        ≈ 0.0460
delta_bic           = 252.13   (delta log-likelihood = 138.5)
significance_sigma  = 16.35    detected = true
environment         = python 3.14.4, numpy 2.3.5 (official image)
wall_time_s         = 118.9    max_rss_mb = 583.6
```

i.e. the known ~841 Hz kHz QPO recovered with the standard `qpo_summary.json`
envelope (`python pipeline/validate_outputs.py` validates it: 1,556 tool
results, all envelopes valid).  The line and ΔBIC agree with the previous custom
image within the fit errors, so the official image reproduces the result.  XSPEC
is containerised too, as `qpo/xspec_fit` on the same official image (spectral
fitter; see [`HEAVY_TOOLS.md`](HEAVY_TOOLS.md)).

The adapter is also the engine of the full **XRONOS 6.0 official-container
survey** of the four LMXBs ([`pipeline/xronos_survey.py`](../pipeline/xronos_survey.py),
2026-12-01): all **1,139** cached RXTE observations were analysed inside
`qpo/xronos_pds:latest` (324 Aql X-1, 367 4U 1608-52, 268 4U 1636-53,
180 4U 1728-34; every envelope `status = ok`) with per-source frequency bands and
16 s windows (`nbint = 32768`, `normalization=2`).  The survey found 63
single-epoch lines, recovers **16 of the 28** rebuilt-catalogue lines at
≤ 0.57 % in frequency (3 confirmed + 13 provisional; including 8/8 for
4U 1728-34) and leaves **47** new candidates (the pre-veto target list had
17 recovered / 46 new); the
products are `outputs/xronos_survey/<source>/survey.json`, `analysis.md` and
`comparison.md` (see
[`docs/ARCHIVAL_SURVEY.md`](ARCHIVAL_SURVEY.md#xronos-60-official-container-survey-2026-12-01)).
The adapter also handles fine-resolution PDSs: for
`df = median(diff(freq)) < 0.05 Hz` it seeds the fit with the multi-scale
broad-line candidates from `pipeline.broadline.broad_excess`, so 256 s windows
now recover the 838.8 Hz line with ΔBIC +166.9 (previously -33.7), while the
coarse 4-16 s path is bit-identical to the pre-patch results.

### 0.2 Why the custom image was replaced

An earlier iteration installed HEASoft from the HEASARC **conda** channel with
micromamba into a custom `qpo/heasoft:latest` (6.18 GB, `HEADAS=/opt/henv/heasoft`).
It has been removed, together with the `qpo/xronos_pds:latest` built on it: the
official image is the reproducible, NASA-supported build, it needs no custom
Dockerfile/micromamba logic, and it ships the Ubuntu scientific Python stack
itself.  The native micromamba notes in §1–§12 are kept only as a historical
local convenience.

### 0.3 XSPEC model data through the official image

HEASoft 6.37.1 ships no XSPEC model data, so the data-driven models need
`ftgetmodeldata`.  [`Tools/heasoft/fetch_model_data.sh`](../Tools/heasoft/fetch_model_data.sh)
fetches one or more models into the repository through the official image with
the model-data directory bind-mounted, so nothing is written inside the image:

```bash
bash Tools/heasoft/fetch_model_data.sh acisabs ezdiskbb   # small models
bash Tools/heasoft/fetch_model_data.sh all                # ~22 GB, multi-hour
```

Mount contract — the only paths the helper mounts:

```text
-v "$PWD/work/heasoft_modeldata:/opt/heasoft/spectral/modelData:rw"
-v "$PWD:/work:rw"
```

The helper refuses to run unless `heasoft:v6.37.1` already exists on demand
(`bash Tools/heasoft/build_official.sh`).  It runs `ftgetmodeldata
modelname=<m> modelversion=latest` inside the image, wraps each call in
`script -q -c ... /dev/null` because `ftgetmodeldata` insists on a controlling
tty, and chowns the downloaded files back to the invoking host user.
`work/heasoft_modeldata/` is gitignored (under `work/`).

Measured on 2026-12-02: `tbabs` has **0** associated data files (HEASoft
answers "The model 'tbabs' doesn't have any associated files" — the analytic
model needs no data), while `acisabs` downloaded **1** file,
`acisabsdata.fits` (37,440 B), into `work/heasoft_modeldata/`.  The count is
printed by the helper; fetch only the models a spectrum needs.

## 1. Native micromamba environment (historical, since removed from the host)

> **Historical record.**  The native install below was executed on 2026-11-30
> and has since been **deleted** (the `~/micromamba` environment and
> `~/bin/micromamba` are gone); HEASoft now comes only from the official Docker
> image of §0.  The section is kept because it documents the interactive XSPEC /
> powspec evidence quoted in §6 and §12 and the version findings (XSPEC 13.0.1).

Everything below was executed on the host `onur-Aspire-VN7-792G`
(192.168.1.127) on 2026-11-30 as user `onur`, without sudo; `/opt/conda` was not
used.

### 1.0 What is installed

| component | version | path / evidence |
|---|---|---|
| HEASoft | **6.37.1** (conda build `hb0f4dca_2`, HEASARC channel) | `~/micromamba/envs/henv/heasoft` |
| XSPEC | **13.0.1**, build date **2026-11-05** | banner `XSPEC version: 13.0.1` |
| pyxspec (XSPEC Python API) | 2.2.0 (XSPEC 13.0.1) | `xspec.Xset.version == ('2.2.0', '13.0.1')` |
| XRONOS | **6.0** (`powspec` task version 1.0) | banner `powspec 1.0 (xronos6.0)` |
| FTOOLS + `ftgetmodeldata` | HEASoft 6.37.1 | `$HEADAS/bin/` (1096 tools) |
| micromamba | **2.10.0** | `~/bin/micromamba` |
| conda env `henv` | 337 packages, 3.5 GB installed | `~/micromamba/envs/henv` |
| `HEADAS` | `~/micromamba/envs/henv/heasoft` | set by activation / `headas-init.sh` |

> **Version note (important, not fabricated):** the task brief expected XSPEC
> 13.0.0, but the HEASoft 6.37.1 conda build that is currently published on the
> HEASARC channel actually embeds **XSPEC 13.0.1** (built 2026-11-05).  The
> channel also offers standalone `xspec` 13.0.0/13.0.1 packages, but they are
> *not* needed: the `heasoft` package already contains XSPEC.  We document and
> verify what is really installed: 13.0.1.  Do not quote 13.0.0 as installed.

## 2. Host and prerequisites

* Linux x86-64 (`linux-64`), glibc 2.39, 31 GB RAM, 66 GB free disk at install time.
* Only `curl`, `tar`, `bzip2` were needed from the system; every HEASoft
  dependency (X11 libraries, `perl`, `gsl`, `fftw`, `mkl`, `python`, `numpy`,
  `astropy-base`, `matplotlib`, `reproject`, …) comes from the conda channels.
* No compiler is required — the conda package is pre-built.
* No sudo: `id` shows a normal user (uid 1000); no `sudo` command was run.

## 3. Step 1 — micromamba (user space)

The host had no conda/mamba client (`which conda mamba micromamba` was empty).
micromamba is a single static binary, which makes it the lightest option:

```bash
mkdir -p "$HOME/bin" "$HOME/work-tmp" && cd "$HOME/work-tmp"
curl -fsSL -o mm.tar.bz2 https://micro.mamba.pm/api/micromamba/linux-64/latest
tar -xjf mm.tar.bz2
cp bin/micromamba "$HOME/bin/micromamba" && chmod +x "$HOME/bin/micromamba"
"$HOME/bin/micromamba" --version        # 2.10.0
```

Checksums of what was downloaded (for reproducibility):

```text
sha256(mm.tar.bz2)          = 9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b  (7,317,886 B)
sha256(~/bin/micromamba)    = 701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd  (19,028,608 B)
```

micromamba is configured with a root prefix under the home directory:

```bash
export MAMBA_ROOT_PREFIX="$HOME/micromamba"     # envs + package cache go here
```

(The package cache ends up in `~/micromamba/pkgs`; total `~/micromamba` after
install is 4.8 GB.)

## 4. Step 2 — create the `henv` environment from the HEASARC channel

The official HEASARC conda channel is open (no account/membership) and carries
the full HEASoft distribution including XSPEC and XRONOS:

```bash
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
"$HOME/bin/micromamba" create -y -n henv \
  -c https://heasarc.gsfc.nasa.gov/FTP/software/conda/ \
  -c conda-forge \
  heasoft=6.37.1
```

Actual solver result (from [`work/heasoft/logs/create.log`](../work/heasoft/logs/create.log)):

```text
  + heasoft  6.37.1  hb0f4dca_2  heasarc.gsfc.nasa.gov/FTP/software/conda  Cached
  + fviewer  0.4.4   pyh4616a5c_0 heasarc.gsfc.nasa.gov/FTP/software/conda

  Install: 337 packages
  Total download: 646MB
  Transaction finished
```

so `henv` = 337 packages / 3.5 GB on disk, with `python 3.14.7`,
`numpy 2.5.5`, `scipy 1.18.1`, `astropy-base 8.0.3`, `matplotlib 3.10.9`,
`perl 5.44.0`, `gsl 2.7`, `fftw 3.3.11` (conda-forge; the rest are runtime
dependencies and scientific Python packages declared by the `heasoft` recipe).

### 4.1 Why a prefetch helper was used (HEASARC bandwidth)

The HEASARC file server throttles each connection to roughly 0.3–0.9 MB/s,
while conda-forge runs at ~12 MB/s on this link.  The `heasoft` archive is
304,561,456 B (290 MiB), i.e. ~15 min on one connection.  To keep the install
quick and still integrity-checked, [`work/heasoft/prefetch_heasoft.sh`](../work/heasoft/prefetch_heasoft.sh)
downloads the archive as 10 parallel HTTP ranges, concatenates them, and
verifies the result against the sha256 published in the channel repodata
before dropping it into `~/micromamba/pkgs/`:

```text
heasoft-6.37.1-hb0f4dca_2.conda
  size   = 304,561,456 bytes
  sha256 = b2e8120c9bba51ec77befb8232c63d07fc66b1b7d4354faa27a9cb83d699309e
```

Log: `[prefetch] assembled size=304561456 expected=304561456` /
`heasoft-6.37.1-hb0f4dca_2.conda: OK` /
`[prefetch] OK: cached /home/onur/micromamba/pkgs/heasoft-6.37.1-hb0f4dca_2.conda`
([`work/heasoft/logs/prefetch.log`](../work/heasoft/logs/prefetch.log)).
micromamba then shows the package as `Cached` and installs it from the local
cache (`create.log` above).  The prefetch is an optimisation only: the plain
`micromamba create` command works as well, just slower.
(There is no anaconda.org mirror for this channel: `conda.anaconda.org/heasarc`
returns 404, so the HEASARC URL is the source.)

## 5. Step 3 — activation

Three equivalent recipes were verified.

### A. micromamba activation (recommended for interactive work)

```bash
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
eval "$("$HOME/bin/micromamba" shell hook -s bash)"   # add to ~/.bashrc once
micromamba activate henv
# -> "Activating heasoft in /home/onur/micromamba/envs/henv/heasoft"
echo "$HEADAS"        # /home/onur/micromamba/envs/henv/heasoft
which xspec powspec ftgetmodeldata
```

The HEASoft conda package ships an activation hook
(`$CONDA_PREFIX/etc/conda/activate.d/heainit.sh`) that exports `HEADAS` and
sources `$HEADAS/BUILD_DIR/headas-init.sh`, so `micromamba activate henv` is
enough — no manual `headas-init.sh` call is required.

### B. Manual HEASoft initialisation (no conda activation at all)

Verified in a clean `env -i` shell:

```bash
export HEADAS="$HOME/micromamba/envs/henv/heasoft"
source "$HEADAS/headas-init.sh"
echo "$HEADAS"                 # /home/onur/micromamba/envs/henv/heasoft
command -v xspec powspec ftgetmodeldata
# /home/onur/micromamba/envs/henv/heasoft/bin/{xspec,powspec,ftgetmodeldata}
printf 'exit\n' | xspec         # banner: XSPEC version: 13.0.1
```

### C. One-off command without activation

```bash
MAMBA_ROOT_PREFIX="$HOME/micromamba" "$HOME/bin/micromamba" run -n henv \
  bash -c 'echo "$HEADAS"; which xspec powspec'
```

## 6. Step 4 — verification results

Main evidence file:
[`work/heasoft/logs/verify_heasoft.txt`](../work/heasoft/logs/verify_heasoft.txt)
(exit code 0).  Highlights:

### 6.1 XSPEC starts and reports its version

```text
$ printf 'exit\n' | xspec

		XSPEC version: 13.0.1
	Build Date/Time: Thu Nov  5 15:10:46 2026

XSPEC>exit
 XSPEC: quit
```

### 6.2 XSPEC loads a model that needs downloaded model data (`ezdiskbb`)

```text
$ printf 'mo ezdiskbb\n1.0\n1.0\nshow mo\nexit\n' | xspec

XSPEC>mo ezdiskbb
1:ezdiskbb:T_max>1.0
2:ezdiskbb:norm>1.0
 opening and reading ezdiskbb data file

========================================================================
Model ezdiskbb<1> Source No.: 1   Active/Off
Model Model Component  Parameter  Unit     Value
 par  comp
   1    1   ezdiskbb   T_max      keV      1.00000      +/-  0.0
   2    1   ezdiskbb   norm                1.00000      +/-  0.0
________________________________________________________________________
```

A trivial analytic model also works:

```text
$ printf 'mo powerlaw\n1.0\n1.0\nexit\n' | xspec
...
Model powerlaw<1> Source No.: 1   Active/Off
   1    1   powerlaw   PhoIndex            1.00000      +/-  0.0
   2    1   powerlaw   norm                1.00000      +/-  0.0
```

Negative control proving the external data file is really used: with
`ezdiskbbdata.fits` temporarily hidden, XSPEC reports

```text
 opening and reading ezdiskbb data file
EZDISKBB: Failed to read .../heasoft/spectral/manager/../modelData/ezdiskbbdata.fits
```

and the file was restored afterwards (verified 207,360 B present).

### 6.3 pyxspec (XSPEC Python API)

Inside the official image PyXspec needs no setup: the image already sets
`PYTHONPATH=/opt/heasoft/lib/python:/opt/heasoft/lib` and
`LD_LIBRARY_PATH=/opt/heasoft/lib`, so
`docker run --rm heasoft:v6.37.1 python3 -c 'import xspec; print(xspec.Xset.version)'`
prints `('2.2.0', '13.0.1')` without sourcing `headas-init.sh` (PyXspec still
creates `$HOME/.xspec`, so give it a writable `HOME`).  That is the runtime
behind the `xspec_fit` tool (`Tools/xspec_fit/`), which fits a PHA plus
response; the historical host-install output below is from the deleted
micromamba environment and is kept as evidence only.

```text
pyxspec/XSPEC versions: ('2.2.0', '13.0.1')
ezdiskbb nParameters = 2 -> [('T_max', 1.0), ('norm', 1.0)]
acisabs*powerlaw nParameters = 10 -> ['Tdays', 'norm', 'tauinf', 'tefold', 'nC', 'nH', 'nO', 'nN', 'PhoIndex', 'norm']
```

### 6.4 XRONOS `powspec` exists and works (functional PDS test)

Banner (this is the XRONOS task, see §8):

```text
$ powspec

powspec 1.0 (xronos6.0)
```

Functional run on a synthetic light curve (4096 bins × 1 s, constant 100
count/s + 20 count/s sinusoid at **0.31 Hz** + noise; FITS created with the
FTOOL `fcreate` in the layout that XRONOS `ascii2flc` produces, i.e. binary
table `TIME/RATE/ERROR` with `TIMEUNIT`, `TSTART`, `TSTOP`, `TIMEDEL`,
`TIMEZERO` header keywords):

```bash
cd work/heasoft/xronos_test
bash build_lc.sh                       # fcreate -> lc_xronos.fits
bash powspec_test.sh                   # powspec dtnb=1.0 nbint=1024 nintfm=1 plot=no ...
```

```text
powspec 1.0 (xronos6.0)
 Series 1 file    1:lc_xronos.fits
 Selected FITS extensions: 1 - RATE TABLE;
 No. of Rows .......         4096        Bin Time (s) ......    1.000
 File contains binned data.
 Maximum of       4 Intvs. with         1024 Newbins of       1.00000     (s)
     512 analysis results per interval
...
```

Output `powspec_test.fits` was read back with astropy:

```text
powspec output powspec_test.fits: columns=['FREQUENCY', 'XAX_E', 'POWER', 'ERROR', 'NUM_POINT'] nrows=512
frequency range: 0.000977 .. 0.500000 Hz
PDS peak: frequency=0.309570 Hz power=25934.047  (injected signal: 0.31 Hz)
```

The PDS peak is exactly at the injected 0.31 Hz — the XRONOS task genuinely
computes a power spectrum, not merely prints a banner.

### 6.5 No root-owned files, no sudo

```text
root-owned entries under $HOME/micromamba: 0
root-owned entries under $HOME/bin:        0
drwxrwxr-x  onur onur  ~/micromamba
drwxrwxr-x  onur onur  ~/micromamba/envs/henv
-rwxrwxr-x  onur onur  ~/bin/micromamba
ls: cannot access '/opt/conda': No such file or directory
```

## 7. Step 5 — XSPEC 13 spectral model data (not bundled, must be downloaded)

Starting with HEASoft 6.37 the XSPEC spectral model data files are **no longer
shipped** in the distribution.  They live in the `heasoft/spectral/modelData`
directory and are fetched by the `ftgetmodeldata` tool, using the catalogue
`$HEADAS/spectral/manager/modelDataFiles.csv` (204 file entries covering 97
models).

Sizes from the catalogue (for planning): 204 unique files, 29.7 GB across all
versions/releases; the `release=1` ("current") subset alone is ~22 GB, so
`modelname=all modelversion=latest` is a **multi-GB / multi-hour** download on
this HEASARC link.  For this install we downloaded two small models and
verified them end-to-end instead:

```bash
export HEADAS="$HOME/micromamba/envs/henv/heasoft"
source "$HEADAS/headas-init.sh"

# dry run first (no download, prints the file list and total size)
ftgetmodeldata modelname=ezdiskbb modelversion=latest dryrun=yes

# small real downloads used for the functional check
ftgetmodeldata modelname=ezdiskbb modelversion=latest   # 207,360 B
ftgetmodeldata modelname=acisabs modelversion=latest    #  37,440 B
```

Output (both): `Completed: 1 of 1 files downloaded successfully`; files land in
`$HEADAS/spectral/modelData/`.  Checksums were compared against the HEASARC
catalogue:

```text
ezdiskbbdata.fits  catalog_sha256=2e8f2bb3d37e91fd4947d34787a108ca1d73876c5c869b5e9d23f3d0628dee3d
                   actual_sha256 =2e8f2bb3d37e91fd4947d34787a108ca1d73876c5c869b5e9d23f3d0628dee3d  -> MATCH
acisabsdata.fits   catalog_sha256=3a8ee8e6d8bec83a84409948cb98c693cfc21a3b2ed66a5aa098935b680836d8
                   actual_sha256 =3a8ee8e6d8bec83a84409948cb98c693cfc21a3b2ed66a5aa098935b680836d8   -> MATCH
```

and the `ezdiskbb` model then loads in XSPEC (§6.2), with the missing-file
negative control confirming the data file is actually read.

To install the complete model-data set (when disk/time allow) use:

```bash
ftgetmodeldata modelname=all modelversion=latest
```

Notes / caveats:

* Running `ftgetmodeldata` (and other HEASoft FTOOLS) from a **non-interactive
  SSH session with no controlling tty** fails with
  `Unable to redirect prompts to the /dev/tty`, even when all parameters are
  supplied on the command line.  Workaround used here:
  `script -q -c 'ftgetmodeldata ...' /dev/null` (allocates a pseudo-tty).  From
  a normal interactive terminal no wrapper is needed.
* Model data is downloaded **inside the environment prefix**, so deleting and
  recreating `henv` deletes the model data too.  For a persistent location use
  `localdir=/some/path`, e.g.
  `ftgetmodeldata modelname=all modelversion=latest localdir=$HOME/xspec_modelData`.
* CALDB is a **separate** product and is *not* installed here; mission-specific
  responses (NuSTAR, XMM, …) need a CALDB on top of HEASoft.

## 8. `powspec` is an XRONOS task, not an XSPEC command

This repository already states the correction in
[`docs/HEAVY_TOOLS.md`](HEAVY_TOOLS.md): `powspec` is the **XRONOS 6.0**
power-spectrum task (task version 1.0), not an XSPEC command.  XSPEC is a
spectral fitter: it cannot ingest a light curve or a PDS as a spectrum without a
response/statistic, so `XSPEC> powspec 1.0` was invalid.

XRONOS 6.0 tasks shipped in this install (`fhelp xronos` task list):

```text
ascii2flc, autocor, crosscor, earth2sun, efold, efsearch, flc2ascii, lcmath,
lcstats, lcurve, listdata, powspec, rbf2fits, timeskew, xronwin
```

`powspec` reads XRONOS FITS light curves (binned or event) and writes the PDS to
a FITS file, e.g. `powspec cfile1=lc.fits dtnb=1.0 nbint=1024 plot=no outfile=powspec.fits`.
More documentation: `$HEADAS/help/powspec.html` (and `$HEADAS/help/xronos.html`).

## 9. Reproduce from scratch (summary recipe)

```bash
# 1. micromamba (no sudo)
mkdir -p "$HOME/bin" && cd "$HOME/work-tmp"
curl -fsSL -o mm.tar.bz2 https://micro.mamba.pm/api/micromamba/linux-64/latest
tar -xjf mm.tar.bz2 && cp bin/micromamba "$HOME/bin/" && chmod +x "$HOME/bin/micromamba"

# 2. environment from the HEASARC channel
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
"$HOME/bin/micromamba" create -y -n henv \
  -c https://heasarc.gsfc.nasa.gov/FTP/software/conda/ \
  -c conda-forge heasoft=6.37.1

# 3. activate (choose one)
eval "$("$HOME/bin/micromamba" shell hook -s bash)"; micromamba activate henv
# or: export HEADAS="$HOME/micromamba/envs/henv/heasoft"; source "$HEADAS/headas-init.sh"

# 4. model data (subset; 'all' is multi-GB)
ftgetmodeldata modelname=ezdiskbb modelversion=latest

# 5. verify
printf 'exit\n' | xspec            # XSPEC version: 13.0.1
powspec                            # powspec 1.0 (xronos6.0)
```

Optional accelerator for step 2: run
[`work/heasoft/prefetch_heasoft.sh`](../work/heasoft/prefetch_heasoft.sh) first
(parallel ranges + sha256 check into the micromamba package cache), then run the
same `micromamba create` command.

## 10. Files and evidence index

All under the repository (scripts and logs are in gitignored `work/`; they are
not committed):

| path | purpose |
|---|---|
| [`Tools/heasoft/build_official.sh`](../Tools/heasoft/build_official.sh) | **current path**: pinned official HEASARC Docker kit (URL + sha256) → `heasoft:v6.37.1`, 12.5 GB, built on demand |
| [`Tools/heasoft/fetch_model_data.sh`](../Tools/heasoft/fetch_model_data.sh) | fetch XSPEC model data through the official image into gitignored `work/heasoft_modeldata/` (mount contract in §0.3) |
| [`Tools/heasoft/README.md`](../Tools/heasoft/README.md) | official provenance, 12.5 GB size, manual build, CI skip, upgrade procedure |
| [`Tools/xronos_pds/Dockerfile`](../Tools/xronos_pds/Dockerfile) | `FROM heasoft:v6.37.1` + adapter entry point (no HEASoft rebuild) |
| [`work/heasoft_official/official_image_info.txt`](../work/heasoft_official/official_image_info.txt) | generated build evidence: image id, size, versions (gitignored `work/`) |
| [`work/heasoft/prefetch_heasoft.sh`](../work/heasoft/prefetch_heasoft.sh) | parallel-range download + sha256 verification of the heasoft conda archive into the micromamba cache |
| [`work/heasoft/install_heasoft.sh`](../work/heasoft/install_heasoft.sh) | `micromamba create -n henv ... heasoft=6.37.1` (logs to `work/heasoft/logs/create.log`) |
| [`work/heasoft/verify_heasoft.sh`](../work/heasoft/verify_heasoft.sh) | regenerates the verification evidence (exit code 0) |
| [`work/heasoft/logs/verify_heasoft.txt`](../work/heasoft/logs/verify_heasoft.txt) | main verification output (206 lines) |
| [`work/heasoft/logs/prefetch.log`](../work/heasoft/logs/prefetch.log), [`create.log`](../work/heasoft/logs/create.log) | download/install logs |
| [`work/heasoft/logs/ftgetmodeldata_ezdiskbb.log`](../work/heasoft/logs/ftgetmodeldata_ezdiskbb.log), [`ftgetmodeldata_acisabs.log`](../work/heasoft/logs/ftgetmodeldata_acisabs.log) | XSPEC model-data download logs |
| [`work/heasoft/xronos_test/`](../work/heasoft/xronos_test/) | synthetic light curve (`build_lc.sh`), `powspec_test.sh`, `powspec_test.fits` PDS, run log |

## 11. Limitations

* **XSPEC is 13.0.1**, not the 13.0.0 quoted in older notes: the official
  source build (Dec 2026) reports `XSPEC version: 13.0.1`, and the historical
  conda build embedded the same 13.0.1.  No 13.0.0-specific data or behaviour
  is claimed.
* XSPEC model data are not bundled by HEASoft 6.37.1.  In the (removed) native
  env only two small files (207 KB + 37 KB) were downloaded and verified; models
  that need other data files (e.g. `apec`, 1.32 GB) report a missing data file
  until `ftgetmodeldata` fetches them.  The official image uses the HEASARC
  **remote** CALDB setting and likewise ships no model data; use
  `Tools/heasoft/fetch_model_data.sh` (§0.3) to fetch models into gitignored
  `work/heasoft_modeldata/`.
* CALDB is not installed.
* The official image is **12.5 GB** by the HEASARC figure (7.81 GB measured with
  Docker 29.10.1), needs network access to `heasarc.gsfc.nasa.gov` and a serial
  `make`, and is therefore built **on demand only** — never by the default CI
  image job.  `qpo/xronos_pds` can only be built where `heasoft:v6.37.1` exists.
* HEASARC server bandwidth (~1 MB/s) is the bottleneck for fresh image builds
  (the 960 MB source tarball took 13m35s here).
* The native per-user install (`~/micromamba`) described in §1–§12 no longer
  exists on this host; it is kept only as historical evidence.


## 12. Real-data verification (2026-11-30)

- **XRONOS `powspec` on a real 4U 1728-34 light curve** (obsid 20083-01-04-00,
  7,555,072 bins at 1/2048 s over 3,691 s; `dtnb=1/2048`, `nbint=8192`):
  923 intervals of 6,144 bins.  The strongest peak is **838.25 Hz at 21.2×
  the local median** — the known 841 Hz QPO (mean `P(841)/median` = 1.60
  over all intervals).  Output: `work/heasoft/real_powspec.fits`; light curve
  builder `pipeline/make_heasoft_lc.py`.
- **PyXspec / XSPEC 13.0.1 on a real RXTE PHA** (corrected 2026-12-02;
  F-test, pexrav profile and cutoffpl interpretation corrected 2026-12-14).
  The previous entry fitted `work/heasoft/b2.pha` with `cstat` and reported
  39,275.8 / 50 dof, PhoIndex 0.516.  Both choices were wrong.  `b2` is the
  HEASARC standard-product **background** spectrum (`M = b` in the stdprod
  naming); it is byte-identical to `xp10339020101_b2.pha`.  And `cstat` is
  invalid for `POISSERR = False`, fractional counts.  The valid analysis uses
  the net source spectrum `s2 - b2` (30.0 cts/s, errors sqrt(s2+b2), built by
  `Tools/heasoft/make_net_spectrum.py`), `chi` with `STAT_ERR` and
  `stdprod.rsp` — see `Tools/xspec_fit/README.md` for the full tables.  In
  3-10 keV (25 bins), `tbabs*(powerlaw+gaussian)` (narrow 6.4 keV line) gives
  **chi2/dof = 18.47/21 = 0.88, chi-square p = 0.62**, nH = 1.05e22 cm^-2
  (90%: 0.43-1.66), Gamma = 1.707 (1.651-1.764), EW(Fe K-alpha) = 103 eV.  In
  3-20 keV the same model gives 67.69/48 (p = 0.032), but the residual is a
  high-energy *deficit*, not a hard excess: data/model = 0.995 (10-15 keV) and
  0.874 (15-20 keV), so the data lie below the model (chi2(10-20) = 38.5/27).
  **M2 is not the preferred model.**  A free-cutoff
  `tbabs*(cutoffpl+gaussian)` fit is the statistically best empirical
  description: **38.86/47, p = 0.795, AIC/BIC 48.86/58.61**, with
  HighECut = 17.8 (+3.5/-2.8) keV (90%: 15.0-26.1), Gamma = 1.29 and
  nH = 0.09e22 cm^-2; it beats M2 (AIC/BIC 75.69/83.49) and pexrav
  (AIC/BIC 70.67/80.42 free; 65.94/73.74 profiled).  M2 remains the best of
  the physical absorbed-powerlaw set M0-M3 and the best model without
  high-energy curvature.  Compton reflection is excluded:
  `tbabs*(reflect*powerlaw+gaussian)` gives 67.85/47 (p = 0.025) with
  rel_refl = 1.0e-4 +/- 0.30, and the free `tbabs*(pexrav+gaussian)` fit
  (60.67/47, rel_refl ~ 7e-9) is not the global MLE: profiling rel_refl from
  0 gives **57.94/48 at rel_refl = 0** (AIC 65.94, BIC 73.74) and a 90% upper
  limit **rel_refl < 0.0560**.  The pexrav improvement comes from its frozen
  100 keV exponential cutoff, not from reflection.  The net-spectrum 3-20 keV
  excess is consistent with the ~1-2% PCA background systematic.
  The raw-`b2` fit is kept as
  `configs/xspec_fit/diagnostic_background_b2.json` (auto-selects `chi`,
  chi2/dof = 683, null 0).  No model data are required for `powerlaw`,
  `tbabs`, `cutoffpl`, `pexrav` or `reflect`; all are analytic.  Archived
  products (AO1, obs 10339-02-01-01):
  `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10339/10339-02-01-01/stdprod/`
  with `xp10339020101_s2.pha.gz` (source), `xp10339020101_b2.pha.gz`
  (background) and `xp10339020101.rsp.gz` (response);
  `Tools/heasoft/make_net_spectrum.py --fetch` downloads and combines them.
  Model-comparison correction: the nested F statistic is
  `F = (dchi2/ddof)/(chi2_new/dof_new)` (the old formula omitted the
  reduced-chi2 denominator); M2-vs-M1 in 3-20 keV is p = 1.76e-4 (~3.8
  sigma) rather than the previously quoted 1.4e-5 (~4.3 sigma), and the
  chi-square goodness-of-fit p-value is reported for every fit.
- **Systematic-error scan of that residual (2026-12-03, re-run 2026-12-14).**
  Re-running the same 3-20 keV `tbabs*(powerlaw+gaussian)` fit with XSPEC
  `systematic` = 1%, 2% and 3% (global, so conservative) gives chi2/dof
  61.67/48, 50.63/48 and 40.86/48, chi-square p = **0.089, 0.370 and 0.758**
  (from 0.032), nH = 2.05-2.56e22 cm^-2 and Gamma = 1.824-1.866.  The 0.032
  is therefore absorbed by a 1-3% model systematic, not evidence for an extra
  spectral component.  Configs `configs/xspec_fit/science_3c120_m2_sys{1,2,3}.json`;
  products `outputs/xspec_fit/SCIENCE_3C120_SYS{1,2,3}` (gitignored); details
  in `Tools/xspec_fit/README.md`.
- This closes the original U34 question functionally: XRONOS is the PDS task
  and XSPEC fits real PHA data; XSPEC is now the containerised `xspec_fit`
  tool (it fits a PHA plus response, not a light curve/PDS).
- The `qpo/xronos_pds` container adapter reproduces the same line on the same
  light curve with the shared envelope: **838.8 ± 0.6 Hz, ΔBIC 252, 16.4σ**
  (§0.1), both on the earlier custom image and on the **official
  `heasoft:v6.37.1`** image (838.799 ± 0.613 Hz, `TEST_OFFICIAL`), so the XRONOS
  path no longer depends on this native install.
