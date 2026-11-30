# HEASoft 6.37.1 / XSPEC / XRONOS — user-level install and verification

Status: **installed and verified** on the remote host `onur-Aspire-VN7-792G`
(192.168.1.127) on 2026-11-30, entirely as user `onur`, **without sudo**, with
all files under `/home/onur`.  `/opt/conda` was not used (it does not exist for
this user on this host) and no root-owned file was created.

This document records the exact commands, versions, install paths, verification
outputs, and the important **`powspec` = XRONOS (not XSPEC)** distinction.
Everything below was executed on the host; the raw outputs are in
[`work/heasoft/logs/`](../work/heasoft/logs/) (the script that regenerates the
main evidence file is [`work/heasoft/verify_heasoft.sh`](../work/heasoft/verify_heasoft.sh)).

## 1. What is installed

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
| [`work/heasoft/prefetch_heasoft.sh`](../work/heasoft/prefetch_heasoft.sh) | parallel-range download + sha256 verification of the heasoft conda archive into the micromamba cache |
| [`work/heasoft/install_heasoft.sh`](../work/heasoft/install_heasoft.sh) | `micromamba create -n henv ... heasoft=6.37.1` (logs to `work/heasoft/logs/create.log`) |
| [`work/heasoft/verify_heasoft.sh`](../work/heasoft/verify_heasoft.sh) | regenerates the verification evidence (exit code 0) |
| [`work/heasoft/logs/verify_heasoft.txt`](../work/heasoft/logs/verify_heasoft.txt) | main verification output (206 lines) |
| [`work/heasoft/logs/prefetch.log`](../work/heasoft/logs/prefetch.log), [`create.log`](../work/heasoft/logs/create.log) | download/install logs |
| [`work/heasoft/logs/ftgetmodeldata_ezdiskbb.log`](../work/heasoft/logs/ftgetmodeldata_ezdiskbb.log), [`ftgetmodeldata_acisabs.log`](../work/heasoft/logs/ftgetmodeldata_acisabs.log) | XSPEC model-data download logs |
| [`work/heasoft/xronos_test/`](../work/heasoft/xronos_test/) | synthetic light curve (`build_lc.sh`), `powspec_test.sh`, `powspec_test.fits` PDS, run log |

## 11. Limitations

* **XSPEC is 13.0.1**, not the 13.0.0 quoted in older notes (the HEASoft 6.37.1
  conda build embeds 13.0.1).  No 13.0.0-specific data or behaviour is claimed.
* Only two small XSPEC model-data files (207 KB + 37 KB) were downloaded and
  verified; models that need other data files (e.g. `apec`, 1.32 GB) will report
  a missing data file until `ftgetmodeldata` fetches them.
* CALDB is not installed.
* Install is per-user (`~/micromamba`, `~/bin`); it is not a system-wide
  HEASoft install and requires no sudo.
* HEASARC server bandwidth is the bottleneck for fresh installs / full model
  data; the parallel prefetch helper mitigates it for the main package.


## 12. Real-data verification (2026-11-30)

- **XRONOS `powspec` on a real 4U 1728-34 light curve** (obsid 20083-01-04-00,
  7,555,072 bins at 1/2048 s over 3,691 s; `dtnb=1/2048`, `nbint=8192`):
  923 intervals of 6,144 bins.  The strongest peak is **838.25 Hz at 21.2×
  the local median** — the known 841 Hz QPO (mean `P(841)/median` = 1.60
  over all intervals).  Output: `work/heasoft/real_powspec.fits`; light curve
  builder `pipeline/make_heasoft_lc.py`.
- **PyXspec / XSPEC 13.0.1 on a real RXTE PHA** (`~/rxte_work/b2_clean.pha`,
  9,808 s, 129 channels, `stdprod.rsp`): `powerlaw`, cstat =
  **39,276.2 / 50 dof**, PhoIndex 0.516, norm 1.85e-3.  No model data are
  required for `powerlaw`; a `tbabs` fit would need its model data.
- This closes the original U34 question functionally: XRONOS is the PDS task
  and XSPEC fits real PHA data; XSPEC remains external to the pipeline
  because it cannot ingest a light curve/PDS without a response.
