# Heavy tools: install and adapter recipes

The runnable matrix is deliberately small.  The heavy codes below are the
reference implementations the community uses.  HEASoft/XRONOS is now a verified
container layer (official `heasoft:v6.37.1` → `qpo/xronos_pds`, `qpo/xspec_fit`);
MaLTPyNT is also built as a tested image (`qpo/maltpynt_pds`, NuSTAR events
only), while the remaining heavy codes (EzTao, REDFIT, pyLag) are documented
literature recipes, not images.

## Adapter contract

An external tool becomes runnable when it provides a command that accepts:

```bash
<tool> --lc work/prepared/<key>/lightcurve.fits \
       --product work/prepared/<key>/product.json \
       --out outputs/<tool>/<key> \
       --config configs/<tool>/default.json
```

and writes `qpo_summary.json` against
[`schemas/qpo_summary.schema.json`](../schemas/qpo_summary.schema.json).  The
simplest path is a thin Python wrapper in `Tools/<name>/run.py` that calls
`Tools.common.run_main`; the wrapper may shell out to the upstream CLI and parse
its output.

## HENDRICS

**Containerised:** `qpo/hendrics_pds` (HENDRICS 8.5.1).  Two paths are
implemented in `Tools/hendrics_pds/run.py`:

1. **Light curve**: a compatibility FITS → `HENfspec`;
2. **Event list**: `HENreadevents --ignore-detectors` → `HENlcurve -e lo hi -b dt`
   → `HENfspec`.

```bash
bash pipeline/runners/build_images.sh hendrics_pds
python pipeline/run_tools.py --source SYNTH_EVENT_X-ray --tools hendrics_pds --force
```

The event path recovers 1.500019 Hz on the synthetic NICER-like event list.
For NuSTAR/CALDB reductions, mount a CALDB and set `QPO_CALDB`:

```bash
export QPO_CALDB=/path/to/caldb
python pipeline/run_tools.py --source NUSTAR-x --tools hendrics_pds
```

`run_tool_docker.sh` and `run_tools.py` add `-v $QPO_CALDB:/caldb:ro -e
CALDB=/caldb`.  CALDB itself is not shipped.

## MaLTPyNT

```bash
pip install maltpynt==2.0.1
export HEADAS=/path/to/heasoft
export CALDB=/path/to/caldb
MPreadevents -e 3-79 -f 100 --nproc 4 events.evt
MPfspec -f 256 -o out/ --nproc 4
```

MaLTPyNT's cross-PDS is the reason to use it on NuSTAR: it corrects for dead
time.  The public event data can be selected/downloaded with:

```bash
python pipeline/fetch_data.py --provider heasarc --source NUSTAR-x \
  --target "MAXI J1820+070" --table numaster --max-mb 800
bash pipeline/runners/fetch_caldb.sh /data/caldb
export QPO_CALDB=/data/caldb
```

**Tested adapter.**  `qpo/maltpynt_pds` is a Python 3.11 image (the pinned
2.0.1 release predates Python 3.12).  It runs
`MPreadevents -> MPcalibrate -> MPlcurve -> MPfspec` on a writable copy and
selects the NuSTAR RMF from CALDB.  On the public NuSTAR observation
60002046002 (FPMB) it returns 5.0 Hz, Delta BIC 459 and 21.8 sigma; the
Lorentzian sits on the Q=1 boundary, so this is a candidate to confirm with the
PDS/Bayes tools, not a standalone claim.  Run it with:

```bash
QPO_CALDB=/path/to/caldb \
  bash pipeline/runners/run_maltpynt_event_docker.sh \
  /path/to/nu60002046002B01_cl.evt --caldb /caldb \
  --out outputs/maltpynt_pds/60002046002
```

The adapter is event-only: MaLTPyNT 2.0.1's `MPfspec` does not accept the
canonical regular FITS light curve, so the normal `run_tools.py --lc` path
continues to use the other detectors.  `--nproc` parallelises **multiple files**,
not one observation; do not claim intra-object speed-up.

## XRONOS / HEASoft and XSPEC (containerised)

**Correction, and the current architecture.** `powspec` is the **XRONOS**
power-spectrum task, not an XSPEC command: XSPEC is a spectral fitter and does
not ingest a light curve or PDS as a spectrum without a response.  HEASoft is
free and needs **no account, membership or login** — its conda channel is an
open download.  XRONOS and XSPEC are both part of the container matrix now.

### `heasoft:v6.37.1`: the official HEASoft image (on demand)

The HEASoft/XRONOS stack is the **official HEASoft Docker image**, built from
the pinned HEASARC kit `heasoft-6.37.1docker1.05.tar`
(sha256 `1f7c2ca3c791e60c890037ce6443870c63b640fa6fd65c89cb82ce77abe5ccd0`).
It is built on demand, not by the default image loop and never by CI: the
image is ~12.5 GB by the HEASARC figure (7.81 GB measured) and the serial
source build takes ~2-2.3 h (138.7 min observed; earlier build 118 min).

```bash
bash Tools/heasoft/build_official.sh          # pinned kit -> heasoft:v6.37.1
# or: bash pipeline/runners/build_images.sh heasoft
# or: make heasoft-official
```

The script is idempotent (`FORCE=1` rebuilds) and records the digest/size under
`work/heasoft_official/`.  `Tools/heasoft/README.md` and
[`docs/HEASOFT_INSTALL.md`](HEASOFT_INSTALL.md) document the kit checksum and
the upgrade path (change the pinned kit/version in the script).

### `qpo/xronos_pds`: the adapter

`Tools/xronos_pds/Dockerfile` is `FROM heasoft:v6.37.1` plus one entry point.
`Tools/xronos_pds/run.py` writes an XRONOS-compatible light curve, runs

```text
powspec cfile1=... dtnb=<dt> nbint=<power of 2> nintfm=1 rebin=0 window=- \
        plot=no outfile=... clobber=yes normalization=2
```

averages the per-interval `RESULTS` extensions, and fits the result with the
shared `pipeline.statistics` bent-null + Lorentzian maximum-likelihood model
(the PDS is XRONOS; the fit is shared, not XSPEC).  `normalization=2` is the
fractional-rms PDS: XRONOS has no `norm` parameter (that is the old XSPEC
spelling) and its `normalization=1` is scaled by the input ERROR column, so the
`norm: "leahy"` branch converts by the mean count rate and records a warning.

```bash
bash pipeline/runners/build_images.sh xronos_pds
bash pipeline/runners/run_xronos_pds_docker.sh \
  --lc work/heasoft/real_lc.fits \
  --out outputs/xronos_pds/TEST \
  --config configs/xronos_pds/default.json
```

Real-data check (4U 1728-34, 7,555,072 bins at 1/2048 s, `nbint=8192`, 923
averaged intervals, `--network none`): **838.8 ± 0.6 Hz**, Q ≈ 59, rms ≈ 4.6 %,
ΔBIC = 252 (16.4σ) — the known ~841 Hz kHz QPO, with the standard
`qpo_summary.json` envelope.  `qpo/xronos_pds` digest
`sha256:af771e7a701d34746da2e1bc793140751b295c32d927396c1f4505b2b4c2673a`,
7,807,388,930 B (7.81 GB measured on the official image; the old 6.18 GB
digest `155460…` belonged to the removed custom conda image).

### `qpo/xspec_fit`: the XSPEC adapter

XSPEC (13.0.1 inside HEASoft 6.37.1) is a spectral fitter: it needs a PHA
spectrum plus a response, not a light curve.  The official `heasoft:v6.37.1`
image already ships XSPEC and PyXspec 2.2.0, so `qpo/xspec_fit` is a thin layer
(`FROM heasoft:v6.37.1`, `ENV PYTHONPATH=/work${PYTHONPATH:+:$PYTHONPATH}`,
`ENTRYPOINT ["python3","-m","Tools.xspec_fit.run"]`).  It is in
`HEASOFT_TOOLS`, so the default `build_images.sh` loop skips it when the
official image is absent and push CI never builds it.

```bash
bash Tools/heasoft/build_official.sh        # once, on demand (~7.81 GB)
bash pipeline/runners/build_images.sh xspec_fit
bash pipeline/runners/run_tool_docker.sh xspec_fit \
  --out outputs/xspec_fit/TEST --config configs/xspec_fit/default.json
```

Real-data check (corrected 2026-12-02; comparison/profiling corrected
2026-12-14): the file previously used, `work/heasoft/b2.pha`, is the HEASARC
standard-product **background** spectrum (`b` = background), and `cstat` is
invalid for its `POISSERR = False`, fractional counts.  The valid fit uses the
net source spectrum `s2 - b2` (`work/heasoft/3c120_net.pha`, 30.0 cts/s, built
by `Tools/heasoft/make_net_spectrum.py`), `chi` with `STAT_ERR`, 3-10 keV
(25 bins): **chi2/dof = 18.47/21 (chi-square p = 0.62)**, nH = 1.05e22 cm^-2,
Gamma = 1.707, EW(Fe K-alpha) = 103 eV.  In 3-20 keV the same
`tbabs*(powerlaw+gaussian)` model gives 67.69/48 (p = 0.032); folding it
through the response shows a high-energy *deficit* rather than a hard excess
(data/model 0.87 at 15-20 keV).  The free `tbabs*(cutoffpl+gaussian)` fit is
the statistically best empirical description (38.86/47, p = 0.795,
HighECut = 17.8 (+3.5/-2.8) keV, AIC/BIC 48.86/58.61) and beats M2
(75.69/83.49) and pexrav (70.67/80.42 free; 65.94/73.74 profiled); M2 remains
the best of the physical absorbed-powerlaw set M0-M3 and is no longer called
preferred.  Compton reflection is excluded: the profiled pexrav global fit is
at rel_refl = 0 (57.94/48, AIC 65.94/BIC 73.74, 90% upper limit rel_refl <
0.0560; the free fit's 60.67/47 is not the global MLE), and `reflect` gives
rel_refl = (1.0 +/- 3.0)e-4.  The raw-`b2` diagnostic gives chi2/dof = 683.
Full tables, the corrected nested F-test `F = (dchi2/ddof)/(chi2_new/dof_new)`
and the pexrav profile: `Tools/xspec_fit/README.md`.

The XSPEC spectral model-data files (`ftgetmodeldata`, ~22 GB for the current
release) are not shipped in the image: the analytic models (`powerlaw`,
`tbabs`) work, the data-driven ones need a mount (see
[`HEASOFT_INSTALL.md`](HEASOFT_INSTALL.md#03-xspec-model-data-through-the-official-image)).
`qpo/spectral_fit` remains the no-HEASoft forward-folding alternative for the
RMF/ARF-aware phase-resolved soft/hard rms and lag.  A PDS still cannot be fit
in XSPEC without staging it as a spectrum with an explicit response, which this
repository does not do.

### Native user-level install (local convenience only)

The original user-level micromamba install is **historical** (it has been
deleted); it is **not** the pipeline path and no tool result depends on it.
XSPEC now runs only from the official image.  The exact commands, paths and
verification evidence are in [`HEASOFT_INSTALL.md`](HEASOFT_INSTALL.md):

```bash
mamba create -n henv heasoft=6.37.1 \
  -c https://heasarc.gsfc.nasa.gov/FTP/software/conda/ -c conda-forge
conda activate henv        # HEADAS and the XRONOS/PFILES variables are set
```

A PDS can still be fit in XSPEC only by staging it as a spectrum with an
explicit response/statistic, which this repository does not do; use
`qpo/spectral_fit` for that capability.

## QPOEstimation

**Containerised:** `qpo/qpo_estimation` (pinned `ba3a75f`).  It uses the
upstream Whittle likelihood and priors with bilby nested sampling, comparing
red noise vs red noise + Lorentzian.  `setup.py` declares MIT.  The adapter
subsamples the PDS to `max_bins`; the amplitude is in QPOEstimation PSD units,
not a calibrated rms.

## QPOML

**Containerised:** `qpo/qpoml` (pinned `9331c5c`).  Upstream is a
training/evaluation framework with no published weights.  The adapter trains a
RandomForest on synthetic injection features and reports QPOML cross-validation,
ROC/AUC and a target probability.  The probability is supporting evidence, not
a detection.

## Removed codes

GHATS (ESA/non-redistributable), QhX (heavy dashboard dependencies, no stable
API) and BayesPSD (Python-2-era API) were removed.  See
`docs/UNRESOLVED_ITEMS.md`.

## vmd4qpo

**Containerised:** `qpo/vmd4qpo`, built from the upstream GPL-3.0 repository at
pinned commit `b38e16f379ff0a9f79c66a246d604f3162a23934`.  The code is cloned at
build time and is not vendored in this BSD repository.

```bash
bash pipeline/runners/build_images.sh vmd4qpo
python pipeline/run_tools.py --source SYNTH_QPO_X-ray --tools vmd4qpo --force
```

The adapter uses a PDS prefit to choose the target frequency, extracts the
corresponding IMF, and reports a Monte Carlo IMF-variance significance.  The
local `Tools/vmd_qpo` remains an independent BSD implementation for comparison.

## EzTao

```bash
pip install eztao==0.5.1
```

EzTao (MIT) provides DRW/CARMA GP modelling on top of celerite.  It is the
natural cross-check for `gp_celerite` on AGN light curves.

## REDFIT

REDFIT is a Fortran program (Schulz & Mudelsee 2002) for bias-corrected spectra
of unevenly sampled data.  It is not on PyPI; compile the upstream source and
wrap the executable.  The licence is unclear, so it is not vendored.

## Docker pattern

If you build an image, follow the `Tools/common.py` contract and keep the image
small:

```dockerfile
FROM python:3.12-slim
RUN pip install --no-cache-dir stingray==2.3.2 astropy==7.2.3
WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
ENTRYPOINT ["python", "-m", "Tools.stingray_pds.run"]
```

Then:

```bash
docker build -f Tools/stingray_pds/Dockerfile -t qpo/stingray_pds:latest .
docker run --rm -v "$PWD:/work" qpo/stingray_pds:latest \
  --lc work/prepared/KEY/lightcurve.fits --out outputs/stingray_pds/KEY
```

The runner `pipeline/runners/run_<tool>_docker.sh` must mount the repository at
`/work`, pass the same four arguments, and set `OMP_NUM_THREADS`.  The planner
detects the image with `docker images`; an unbuilt image is excluded with a
reason, not silently skipped.
