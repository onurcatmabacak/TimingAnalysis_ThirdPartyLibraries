# Heavy tools: install and adapter recipes

The runnable matrix is deliberately small.  The heavy codes below are the
reference implementations the community uses; they are documented and wired in
the registry as `external`, not shipped as unverified images.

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

## XSPEC / XRONOS (external; no membership required)

**Correction.** `powspec` is the **XRONOS** power-spectrum task, not an XSPEC
command.  The earlier recipe `XSPEC> powspec 1.0` was invalid: XSPEC is a
spectral fitter and does not ingest a light curve or PDS as a spectrum without
a response.  The registry name `xspec_powspec` is a misnomer; the entry stays
`external`, and `qpo/spectral_fit` (OGIP RMF/ARF forward folding) provides the
response-aware soft/hard rms and lag without HEASoft.

HEASoft is free and needs **no account, membership or login**: the source
tarball and the conda channel are open downloads.  Current release at the time
of writing: **HEASoft 6.37.1** (2026-09-02), which ships **XSPEC 13.0.0** and
XRONOS.

Fastest install (conda, ~300 MB, no compilation):

```bash
mamba create -n henv heasoft \
  -c https://heasarc.gsfc.nasa.gov/FTP/software/conda/ -c conda-forge
conda activate henv          # HEASoft initialises itself
```

Source install (HEASoft 6.37 no longer ships pre-compiled binaries): download
`https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/lheasoft6.37.1/heasoft-6.37.1src.tar.gz`,
install the apt/dnf prerequisites, then `./configure && make && make install`
(1–2 h) and `export HEADAS=...; source $HEADAS/headas-init.sh`.

XSPEC 13.0.0 no longer bundles its spectral model data: after install run
`ftgetmodeldata modelname=all modelversion=latest`.  CALDB is still separate.
The XRONOS task is then:

```text
powspec lcurve.fits        # writes the PDS to FITS
```

A PDS can be fit in XSPEC only by staging it as a spectrum with an explicit
response/statistic, which this repository does not do.  SciServer and the
HEASoft Docker image are hosted alternatives; SciServer needs a free account,
the local install does not.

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
