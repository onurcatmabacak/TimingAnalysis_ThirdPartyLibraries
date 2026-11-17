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
time.  `--nproc` parallelises **multiple files**, not one observation; do not
claim intra-object speed-up.

## XSPEC / HEASoft

XSPEC is part of HEASoft (6.36 at the time of writing):

1. Install HEASoft from HEASARC (source or the mission's binary distribution).
2. Initialise: `headas-init.sh` and `CALDB` environment variables.
3. Extract a light curve and a PHA spectrum from the same GTI and energy band.
4. Fit the PDS:

```text
XSPEC> data lc.fits
XSPEC> powspec 1.0
XSPEC> model powerlaw + lorentz
```

The adapter should write the PDS, the best-fit parameters and the Δχ² of the
Lorentzian into the envelope.  XSPEC is not a general periodogram; it is the
reference for X-ray PDS fitting.

## GHATS

GHATS is distributed by ESA after registration:
<https://www.cosmos.esa.int/web/ghats>.  It is not on PyPI and cannot be
redistributed here.  Use it as a cross-check of the Stingray PDS; record the
version in `run.json`.

## QhX (Quasar harmonics eXplorer)

```bash
git clone https://github.com/lionandjelka/QhX1.git
cd QhX1
pip install -r requirements.txt
```

QhX targets long, uneven AGN light curves with a wavelet cross-correlation
matrix.  Pin the commit; the repository is research code.

## QPOEstimation

```bash
git clone https://github.com/MoritzThomasHuebner/QPOEstimation.git
cd QPOEstimation
pip install -e .
```

The repository has **no licence file** in the snapshot checked here.  Do not
redistribute it; run it locally and cite Huebner et al. (2022).  The evidence
is a GP/nested-sampling Bayes factor, so compare it with `gp_celerite` and
`bayes_lorentz` on the same light curve.

## BayesPSD

```bash
git clone https://github.com/dhuppenkothen/BayesPSD.git
cd BayesPSD
pip install -e .
```

BSD-2-Clause.  It fits parametric PSD models with MCMC; validate it against
`bayes_lorentz` on the same PDS before trusting a Bayes factor.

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

## QPOML

<https://github.com/thissop/QPOML> — research code, no licence file and no
published weights in the snapshot.  Do not use it as the only evidence; a
classifier probability is not a physical error bar.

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
