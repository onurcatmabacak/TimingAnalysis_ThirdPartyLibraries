# Unresolved items

Working list of problems that prevent the repository from being a fully
production-grade, containerised QPO framework.  Items close only with a command
and a result.

Status: **open**, **in progress**, **fixed**, **caveated** (documented method
limitation, not a container bug).

| id | problem | impact | status |
|---|---|---|---|
| U1 | Tools ran in the host venv | results depended on the host | **fixed** |
| U2 | No base image or per-tool Dockerfiles | containerisation was a claim | **fixed** |
| U3 | Planner checked Python imports, not images | could recommend a tool that could not run | **fixed** |
| U4 | Heavy codes are external recipes | matrix narrower than literature | **in progress** |
| U5 | Committed outputs came from the host venv | not reproducible | **fixed** |
| U6 | No image digest/provenance record | image drift invisible | **fixed** |
| U7 | Physics-intern used `deepseek-v4-pro` and stopped before `ANSWER.md` | no final method answer | **fixed** |
| U8 | `wavelet_morlet` does not detect the stationary broad QPO | one family missing | **caveated** |
| U9 | `emd_hht`, `vmd_qpo`, `pdm_phase` fail on the broad QPO | three non-detections | **caveated** |
| U10 | `gp_celerite` peaks 0.005 Hz off | GP numbers caveated | **caveated** |
| U11 | `bayes_lorentz` rms posterior 0.066 vs injected 0.15 | amplitude not validated | **caveated** |
| U12 | No upper limits | sparse-source results incomplete | **fixed for PDS/LSP/WWZ/GP, including fixed-frequency WWZ/GP** |
| U13 | PI→energy skipped without `EBOUNDS` | wrong photon selection | **fixed** |
| U14 | Archive downloads were recipes | no one-command real dataset | **fixed for TESS/XMM; HEASARC generic open** |
| U15 | No CI builds/smoke tests | Docker regressions | **fixed** (`.github/workflows/ci.yml`) |
| U16 | No shared harness for external tools | adapters can drift | open |
| U17 | Mixed host/container products | provenance ambiguous | **fixed** |
| U18 | Consensus mean vs reference frequency | can quote the wrong one | **caveated** |
| U19 | No phase-resolved/spectral timing | QPO physics stops at frequency | **fixed (phase + spectral timing); XSPEC response fit open** |
| U20 | No multi-band layer | cross-band claims unsupported | **fixed (coherence/lag + real soft/hard test); multi-instrument open** |
| U21 | Build needs network, runtime `--network none` | build/run differ | **fixed** (documented) |
| U22 | `stingray_pds`/`pds_lorentz` share fitting code | not fully independent | **caveated** |
| U23 | HENDRICS adapter only used the light-curve path | event-list/CALDB reductions missing | **fixed (event path); CALDB mount supported, not shipped** |
| U24 | Images 1.1–1.3 GB and local only | no registry pull | open |
| U25 | Absolute `--config` silently ignored | wrong defaults | **fixed** |
| U26 | HENDRICS uses pickle (no NetCDF) | product format differs | caveated |
| U27 | Base tag not digest-pinned | rebuild drift | open |
| U28 | TESS window/systematics mimic QPOs | false positives | **partially fixed** (window flag) |
| U29 | `bayes_lorentz` does not support gapped PDS | X-ray gapped evidence missing | **fixed** |
| U30 | `vmd4qpo` is a decomposition, not an independent detection | cannot create consensus alone | **caveated** |
| U31 | Phase-bin exposure approximated as GTI/n_bins | biased phase rates for short/gappy data | open |
| U32 | Fixed-frequency upper limits for WWZ/GP | TESS/radio non-detections lack a fixed-frequency line limit | open |
| U33 | Multiband real test is same-instrument soft/hard | no multi-instrument simultaneous lag | open |

## U1, U2, U3, U5, U6, U17, U21, U25 — fixed

- `pipeline/run_tools.py` invokes only
  `docker run --rm --pull never --network none --user UID:GID -v ROOT:/work`.
- `Tools.common.run_main` refuses to start without `QPO_IN_CONTAINER=1`.
- 22 images: `qpo/base` + 20 tool images (16 detectors, simulator, phase,
  multiband, spectral timing, HENDRICS, vmd4qpo, QPOEstimation, QPOML).
- `pipeline/plan_analysis.py` checks `docker image inspect`.
- Every `run.json` records `kind`, `image`, `image_id`, command, input SHA-256.
- Image IDs are generated locally by `record_image_digests.sh`; results and
session records are not committed.
- `run_tool_docker.sh` rejects absolute `--config`; `load_config` raises.

## U4 — external and removed codes

Containerised: **HENDRICS** (light curve + event path), **vmd4qpo** (GPL
upstream, pinned commit), **QPOEstimation** (Whittle/bilby evidence) and
**QPOML** (classifier framework).  Only XSPEC remains a blocked registered tool.  MaLTPyNT now has a tested event adapter (image `qpo/maltpynt_pds`), but it is intentionally outside the regular-light-curve orchestrator:

| tool | concrete blocker |
|---|---|
| MaLTPyNT | event adapter **tested** on NuSTAR 60002046002 (5.0 Hz, Delta BIC 459); needs a CALDB mount and an event file, not a regular FITS light curve |
| XSPEC | the available HEASoft PyXspec has no `Powerspectrum` class; the CLI `powspec` path needs a validated PHA spectrum plus response (PHA is a FITS spectrum, not a login) |

### Removed from the runnable matrix

These were reviewed and deliberately removed rather than left as
"external" placeholders:

| code | reason |
|---|---|
| GHATS | ESA registration, non-redistributable source; cannot be built reproducibly |
| QhX | heavy dashboard dependencies (panel/dask/hvplot); no stable single-light-curve API in the snapshot |
| BayesPSD | Python-2-era API; superseded by the tested `bayes_lorentz` |

The registry now has 22 tools: 16 detectors + simulator + phase + multiband +
one registered external tool (XSPEC), plus the tested MaLTPyNT event adapter.  `plan_analysis` never recommends an external
tool.

## U8–U11, U18, U22, U30 — method caveats

Measured in the committed run:

- `wavelet_morlet`: σ=0.76 on the broad QPO.
- `emd_hht`: 3.421 Hz, deterministic after seeding, non-detection.
- `vmd_qpo`: 0.148 Hz, non-detection.
- `pdm_phase`: 3.534 Hz, non-detection.
- `gp_celerite`: 1.4947 Hz, ΔBIC 1140.
- `bayes_lorentz`: 1.50625 Hz, Q 7.8, rms 0.066; adaptive prior conditional on
  the PDS candidate.
- `vmd4qpo`: extracts 1.49837 Hz/rms 0.139 but only 2.1σ in the IMF variance;
  it uses the PDS candidate and is not an independent detection.
- `stingray_pds`/`pds_lorentz` share the fitting module, not the PDS front end.

## U12 — upper limits

Fixed for:

- PDS tools: analytic integrated-excess limit, tested on strong, noise and real
  XMM data;
- LSP: weighted sinusoidal covariance at a fixed frequency (a coherent-sinusoid
  limit, not a broad-line limit);
- WWZ: 90th percentile of the WWZ amplitude over time;
- GP: Gaussian covariance of the QPO-kernel amplitude;
- Bayes: posterior 90% quantile.

Fixed-frequency WWZ/GP: `pipeline/run_fixed_limits.py` freezes the target
frequency and writes the 90% limit (noise control: WWZ 0.077, GP 0.089 at 1.5 Hz).

## U13 — energy calibration

Fixed in `pipeline/missions.py` and `pipeline/ingest.py`:

- NICER/XMM/NuSTAR/Swift scales; RXTE/HXMT/Chandra require `EBOUNDS`/override;
- no silent fallback when PI has no scale;
- TESS BTJD vs XMM MET seconds handled by unit detection;
- GTI extension written to the canonical product; PDS tools average inside
  GTIs without zero filling.

## U14 — archive automation

Fixed for:

- **TESS/MAST**: `pipeline/fetch_data.py --provider mast_tess`,
  `pipeline/autonomous.py`; real OJ 287 and S5 0716+714 downloads tested.
- **XMM-Newton/XSA**: `--provider xmm` downloads the PPS TAR, extracts the PN
  source light curve, deletes the TAR, and writes the manifest; real
  RE J1034+396 data tested.

Generic HEASARC product selection remains a recipe: `Heasarc.locate_data`
returns observation directories for several tables, not per-file FITS links.

## U15 — CI

`.github/workflows/ci.yml`:

- `quality`: ruff error checks, compileall, pytest with coverage upload,
  audit, registry/docs consistency, schema validation;
- `docker`: builds all images, runs `smoke_test.py`, `make demo`,
  `make control`, `make phase`, `make multiband`, validation, and records image
  digests.

`make smoke-test`, `make lint`, `make test-cov` and `make check-docs` run the
same checks locally.  Images are not pushed.

## U19 / U23 — phase-resolved and HENDRICS event path

- `phase_resolved` container reads `raw_events`, applies mission PI calibration,
  folds into 8 phase bins in two bands, fits the fundamental, and reports
  rates, hardness, rms and lag.  Synthetic validation: rms 0.289/0.096 vs
  0.30/0.10, lag −31.3° vs 36°.
- HENDRICS event path: `HENreadevents --ignore-detectors -> HENlcurve -> HENfspec`
  works and recovers 1.500019 Hz.  CALDB can be mounted with
  `QPO_CALDB=/path`; CALDB itself is not shipped.
- `spectral_timing` container now computes rms spectra, covariance spectra and
  energy-dependent lags in four bands, and writes phase-resolved PHA spectra.
  Remaining: an RMF/ARF-aware XSPEC fit of those phase spectra.

## U20 — multiband

`multiband_timing` container computes Welch coherence/CSD on a common grid.
Synthetic shared 0.5 Hz QPO: coherence **0.867**, lag **−4.3°**.  A real
same-observation test used the XMM PN soft/hard bands of RE J1034+396:
coherence **0.0148**, threshold 0.0192, no significant coherence (low count
rate, no QPO).  A real XMM-Newton EPIC-pn + Optical Monitor simultaneous pair was tested
(coherence 0.932, threshold 0.999 with only two segments; not significant).
A longer multi-instrument campaign remains open.

## U24, U27 — images

Images are local only (`qpo/*:latest`, 1.1–1.3 GB).  `record_image_digests.sh`
writes IDs locally; the base tag is `python:3.12-slim-bookworm`, not a digest.
A registry push and digest pinning are open (accepted).

## Verification loop

```bash
make images
make demo
make control
make phase
make multiband
make smoke-test
python pipeline/validate_outputs.py
```

Current result: all commands succeed; 14/14 strong-source containers run,
9/14 detect, consensus 1.5378 Hz (spread 0.102), the 14-tool noise control has
three individual false positives but no consensus, phase and spectral-timing
rms/lags are recovered, synthetic multiband coherence is 0.87, real soft/hard
XMM coherence is not significant, and the smoke test passes.
