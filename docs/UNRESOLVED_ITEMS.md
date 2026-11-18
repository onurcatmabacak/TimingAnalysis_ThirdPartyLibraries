# Unresolved items

Working list of problems that prevent the repository from being a fully
production-grade, containerised QPO framework.  Items close only with a command
and a result.

Status: **open**, **in progress**, **fixed**, **caveated** (documented method
limitation, not a container bug), **blocked** (upstream or access).

| id | problem | impact | status |
|---|---|---|---|
| U1 | Tools ran in the host venv | results depended on the host | **fixed** |
| U2 | No base image or per-tool Dockerfiles | containerisation was a claim | **fixed** |
| U3 | Planner checked Python imports, not images | could recommend a tool that could not run | **fixed** |
| U4 | Heavy codes are external recipes | matrix narrower than literature | **in progress** |
| U5 | Committed outputs came from the host venv | not reproducible | **fixed** |
| U6 | No image digest/provenance record | image drift invisible | **fixed** |
| U7 | Physics-intern used `deepseek-v4-pro` and stopped before `ANSWER.md` | no final method answer | **fixed** |
| U8 | `wavelet_morlet` does not detect the stationary broad QPO | one family missing | **fixed** |
| U9 | `emd_hht`, `vmd_qpo`, `pdm_phase` fail on the broad QPO | three non-detections | **partially fixed** (frequencies recovered; significance caveated) |
| U10 | `gp_celerite` peaks 0.005 Hz off | GP numbers caveated | **caveated** (0.3%, inside FWHM) |
| U11 | `bayes_lorentz` rms posterior 0.066 vs injected 0.15 | amplitude not validated | **fixed** (MLE rms 0.132) |
| U12 | No upper limits | sparse-source results incomplete | **fixed** (PDS/LSP/WWZ/GP/Bayes, plus a fixed-frequency fallback for every detector) |
| U13 | PI→energy skipped without `EBOUNDS` | wrong photon selection | **fixed** |
| U14 | Archive downloads were recipes | no one-command real dataset | **fixed for TESS/XMM; HEASARC generic open** |
| U15 | No CI builds/smoke tests | Docker regressions | **fixed** (`.github/workflows/ci.yml`) |
| U16 | No shared harness for external tools | adapters can drift | **fixed** (`run_tool_docker.sh`; only MaLTPyNT has a documented event-staging path) |
| U17 | Mixed host/container products | provenance ambiguous | **fixed** |
| U18 | Consensus mean vs reference frequency | can quote the wrong one | **fixed** (both are reported) |
| U19 | No phase-resolved/spectral timing | QPO physics stops at frequency | **fixed** (phase + spectral timing + RMF/ARF fit) |
| U20 | No multi-band layer | cross-band claims unsupported | **fixed** (coherence/lag + real PN/OM pair) |
| U21 | Build needs network, runtime `--network none` | build/run differ | **fixed** (documented) |
| U22 | `stingray_pds`/`pds_lorentz` share fitting code | not fully independent | **caveated** |
| U23 | HENDRICS adapter only used the light-curve path | event-list/CALDB reductions missing | **fixed (event path); CALDB mount supported, not shipped** |
| U24 | Images 1.1–1.3 GB and local only | no registry pull | **fixed for push path** (`push_images.sh`; no public push without credentials) |
| U25 | Absolute `--config` silently ignored | wrong defaults | **fixed** |
| U26 | HENDRICS uses pickle (no NetCDF) | product format differs | **caveated** |
| U27 | Base tag not digest-pinned | rebuild drift | **fixed** (`python:3.12-slim-bookworm@sha256:935c…`) |
| U28 | TESS window/systematics mimic QPOs | false positives | **partially fixed** (window flag) |
| U29 | `bayes_lorentz` does not support gapped PDS | X-ray gapped evidence missing | **fixed** |
| U30 | `vmd4qpo` is a decomposition, not an independent detection | cannot create consensus alone | **caveated** |
| U31 | Phase-bin exposure approximated as GTI/n_bins | biased phase rates for short/gappy data | **fixed** |
| U32 | Fixed-frequency upper limits for WWZ/GP | TESS/radio non-detections lack a fixed-frequency line limit | **fixed** (`pipeline/run_fixed_limits.py`; docs updated) |
| U33 | Multiband real test is same-instrument soft/hard | no multi-instrument simultaneous lag | **partially fixed** (PN+OM with overlap + shift null; 4.4 ks is still short) |
| U34 | XSPEC `powspec` unavailable in HEASoft/XSPEC 13.0.0 | no XSPEC-native response fit | **blocked** (replaced by `spectral_fit`) |
| U35 | BADMET had no timing-pipeline integration | AGN mass not available | **fixed** (`qpo/badmet` + 1000-row mock calibration) |

## U4 / U34 — external codes and the XSPEC blocker

Containerised: **HENDRICS**, **vmd4qpo**, **QPOEstimation**, **QPOML**,
**MaLTPyNT** (event adapter) and now **BADMET**.

| tool | concrete status |
|---|---|
| MaLTPyNT | tested NuSTAR event adapter (60002046002: 5.0 Hz, ΔBIC 459); needs a CALDB mount and an event file |
| XSPEC | **blocked**: the available HEASoft/XSPEC 13.0.0 has no `powspec` help topic, no executable and no `Powerspectrum` class in PyXspec. A regular light curve cannot be turned into a PHA without a response, and the phase-resolved PHA files had no validated RMF path. **Solved functionally** by `qpo/spectral_fit`: an OGIP RMF/ARF forward-folding Poisson fit (Cash) that recovers soft/hard rms and the lag without HEASoft. XSPEC itself remains unavailable; no XSPEC number is fabricated. |

### Removed from the runnable matrix

| code | reason |
|---|---|
| GHATS | ESA registration, non-redistributable source; cannot be built reproducibly |
| QhX | heavy dashboard dependencies (panel/dask/hvplot); no stable single-light-curve API in the snapshot |
| BayesPSD | Python-2-era API; superseded by the tested `bayes_lorentz` |

The registry now has **24 tools**: 16 detectors + simulator + phase + multiband
+ spectral timing + RMF/ARF spectral fit + BADMET + one registered external tool
(XSPEC), plus the tested MaLTPyNT event adapter.  `plan_analysis` never
recommends an external tool.

## U8 — wavelet (fixed)

The old Monte Carlo null generated surrogates from the *wavelet* global
spectrum and fed that into a Fourier amplitude, mixing two normalisations; the
surrogates were far too strong.  The detection statistic is now a quadratic
continuum + Gaussian-line fit to the global wavelet spectrum in the search band:

* `SYNTH_QPO_X-ray`: **1.556 Hz**, ΔBIC **9113**, 37σ;
* the Monte Carlo FAP is still written as `fap_mc` for cross-checking.

## U9 — EMD/VMD/PDM (partially fixed)

| tool | before | after |
|---|---|---|
| `emd_hht` | 3.421 Hz | **1.532 Hz** (IMF FFT peak + smooth-continuum EEMD null; ~2σ) |
| `vmd_qpo` | 0.148 Hz | **1.463 Hz** (in-band power ranking, K=6; ~1.3σ) |
| `pdm_phase` | 3.534 Hz | **1.475 Hz** (dip fit; the broad-QPO dip is still <3σ) |

The remaining issue is significance, not frequency: a Q≈8 QPO is only coherent
for ~2 s, so a 20 ks phase dispersion is diluted.  This is documented rather
than forced; PDS/LSP/Bayes remain the detection methods for broad QPOs.

## U11 — Bayes amplitude (fixed)

The old summary applied the log-uniform rms prior transform twice and measured
the line on a decimated PDS.  The reported rms is now the undecimated
maximum-likelihood value:

* `SYNTH_QPO_X-ray`: **rms 0.132** vs injected **0.15**, f0 1.515 Hz, Q 8.0,
  log BF 6419.

The posterior rms (0.58) is written separately as `rms_fraction_posterior`; the
line/continuum degeneracy still inflates it, so it is a diagnostic, not the
headline number.

## U19 / U23 — phase-resolved, spectral timing and responses

- `phase_resolved` folds an event list into phase bins and measures rates,
  hardness, rms and lag.  Per-bin exposure now comes from the GTI overlap
  (`phase_bin_exposure`) instead of `GTI / n_bins` (U31).
- `spectral_timing` writes one OGIP PHA per phase bin with `EXPOSURE`,
  `DETCHANS`, `BACKFILE`, `RESPFILE` and `ANCRFILE`.
- `spectral_fit` folds a broken power law through an RMF/ARF and fits each phase
  bin with a Poisson likelihood, then fits the fundamental to the soft/hard
  flux.  On `SYNTH_PHASE_X-ray`: soft rms **0.318** (injected 0.30), hard rms
  **0.099** (0.10), lag **0.084** cycle (0.10).
- The RMF reader was checked against a real Swift XRT RMF (1024×2400) and
  parsed its grouped response matrix correctly; the 9.5 MB calibration file is
  not redistributed.

## U20 / U33 — multiband

`multiband_timing` now bin-averages (instead of interpolating) the 0.12 s PN
curve onto the 10 s OM grid, uses non-overlapping segments, linear detrending
and a time-shift null.  On the real XMM-Newton EPIC-pn + Optical Monitor pair
(obs 0865010101, 4.39 ks overlap, 439 samples):

* coherence **0.909** at 0.0486 Hz, 3 independent segments, 99.9% threshold
  **0.968**, Beta p **0.0084**, shift-null p **0.005**;
* the earlier 0.932 came partly from interpolation and a shared slow trend:
  bin-averaging and linear detrending lower it to 0.91;
* it is still **not** a 99.9% detection.

To close U33 we need a longer simultaneous dataset with at least 5-6
independent segments (roughly 7-10 ks of simultaneous OM coverage at 10 s, or
a different instrument pair with comparable sampling).  With 3 segments the
99.9% threshold for coherence is 0.968, so no amount of re-analysis of this
4.4 ks pair can turn 0.91 into a 99.9% claim.

## U24 / U27 — images

The base image is digest-pinned.  `pipeline/runners/push_images.sh` tags and
pushes `qpo/*` to `QPO_REGISTRY`, writes repo digests to
`docs/image_digests.json`, and was verified end-to-end against a local
`registry:2` (`qpo/base` → `localhost:5000/base@sha256:19a3…`).  Publishing to a
public registry is a release action that needs credentials and is not performed
by CI.

## U35 — BADMET

`qpo/badmet` wraps upstream BADMET v1.0.0 (commit `acb7c32`, MIT).  It supports
the paper tables and the canonical light curve (NXV; optional DRW timescale and
X-ray luminosity).  Verification:

* demo source IRAS 11119+3257: Timescale 9.30 (paper 9.14), Lx 8.21 (8.17),
  NXV 6.96 (6.92), Combination 7.53 (7.51); reference 7.92.
* 1000-row mock catalogue: combination bias **-0.01 dex**, scatter **0.41
  dex**, 53% within 0.3 dex.

## Verification loop

```bash
make images
make demo
make control
make phase
make spectral-fit
make multiband
make smoke-test
make test
python pipeline/validate_outputs.py
python pipeline/audit_repo.py
```

Current result: the strong-source demo runs all 16 detectors, the noise control
has no consensus, phase and spectral-timing rms/lags are recovered, the
RMF/ARF fit recovers 0.318/0.099, synthetic multiband coherence is 0.87, the
real PN/OM pair is not significant at 99.9%, BADMET reproduces the paper, and
the smoke test passes.
