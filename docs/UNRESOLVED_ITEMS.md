# Unresolved items

This is the working list of problems that prevent the repository from being a
fully containerised, reproducible QPO comparison framework.  Items close only
when there is a command and a result, not an intention.

Status: **open**, **in progress**, **fixed**, **caveated** (a documented,
tested method limitation, not a container bug).

| id | problem | impact | status |
|---|---|---|---|
| U1 | Tools executed in the host venv | results depended on the host environment | **fixed** |
| U2 | No base image or per-tool Dockerfiles | containerisation was a claim | **fixed** |
| U3 | Planner checked Python imports, not images | could recommend a tool that could not run | **fixed** |
| U4 | Heavy codes are external recipes | the matrix is narrower than the literature | **in progress** |
| U5 | Committed outputs came from the host venv | not reproducible from a clean clone | **fixed** |
| U6 | No image digest/provenance record | image drift invisible | **fixed** |
| U7 | Physics-intern used `deepseek-v4-pro` and stopped before `ANSWER.md` | no final method answer | **fixed** |
| U8 | `wavelet_morlet` does not detect the stationary broad QPO | one family missing from consensus | **caveated** |
| U9 | `emd_hht`, `vmd_qpo`, `pdm_phase` fail on the broad QPO | three non-detections | **caveated** |
| U10 | `gp_celerite` peaks 0.005 Hz off; kernel-dependent rms | GP numbers need a caveat | **caveated** |
| U11 | `bayes_lorentz` rms posterior (0.066) is below the injected 0.15 | amplitude is not validated | **caveated** |
| U12 | No 90% upper-limit product for non-detections | sparse AGN/HLX/ULX results incomplete | open |
| U13 | PI→energy conversion skipped without `EBOUNDS` | event-list energy selection unreliable | open |
| U14 | Archive downloads are recipes, not queries | no one-command real dataset | open |
| U15 | No CI job that builds images and runs the smoke test | Docker regressions can land | open |
| U16 | No shared container-level harness for external tools | adapters can drift | open |
| U17 | `outputs/` mixed host-run and container-run products | provenance ambiguous | **fixed** |
| U18 | Consensus weighted mean and reference frequency both reported | a reader can quote the wrong one | **caveated** |
| U19 | No phase-resolved/spectral-timing layer | QPO physics stops at the frequency | open |
| U20 | No simultaneous multi-band analysis | cross-band claims unsupported | open |
| U21 | Build needs network, runtime is `--network none` | build/run environments differ | **fixed** (documented) |
| U22 | `stingray_pds`/`pds_lorentz` share fitting code | not fully independent | **caveated** |
| U23 | HENDRICS adapter writes a compatibility FITS; light-curve path only | event-list/CALDB path not covered | open |
| U24 | Images are 1.1–1.3 GB and local only | no registry pull; disk/build cost | open |
| U25 | Direct wrapper silently ignored absolute `--config` | wrong defaults (hit during VMD K test) | **fixed** |
| U26 | HENDRICS uses pickle (no NetCDF in image) | product format differs from a NetCDF install | caveated |
| U27 | Base tag is not digest-pinned | rebuilds can move if the upstream tag moves | open |

## Closed: U1, U2, U3, U5, U6, U7, U17, U21, U25

Evidence:

- `pipeline/run_tools.py` invokes only
  `docker run --rm --pull never --network none --user UID:GID -v ROOT:/work`.
- `Tools.common.run_main` refuses to start when `QPO_IN_CONTAINER` is not `1`;
  a host `python -m Tools.<tool>.run` exits with a Docker-only message.
- `pipeline/runners/build_images.sh` builds `qpo/base` and 14 tool images:
  13 detectors + `pylcsim`; `qpo/hendrics_pds` is a real third-party
  HENDRICS 8.5.1 container.
- `pipeline/plan_analysis.py:availability` checks
  `docker image inspect qpo/<tool>:latest`.
- All 13 strong-source envelopes and all 5 control envelopes were produced
  through Docker; each `run.json` has `"kind": "docker"`, `image`,
  `image_id`, the exact command and the input SHA-256.
- `docs/image_digests.json` records 15 image IDs/digests.
- The physics-intern run uses `deepseek-flash` and produced
  `docs/research/physics_intern_answer.md` (formal code-block evaluation is
  `inconclusive` by design for a text methods note).
- `run_tool_docker.sh` rejects an absolute `--config`; `Tools.common.load_config`
  raises instead of silently returning `{}`.

## U4 — remaining external tools

Containerised: HENDRICS.  Still external, with reasons:

| tool | blocker |
|---|---|
| MaLTPyNT | requires NuSTAR CALDB and mission event files; not a light-curve tool |
| XSPEC | HEASoft 6.36 image is large; `powspec` needs a PHA/response product |
| GHATS | ESA registration/download; no redistributable source |
| QhX | research repository; commit pin and API need validation |
| QPOEstimation | no upstream licence file (cannot redistribute an image) |
| BayesPSD | older codebase; API/validation not yet done |
| vmd4qpo | GPL-3.0; the local `vmd_qpo` is an independent BSD implementation |
| QPOML | no licence and no published weights in the snapshot |

**Acceptance for closing U4:** each row either has a tested image with a
compatible licence, or is removed from the runnable registry and remains in
`docs/HEAVY_TOOLS.md` as a documented external code.  The current registry marks
them `external`, and `plan_analysis` excludes them with that reason.

## U8–U11, U18, U22 — method caveats

These are scientific limitations, not container bugs:

- `wavelet_morlet`: local Monte Carlo against a smooth-PSD null, with a trials
  penalty; still not significant for a stationary broad QPO (σ=0.76).
- `emd_hht`: deterministic, but ranks a 3.42 Hz IMF above the 1.5 Hz QPO.
- `vmd_qpo`: K=8/alpha=1000 does not produce a 1.5 Hz mode; all modes are below
  0.5 Hz.
- `pdm_phase`: phase folding over 20 ks destroys a Q≈8 signal.
- `gp_celerite`: 1.4947 Hz, ΔBIC 1140; within the line width.
- `bayes_lorentz`: frequency 1.50625 Hz (0.06 FWHM above the PDS value),
  Q 7.8 (truth 8), rms posterior 0.066 (truth 0.15).  The adaptive prior is
  conditional on the PDS candidate; the rms is reported with an interval and a
  caveat.
- `stingray_pds` and `pds_lorentz` use the same fitting module; they are not
  independent likelihood implementations, only independent PDS front ends.

## Open: U12–U16, U19–U20, U23–U24, U26–U27

See `docs/ROADMAP.md`.  They do not block the container acceptance test, but
they block a claim of "publication-ready".

## Verification loop

```bash
make images
make audit
make test
make demo
make control
python pipeline/validate_outputs.py
bash pipeline/runners/record_image_digests.sh
```

Current result: all six commands succeed; 13/13 strong-source containers run,
9/13 detect, consensus is stable at 1.5378 Hz with a 0.102 Hz spread, and the
13-tool noise control produces three individual false positives but no
consensus.
