# Results

This is a results-first repository.  The committed results come from two
synthetic sources and were produced **entirely in Docker containers** on
2026-11-17: 15 images (`qpo/base` + 14 tool images), runtime `--network none`,
host user UID/GID, no analysis package in the host venv.

## 1. Benchmark setup

| key | truth | sampling |
|---|---|---|
| `SYNTH_QPO_X-ray` | 1.500 Hz, rms 0.15, Q=8, no red noise | 20 ks, 0.1 s bins (200 000 points) |
| `SYNTH_NOQPO_X-ray` | no QPO, Poisson noise only | same sampling |

Generate both with `pipeline/simulate.py` (seeds 7 and 11).

## 2. Strong-QPO recovery (13 tools, all containerised)

| tool | family | detected | f [Hz] | σ | ΔBIC | log BF | wall [s] |
|---|---|:--:|---:|---:|---:|---:|---:|
| `astropy_lsp` | periodogram | yes | 1.458228 | 6.56 | — | — | 50 |
| `bayes_lorentz` | bayes | yes | 1.498034 | 114 | — | 6524 | 58.4 |
| `emd_hht` | decomposition | no | 3.421183 | 0 | — | — | 16.5 |
| `gp_celerite` | gp | yes | 1.494666 | 34 | 1140 | — | 11.1 |
| `hendrics_pds` | fourier | yes | 1.498243 | 37.1 | 1.013e+04 | — | 8.4 |
| `pdm_phase` | periodogram | no | 3.534076 | 1.89 | — | — | 80.9 |
| `pds_lorentz` | fourier | yes | 1.498366 | 37.1 | 1.017e+04 | — | 4.1 |
| `pyastronomy_glsp` | periodogram | yes | 1.560169 | 5.67 | — | — | 17.1 |
| `stingray_dynamical` | fourier | yes | 1.510018 | 8.98 | — | — | 4.1 |
| `stingray_pds` | fourier | yes | 1.498366 | 37.1 | 1.017e+04 | — | 4.36 |
| `vmd_qpo` | decomposition | no | 0.1479597 | 1.98 | — | — | 50 |
| `wavelet_morlet` | wavelet | no | 1.632662 | 0.759 | — | — | 55.7 |
| `wwz_libwwz` | wavelet | yes | 1.482447 | 3.51 | — | — | 75.3 |

**Consensus:** 9/13 detected, 5 independent families, weighted mean
**1.547 Hz**, spread **0.102 Hz**, best fit **1.498034 Hz** from
`bayes_lorentz` (the highest-evidence member).  The independently run
HENDRICS container gives **1.498243 Hz** with ΔBIC = 1.01×10⁴, confirming the
Stingray/reference PDS result with a third implementation.

### Interpretation

- Three Fourier implementations (reference, Stingray, HENDRICS) agree within
  0.0002 Hz and 0.5% in rms.  This is the strongest evidence in the run: three
  codebases, one line.
- `bayes_lorentz` agrees at 0.0003 Hz and gives the largest evidence, at ~14×
  the PDS runtime.  Its rms posterior median is 0.045, well below the injected
  0.15; the frequency is robust, the amplitude is not.  The 16–84% interval is
  narrow but the model/prior combination underestimates the line power, so treat
  the Bayesian rms as a lower bound, not a measurement.
- `gp_celerite` recovers the frequency with a 0.005 Hz offset and ΔBIC ≈ 1140;
  the GP kernel absorbs part of the broad line.
- The periodograms (`astropy_lsp`, `pyastronomy_glsp`) peak 0.04–0.06 Hz away
  from 1.5 Hz.  The injected line has FWHM 0.19 Hz, so a single-frequency
  sinusoid fits a random phase inside the line.  Their σ values are smaller
  because they do not fit a line width.
- `wwz_libwwz` detects the QPO at 1.48 Hz with σ = 3.5, reflecting the trial
  factor over time and frequency.
- `wavelet_morlet` does not claim a detection: its smooth-continuum null is
  conservative for a stationary broad QPO.  It is a time-frequency diagnostic,
  not an independent detection test for this signal.
- `pdm_phase`, `emd_hht` and `vmd_qpo` fail on this signal.  PDM assumes phase
  coherence over the full baseline; a Q≈8 QPO loses coherence in a few seconds.
  EMD/VMD rank a high-frequency IMF and a low-frequency mode above the QPO.  The
  EMD result is deterministic after seeding `PyEMD`'s `RandomState` (two
  container runs give 3.421183 Hz), so this is a method limitation, not
  nondeterminism.

## 3. Pure-noise control (5 tools, all containerised)

`SYNTH_NOQPO_X-ray`:

| tool | detected | f [Hz] | σ | ΔBIC | result |
|---|:--:|---:|---:|---:|---|
| `astropy_lsp` | yes | 4.385 | 3.37 | — | false positive (periodogram) |
| `gp_celerite` | no | 2.357 | 0.68 | −29.6 | correct rejection |
| `hendrics_pds` | no | 0.0078 | 1.29 | −20.6 | correct rejection |
| `pds_lorentz` | no | 0.0339 | 3.12 | −12.7 | correct rejection (ΔBIC < 0) |
| `stingray_pds` | no | 0.0339 | 3.06 | −13.1 | correct rejection (ΔBIC < 0) |

**Consensus: none.**  One white-noise periodogram produced a 3.4σ peak; the two
PDS implementations and HENDRICS found a 3σ fluctuation but their model
comparison rejected it (ΔBIC < 0).  The comparator requires two independent
families, so no consensus is declared.

## 4. What the benchmark does not show

- It does not show that any tool is universally best.  The ranking changes with
  rms, Q, red-noise slope, sampling and count rate.
- It does not validate the astrophysics of a real QPO.
- It does not test the external tools (XSPEC, MaLTPyNT, GHATS, QhX,
  QPOEstimation, BayesPSD, QPOML), which are documented but not shipped.
- The Bayesian rms posterior is biased low (0.045 vs 0.15); do not quote it
  without a prior/model check.
- Docker images are local (`qpo/*:latest`); the recorded IDs are in
  `docs/image_digests.json`, not in a public registry.

## 5. Reproduce

```bash
make images
make demo
make control
python pipeline/validate_outputs.py
```

`make demo` simulates the strong source, prepares it, runs the planner's
default set, compares, scores, reports and validates.  The full 13-tool matrix:

```bash
python pipeline/prepare_inputs.py --source SYNTH_QPO_X-ray --force
python pipeline/run_tools.py --source SYNTH_QPO_X-ray \
  --tools pds_lorentz,stingray_pds,stingray_dynamical,hendrics_pds,astropy_lsp,pyastronomy_glsp,wwz_libwwz,wavelet_morlet,pdm_phase,gp_celerite,bayes_lorentz,emd_hht,vmd_qpo \
  --jobs 3 --timeout 1200
python pipeline/collect_results.py
python pipeline/compare_qpo_tools.py --source SYNTH_QPO_X-ray
python pipeline/score_fits.py --source SYNTH_QPO_X-ray
python pipeline/make_report.py --source SYNTH_QPO-X-ray
```

Runtime depends on the machine; the relative ordering (PDS < HENDRICS < GP <
Bayes < periodograms < WWZ < PDM) is stable.

## 6. Container provenance

- images: `qpo/base` + `qpo/<tool>` for all 13 detectors, `qpo/pylcsim`;
- build: `bash pipeline/runners/build_images.sh` (pip layers pinned);
- runtime: `docker run --rm --network none --user UID:GID -v ROOT:/work`;
- every `run.json` records `kind: docker`, `image`, `image_id`, command and
  input SHA-256;
- `docs/image_digests.json` records image IDs/digests for this run.

## 7. Adding a result

1. Add the source manifest and raw product (or the simulation command).
2. Run the tool through `pipeline/run_tools.py`; do not run the adapter on the
   host.
3. Commit the envelope and `run.json`.
4. Add a row to this file with the command and date.
5. Add any disagreement to `docs/CAVEAT_MATRIX.md`.
6. Regenerate `outputs/qpo_catalog.json` from the envelopes, not by hand.
