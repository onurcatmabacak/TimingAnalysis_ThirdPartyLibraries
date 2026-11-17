# Results

This is a results-first repository.  The committed results come from two
synthetic sources and were produced **entirely in Docker containers**: 15
images (`qpo/base` + 14 tool images), runtime `--network none`, host user
UID/GID, and no analysis package in the host venv.

## 1. Benchmark setup

| key | truth | sampling |
|---|---|---|
| `SYNTH_QPO_X-ray` | 1.500 Hz, rms 0.15, Q=8, no red noise | 20 ks, 0.1 s bins (200 000 points) |
| `SYNTH_NOQPO_X-ray` | no QPO, Poisson noise only | same sampling |

Generate both with `pipeline/simulate.py` (seeds 7 and 11).

## 2. Strong-QPO recovery (13 tools, all containerised)

| tool | family | detected | f [Hz] | σ | ΔBIC | log BF | wall [s] |
|---|---|:--:|---:|---:|---:|---:|---:|
| `bayes_lorentz` | bayes | yes | 1.506250 | 113 | — | 6403 | 28.8 |
| `stingray_pds` | fourier | yes | 1.498366 | 37.1 | 10 175 | — | 4.4 |
| `pds_lorentz` | fourier | yes | 1.498366 | 37.1 | 10 175 | — | 4.1 |
| `hendrics_pds` | fourier (HENDRICS 8.5.1) | yes | 1.498243 | 37.1 | 10 130 | — | 8.4 |
| `gp_celerite` | gp | yes | 1.494666 | 34.0 | 1 140 | — | 11.1 |
| `stingray_dynamical` | fourier | yes | 1.510018 | 9.0 | — | — | 4.1 |
| `astropy_lsp` | periodogram | yes | 1.458228 | 6.6 | — | — | 50.0 |
| `pyastronomy_glsp` | periodogram | yes | 1.560169 | 5.7 | — | — | 17.1 |
| `wwz_libwwz` | wavelet | yes | 1.482447 | 3.5 | — | — | 75.3 |
| `wavelet_morlet` | wavelet | no | 1.632662 | 0.8 | — | — | 55.7 |
| `pdm_phase` | periodogram | no | 3.534076 | 1.9 | — | — | 80.9 |
| `emd_hht` | decomposition | no | 3.421183 | 0.0 | — | — | 16.5 |
| `vmd_qpo` | decomposition | no | 0.147960 | 2.0 | — | — | 50.0 |

**Consensus:** 9/13 detected, 5 independent families, weighted mean
**1.5378 Hz**, spread **0.1019 Hz**, best fit **1.506250 Hz** from
`bayes_lorentz` (the highest-evidence member).  The injected 1.500 Hz lies
inside the spread.  Two fully independent Fourier implementations (Stingray and
HENDRICS) give **1.49837** and **1.49824 Hz**, within 0.0002 Hz of each other.

### Interpretation

- Three Fourier front ends (reference, Stingray, HENDRICS) agree within
  0.0002 Hz and 0.5% in rms.  This is the strongest evidence in the run: three
  codebases, one line.
- `bayes_lorentz` gives the largest evidence (log BF 6403) and a frequency
  0.008 Hz above the PDS value.  The shift is ~0.06 FWHM of the injected broad
  line; the adaptive prior is centred on the PDS candidate but the free
  continuum and log-uniform rms prior move the posterior slightly.  Its rms
  posterior median is 0.066, below the injected 0.15; the frequency is robust,
  the amplitude is not.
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

## 3. Pure-noise control (13 tools, all containerised)

`SYNTH_NOQPO-X-ray`:

| tool | detected | f [Hz] | σ | ΔBIC | result |
|---|:--:|---:|---:|---:|---|
| `stingray_dynamical` | yes | 2.6675 | 5.25 | — | false positive (descriptive z-score) |
| `astropy_lsp` | yes | 4.3853 | 3.37 | — | false positive (periodogram) |
| `pyastronomy_glsp` | yes | 2.2290 | 3.28 | — | false positive (periodogram) |
| `wwz_libwwz` | no | 3.9447 | 2.04 | — | below threshold |
| `bayes_lorentz` | no | 2.9901 | 0.0 | — | log BF −0.35 |
| `gp_celerite` | no | 2.3572 | 0.68 | −29.6 | correct rejection |
| `hendrics_pds` | no | 0.0078 | 1.29 | −20.6 | correct rejection |
| `pds_lorentz` | no | 0.0339 | 3.12 | −12.7 | correct rejection (ΔBIC < 0) |
| `stingray_pds` | no | 0.0339 | 3.06 | −13.1 | correct rejection (ΔBIC < 0) |
| `pdm_phase` | no | 1.5866 | 1.42 | — | correct rejection |
| `vmd_qpo` | no | 0.4142 | 1.98 | — | correct rejection |
| `emd_hht` | no | 3.5115 | 0.0 | — | correct rejection |
| `wavelet_morlet` | no | 3.6315 | 0.0 | — | correct rejection |

**Consensus: none.**  Three tools produced individual 3–5σ candidates, but at
three different frequencies and from two families in separate clusters
(2.6675 Hz Fourier, 4.3853/2.2290 Hz periodograms); no cluster contains two
independent families.  The two PDS implementations and HENDRICS found 3σ
fluctuations but their model comparison rejected them (ΔBIC < 0).  The
dynamical-PDS z-score is a descriptive diagnostic, not a calibrated
false-alarm probability; its noise trigger is exactly why it is not allowed to
create a consensus alone.

## 4. What the benchmark does not show

- It does not show that any tool is universally best.  The ranking changes with
  rms, Q, red-noise slope, sampling and count rate.
- It does not validate the astrophysics of a real QPO.
- It does not test the external tools (XSPEC, MaLTPyNT, GHATS, QhX,
  QPOEstimation, BayesPSD, QPOML), which are documented but not shipped.
- The Bayesian rms posterior is biased low (0.066 vs 0.15); do not quote it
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
Bayes < periodograms < WWZ < PDM) is stable.  Bayes uses an adaptive prior: a
fast PDS prefit narrows the frequency/Q prior when a candidate exists; on pure
noise it uses the full band and a capped sampler (log BF −0.35).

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
