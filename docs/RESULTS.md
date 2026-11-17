# Results

This is a results-first repository.  The committed results come from two
synthetic sources so that every number is reproducible without downloading
data.

## 1. Benchmark setup

| key | truth | sampling |
|---|---|---|
| `SYNTH_QPO_X-ray` | 1.500 Hz, rms 0.15, Q=8, no red noise | 20 ks, 0.1 s bins (200 000 points) |
| `SYNTH_NOQPO-X-ray` | no QPO, Poisson noise only | same sampling |

Generate both with `pipeline/simulate.py` (seeds 7 and 11).

## 2. Strong-QPO recovery

Committed run on `SYNTH_QPO_X-ray` (2026-11-17, Python 3.12, 1–3 workers):

| tool | family | detected | f [Hz] | σ | ΔBIC | log BF | wall [s] |
|---|---|:--:|---:|---:|---:|---:|---:|
| `bayes_lorentz` | bayes | yes | 1.497962 | 114 | — | 6526 | 44.4 |
| `stingray_pds` | fourier | yes | 1.498366 | 37.1 | 10 175 | — | 3.5 |
| `pds_lorentz` | fourier | yes | 1.498366 | 37.1 | 10 175 | — | 3.3 |
| `gp_celerite` | gp | yes | 1.494666 | 34.0 | 1 140 | — | 10.4 |
| `stingray_dynamical` | fourier | yes | 1.510018 | 9.0 | — | — | 3.8 |
| `astropy_lsp` | periodogram | yes | 1.458228 | 6.6 | — | — | 42 |
| `pyastronomy_glsp` | periodogram | yes | 1.560169 | 5.7 | — | — | 15.2 |
| `wwz_libwwz` | wavelet | yes | 1.482447 | 3.5 | — | — | 65.6 |
| `wavelet_morlet` | wavelet | no | 1.632662 | 0.0 | — | — | 36.5 |
| `pdm_phase` | periodogram | no | 3.534076 | 1.9 | — | — | 63.5 |
| `emd_hht` | decomposition | no | 3.425457 | 0.0 | — | — | 14.4 |
| `vmd_qpo` | decomposition | no | 0.147960 | 2.0 | — | — | 52.6 |

**Consensus:** 8/12 detected, 5 independent families, weighted mean
**1.547 Hz**, spread **0.102 Hz**, best fit **1.49796 Hz** from
`bayes_lorentz` (the highest-evidence member).  The injected 1.500 Hz lies
inside the spread.

### Interpretation

- The two Fourier PDS implementations agree to 10⁻⁶ Hz and are the fastest
  accurate methods.  This is the expected result: for regular, high-count data,
  the PDS is the right tool.
- `bayes_lorentz` agrees at 0.001 Hz and gives the largest evidence, at 13× the
  runtime of the PDS.
- `gp_celerite` recovers the frequency with a 0.005 Hz offset and ΔBIC ≈ 1140;
  the GP kernel is flexible enough to absorb part of the line.
- The periodograms (`astropy_lsp`, `pyastronomy_glsp`) peak 0.04–0.06 Hz away
  from 1.5 Hz.  This is **not** a bug: the injected line is broad
  (FWHM 0.19 Hz), so a single-frequency sinusoid fits a random phase inside the
  line.  Their σ values are smaller because they do not fit a line width.
- `wwz_libwwz` detects the QPO at 1.482 Hz but with a modest σ = 3.5, reflecting
  the trial factor over time and frequency.
- `wavelet_morlet` does not claim a detection: its smooth-continuum null is
  conservative, and a stationary broad QPO is already a PDS feature.
- `pdm_phase`, `emd_hht` and `vmd_qpo` fail on this signal.  PDM assumes phase
  coherence over the full baseline, which a Q≈8 QPO does not have.  EMD/VMD
  split the stochastic signal across modes and rank a low-frequency trend or a
  high-frequency IMF above the QPO.  These are method limitations, not
  implementation excuses.

## 3. Pure-noise control

`SYNTH_NOQPO-X-ray`, four tools:

| tool | detected | f [Hz] | σ | ΔBIC | result |
|---|:--:|---:|---:|---:|---|
| `astropy_lsp` | yes | 4.385 | 3.37 | — | false positive (periodogram) |
| `gp_celerite` | no | 2.357 | 0.68 | −29.6 | correct rejection |
| `pds_lorentz` | no | 0.0339 | 3.12 | −12.7 | correct rejection (ΔBIC < 0) |
| `stingray_pds` | no | 0.0339 | 3.06 | −13.1 | correct rejection (ΔBIC < 0) |

**Consensus: none.**  One white-noise periodogram produced a 3.4σ peak; the
PDS tools found a 3σ fluctuation but their model comparison rejected it
(ΔBIC < 0).  This is exactly why the comparator requires two independent
families: a single-method 3σ result is not a detection.

## 4. What the benchmark does not show

- It does not show that any tool is universally best.  The ranking changes with
  rms, Q, red-noise slope, sampling and count rate.
- It does not validate the astrophysics of a real QPO.
- It does not test the heavy tools (XSPEC, HENDRICS, MaLTPyNT, GHATS), which
  are external in this release.
- The Bayesian rms posterior (0.40) is larger than the injected 0.15; the
  frequency is well constrained, the amplitude is not.  Do not quote the
  Bayesian rms as a measurement without a prior check.

## 5. Reproduce

```bash
python pipeline/simulate.py --key SYNTH_QPO-X-ray --duration 20000 --dt 0.1 \
    --qpo-freq 1.5 --qpo-rms 0.15 --qpo-q 8 --red-rms 0.0 --seed 7
python pipeline/prepare_inputs.py --source SYNTH_QPO-X-ray --force
python pipeline/run_tools.py --source SYNTH_QPO-X-ray \
    --tools pds_lorentz,stingray_pds,stingray_dynamical,astropy_lsp,pyastronomy_glsp,wwz_libwwz,wavelet_morlet,pdm_phase,gp_celerite,bayes_lorentz,emd_hht,vmd_qpo \
    --jobs 3 --timeout 900
python pipeline/collect_results.py
python pipeline/compare_qpo_tools.py --source SYNTH_QPO-X-ray
python pipeline/score_fits.py --source SYNTH_QPO-X-ray
python pipeline/make_report.py --source SYNTH_QPO-X-ray
```

For the control:

```bash
python pipeline/simulate.py --key SYNTH_NOQPO-X-ray --duration 20000 --dt 0.1 \
    --qpo-rms 0.0 --red-rms 0.0 --seed 11
python pipeline/prepare_inputs.py --source SYNTH_NOQPO-X-ray --force
python pipeline/run_tools.py --source SYNTH_NOQPO-X-ray \
    --tools pds_lorentz,stingray_pds,astropy_lsp,gp_celerite --jobs 2
python pipeline/compare_qpo_tools.py --source SYNTH_NOQPO-X-ray
```

Runtime depends on the machine; the relative ordering (PDS ≪ GP < Bayes <
periodograms < WWZ) is stable.

## 6. Adding a result

1. Add the source manifest and raw product (or the simulation command).
2. Run the tools and commit the envelopes.
3. Add a row to this file with the command and date.
4. Add any disagreement to `docs/CAVEAT_MATRIX.md`.
5. Regenerate `outputs/qpo_catalog.json` and `docs/RESULTS.md` from the
   envelopes, not by hand-editing numbers.
