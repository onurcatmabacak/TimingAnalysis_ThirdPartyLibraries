# Results

This is a results-first repository.  All analysis products were produced in
Docker containers: `qpo/base` plus 18 tool images, runtime `--network none`,
host UID/GID, and no analysis package in the host venv.

## 1. Synthetic benchmarks

| key | truth | sampling |
|---|---|---|
| `SYNTH_QPO_X-ray` | 1.500 Hz, rms 0.15, Q=8, no red noise | 20 ks, 0.1 s bins (200 000 points) |
| `SYNTH_NOQPO_X-ray` | no QPO, Poisson noise only | same |
| `SYNTH_PHASE_X-ray` | 1.5 Hz; soft rms 0.30, hard rms 0.10, 0.10-cycle lag | 2000 s NICER-like event list |
| `SYNTH_MB_X-ray` + `SYNTH_MB_optical` | shared 0.5 Hz QPO, independent noise | 2000 s, 0.1 s bins |

Generate with `pipeline/simulate.py` and `pipeline/simulate_events.py`.

## 2. Strong-QPO recovery (14 detectors, all containerised)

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
| `vmd4qpo` | decomposition | no | 1.498366 | 2.1 | — | — | 8.8 |
| `wavelet_morlet` | wavelet | no | 1.632662 | 0.8 | — | — | 55.7 |
| `pdm_phase` | periodogram | no | 3.534076 | 1.9 | — | — | 80.9 |
| `emd_hht` | decomposition | no | 3.421183 | 0.0 | — | — | 16.5 |
| `vmd_qpo` | decomposition | no | 0.147960 | 2.0 | — | — | 50.0 |

**Consensus:** 9/14 detected, 5 independent families, weighted mean
**1.5378 Hz**, spread **0.1019 Hz**, best fit **1.506250 Hz** from
`bayes_lorentz`.  The injected 1.500 Hz lies inside the spread.

- Three Fourier front ends (reference, Stingray, HENDRICS) agree within
  0.0002 Hz.  The HENDRICS **event-list** path (HENreadevents → HENlcurve →
  HENfspec) recovers 1.500019 Hz on `SYNTH_EVENT_X-ray`.  HENDRICS is a real third-party container, not a reimplementation.
- `vmd4qpo` (Qin et al. 2026) extracts a mode at **1.49837 Hz** with rms
  **0.139**; its 2.1σ Monte Carlo variance is below the detection threshold, so
  it is reported as a decomposition and listed as **supporting**, not as an
  independent detection.
- The Bayesian frequency is 0.008 Hz above the PDS value (~0.06 FWHM); the rms
  posterior median is 0.066 (injected 0.15).  Frequency robust, amplitude
  caveated.
- PDM/EMD/VMD and the Morlet wavelet fail on this broad stationary QPO; the
  caveats are in `docs/CAVEAT_MATRIX.md`.

## 3. Pure-noise control (14 detectors)

| tool | detected | f [Hz] | σ | result |
|---|:--:|---:|---:|---|
| `stingray_dynamical` | yes | 2.6675 | 5.25 | false positive (descriptive z-score) |
| `astropy_lsp` | yes | 4.3853 | 3.37 | false positive (periodogram) |
| `pyastronomy_glsp` | yes | 2.2290 | 3.28 | false positive (periodogram) |
| `wwz_libwwz` | no | 3.9447 | 2.04 | below threshold |
| `bayes_lorentz` | no | 2.9901 | 0.0 | log BF −0.35 |
| `gp_celerite` | no | 2.3572 | 0.68 | correct rejection |
| `hendrics_pds` | no | 0.0078 | 1.29 | correct rejection |
| `pds_lorentz` | no | 0.0339 | 3.12 | correct rejection (ΔBIC < 0) |
| `stingray_pds` | no | 0.0339 | 3.06 | correct rejection (ΔBIC < 0) |
| `pdm_phase` | no | 1.5866 | 1.42 | correct rejection |
| `vmd_qpo` | no | 0.4142 | 1.98 | correct rejection |
| `vmd4qpo` | no | 2.7880 | 0.0 | correct rejection |
| `emd_hht` | no | 3.5115 | 0.0 | correct rejection |
| `wavelet_morlet` | no | 3.6315 | 0.0 | correct rejection |

**Consensus: none.**  Three tools produced individual 3–5σ candidates at three
different frequencies from two separate clusters; no cluster contains two
independent families.  The dynamical-PDS z-score is descriptive; its noise
trigger is why it cannot create a consensus alone.

## 4. Phase-resolved spectral timing

`SYNTH_PHASE_X-ray` (NICER-like event list, soft 0.5–2 keV, hard 2–10 keV):

| quantity | injected | recovered |
|---|---:|---:|
| soft-band rms | 0.30 | **0.289** |
| hard-band rms | 0.10 | **0.096** |
| soft/hard lag | 36° (0.10 cycle) | **−31.3°** |
| soft-band significance | — | 37σ |

The lag sign follows the Fourier convention; the magnitude is recovered.  The
phase curves and hardness curve are in
`outputs/phase_resolved/SYNTH_PHASE_X-ray/phase_resolved.png`.

## 4b. Spectral timing

`SYNTH_PHASE_X-ray` in four bands (reference 0.5–1 keV):

| band [keV] | rms | coherence | lag [deg] |
|---|---:|---:|---:|
| 0.5–1 | 0.277 | 1.000 | 0.0 |
| 1–2 | 0.287 | 0.990 | −0.8 |
| 2–4 | 0.103 | 0.843 | −26.8 |
| 4–10 | 0.107 | 0.930 | −32.8 |

The rms drop and increasing lag reproduce the injected energy dependence.
Phase-resolved PHA spectra are written for each of 8 phase bins; an
RMF/ARF-aware XSPEC fit is the remaining step.

## 5. Cross-band coherence and lag

`SYNTH_MB_X-ray` + `SYNTH_MB_optical` share a 0.5 Hz QPO but have independent
photon noise.  The multiband container, using Welch coherence/CSD on a common
0.1 s grid:

| quantity | value |
|---|---:|
| peak coherence | **0.867** |
| frequency | **0.5029 Hz** |
| lag | **−4.3°** (−0.024 s) |
| expected | coherence ≫ 0, lag ≈ 0 |

A **real same-observation** test used the XMM-Newton PN `RATE1`/`RATE4` columns
of RE J1034+396 (soft 0.2–0.5 keV, hard 2–4.5 keV): peak coherence 0.0148,
99.9% threshold 0.0192, no significant coherence.  The reason is low count rate
and no QPO in this 2010 observation.  A multi-instrument simultaneous dataset
is still open.

## 6. Real public data (automated download and containers)

| source | data | tools | result |
|---|---|---|---|
| **OJ 287** | TESS sector 44, 15 279 bins, 2.08 Ms | LSP, WWZ, GP, PDM | 1/4 detected; WWZ 24.1 d at 9.4σ; LSP 3.8 d peak is **window-contaminated** (flagged); no consensus |
| **S5 0716+714** | TESS sector 20, 17 626 bins, 2.27 Ms | LSP, WWZ, GP, PDM | 1/4 detected; WWZ 26.3 d at 4.2σ; LSP window-contaminated; no consensus |
| **RE J1034+396** | XMM-Newton EPIC-pn PPS, 734 044 bins, 13 GTIs | PDS, Stingray PDS | no detection at 2.7×10⁻⁴ Hz; gapped PDS inside GTIs; 90% rms limit 6.3% at the expected frequency |

The TESS LSP case is the clearest band lesson: the 3.8 d peak is a harmonic of
the sampling window, not a QPO.  `astropy_lsp` now computes the spectral window,
flags the candidate, and the comparator refuses to count a window-contaminated
peak.  The WWZ peaks at 24–26 d are comparable to the TESS sector length and are
also treated as candidate systematics, not a consensus.

## 7. Upper limits for non-detections

| source | tool | f [Hz] | rms90 |
|---|---|---:|---:|
| `SYNTH_QPO_X-ray` (injected 0.15) | pds_lorentz | 1.5 | 0.1289 |
| `SYNTH_QPO_X-ray` | stingray_pds | 1.5 | 0.1289 |
| `SYNTH_QPO_X-ray` | hendrics_pds | 1.5 | 0.1287 |
| `SYNTH_NOQPO_X-ray` | pds_lorentz | 1.5 | 0.00859 |
| `SYNTH_NOQPO_X-ray` | stingray_pds | 1.5 | 0.00861 |
| `SYNTH_NOQPO_X-ray` | hendrics_pds | 1.5 | 0.01219 |
| `REJ1034_X-ray` | pds_lorentz | 2.7×10⁻⁴ | 0.0627 |
| `REJ1034_X-ray` | stingray_pds | 2.7×10⁻⁴ | 0.0636 |
| `SYNTH_QPO_X-ray` | astropy_lsp (coherent sinusoid) | 1.5 | 0.0028 |
| `SYNTH_NOQPO_X-ray` | astropy_lsp (coherent sinusoid) | 1.5 | 0.0015 |
| `SYNTH_QPO_X-ray` | wwz_libwwz (candidate) | 1.482 | 0.1487 |
| `SYNTH_QPO_X-ray` | gp_celerite (candidate) | 1.495 | 0.1876 |
| `SYNTH_QPO_X-ray` | bayes_lorentz (posterior 90%) | 1.506 | 0.0656 |
| `SYNTH_NOQPO_X-ray` | bayes_lorentz (posterior 90%) | 2.990 | 0.0017 |

## 8. Energy calibration and ingestion

- PI→keV mission adapters: NICER 0.01, XMM 0.001, NuSTAR 0.04, Swift 0.01
  keV/channel; RXTE/HXMT/Chandra require `EBOUNDS` or an explicit override.
- A PI column without `EBOUNDS` and without a scale now **raises** instead of
  silently skipping the energy filter.
- TESS BTJD is detected from the column unit; XMM MET seconds are not mistaken
  for days.
- Gapped regular X-ray light curves are processed inside GTIs; no zero filling.

## 9. What the benchmark does not show

- It does not prove any tool is universally best; ranking changes with band,
  sampling, rms, Q and red noise.
- The real TESS/XMM peaks are candidate systematics, not QPO claims.
- The Bayesian rms is biased low (0.066 vs 0.15).
- The PDS upper limit is analytic (line-template integrated excess); the LSP
  limit is a coherent-sinusoid limit, not a broad-line integrated rms; the WWZ
  and GP limits are evaluated at their candidate frequency.  None is a full
  injection-recovery limit.
- Images are local (`qpo/*:latest`); IDs are in `docs/image_digests.json`.

## 10. Reproduce

```bash
make images
make demo
make control
make phase
make multiband
python pipeline/validate_outputs.py
```

Autonomous real-data example:

```bash
python pipeline/autonomous.py --catalog "S5 0716+714"
```

Reports: `outputs/report/<source>/report.html`.  Every `run.json` records the
image, image ID, command and input SHA-256.
