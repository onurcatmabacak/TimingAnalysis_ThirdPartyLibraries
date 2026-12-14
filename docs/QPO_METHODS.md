# QPO methods: what each one assumes, and when it lies

A quasi-periodic oscillation is a narrow excess in a time series' power
spectrum, usually described by a centroid frequency `f0`, a width (FWHM or
quality factor `Q = f0/FWHM`), and a fractional rms amplitude.  “Quasi” is the
important word: the signal is not a coherent clock, and most disagreement
between tools comes from how each one treats that incoherence.

## 1. The five numbers every result needs

| quantity | why it matters |
|---|---|
| `f0` | the science number; always quote the resolution `1/T` next to it |
| `FWHM` or `Q` | distinguishes a broad noise feature from a narrow QPO |
| `rms` | amplitude; a 3σ QPO with 0.5% rms is not the same as one with 15% |
| significance | must name the null: white noise, red noise, or a specified model |
| baseline `T` and bin `dt` | set the resolution and the Nyquist frequency |

A frequency without `T`, and a significance without a null, are not results.

## 2. Method families

### 2.1 Fourier power spectral density (PDS)

**Assumes:** regularly sampled data (or GTIs with a fixed bin), and that the
PSD is stationary over the segment used to compute it.

**How it works:** bin the counts, FFT, average `m` segments, subtract the
Poisson floor, fit a red-noise continuum plus one or more Lorentzians.  The
likelihood is Gamma-distributed for averaged Leahy/fractional powers:

```
P_j ~ Gamma(shape=m, scale=model_j/m)
```

**Strengths:** fast, well-understood, natural for X-ray event lists; gives
frequency, width and rms in one fit.

**Failure modes:**

- A broad Lorentzian can absorb the red-noise continuum.  This repository ties
  the QPO width to its frequency (`Q = f0/FWHM`) and freezes the continuum
  before fitting the line.
- A single-segment PDS is exponentially noisy; one high bin can look like a
  QPO.  Average segments and require ΔBIC > 0.
- A QPO narrower than the resolution is not a QPO; the fit requires at least
  four resolution elements across the line.

**Tools:** `pds_lorentz`, `stingray_pds`, `bayes_lorentz`, XRONOS `xronos_pds`.

### 2.2 Lomb-Scargle periodogram

**Assumes:** the signal is a sinusoid plus white Gaussian noise; the sampling
can be arbitrary.

**Strengths:** the standard for optical/radio/gamma-ray data; analytic false
alarm probabilities (Baluev) and bootstrap calibration.

**Failure modes:**

- The null is white noise.  Red noise produces low-frequency peaks that look
  highly significant; the FAP is then meaningless.
- A broad QPO is not a sinusoid; the peak can sit anywhere inside the line.
- The number of independent frequencies is large; a 3σ peak in a million-bin
  periodogram is expected by chance.

**Tools:** `astropy_lsp`, `pyastronomy_glsp`.

### 2.3 Weighted Wavelet Z-transform (WWZ)

**Assumes:** the oscillation is localized in time; the local mean and variance
can be estimated with a sliding window.

**Strengths:** tracks a transient QPO and its frequency evolution; handles
uneven sampling.

**Failure modes:**

- The trial factor over time and frequency is large; a single hot cell is not a
  detection.
- The decay constant sets the time–frequency trade-off; a bad choice smears or
  fragments the signal.
- The null is not unique; this adapter uses a χ² approximation plus an optional
  Monte Carlo.

**Tools:** `wwz_libwwz`, WWZ/Foster, `libwwz`.

### 2.4 Morlet continuous wavelet transform

**Assumes:** a locally sinusoidal signal; the scale–frequency mapping depends on
the wavelet's central frequency.

**Strengths:** excellent time–frequency maps; fast with the FFT backend.

**Failure modes:**

- White-noise wavelet power grows with scale; normalise by scale or by a noise
  model.
- Edge effects at the start/end of the series.
- A stationary broad QPO is already a PSD feature; the wavelet adds no
  independent evidence unless the signal is time-localized.

**Tools:** `wavelet_morlet`.

### 2.5 Gaussian processes

**Assumes:** the light curve is a realisation of a stationary Gaussian process;
the null is a damped random walk (DRW) and the alternative adds a damped
oscillator.

**Strengths:** handles uneven sampling natively; the DRW is the community
standard for AGN optical variability; model comparison is well defined.

**Failure modes:**

- The kernel is an assumption.  A QPO kernel can absorb red noise, and a DRW
  can absorb a long-timescale QPO.
- The likelihood is sensitive to the error bars and to outliers.
- A QPO in a non-stationary light curve violates the stationarity assumption.

**Tools:** `gp_celerite`, `qpo_estimation` (GP/Whittle evidence), `qpoml` (supporting ML probability).

### 2.6 Bayesian evidence / nested sampling

**Assumes:** a parametric PSD model and priors on its parameters.

**Strengths:** the Bayes factor compares models rather than rejecting a null;
it naturally penalizes extra parameters; it gives a posterior on `f0`.

**Failure modes:**

- Evidence is prior-sensitive; a wide `rms` prior can hide a weak line.
- Nested sampling is slow; the adapter decimates the PDS statistically
  (summing neighbouring bins, increasing the Gamma shape).
- A large Bayes factor for “QPO vs red noise” does not prove the QPO is
  astrophysical rather than instrumental.

**Tools:** `bayes_lorentz`, `qpo_estimation` (BayesPSD removed: stale).

### 2.7 Phase dispersion minimization (PDM)

**Assumes:** the signal is coherent over the whole baseline and repeats with a
fixed shape.

**Strengths:** detects non-sinusoidal periodicities; cheap; robust to shape.

**Failure modes:**

- A broad QPO loses phase coherence after `~Q/f0`; folding the whole baseline
  smears it.  PDM should be applied to a short segment, not a 20 ks exposure.
- Aliases and harmonics.

**Tools:** `pdm_phase`.

### 2.8 EMD / Hilbert-Huang transform

**Assumes:** the signal is a sum of intrinsic mode functions with slowly varying
instantaneous frequencies.

**Strengths:** adaptive, no Fourier basis; useful for non-stationary and
non-linear signals.

**Failure modes:**

- Mode mixing; the number of modes and the EEMD noise change the answer.
- No native significance; this adapter uses a Monte Carlo on IMF variance.
- A stochastic QPO may be split across modes.

**Tools:** `emd_hht`, `vmd4qpo`.

### 2.9 Variational Mode Decomposition (VMD)

**Assumes:** the signal is a sum of `K` narrow-band modes around unknown centre
frequencies.

**Strengths:** good for phase-resolved QPO tracking; less mode mixing than EMD.

**Failure modes:**

- `K` and the bandwidth parameter `alpha` must be chosen; a low-frequency trend
  can dominate the energy ranking.
- The centre frequency is not a statistical detection.

**Tools:** `vmd_qpo`, `vmd4qpo`.

## 3. Significance and the look-elsewhere effect

Every search over `N_f` independent frequencies pays a trials penalty.  For a
single-frequency test with p-value `p`, the post-trial probability is roughly

```
p_trial ≈ 1 - (1 - p)^N_f
```

Tools handle this differently:

- **Lomb-Scargle:** Baluev's analytic FAP includes the search band; bootstrap
  calibration is a cross-check.
- **PDS:** the likelihood ratio is per-bin; the number of bins enters through
  the ΔBIC penalty.  A 3σ bin in 10⁵ bins is not a detection.
- **WWZ/wavelet:** the trial factor is over time and frequency; Monte Carlo is
  the honest route.
- **GP/Bayes:** the evidence integrates over the prior volume; it is not a
  post-trial p-value, but it is also not immune to a flexible alternative.

This repository's comparator applies a **uniform** threshold: the tool's own
`detected` flag, plus 3σ or log Bayes factor ≥ 5, plus at least two
independent method families for a consensus.  The last condition is the
strongest defence against a single-method false positive.

## 4. Red noise is the default, not the exception

AGN and X-ray binaries are red-noise dominated.  A white-noise periodogram will
always find a “QPO” at the lowest frequency.  Three defences:

1. Fit a red-noise continuum (power law or bending power law) before the line.
2. Use a GP/DRW null for uneven data.
3. Run the same method on a pure-noise control with the same sampling and
   count rate; if the control also “detects”, the method is not calibrated.

`SYNTH_NOQPO_X-ray` is that control.  In the committed run, three of sixteen tools
produced 3.1–5.1σ candidates at different frequencies (one-sided convention) and none produced a
consensus — which is the expected behaviour, not a failure of the framework.

## 5. Sampling, gaps and the window function

- A regular PDS assumes contiguous bins.  Gaps create aliases; use GTIs and
  either fill with a gap-aware method or compute the spectral window.
- For uneven data, the window function can produce peaks at the observing
  cadence (1 day, 1 month, 1 year).  Always plot the window.
- The frequency resolution is `1/T`, not `1/(N dt)`.  Two tools that differ by
  less than `1/T` agree, even if their formal errors are smaller.

## 6. Broad versus coherent QPOs

| type | example | best methods | trap |
|---|---|---|---|
| coherent (Q ≫ 10) | kHz QPO, pulsar | PDS, phase folding, PDM | harmonics and aliases |
| broad (Q ≈ 2–10) | type-C QPO, AGN mHz | PDS + Lorentzian, Bayes | different tools peak at different places; the weighted mean is over-precise |
| transient | GRB, state transition | dynamical PDS, WWZ, wavelet | trial factor over time |
| non-stationary | changing-look AGN | GP with time-dependent kernel, wavelet | stationarity assumption |

## 7. Phase-resolved and spectral-timing follow-up

Once a QPO is established, the interesting physics is in its phase dependence:

- phase-resolved spectroscopy (XSPEC/ISIS, Stingray event selection);
- covariance spectra and lags (`stingray`, `pylag`, MaLTPyNT);
- rms spectra (energy-dependent amplitude);
- QPO phase lags (hard vs soft).

These are outside the current comparison matrix but are the natural next layer;
see [`ROADMAP.md`](ROADMAP.md).

## 8. Injection/recovery is the referee

For a known injected signal, measure:

- **recovery rate** at a given rms and `Q`;
- **frequency bias** `|f_rec - f_true| / (1/T)`;
- **rms bias**;
- **false-positive rate** on a pure-noise control;
- **runtime**.

`pipeline/simulate.py` + `pipeline/score_fits.py` implement this.  A tool that
wins on one strong QPO but fails the control is not the best tool; it is the
most optimistic one.

## 9. A decision tree

```text
regular sampling? ── yes ──> PDS (Stingray/reference) + Bayes
        │                         │
        │                         └─ transient? add dynamical PDS
        no
        │
        ├─ long baseline, red noise? ──> GP (DRW vs QPO)
        ├─ coherent, non-sinusoidal? ──> PDM on a short segment
        ├─ transient? ──> WWZ / wavelet
        └─ sparse, white noise? ──> Lomb-Scargle + bootstrap
```

Then run at least two independent families and compare.  If they disagree by
more than the QPO width, the correct answer is “unresolved”, not the average.
