# Object classes: expected QPOs and per-class pitfalls

The planner uses the `class` field in `source.json` to decide which methods are
appropriate.  The class also sets expectations for frequency, coherence and
data volume; a 1.5 Hz QPO in an AGN and a 1.5 Hz QPO in a black-hole binary mean
different things.

## 1. Quick reference

| class | typical QPO frequency | typical coherence | best data | first methods |
|---|---|---|---|---|
| AGN (NLS1/Seyfert) | 10⁻⁵–10⁻³ Hz (X-ray); days–years (optical/radio) | low–moderate | long XMM/NICER, TESS, monitoring | PDS + Bayes; LSP/WWZ/GP |
| stellar-mass BH LMXB | 0.1–30 Hz (type-C); 0.01–1 Hz (type-B/A) | moderate–high | NICER, RXTE, HXMT | PDS, dynamical PDS |
| NS LMXB (atoll/Z) | 5–60 Hz (normal branch); 300–1200 Hz (kHz) | high | RXTE, NICER | fine-bin PDS, XSPEC |
| HMXB | 10⁻³–1 Hz; pulsations | variable | XMM, NuSTAR | PDS + pulse removal |
| ULX | 0.01–0.2 Hz | low | long XMM/NuSTAR | PDS, Bayes |
| HLX | mHz; often undetected | unknown | XMM, Swift | Bayesian PDS, upper limits |
| GRB | 0.01–10 Hz | low | Swift, Fermi, NICER | WWZ/wavelet, LSP |

## 2. AGN

**X-ray mHz QPOs.**  The canonical case is RE J1034+396 at ~2.7×10⁻⁴ Hz.  The
signal is broad (Q ~ 5–20) and sits on a steep red-noise continuum.  A PDS with
16 averaged segments and a bending power-law null is the right first pass; a
Bayes factor is the right second pass.  A white-noise Lomb-Scargle FAP is not.

**Optical/radio days–years.**  TESS and monitoring campaigns produce unevenly
sampled light curves with red noise and a window function at the observing
cadence.  Use GP (DRW vs QPO) and WWZ; a Lomb-Scargle peak at the lowest
frequency is usually the red noise, not a QPO.

**Pitfalls.**

- A single epoch is not a periodicity.  Repeat across observations.
- The QPO frequency can drift; a global PDS smears it.  Use a dynamical PDS or
  wavelet.
- Accretion-disc and jet variability can mimic a QPO; a multi-band detection is
  much stronger than a single-band one.

## 3. Stellar-mass black-hole LMXBs

**Type-C QPOs** (0.1–30 Hz) are the workhorse: narrow, strong, and tied to the
hard-intermediate state.  Use NICER/RXTE event lists, 0.01–0.1 s bins, a PDS
with 8–32 segments, and a multi-Lorentzian fit.  The frequency tracks the
spectral state, so analyse state-resolved segments rather than a whole outburst.

**Type-B/A QPOs** are lower-frequency and more coherent/transient; a dynamical
PDS or WWZ is appropriate.

**Pitfalls.**

- Dead time and detector dropouts distort the PDS; MaLTPyNT's cross-PDS is the
  NuSTAR-specific cure.
- A type-C QPO can have harmonics; a single Lorentzian is not the full model.
- The QPO rms is energy-dependent; a 2–20 keV PDS is not the same as 0.5–10 keV.

## 4. Neutron-star LMXBs

**Atoll sources** show kHz QPOs (300–1200 Hz) and broad low-frequency noise.
The data need sub-millisecond bins, barycentric correction and careful Poisson
noise treatment.  A 20 ks NICER observation has ~10⁶ counts; the PDS is
well-sampled, but the QPO can drift on seconds timescales.

**Z sources** show horizontal-branch, normal-branch (~6 Hz in Sco X-1) and
flare-branch QPOs.  The normal-branch QPO is broad and strong; the
horizontal-branch QPO is subtle.

**Pitfalls.**

- Pulsations (e.g. SAX J1808 at 401 Hz) must be removed or they dominate the PDS.
- Burst oscillations are coherent and short-lived; a global PDS dilutes them.
- The kHz QPO frequency can change by tens of Hz within an observation.

## 5. High-mass X-ray binaries

Wind-fed pulsars show stochastic variability and low-frequency QPOs; the pulse
period and its harmonics dominate.  Remove the pulse (ephemeris folding) before
searching for a QPO.  Cyclotron lines affect the energy band but not the timing
analysis.

## 6. Ultraluminous X-ray sources

M82 X-1 is the best case: a ~54 mHz QPO with a possible 3:2 sister.  The data
are long XMM/NuSTAR exposures with low count rates; the Poisson floor and the
background are the limiting systematics.  A Bayesian PDS or a GP with a
bending-power-law null is more honest than a single-periodogram peak.

## 7. Hyper-luminous X-ray sources

ESO 243-49 HLX-1 is the archetype.  The data are sparse, the QPO is often not
detected, and the scientifically useful result is an **upper limit** on the
fractional rms at a given frequency.  The framework reports a best candidate
even when `detected=false`; use the `rms_fraction` and its error to quote a
limit, not the frequency.

## 8. Gamma-ray bursts

Prompt and early-afterglow QPOs (e.g. the 50 s QPO in GRB 220711B) are
transient, low-significance and short-lived.  A global periodogram over the
whole afterglow is the wrong tool: use a dynamical PDS or WWZ, and calibrate
the trial factor with simulations that match the burst duration and count rate.

## 9. Choosing `class` in a manifest

`class` is one of `agn`, `bh_lmxb`, `ns_lmxb`, `hmxb`, `ulx`, `hlx`, `grb` (or
`any`).  It affects:

- whether the planner recommends high-frequency methods (NS/BH) or long-baseline
  periodograms (AGN);
- which caveats are shown in the report;
- how the catalogue groups sources.

If you are unsure, use `any`: the planner will still enforce the sampling and
band constraints, and the report will not over-claim a class-specific
interpretation.
