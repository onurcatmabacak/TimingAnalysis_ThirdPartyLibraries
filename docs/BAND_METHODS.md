# Does the band change the method? Yes.

A QPO search is a sampling problem before it is an astrophysics problem.
The same 1.5 Hz signal is trivial in a 0.1 s X-ray light curve and invisible in
a nightly optical survey.

## 1. Lomb-Scargle: implemented, but not universal

Two independent implementations are in the runnable matrix:

- `astropy_lsp` — fast/chi2 Lomb-Scargle, Baluev FAP, bootstrap, spectral-window
  test;
- `pyastronomy_glsp` — generalized Lomb-Scargle with an independent
  implementation and analytic FAP.

Lomb-Scargle is the right first tool for **unevenly sampled** optical, IR, radio
and gamma-ray data.  It is not the right first tool for a regular X-ray PDS:
for a broad QPO (Q≈8) a single-frequency sinusoid fits a random phase inside the
line, so the LSP peak is offset by ~0.04–0.06 Hz and its σ is not comparable to
a Lorentzian fit.

On the synthetic strong source:

| method | f [Hz] | σ |
|---|---:|---:|
| PDS / Stingray / HENDRICS | 1.4982–1.4984 | 37 |
| astropy LSP | 1.4582 | 6.6 |
| PyAstronomy GLSP | 1.5602 | 5.7 |

All three are “correct” within the 0.19 Hz line width, but the PDS is the precise
measurement.

## 2. Real TESS data: the window matters

Two real TESS blazars were downloaded automatically and analysed with the
planner's uneven-data set (LSP, WWZ, GP, PDM):

| source | bins/baseline | LSP | WWZ | GP | PDM | consensus |
|---|---|---|---|---|---|---|
| OJ 287 (sector 44) | 15 279 / 2.08 Ms | **window-contaminated** 3.8 d | 24.1 d, 9.4σ | no | no | none |
| S5 0716+714 (sector 20) | 17 626 / 2.27 Ms | **window-contaminated** | 26.3 d, 4.2σ | no | no | none |

The OJ 287 3.8 d LSP peak is a harmonic of the TESS sampling window (7.6 d).
`astropy_lsp` now computes the window, flags the candidate, sets its
significance to zero, and the comparator refuses to count it.  The 24–26 d WWZ
peaks are comparable to the sector length and are not treated as a consensus.
This is what a production periodogram must do.

## 3. Tool selection by band

| band | typical sampling | first tools | avoid |
|---|---|---|---|
| X-ray (NICER/XMM/NuSTAR/RXTE) | regular or gapped regular, event lists | `pds_lorentz`, `stingray_pds`, `hendrics_pds`, `bayes_lorentz` | raw LSP on regular data; PDM for broad QPOs |
| gamma-ray (Fermi-LAT, GRB) | uneven, sparse | `astropy_lsp`, `wwz_libwwz`, `gp_celerite` | PDS without continuous coverage |
| optical/UV (TESS/Kepler) | 2-min/20-s with gaps | `astropy_lsp`, `wwz_libwwz`, `gp_celerite`, `pdm_phase` | PDS on gapped TESS without GTIs |
| radio/sub-mm | uneven monitoring | `astropy_lsp`, `wwz_libwwz`, `gp_celerite` | white-noise FAP on red noise |
| IR (WISE/Spitzer) | sparse | `astropy_lsp`, `gp_celerite` | short-baseline periodograms |

## 4. The practical rule

1. **Regular or GTI-gapped X-ray**: PDS, fit the line, compare to a red-noise
   null, then Bayesian evidence.
2. **Uneven optical/radio/gamma**: LSP + WWZ + GP; demand a second family and
   check the window.
3. **Always**: quote `1/T`, the band, the sampling, and the null.  A frequency
   without those is not a measurement.

The planner encodes this logic; the real TESS cases show why it matters.
