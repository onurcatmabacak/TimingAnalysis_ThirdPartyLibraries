# Literature coverage

This is an evidence-based coverage map, not a claim that the registry contains
“every QPO tool”.  It was produced by a read-only sweep of the public
literature and package metadata on **2026-11-17**.

## 1. How the sweep was done

Seven arXiv API queries were run (titles + abstracts), with 40 results each:

| query | focus |
|---|---|
| `"quasi-periodic oscillation" AND (software OR python OR package OR pipeline)` | tools and methods |
| `... AND (X-ray OR NICER OR RXTE OR XMM)` | high-energy data |
| `... AND (radio OR blazar)` | radio/AGN |
| `... AND (optical OR TESS OR Kepler)` | optical |
| `... AND gamma-ray` | gamma-ray |
| `... AND AGN` | AGN |
| `... AND (wavelet OR "Lomb-Scargle" OR periodogram OR "Gaussian process")` | method papers |

The union contained **166 unique titles**.  The most useful method papers were
then checked against PyPI/GitHub for a licence and an installable package.  The
result is the matrix in [`TOOL_MATRIX.md`](TOOL_MATRIX.md).

## 2. What is covered

| category | implemented or documented |
|---|---|
| Fourier PDS | `pds_lorentz`, Stingray, HENDRICS, MaLTPyNT, XSPEC `powspec`, GHATS |
| Periodograms | astropy Lomb-Scargle, PyAstronomy GLSP, PDM |
| Wavelets | WWZ (libwwz), Morlet (PyWavelets), QhX |
| Gaussian processes | celerite2, EzTao, QPOEstimation |
| Bayesian PSD | `bayes_lorentz`, BayesPSD |
| Decomposition | EMD/HHT (PyEMD), VMD (own + `vmd4qpo`) |
| Machine learning | QPOML (documented) |
| Simulation | PyLCSIM, `pipeline/simulate.py` |

The local matrix deliberately includes two independent implementations of the
same family where possible (reference PDS vs Stingray; astropy LSP vs
PyAstronomy GLSP; own VMD vs `vmd4qpo`), because a single implementation cannot
distinguish a method failure from a coding bug.

## 3. Key method references

These are the papers a user should read before trusting a number.  The list is
deliberately short and stable; it is not a bibliography of every QPO paper.

| topic | reference |
|---|---|
| QPO phenomenology in X-ray binaries | van der Klis 2006, in *Compact Stellar X-ray Sources*; Belloni, Méndez & van der Klis 2002, ApJ 572, 392 |
| Leahy normalisation | Leahy et al. 1983, ApJ 266, 160 |
| Multi-Lorentzian PDS | Belloni, Psaltis & van der Klis 2002, ApJ 572, 392 |
| Lomb-Scargle | Lomb 1976; Scargle 1982; Zechmeister & Kürster 2009, A&A 496, 577 |
| Baluev FAP | Baluev 2008, MNRAS 385, 1279 |
| Weighted wavelet Z-transform | Foster 1996, AJ 112, 1709 |
| PDM | Stellingwerf 1978, ApJ 224, 953 |
| Gaussian processes / celerite | Foreman-Mackey et al. 2017, AJ 154, 220; celerite2 documentation |
| GP QPO search | Hübner et al. 2022, “Searching for quasi-periodic oscillations in astrophysical transients using Gaussian processes” |
| Nested sampling | Skilling 2004; dynesty (Speagle 2020) |
| VMD | Dragomiretskiy & Zosso 2014, IEEE Trans. Signal Process. 62, 531 |
| EMD/HHT | Huang et al. 1998 |
| Stingray | Huppenkothen et al. 2019, JOSS 4, 1393 |
| HENDRICS | Bachetti 2018, ASCL 1804.001 |
| MaLTPyNT | Bachetti 2015, ApJ 800, 109 |
| AGN X-ray QPOs | Gierliński et al. 2008, Nature 455, 369; Vaughan & Uttley 2008; Masterson et al. 2024/2025 |
| ULX QPOs | Strohmayer & Mushotzky 2009; Pasham et al. 2014 |
| GRB QPOs | 2025 reports of high-frequency QPOs in short GRBs; GRB 220711B 50 s QPO |

Where a paper's exact volume/page is uncertain, the title is given instead of a
fabricated citation.  A citation with a wrong DOI is worse than a searchable
title.

## 4. High-value gaps

These are absent from the runnable matrix and are the scientifically defensible
next additions.  They are not silently claimed as implemented.

| candidate | why it matters | licence/runtime | status |
|---|---|---|---|
| **XSPEC `powspec`** | the reference PDS fit for X-ray data | HEASoft, large | documented (`external`) |
| **HENDRICS** | event-list CLI suite with MPI segments | BSD-3, `qpo/hendrics_pds` | **containerised** (light curve + event path) |
| **MaLTPyNT** | dead-time-corrected NuSTAR cross-PDS | BSD-3 + CALDB | documented (`external`) |
| **GHATS** | multi-mission aperiodic timing | ESA download | documented (`external`) |
| **QPOEstimation** | GP + nested-sampling evidence for transients | no licence declared | documented (`external`) |
| **QhX** | wavelet cross-correlation for long AGN baselines | MIT | documented (`external`) |
| **BayesPSD** | Bayesian PSD evidence | BSD-2 | documented (`external`) |
| **vmd4qpo** | improved VMD phase-resolved analysis | GPL-3.0 | **containerised** (pinned upstream clone); independent BSD VMD is local |
| **QPOML** | ML classifier for X-ray binaries | no licence declared | documented (`external`) |
| **REDFIT** | bias-corrected PSD for uneven data | unclear | not implemented |
| **pyLag** | spectral-timing lags/covariance | literature code | not implemented |
| **phase-resolved spectroscopy** | QPO phase dependence | XSPEC/ISIS/Stingray | not implemented |

## 5. Coverage by band

| band | depth in this repository | comment |
|---|---|---|
| X-ray | high | PDS, GP, Bayes, dynamical; HENDRICS containerised; XSPEC/MaLTPyNT documented |
| gamma-ray | medium | LSP/WWZ/GP; no LAT-specific aperture photometry |
| optical/UV | high | LSP/GLSP/WWZ/GP/PDM; TESS ingestion is a recipe, not an automated download |
| IR | medium | same methods; no WISE-specific pipeline |
| radio/sub-mm | medium | LSP/WWZ/GP; no VLA/ALMA calibration |
| multi-band | low | no simultaneous multi-band fitting yet |

## 6. Acceptance rules for a new tool

A tool is added only if it has:

1. a public, verifiable source and licence;
2. a pinned install (venv or Docker) that runs on the canonical light curve;
3. a real or synthetic test with a known QPO;
4. an output envelope and a caveat entry;
5. a pure-noise control result.

The acceptance rule is deliberately stricter than “it is on GitHub”.  A tool
that cannot be installed reproducibly is documented as `external`, not counted
as part of the matrix.
