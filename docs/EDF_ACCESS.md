# Aql X-1 1997-03-01 burst QPO (U37): EDF availability, FS3f decode, and solvability

**Obsid:** 20098-03-08-00 · **Date:** 1997-03-01 · **Archive base:**
`https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00/`

## Verdict (reconciled, after the statistical checks requested by the lead)

| question | verdict |
|---|---|
| Is the **813 → 776 Hz QPO** recoverable from public PPS products? | **YES — RECOVERED from public data**, with honest significance: **PRE-burst 814.2 ± 1.0 Hz, conditional band z = 7.3σ, look-elsewhere-corrected ≈ 7σ** (empirical out-of-QPO noise floor 2.2σ); **POST-burst 772.6 ± 0.7 Hz, 4.6σ conditional / ≈ 4σ corrected — marginal on its own** but predicted by the literature and consistent with the same profile. The shift **814.2 → 772.6 Hz = 41.6 ± 1.2 Hz** matches the published **813 ± 3 → 776 ± 4 Hz (37 ± 5 Hz)** within 1σ. The energy dependence (rms 4.8 % in 2–5 keV vs 8.8–9.0 % in 5–10 keV) reproduces Zhang et al.'s 5 %/9 %. |
| Is the **549.5 Hz** feature in the FS3f burst catcher an alias of 813/776? | **NO.** It is the **published burst NCO at 549 Hz** of Zhang et al. (1998, ApJ 495, L9), recovered from exactly the 14 s burst-catcher product they used; chirp analysis reproduces their ν̇ = 0.14 Hz/s. 813/776 Hz are not burst signals, so they cannot be the parent of 549.5 Hz in this file. |
| Is the **untruncated PCA EDF / raw telemetry** obtainable? | **NO — explicitly no, and it is not needed.** (a) No EDF/ODF product exists in the public RXTE archive: 20+ tested URLs return 404, the archive defines exactly 15 subsystem directories (no edf/odf/raw/level-0), and no RXTE document (Technical Appendix, EDS-modes report, XFF design docs, archive/FAQ pages) defines such a product. (b) Decisive: the burst truncation happened **between the PCA/EDS and the spacecraft, before ground telemetry** (Zhang et al. 1998, §2), so no ground product — public or private — can contain the missing photons. |
| Is U37 **solvable**? | **YES for the requested measurement (813→776 Hz QPO).** NOT solvable: recovering the **61 % of the peak burst second** dropped by the event telemetry — that information never reached the ground and no request can recover it. |

The earlier "blocked" conclusion in `docs/AQL_BURST.md` / U37 was based on (i) 96 s / 100 s
windows and (ii) a narrow-Lorentzian search at the published frequencies. The QPO is
**drift-broadened** (window-averaged FWHM 10–21 Hz) and the burst-window sensitivity was ~1.7–2σ
(§3.1), so the old null was a sensitivity/method limitation, **not evidence of absence**.
This document supersedes that verdict; `docs/AQL_BURST.md` and `docs/UNRESOLVED_ITEMS.md` now
carry the corrected verdict, and the reproducible evidence product (scripts, JSON, PDS, README
and commands) is in [`outputs/aql_burst/`](../outputs/aql_burst/README.md).

---

## 1. What the FS3f burst-catcher product actually contains

File: `pca/FS3f_5f3fe2b-5f3fe39.gz` — 14 s, mode **`CB_125us_1M_0_249_H`**.

FITS structure (verified by reading the file, `outputs/aql_burst/bc_chirp.py`):

| item | value |
|---|---|
| HDUs | `PRIMARY`, `XTE_SA` (14 rows), 2 × `GTI` |
| columns | `Time` (D), **`XeCnt` = `8192I`, TDIM2 = (8192)**, `Spillage` (B), `ModeSpecific` (B) |
| data shape | (14, 8192) = **one 8192-bin histogram per second**, 14 s |
| `TDDES2` | `D[0~4] & E[X1L^X1R^X2L^X2R^X3L^X3R] & C[0~249] & T[0.0;0.0001220703125;8192]` — data **collapsed over all 5 PCUs, all 6 anode chains and all 250 PHA channels**; the only remaining axis is time |
| `1CDLT2` | `0.0001220703125` s = **1/8192 s = 122.0703125 µs exactly**; 8192 × 122.07 µs = 1.000 s |
| `TIMEDEL` | 1.0 s (one row = one second) |
| `TSTART`/`TSTOP` | 99876395 / 99876409 (14 s); `TIMEZERO` = 3.37843167; `MJDREFI` = 49353, `MJDREFF` = 0.000696574074 |
| per-second totals | 992, 16828, 35620, 39705, **41975**, 38045, 30095, 25232, 20385, 17512, 14283, 11750, 9771, 8271 |

**Primary-source confirmation that this is a *single* (1-channel) histogram:** RXTE NRA
Appendix F, *Table Ap.1.23 "Binned Burst Catcher Configurations"*
(<https://heasarc.gsfc.nasa.gov/FTP/xte/nra/appendix_f/RXTE_tech_append.pdf>):

```
Name                     TimeBin   Interval  Number   Bits/bin  Peak    Max
                                   Duration  channels           Telem.  Count rate
CB_125us_1M_0_249_H      125 µs    1 s       1        8         67      350,000
```

There is **no PCU axis and no energy axis** in the burst catcher: one 8-bit time histogram, exactly
as the FITS header says. Mode documentation
(<https://heasarc.gsfc.nasa.gov/docs/xte/RXTE_PCA_EDS_modes.pdf>, §3.16) describes CB_ as "caught
a string of X-ray events, logging them as a binned time sequence … for use when accumulating
>32k events following a triggering pulse."

**125 µs vs 122.07 µs:** the mode *name* says 125 µs, but the FITS time axis is exactly 1/8192 s =
122.0703 µs (the EDS clock), and event-mode papers quote 122 µs for `E_125us_64M_0_1s`. There is
**no 2.4 % calibration uncertainty** — 1/8192 s is the correct scale (wrongly using 125 µs would
move 549.5 → 536.6 Hz, which still does not reach 776/813 Hz).

**UTC check:** TSTART 99876395 + TIMEZERO 3.378 = 1997-03-01 23:27:38.6 UTC — matching Zhang et
al. (1998) Fig. 5, "the time 0 in the plot corresponds to UTC 23:27:39 on 1997 March 1". The
archive FS3f file is the very product used in that paper.

---

## 2. The 549.5 Hz line = the published 549 Hz burst NCO (not an alias)

Zhang et al. (1998, ApJ 495, L9;
<https://iopscience.iop.org/article/10.1086/311210/fulltext/975781.text.html>) report "nearly
coherent oscillations (NCOs) during a type I burst with a frequency of 549 Hz", analysed from
**the 14 s burst-catcher time series** (their Figs. 4–5), with **ν0 = 547.8 Hz and
ν̇ = 0.14 Hz s⁻¹** (8 s after the light-curve peak), and note that "statistically speaking, the
oscillations do not start until after the peak of the light curve".

Reproduction from the public FS3f file (`outputs/aql_burst/bc_chirp.py`, `outputs/aql_burst/verify_extra.py`):

| check | result |
|---|---|
| plain 14 s FFT, peak in 450–650 Hz | 548.21 Hz, Leahy peak 47.6, ΣP(540–560 Hz) = 917.3 |
| chirp-corrected (Zhang transform coefficient 0.070 ↔ physical \|ν̇\| = 0.14 Hz/s; best coefficient 0.068 ↔ 0.136 Hz/s) | **548.02 Hz, Leahy peak 115.9** (best 548.05 Hz, Leahy 119.1), ΣP(540–560) = 899.4 |
| signal concentration | peak power ×2.4 while total line power is conserved (917 → 899) — a genuine frequency derivative; same behaviour as Zhang's 418 → 425 total power |
| when the line is strong | 2 s sliding PDS weak/absent at t = 0–3.5 s, strong from t ≈ 4 s; light-curve maximum at t = 4 s (row total 41 975) — matches "oscillations start after the peak" |
| frequency drift from 2 s windows | 548.0 Hz (t ≈ 4–7 s) → **549.5 Hz** (t ≈ 8–12 s), ≈ +0.19 Hz/s; consistent with ν̇ = 0.14 Hz/s and explains why the long-FFT peak sits at 548–549.5 Hz |

**Alias arithmetic (verified):**
- Sampling is uniform 1/8192 s ⇒ Nyquist = **4096 Hz**; 549.5, 776, 813 Hz are all far below
  Nyquist, so no aliasing between them is possible in this product.
- 776/549.5 = 1.412, 813/549.5 = 1.480 — not integer/harmonic ratios; the 125/122.07 µs rescale
  gives 562.7 Hz, not 776/813 Hz.
- Decisively: **813 Hz and 776 Hz are not burst signals at all** (§3), so nothing in the 14 s
  burst window can be their alias.

The 549.5 Hz feature is therefore **explained, and is a positive recovery of a published result**:
the same public burst-catcher product that preserves the full 41 975 c/s peak also contains the
published 549 Hz burst NCO.

---

## 3. The 813 → 776 Hz QPO **is recoverable from public PPS products**

### 3.0 Method and selection (answer to lead item 1)

- **Data:** public `pca/FS37_5f3f6a0-5f40421.gz` (orbit 2, contains the burst) and
  `pca/FS37_5f3e360-5f3ed2a.gz` (orbit 1); cross-checked with `pca/SE1_5f3f6a0-5f40421.evt.gz`
  using its `PCUID`/`PHA` columns directly (independent of the `Event` bit decode).
- **GTIs:** taken **directly from the FITS `GTI` extensions** of the product (seg2 has 11 GTIs,
  including the 0.40–0.99 s burst-overflow slivers); only 64 s PDS segments fully inside a GTI are
  used. **`barycenter_linear` was not used** — its U44 fix concerns the multiscale-survey pipeline,
  and a barycentric correction is irrelevant here: it shifts a 800 Hz line by <0.15 Hz
  (v/c ≈ 1e-4), far below the drift-broadened width. Using the archive GTIs is the conservative
  choice (it excludes the truncated burst seconds entirely).
- **Selection:** `Event` bit 0 = good (`event_bit=0`), **all PCUs** (PCU bits 1–3 = 0–4; no PCU is
  excluded), 2–10 keV = PHA 2–15 (from the `CPIX5` rebinning + response `EBOUNDS`); 2–5 keV =
  PHA 2–7, 5–10 keV = PHA 9–15.
- **Statistic:** averaged **Leahy** PDS over 64 s segments; the QPO is drift-broadened, so the
  excess is integrated over a band and a Gaussian gives centroid/width/rms.
  rms = √(Σ(P−2)/N_photons_per_segment); conditional noise σ = √(4/N_seg × n_bins).

### 3.1 Why the earlier 96 s / 100 s search returned a null (control run)

The previous U37 search used pre = 99876300–99876396 (96 s) and post = 99876420–99876520 (100 s).
Running the **same band-integrated method** on those exact windows (`outputs/aql_burst/stats_checks.py`):

| old window | live | counts (2–10 keV) | band-integrated z (±35 Hz at published f) |
|---|---:|---:|---:|
| OLD PRE 96 s | 96 s | 41 101 | **−0.30** (null) |
| OLD POST 100 s | 100 s | 73 559 | **−0.29** (null) |

These nulls are exactly what the sensitivity budget predicts. For a broad QPO, the matched-filter
S/N is S/N ≈ rate · rms² · √(L/280) (derived from σ = √(4 n_bins/N_seg), line much wider than a
PDS bin): with rms = 6.8 %,
S/N ≈ 620 × 0.00462 × √(96/280) = **1.7σ** (old PRE) and ≈ 735 × 0.00462 × √(100/280) = **2.0σ**
(old POST). The old windows were **too short to detect a 6.8 %-rms, drift-broadened kHz QPO at
all**, and the narrow-line fit at 813/776 Hz added a further mismatch. The discrepancy is
**method/window, not data**: the same data with L = 1929 s pre / 1501 s post give 7.3σ / 4.6σ.

### 3.2 What the 813 → 776 Hz actually is

It is the **persistent-emission kilohertz QPO**, not a burst oscillation:

- Yu, Li, Zhang & Zhang 1999 (astro-ph/9812386, ApJ 511, L?: <https://arxiv.org/abs/astro-ph/9812386>):
  "…immediately following a Type-I burst, the broad-band 2–10 keV flux decreased by about 10 %
  and the **kilohertz QPO frequency decreased from 813 ± 3 Hz to 776 ± 4 Hz**." Timing data:
  "taken in the event mode E_125us_64M_0_1s … energy range 2–10 keV".
- Zhang et al. 1998 (§3.1): persistent kHz QPO range 740–830 Hz, Q > 100, rms 6.8 ± 0.6 %, average
  FWHM 6.23 Hz, from **event-mode** data; rms 5 ± 1 % (2–5 keV) and 9 ± 1 % (5–10 keV).

The relevant photons are **persistent** photons (before/after the burst), for which the public event
mode is complete; the truncated burst second is irrelevant to this QPO.

### 3.3 Independent detection from the public FS37/SE1 event files

| window (public product) | band | N/seg | centroid | FWHM | integrated power | conditional z | **rms** | published |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **PRE** seg2 99874464–99876395.5 (1929 s) | 2–10 keV | 39 677 | **814.24 ± 0.95 Hz** | 21.1 Hz | 180.6 | **7.3σ** | **6.75 %** | 813 ± 3 Hz, 6.8 ± 0.6 % |
| PRE seg2 | 5–10 keV | 17 258 | **813.81 ± 0.93 Hz** | 17.3 Hz | 132.5 | 5.3σ | **8.76 %** | 9 ± 1 % |
| PRE seg2 | 2–5 keV | 19 283 | (weak) | — | 44.5 | 1.8σ | **4.80 %** | 5 ± 1 % |
| **POST** seg2 99876420–99877921 (1501 s) | 2–10 keV | 38 175 | **772.61 ± 0.69 Hz** | 10.6 Hz | 104.7 | **4.6σ** | **5.24 %** | 776 ± 4 Hz |
| POST seg2 | 5–10 keV | 16 033 | **772.88 ± 0.64 Hz** | 8.2 Hz | 131.1 | 5.1σ | **9.04 %** | 9 ± 1 % |
| **ORBIT 1** seg1 99869560–99872042 (2482 s) | 2–10 keV | 38 888 | **793.02 ± 1.92 Hz** | 22.3 Hz | 108.4 | 7.6σ | **5.28 %** | within 740–830 Hz |
| **SE1 cross-check** (PCUID/PHA columns only) | 2–10 keV | 41 290 | **814.15 ± 0.98 Hz** | 19.7 Hz | 208 | — | **7.24 %** | 813 ± 3 Hz |

Raw 1-Hz-binned average PDS around the peaks (Leahy units; flat PDS = 2.00):

| PRE seg2, 2–10 keV | | | | | | | | |
|---|---|---|---|---|---|---|---|---|
| f (Hz) | 800 | 804 | **808** | **812** | **816** | **820** | 824 | 828 |
| P | 2.048 | 2.092 | **2.148** | **2.127** | **2.141** | **2.072** | 2.073 | 2.031 |

| POST seg2, 2–10 keV | | | |
|---|---|---|---|
| f (Hz) | **768** | **772** | **776** | 780 |
| P | **2.150** | **2.137** | **2.078** | 2.036 |

### 3.4 Look-elsewhere, noise distribution, and the 1015 Hz "9.3σ" (lead items 2–3)

**Look-elsewhere.** The ±35 Hz band placement is a searched parameter. `outputs/aql_burst/stats_checks.py`
scans all 1100 one-Hz-spaced placements from 100–1200 Hz, so the trial factor is measured rather
than assumed:

| window | conditional z (±35 Hz at published f) | max band z over 100–1200 Hz | **max band z *outside* the QPO region** | empirical out-of-QPO noise floor |
|---|---:|---:|---:|---:|
| PRE | 6.95 at 814 Hz | **7.44 at 806 Hz** (the same QPO bump) | **2.20 at 1065 Hz** | 2.2σ |
| POST | 4.64 at 773 Hz | **5.75 at 793 Hz** (same broadened bump) | **2.32 at 121 Hz** | 2.3σ |

The out-of-QPO noise floor (2.2–2.3σ) is exactly the Gaussian expectation for ~16 independent
70-Hz bands, √(2 ln 16) = 2.35σ. Trials-corrected probabilities (N_eff = 1100/70 ≈ 16; a very
conservative factor ×6 for 2 windows × 3 energy bands is also quoted):

| line | conditional z | p (single band) | p (×16 placements) | equivalent z | conservative p (×96) | conservative equivalent z |
|---|---:|---:|---:|---:|---:|---:|
| **PRE 814 Hz** | 6.95 (7.3 in §3.3 with the 785–855 band) | 1.8e-12 | **2.9e-11** | **≈6.6σ** | ≈1.7e-10 | ≈6.3σ |
| PRE max (806 Hz) | 7.44 | 5.0e-14 | **8.0e-13** | **≈7.0σ** | ≈4.8e-12 | ≈6.8σ |
| **POST 773 Hz** | 4.64 | 1.7e-6 | **2.8e-5** | **≈4.0σ** | ≈1.7e-4 | ≈3.6σ |
| POST max (793 Hz) | 5.75 | 4.5e-9 | **7.2e-8** | **≈5.3σ** | ≈4.3e-7 | ≈4.9σ |

**Honest numbers:** the 7.3σ/4.6σ quoted in §3.3 are **conditional band-integrated values**. After
the look-elsewhere correction the PRE line remains **≈7σ** (the band statistic is 7.4σ and the
out-of-QPO noise floor is only 2.2σ, so correction is small); **POST is ≈4σ, marginal on its own**.
The two frequencies were *externally specified* by the literature (±40 Hz each), which reduces the
true trial factor to ~2–3 (PRE ≈ 6.9σ, POST ≈ 4.4σ). The POST line is therefore accepted **not as
an independent discovery but as the predicted counterpart of the secure PRE line** (same source,
same method, frequency shift matching 813→776, same energy dependence).

**The 1015 Hz control peak.** The 9.3σ value came from the *exploratory* `outputs/aql_burst/qpo_measure.py`
control fit, which used an **unbounded** Gaussian; it collapsed onto a single 1-Hz bin. Inspection
kills it as a line:
- the 1-Hz-binned POST PDS at 1014.5/1015.5 Hz is **2.097 / 2.099** (flat level 2.0, noise
  0.052 ⇒ ~1.9σ); in the clean POST window (`stats_checks.py`) 1013–1017 Hz = 1.98–2.10;
- the underlying excursion is a **single 0.0156-Hz bin with Leahy 9.1 in one 64 s segment**
  (exponential-tail probability e^(−9.1/2) ≈ 1 %, and there are ~1.5×10⁶ such fine bins);
- the **max fine-bin averaged PDS value over 100–1200 Hz is 3.8 (PRE) / 4.4 (POST) at random
  frequencies (599 / 333 Hz)**, exactly the Gaussian expectation 2 + (2/√M)·√(2 ln N_bins) ≈ 3.8–4.0
  — the noise is white and Gaussian-like in the band sums;
- the earlier fit also landed in the POST window that started at 99876406 and included the
  non-stationary burst-tail segment (elevated and decaying rate), which generates broadband excess.

There is **no coherent feature at 1015 Hz**; the out-of-QPO band-statistic maximum is 2.2–2.3σ.

### 3.5 Is the 814 → 773 Hz drift significant and consistent with 813 → 776? (lead item 4)

**Yes.** The two centroids come from independent windows using the same fit:
**814.23 ± 0.95 Hz (PRE)** vs **772.60 ± 0.72 Hz (POST)** ⇒ shift **41.6 ± 1.2 Hz** (formal 35σ,
which reflects only the centroid errors; allowing a few Hz of systematics from the drift-broadened
line shape the shift remains > 10σ). The published value is **813 ± 3 → 776 ± 4 Hz = 37 ± 5 Hz**;
our shift agrees within **0.9σ**. Time-resolved 256 s centroids in the PRE window scatter around
810–817 Hz, while post-burst 256 s centroids sit at 772–773 Hz (with the first post-burst chunk at
~794 Hz, i.e. the frequency is higher when the flux is higher — the same frequency–flux behaviour
shown in Zhang et al. Fig. 3 and Yu et al. Fig. 2). The direction and magnitude of the drift are
therefore reproduced.

---

## 4. Is there an EDF/ODF? Archive evidence (lead item 5)

**Explicit answer: NO — the untruncated PCA EDF/raw telemetry is not obtainable, and no product
of that kind is documented for RXTE.**

### 4.1 The public RXTE archive structure contains no EDF/ODF

RXTE GOF archive page (<https://heasarc.gsfc.nasa.gov/docs/xte/archive.html>), "Spacecraft
Subsystems": each ObsID directory contains exactly **15** subdirectories —
`ace acs cal clock eds fds gsace hexte ifog ipsdu orbit pca pse spsdu stdprod` — **no edf, no odf**.
The top-level archive README (<https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/00README>) says
the archive is the "XTE FITS DataBase (XFDB)": *"All XTE data (telemetry and auxiliary files) are
deposited in a mission database that consists exclusively of FITS binary tables."* Subsystem
directories contain only `FS` (science), `FH` (housekeeping) and `FP` (product) FITS files.
The obsid directory has exactly those 15 subdirectories (verified by listing it).

### 4.2 URL tests (all HTTP 404 except where noted)

| URL | HTTP |
|---|---|
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/EDF/` | 404 |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/EDF/20098-03-08-00/` | 404 |
| `https://heasarc.gsfc.nasa.gov/FTP/rxte/data/archive/EDF/20098-03-08-00/` | 404 |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ODF/` | 404 |
| `.../AO2/P20098/20098-03-08-00/edf/`, `.../odf/`, `.../EDF/` | 404, 404, 404 |
| `.../AO2/P20098/20098-03-08-00/raw/` | 404 |
| `.../AO2/P20098/20098-03-08-00/level0/`, `.../level_0/`, `.../l0/`, `.../Level0/` | 404, 404, 404, 404 |
| `.../AO2/P20098/20098-03-08-00/telemetry/`, `.../telemetry_raw/` | 404, 404 |
| `.../AO2/P20098/20098-03-08-00/archive_edf/` | 404 |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/edf/`, `https://heasarc.gsfc.nasa.gov/FTP/xte/edf/` | 404, 404 |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/raw/`, `https://heasarc.gsfc.nasa.gov/FTP/xte/data/level0/` | 404, 404 |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/realtime/` | 301 → `.../data/realtime/default.html` (real-time **FITS** products) |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/data/xtesof/pub/FITS/` | 200 — SOF **FITS** products, not raw telemetry |
| `https://heasarc.gsfc.nasa.gov/FTP/xte/xte_staging/` | 200 — only `pcateam/{breakdown,clock,saahist}`, `socops/{mail,rttoo,saahist,...}` — no telemetry |

### 4.3 No RXTE document defines an "EDF"/"ODF" product

The strings `EDF`, `Experiment Data File`, `level 0`, `ODF` do **not** occur in:

- RXTE NRA **Appendix F / Technical Appendix**, 205 pp.
  (<https://heasarc.gsfc.nasa.gov/FTP/xte/nra/appendix_f/RXTE_tech_append.pdf>) — full extracted
  text searched, including Chapter 5 "Data System" and Chapter 7 "EDS Instrument Description";
- the **RXTE PCA/EDS modes** report
  (<https://heasarc.gsfc.nasa.gov/docs/xte/RXTE_PCA_EDS_modes.pdf>);
- the XTE FITS Formatter design documents
  (`https://heasarc.gsfc.nasa.gov/FTP/xte/doc/XFF/`: `XFF.book`, `XFFDesign.doc`, `XFFFITSConv.doc`,
  `XFFImplem.doc`, `XFFTime.doc`);
- the RXTE archive / getting-started / ABC / FAQ pages.

"EDF"/"ODF" are therefore not RXTE archive products: they are generic level-0/raw-telemetry labels
from other missions (e.g. XMM `ODF`) with no distributed RXTE counterpart.

### 4.4 Decisive: the burst truncation is *onboard*, so no ground product can fix it

The truncation happens **before the ground**, not in the PPS pipeline. Zhang et al. (1998, §2)
state it explicitly for this very burst:

> "During the type I burst, the **event-mode data exceeds the bandwidth between the proportional
> counter array (PCA) and the spacecraft, and therefore it has gaps**. We have used the
> burst-catcher data to perform the timing analysis reported below."

This is exactly the measured signature: the `E_125us_64M_0_1s` GTIs break into 0.40–0.99 s slivers
in the peak seconds, and the recorded count is hard-capped at **16 332 events/s** (0.398 s live in
the peak second) against an independent full-rate measure of **41 975 c/s** in the burst catcher
and 41 087 c/s from the live-time geometry (≈ **61 % of the peak-second events lost**). The NRA
technical appendix puts the scale in context: PCA/EDS average telemetry ≈ 18 kbps, while
42 000 events/s × 16 bits ≈ 670 kbit/s ≈ 37× the allocation; the onboard EDS buffer was full, so
the events were discarded in space. **No EDF, raw telemetry dump, or author product can contain
photons that were never transmitted.** The only full-rate data that reached the ground is the
compact burst-catcher histogram (§1–§2), and it is public.

---

## 5. Concrete request path (if raw/legacy data is still wanted)

There is no documented public EDF/ODF product to request, so any request is for a
**non-standard, undocumented** legacy product — and it cannot recover the burst photons.
Contact routes, in order:

1. **HEASARC help desk / feedback** — <https://heasarc.gsfc.nasa.gov/cgi-bin/Feedback>
   (ask explicitly about "RXTE level-0 / raw telemetry for obsid 20098-03-08-00" and whether any
   non-FITS telemetry is retained).
2. **RXTE GOF help desk** — `xtehelp@athena.gsfc.nasa.gov`
   (<https://heasarc.gsfc.nasa.gov/docs/xte/xte_hlpdesk.html>; FTOOLS:
   `ftoolshelp@athena.gsfc.nasa.gov`) — the historical RXTE-GOF address, most specific for
   archived-product questions.
3. **RXTE Project Scientist** — Tod Strohmayer (NASA/GSFC), as listed in the RXTE web-site footer
   (<https://heasarc.gsfc.nasa.gov/docs/xte/archive.html>).
4. **Authors** — W. Zhang, K. Jahoda, J. H. Swank (NASA/GSFC), T. E. Strohmayer, S. N. Zhang — for
   their reduced event lists / analysis products of the 1997 March 1 burst. They would hold the
   same truncated event stream (per their own §2) plus the public burst-catcher histogram they
   already analysed.

**Cost/feasibility:** one e-mail is cheap, but the expected yield for U37 is **zero** — the photons
were lost in space, the QPO does not need them, and no EDF/ODF product is documented or archived.
**Recommended: do not spend effort on a request** unless a different (non-timing) question needs
pre-FITS telemetry.

---

## 6. Reproduce

The reproducible evidence product is `outputs/aql_burst/` (scripts, JSON,
PDS arrays, `README.md`, `fetch_raw.sh`, `run_all.sh`).  The raw archive files
are gitignored and cached in `work/aql_burst/raw/` (or download them with
`fetch_raw.sh`):

```bash
cd ~/Documents/TimingAnalysis_ThirdPartyLibraries
cd outputs/aql_burst
bash fetch_raw.sh          # five public products -> outputs/aql_burst/raw/
bash run_all.sh            # runs every script, refreshes JSON/PDS/out; SKIP_SLOW=1 skips khz_qpo

# or individually (scripts write their JSON next to themselves):
../../.venv/bin/python bc_chirp.py
../../.venv/bin/python qpo_final.py
../../.venv/bin/python stats_checks.py
../../.venv/bin/python qpo_measure.py
../../.venv/bin/python verify_extra.py
../../.venv/bin/python diag_events.py > diag_events.out
../../.venv/bin/python khz_qpo.py       # slow, ~9 min

# Archive / EDF-ODF availability
B=https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00
curl -sS "$B/" | sed -e 's/<[^>]*>//g' | grep -v '^\s*$'      # 15 subsystems, no edf
for p in edf odf raw level0 level_0 telemetry telemetry_raw l0 Level0 archive_edf; do
  printf '%s  %s\n' "$(curl -sS -o /dev/null -w '%{http_code}' "$B/$p/")" "$p"; done
```

Result JSONs: `outputs/aql_burst/bc_chirp.json`, `qpo_final.json`,
`qpo_measure.json`, `khz_qpo_result.json`, `stats_checks.json`, and the PDS
arrays `pds_{PRE,POST,ORBIT1}.npz`; downloaded documentation PDFs/text are in
`work/edf/docs/` (not duplicated in the product).

**Note on `outputs/aql_burst/qpo_measure.py`:** its control-band "9.3σ at 1015 Hz" is an artifact of an
unbounded single-bin Gaussian fit in the exploratory pass (and that pass's POST window started at
99876406, including the non-stationary burst-tail segment). It is superseded by
`outputs/aql_burst/stats_checks.py`; see §3.4. No detection claim rests on it.

No git commit/push was performed.

## 7. Caveats (honest limits)

- The QPO lines are **drift-broadened**; the fitted widths (10–21 Hz) are window-averaged (intrinsic
  Zhang FWHM 6.2 Hz plus frequency drift with count rate). The centroid is the power-weighted mean
  over each window; it matches the published 813 → 776 Hz, the 6.8 % rms and the published
  energy dependence, which is the validation that this is the same QPO.
- Significance: **PRE ≈ 7σ after look-elsewhere** (conditional band z 7.3σ; empirical out-of-QPO
  noise floor only 2.2σ); **POST ≈ 4σ** after look-elsewhere and is accepted as the predicted
  counterpart of the secure PRE line, not as an independent discovery. The 785–855 / 745–805 Hz
  integration bands are data-guided; the scan over all placements (§3.4) is the look-elsewhere
  correction.
- Significance values assume white noise in the Leahy PDS (standard for kHz QPOs); this is checked
  empirically: out-of-QPO band-statistic max 2.2–2.3σ and max fine-bin values 3.8–4.4 are exactly
  the Gaussian/exponential expectations. The SE1 (`PCUID`/`PHA` columns) re-derivation is
  independent of the `Event` bit decode. The `PRE 2–5 keV` band is weak (1.8σ), so its centroid is
  not constrained, but its rms (4.8 %) matches Zhang's 5 ± 1 %.
- No claim is made about the exact EDS memory-overflow mechanism beyond what the primary source
  states (bandwidth PCA→spacecraft exceeded); the operational numbers (18 kbps average telemetry,
  64 Mbit event buffer from the mode name) are from the NRA technical appendix and are quoted only
  as order-of-magnitude context.
