# Datasets

No observations are shipped in this repository.  `inputs/catalog.json` is a
curated list of **public** QPO sources with archive recipes; each downloaded
product belongs in `inputs/<source_key>/raw/` and is git-ignored.

## 1. Archives

| archive | what it provides | access |
|---|---|---|
| [HEASARC](https://heasarc.gsfc.nasa.gov/) | XMM-Newton, NICER, NuSTAR, RXTE, Swift, Chandra, MAXI | web browse, `astroquery.heasarc` |
| [XMM-Newton Science Archive](https://www.cosmos.esa.int/web/xmm-newton/xsa) | XMM event lists, light curves, spectra | web, `astroquery.esa.xmm_newton` |
| [MAST](https://mast.stsci.edu/) | TESS, Kepler, HST | web, `astroquery.mast`, `lightkurve` |
| [Fermi SSC](https://fermi.gsfc.nasa.gov/ssc/data/access/lat/) | LAT weekly/monthly light curves | web tools |
| [Insight-HXMT](http://archive.hxmt.cn/) | HXMT event lists | web |
| [ISSDC](https://www.issdc.gov.in/) | AstroSat | web |
| [ALMA](https://almascience.nrao.edu/) / [NRAO](https://data.nrao.edu/) | radio/sub-mm cubes and light curves | web |
| [AAVSO](https://www.aavso.org/) | optical monitoring | web API |
| [Zenodo](https://zenodo.org/) | reproduction packages | direct DOI |

## 2. Catalogue at a glance

The full machine-readable list is `inputs/catalog.json`.  Frequencies are the
literature values or ranges; `—` means “reported but not fixed” and should be
treated as a search band, not a prior.

| source | class | band | instrument | reported QPO | archive |
|---|---|---|---|---|---|
| RE J1034+396 | AGN (NLS1) | X-ray | XMM EPIC-pn | 2.7×10⁻⁴ Hz | HEASARC |
| 1ES 1927+654 | AGN | X-ray | XMM/NICER | 1.2×10⁻⁴ Hz | HEASARC |
| 1H 0707-495 | AGN (NLS1) | X-ray | XMM EPIC-pn | sub-mHz (tentative) | HEASARC |
| MCG-6-30-15 | AGN | X-ray | XMM EPIC-pn | sub-mHz (tentative) | HEASARC |
| NGC 4051 | AGN (NLS1) | X-ray | XMM EPIC-pn | sub-mHz (tentative) | HEASARC |
| IRAS 13224-3809 | AGN (NLS1) | X-ray | XMM EPIC-pn | sub-mHz (tentative) | HEASARC |
| Mrk 766 | AGN (NLS1) | X-ray | XMM EPIC-pn | sub-mHz (tentative) | HEASARC |
| NGC 1365 | AGN | X-ray | XMM EPIC-pn | mHz (tentative) | HEASARC |
| OJ 287 | blazar | optical/γ | TESS/Fermi | ~314 d | MAST/FSSC |
| S5 0716+714 | blazar | optical | TESS/ground | ~43 d | MAST |
| 3C 454.3 | FSRQ | γ | Fermi-LAT | days (tentative) | FSSC |
| BL Lacertae | blazar | radio | OVRO/Metsähovi | days (tentative) | NRAO |
| GRS 1915+105 | BH LMXB | X-ray | RXTE/NICER | 0.5–6 Hz | HEASARC |
| Cyg X-1 | BH LMXB | X-ray | NICER | 0.1–10 Hz | HEASARC |
| MAXI J1820+070 | BH LMXB | X-ray | NICER | 0.1–20 Hz | HEASARC |
| MAXI J1535-571 | BH LMXB | X-ray | NICER/HXMT | 0.5–10 Hz | HEASARC |
| Swift J1727.8-1613 | BH LMXB | X-ray | NICER/HXMT | 0.1–10 Hz | HEASARC |
| GX 339-4 | BH LMXB | X-ray | RXTE/NICER | 0.1–10 Hz | HEASARC |
| H 1743-322 | BH LMXB | X-ray | RXTE | 0.1–10 Hz | HEASARC |
| Sco X-1 | NS LMXB | X-ray | RXTE | ~6 Hz + kHz | HEASARC |
| 4U 0614+09 | NS LMXB | X-ray | NICER | 500–800 Hz | HEASARC |
| 4U 1728-34 | NS LMXB | X-ray | RXTE | 600–1100 Hz | HEASARC |
| SAX J1808.4-3658 | NS LMXB | X-ray | RXTE/NICER | 401 Hz + kHz | HEASARC |
| Vela X-1 | HMXB | X-ray | XMM/NuSTAR | mHz (tentative) | HEASARC |
| M82 X-1 | ULX | X-ray | XMM/NuSTAR | ~54 mHz (3:2 pair) | HEASARC |
| NGC 5408 X-1 | ULX | X-ray | XMM EPIC-pn | ~10 mHz | HEASARC |
| NGC 1313 X-1 | ULX | X-ray | XMM EPIC-pn | mHz (tentative) | HEASARC |
| ESO 243-49 HLX-1 | HLX | X-ray | XMM/Swift | unknown / upper limits | HEASARC |
| GRB 220711B | GRB | X-ray | Swift XRT/NICER | ~50 s (0.02 Hz) | HEASARC |

The catalogue's `status` is `catalogued`, not `confirmed`: treat it as a
to-do list with provenance, and set `verified: true` only after you have
downloaded and ingested a product.

## 3. Recommended first datasets per band

| band | dataset | why |
|---|---|---|
| X-ray | NICER observation of MAXI J1820+070 | bright, public, 0.1 s bins, strong type-C QPO |
| X-ray (AGN) | XMM EPIC-pn of RE J1034+396 | the canonical 1 h AGN QPO |
| X-ray (ULX) | XMM EPIC-pn of M82 X-1 | low-frequency QPO, tests long exposures |
| γ-ray | Fermi-LAT weekly light curve of 3C 454.3 | uneven sampling, LSP/WWZ territory |
| optical | TESS 2-min light curve of a bright blazar | high cadence, gap structure, DRW null |
| radio | OVRO 15 GHz monitoring of BL Lac | decades of uneven sampling |
| IR | WISE multi-epoch photometry | sparse; good for GP upper limits |

## 4. Ingestion recipes

### 4.1 Event lists

```json
"ingest": {"kind": "events", "energy_min_kev": 0.5, "energy_max_kev": 10.0,
           "bin_time_s": 0.05, "barycenter": false}
```

The ingester:

1. finds `EVENTS` (or the first table with `TIME` + `PI`/`ENERGY`);
2. applies the `GTI` extension and computes per-bin live time;
3. selects the energy band when `EBOUNDS` or an `ENERGY` column exists;
4. bins counts and computes Poisson errors;
5. optionally applies a barycentric correction (`ra_deg`, `dec_deg`, `t0_mjd`).

**PI units.** XMM, NICER and NuSTAR use different PI scales.  If `EBOUNDS` is
missing, the energy filter is skipped and a warning is written; supply
`pi_scale_kev` in `ingest` when you know the mission convention.  Always check
`energy_range_kev` in `product.json`.

**Barycentring.** For kHz QPOs it is mandatory; for mHz AGN QPOs it is
negligible.  The correction uses `astropy.time.Time.light_travel_time`.

### 4.2 Light curves

```json
"ingest": {"kind": "lightcurve", "bin_time_s": 100.0}
```

The ingester matches `TIME`/`MJD` and `RATE`/`COUNTS`/`FLUX` columns, converts
MJD/JD to seconds, sorts, removes non-finite samples and reconstructs Poisson
errors when no error column exists.

### 4.3 ASCII tables

Fermi-LAT, AAVSO and radio monitoring products are often ASCII.  Convert to a
FITS table with `TIME` and `RATE` columns, or extend `pipeline/ingest.py` with a
column map.  The canonical product is deliberately minimal: `TIME`, `RATE`,
`ERROR`, `COUNTS`.

### 4.4 What not to do

- Do not concatenate observations with different binning into one “light curve”
  without recording the gaps; use GTIs and a gap-aware method.
- Do not compare a QPO frequency from a 1 ks exposure with one from a 100 ks
  exposure without quoting the resolution `1/T`.
- Do not fit a QPO to a light curve whose fractional rms is dominated by
  Poisson noise without checking the Poisson floor.

## 5. Synthetic benchmark suite

The repository ships a reproducible benchmark instead of data:

| key | what it is | purpose |
|---|---|---|
| `SYNTH_QPO_X-ray` | 20 ks, 0.1 s, 1.5 Hz QPO, rms 15%, Q=8 | recovery and cross-tool agreement |
| `SYNTH_NOQPO_X-ray` | same sampling, pure Poisson noise | false-positive control |
| `SYNTH_WEAK_X-ray` | optional weaker QPO | sensitivity threshold |

Generate with `pipeline/simulate.py`; the `truth` block is written to
`product.json` and used by `score_fits.py`.

## 5b. Automated downloads and the autonomous loop

`pipeline/fetch_data.py` now automates the `mast_tess`, `xmm` and `heasarc`
providers (plus direct `--url` downloads):

```bash
# TESS 2-minute light curve from MAST
python pipeline/fetch_data.py --provider mast_tess \
  --source S5_0716_optical --target "S5 0716+714"

# XMM-Newton PPS TAR -> PN source light curve (deletes the TAR)
python pipeline/fetch_data.py --provider xmm \
  --source REJ1034_X-ray --target "RE J1034+396" --max-mb 800

# HEASARC mission directory (NuSTAR/NICER), with a size cap
python pipeline/fetch_data.py --provider heasarc --source NUSTAR_x \
  --target "MAXI J1820+070" --table numaster --max-mb 800

# NuSTAR CALDB (public, multi-GB, no login); mount via QPO_CALDB
bash pipeline/runners/fetch_caldb.sh /data/caldb
```

`pipeline/autonomous.py` runs the whole chain:

```bash
python pipeline/autonomous.py --catalog "S5 0716+714"
python pipeline/autonomous.py --catalog "OJ 287" --skip-download
python pipeline/autonomous.py --provider xmm --target "RE J1034+396" --key REJ1034_X-ray
```

It downloads, prepares, plans, runs the planner's default tools, compares,
reports and validates.  Real products analysed in this release: TESS OJ 287
(sector 44), TESS S5 0716+714 (sector 20), XMM-Newton RE J1034+396 (ObsID
0865010101, EPIC-pn PPS light curve).

Generic HEASARC catalogue queries still return observation directories rather
than per-file FITS links for several tables; that remains a recipe rather than a
blind downloader.

## 6. BADMET calibration data

`Tools/badmet/data/` contains two tables derived from BADMET v1.0.0
(`Paper/data/*.pkl`, commit `acb7c32`, MIT):

| file | rows | content |
|---|---:|---|
| `badmet_real.csv` | 399 | real XMM/EPIC sources with timescale, Lx, NXV and the paper's reference mass |
| `badmet_mock1000.csv` | 1000 | mock catalogue with the true mass and the three measured indicators |

Only the columns the adapter uses are kept.  `make verify-badmet` runs the
estimator over all 1000 mock rows and writes the bias/scatter report.

## 7. Simultaneous XMM-Newton PN + OM-fast datasets

Three public AGN observations provide simultaneous X-ray and UV/optical fast
photometry.  The ODF OM event lists are not in the PPS, so use:

```bash
python pipeline/fetch_xmm_multiband.py --obsid 0304030101 --name "Mrk 766" \
  --class agn --subclass NLS1 --filter U --key-prefix MKN766
python pipeline/fetch_xmm_multiband.py --obsid 0152840101 --name "3C 120" \
  --class agn --subclass Seyfert1 --filter UVW1 --key-prefix 3C120
python pipeline/fetch_xmm_multiband.py --obsid 0303720201 --name "1ES 1028+511" \
  --class agn --subclass "BL Lac" --filter U --key-prefix 1ES1028
python pipeline/verify_multiband.py
```

| key | PN | OM fast | exposures | segments |
|---|---|---|---:|---:|
| `MKN766_X-ray` / `MKN766_optical` | 95 ks | 5 x 4.0 ks | 5 | 34 |
| `3C120_X-ray` / `3C120_optical` | 128 ks | 27 x 4.4 ks | 27 | 211 |
| `1ES1028_X-ray` / `1ES1028_optical` | 91 ks | 19 x 4.4 ks | 19 | 151 |

The raw products are git-ignored; the manifests and the fetch command are
tracked.

## 8. Data policy

- `inputs/*/raw/` and `work/` are git-ignored.
- `outputs/` keeps envelopes and small tables; large FITS/PNG/NPZ products are
  ignored by default.
- Every downloaded file gets a SHA-256 record in
  `inputs/<source>/provenance.json`.
- If you add a public dataset, record the URL, access date, instrument, obsID
  and energy band in `source.json`; a number without provenance is not a result.
