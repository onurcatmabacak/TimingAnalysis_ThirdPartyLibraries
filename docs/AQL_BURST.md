# Aql X-1 1997-03-01 burst QPO (U37): recovered from public PPS data

**Verdict: RECOVERED (2026-11-30).**  The persistent 813 → 776 Hz kHz QPO
*is* present in the public PPS `FS37`/`SE1` event files.  With 64 s segments,
2–10 keV, all PCUs and the FITS GTIs, the pre-burst line is
**814.24 ± 0.95 Hz** (conditional band z = 7.3σ; **≈7σ after look-elsewhere**,
out-of-QPO noise floor 2.2σ) and the post-burst line is
**772.60 ± 0.69 Hz** (4.6σ conditional; **≈4σ corrected**, marginal alone but
the predicted counterpart).  The shift **41.6 ± 1.2 Hz** matches the published
**37 ± 5 Hz** within 1σ, and the rms (6.75 % total; 4.8 % in 2–5 keV, 8.8 % in
5–10 keV) matches Zhang et al.

The earlier "blocked" analysis below was a **sensitivity failure**, not
evidence of absence: its 96 s / 100 s windows have a 1.7–2.0σ budget for a
6.8 %-rms drift-broadened line, and the same data with 1929 s / 1501 s windows
give 7.3σ / 4.6σ.  The untruncated EDF is **not public and not needed**: the
peak-second truncation was onboard (Zhang et al. 1998 §2: event-mode data
exceeded the PCA–spacecraft bandwidth), so the missing 61 % never reached the
ground.  See [`EDF_ACCESS.md`](EDF_ACCESS.md) for the full evidence, the FS3f
549 Hz NCO recovery and the 1015 Hz artifact diagnosis.

The reproducible evidence product — scripts, JSON results, PDS arrays, README
and exact commands — is [`outputs/aql_burst/`](../outputs/aql_burst/README.md).

> Historical blocked analysis (retained as the method lesson):

The historical blocked analysis used `work/aql_burst/` (raw downloads in
`work/aql_burst/raw/`; the published scripts and JSON products are now in
`outputs/aql_burst/`),
listings in `pca_listing.html`, `obsid_listing.html`, results in
`event_pds.json`, `bc_pds.json`, `pds_result.json`, `burst_events.json`).

---

## 1. Every public product for obsid 20098-03-08-00

Base URL (the AO2 path is the correct one; AO3/P20098 returns 404):

```
https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00/
```

Obsid directory listing (`curl -sS <base>/`) contains **no `edf/`
directory**.  Subdirectories present: `ace acs cal clock eds fds gsace hexte
ifog ipsdu orbit pca pse spsdu stdprod`.

`curl -sS <base>/pca/` (saved verbatim in `work/aql_burst/pca_listing.html`):

| file | bytes | content |
|---|---:|---|
| `FS3b_5f3e360-5f3ed2a.gz`, `FS3b_5f3f6a0-5f40422.gz` | 13 K, 17 K | `TLA_1s_10_249_1s_10000_F` 1 s array (XeSpec/Spillage) |
| `FS3f_5f3fe2b-5f3fe39.gz` | 55 K | **`CB_125us_1M_0_249_H` burst catcher**, 14×8192 bins at 125 µs |
| `FS4a_5f3e379-5f3ed10.gz`, `FS4a_5f3f320-5f40530.gz`, `FS4a_5f409a0-5f40ab9.gz` | 328 K, 568 K, 40 K | `Standard2f` 16 s, 6-anode spectra per PCU |
| `FS37_5f3e360-5f3ed2a.gz`, `FS37_5f3f6a0-5f40421.gz` | 11 M, 16 M | **`E_125us_64M_0_1s` events** (`TIME`, 16-flag `Event`) |
| `FS46_5f3e379-5f3ece0.gz`, `FS46_5f3f310-5f40510.gz`, `FS46_5f40990-5f40ab9.gz` | 164 K, 314 K, 36 K | `Standard1b` 128 s Xe spectra per PCU |
| `FH5a..FH5e_5f3e379-5f40ac8.gz` | 62–65 K each | PCU 0–4 housekeeping (8 s), incl. `evXEgood`, `rateov`, `rateinh` |
| `SE1_5f3e378-5f3ed2a.evt.gz`, `SE1_5f3f6a0-5f40421.evt.gz` | 12 M, 18 M | filtered good-event product (`TIME, Event, PCUID, ANODEID, PHA`) |

Other subdirectories: `eds/` → 2 `FH2e/FH2f` housekeeping files; `fds/` → 11
`FH*` housekeeping files; `stdprod/` → 55 files (`GIFS/`, PCA/HEXTE light
curves at 0.125/16/64 s, `xp20098030800.rsp`, `xh*.pha`, `x20098030800.gti`,
`x20098030800.xfl` filter file).  Nothing else contains PCA events.

**No EDF/ODF products are public for this obsid.**  Checked and 404:

```
https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/EDF/20098-03-08-00/   404
https://heasarc.gsfc.nasa.gov/FTP/rxte/data/archive/EDF/20098-03-08-00/  404
https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ODF/20098-03-08-00/   404
<base>/edf/                                                              404 (no such subdirectory)
```

The previous note "only SE1/FS37 are public" is therefore wrong: FS3f (the
burst catcher — the one product that *does* record the full-rate 125 µs light
curve) and the standard-product light curves are also public.  This is what
made a re-analysis possible.

---

## 2. Verified `Event` layout (re-verified from scratch)

The PPS `Event` column is a **16-flag boolean vector per event** (`TFORM2=16X`
in the FITS header), *not* a packed integer word.  With bit order
`bit 0 | bits 1-3 = PCU (bit 1 = MSB) | bits 4-9 = PHA (bit 4 = MSB)`:

| check | result |
|---|---|
| round-trip vs independent `PCUID` column (SE1 seg 2) | **3 081 847 / 3 081 847 = 100 %** |
| round-trip vs independent `PHA` column (SE1 seg 2) | **3 081 847 / 3 081 847 = 100 %** |
| `bit0 = 1` in FS37 selects exactly the SE1 events | seg 1: 2 066 718 = SE1 rows; seg 2: 3 081 847 = SE1 rows (**exact**) |
| bit 0 in SE1 | 100 % true (SE1 is the good-event product) |
| bits 10–15 in SE1 | random (fraction 0.4997–0.5002 each), uncorrelated with PHA → unused |
| rejected layouts | packed-word alternatives give 17k–34k of 3.5M events; all fail the round-trip |

FS37 additionally contains 330 106 (seg 1) / 459 065 (seg 2) events with
`bit0 = 0` and 320 178 / 445 245 events with `PCU = 7`; these are the extra
events not present in SE1.  `ANODEID` is a null column (255) in SE1, so no
anode selection is possible from the archive products.

PHA → energy: the SE1 header `CPIX5` gives the exact 64-channel rebinning of
native PCA channels 0–249, and the response `EBOUNDS` gives native channel
energy `E ≈ 0.35711 × n` keV.  This yields **2–10 keV = PHA 2–16** and
**2–60 keV = PHA 2–52** (PHA 0–63 covers 0–89 keV).  This is a documented,
reproducible calibration (see `work/aql_burst/burstcatcher2.py` output).

---

## 3. Where the burst is and what the event mode does to it

The burst is in the **second** orbit segment (FS37/SE1 `5f3f6a0-5f40421`),
at RXTE MET **99876396–99876410** (1997-03-01 ≈ 23:26:3x UTC).  The
`E_125us_64M_0_1s` (FS37/SE1) one-second buffers **overflow during the
burst**: the GTIs break into 0.40–0.99 s slivers for exactly those seconds,
and the number of recorded events per calendar second is **hard-capped**:

| second (MET) | live (s) | recorded events | rate from live time (c/s) | FS3f burst-catcher count (c/s) |
|---|---:|---:|---:|---:|
| 99876396 | 0.984 | 16 257 | 16 530 | 16 828 |
| 99876397 | 0.483 | 16 321 | 33 791 | 35 620 |
| 99876398 | 0.418 | 16 329 | 39 111 | 39 705 |
| **99876399** | 0.398 | **16 332** | **41 087** | **41 975** |
| 99876400 | 0.399 | 16 331 | 40 981 | 38 045 |
| 99876401 | 0.520 | 16 316 | 31 377 | 30 095 |
| 99876402 | 0.612 | 16 304 | 26 641 | 25 232 |
| 99876403 | 0.785 | 16 282 | 20 741 | 20 385 |
| 99876404 | 0.924 | 16 264 | 17 611 | 17 512 |
| 99876406 (buffer released) | 1.000 | 11 750 | 11 750 | 11 750 |

Two independent public products agree to 1–8 %:
`FS3f` (burst catcher) counts 41 975 events in its peak 1 s, and the
event-file geometry (recorded events ÷ truncated live time) gives 41 087 c/s.
**The burst peak 1-s rate is therefore ≈ 42 000 c/s (all 5 PCUs, all
energies) — the paper's >40 000 c/s — and it is public.**  The event mode
records only **16 332 of those 41 975 events (39 %) in the peak second**;
61 % of the peak flux is discarded before it reaches the archive.  The
CSHELL "ceiling" 6 307 c/s quoted earlier is the value obtained by ignoring
the live-time truncation and using the wrong (too soft) PHA window.

Dead-time-corrected ceiling: using the standard PCA per-PCU event dead time
τ ≈ 10 µs (stated assumption, not re-measured here) and 5 PCUs, the observed
41 975 c/s implies a true rate 41 975 / (1 − (41 975/5)·1e-5) ≈ **45 500 c/s**.
The archive event data can never exceed 16 332 counts/s regardless of band.

---

## 4. Evidence table (product / selection / events / max 1 s rate / 813–776 result)

PDS = Leahy-normalised, GTI-aware, averaged over contiguous live segments;
fixed-frequency result = constant + Lorentzian at 813 or 776 Hz.
"No line" means the PDS at 813/776 Hz is consistent with the surrounding
noise (largest Leahy/median anywhere in 200–2000 Hz quoted).

| product | selection | events | max recorded 1 s rate | max live-corrected rate | 813 / 776 Hz result |
|---|---|---:|---:|---:|---|
| **FS3f** burst catcher (125 µs, 14 s) | all xenon, all PCUs | 310 464 | **41 975 c/s** | 41 975 (raw) → ~45 500 dead-time-corr. | **not detected**; strongest peak 549.5 Hz (Leahy/median 65–69 in 2 s windows), not 813/776 |
| **FS37** seg 2 (`E_125us_64M`) | bit0 good, PCU≤4, all PHA 0–63 | 3 081 847 | 16 332 (buffer cap) | 41 087 (best sliver) | no line |
| FS37 seg 2 | bit0 good, all PHA, 2–10 keV (PHA 2–16) | 198 246 in burst window | 12 967 | 31 061 | no line; maxima 548–550 Hz, ratio 1.5–2.0 |
| FS37 seg 2 | bit0 good, all PHA, 2–60 keV (PHA 2–52) | 238 216 | ~15 000 | ~39 000 | no line; maxima 548–550 Hz, ratio 1.9–2.5 |
| FS37 seg 2 | PCU 0/1/2/3/4 singles and combos | — | cap is shared (≤16 332 total) | — | no line |
| **SE1** seg 2 (good events, same data) | all PHA | 3 081 847 | 16 332 | 41 087 | no line |
| FS37/SE1 seg 1 (pre-burst orbit) | good, all PHA | 2 066 718 | — | — | no line (max Leahy/median 1.34) |
| FS37 seg 2 pre-burst (96 s) | 2–10 / 2–60 keV | 65 387 / 78 795 | 681 / 821 c/s mean | — | no line (ratio ≤1.34) |
| FS37 seg 2 post-burst (100 s) | 2–10 / 2–60 keV | 104 990 / 118 882 | 1 050 / 1 189 c/s mean | — | no line (ratio ≤1.32) |
| **n1** stdprod 0.125 s light curve | one-detector/partial-band product | 44 618 bins | 8 619 c/s peak | — | not used: time base offset ≈4 s vs FS3f/FS37; inconsistent normalisation |
| **FS4a** `Standard2f` (16 s) | all PCUs, 6 anodes | 222 316 counts in burst bin | 13 895 c/s (16 s mean) | consistent with ~42 kc/s 1 s peak | not usable (16 s only) |
| **FH5a–e** PCU housekeeping (8 s) | `evXEgood`, all PCUs | 194 558 counts / 8 s peak | 24 320 c/s (8 s mean) | consistent | not usable (8 s) |
| `stdprod xp…_s2.pha` | 129 ch, 2–60 keV, whole obs | 4 986 639 counts | 873 c/s mean | — | not usable |
| EDF / ODF raw telemetry | — | **none public (404)** | — | — | **the only product that could contain the QPO** |

Segment lengths tested: 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64 s (bounded by the
burst live time: only 0.25–1 s windows fit inside the burst because of the
buffer gaps; 4–64 s windows used outside the burst).  Burst-window PDS: 75
segments of 0.25 s (nb=1024, dt=1/4096 s), 34 of 0.5 s, 15 of 1 s.

No 813 Hz or 776 Hz line is present in any cell of the table.  A strong
unexplained feature at ~549.5 Hz appears in the FS3f burst-catcher PDS (and
weakly at ~548–550 Hz in the truncated event data).  It is **not** the paper's
813→776 Hz QPO and it is **not** claimed as a recovery; its origin
(burst-catcher timing calibration, mode artefacts, or a genuine but different
oscillation) must be established before any use.  In particular the FS3f
frequency scale carries a ≤2.4 % calibration uncertainty (125 µs mode vs
122.07 µs FITS binning), which cannot move 549.5 Hz to 776–813 Hz.

---

## 5. Exact commands

```bash
# directory listings (saved in work/aql_burst/)
B=https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00
curl -sS "$B/" > work/aql_burst/obsid_listing.html
curl -sS "$B/pca/" > work/aql_burst/pca_listing.html
# all pca/eds/fds/stdprod products
work/aql_burst/fetch.sh
# headers / product identification
.venv/bin/python work/aql_burst/inspect_products.py > work/aql_burst/inspect.out
.venv/bin/python work/aql_burst/lc_look.py
.venv/bin/python work/aql_burst/pca_lc.py
.venv/bin/python work/aql_burst/burst_window.py     # n1 0.125 s burst profile
.venv/bin/python work/aql_burst/burstcatcher2.py   # FS3f row sums + CPIX5/E mapping
.venv/bin/python work/aql_burst/filter_hk.py       # xfl + FH5 housekeeping
# decode check + event-file burst rates (JSON: burst_events.json)
.venv/bin/python work/aql_burst/decode2.py
.venv/bin/python work/aql_burst/burst_events.py
# PDS searches (JSON: event_pds.json, bc_pds.json)
.venv/bin/python work/aql_burst/event_pds.py
.venv/bin/python work/aql_burst/bc_pds.py
```

No git operations were performed.

---

> **Superseded (2026-11-30):** the QPO is recovered from public data with
> 64 s segments (see the top verdict and [`EDF_ACCESS.md`](EDF_ACCESS.md)); the
> EDF is not obtainable and not needed.  The text below is the historical
> blocked analysis.

## 6. Historical verdict and what was then thought needed (superseded)

**Historical (superseded): BLOCKED, not recovered.**  The 813 → 776 Hz QPO of Zhang et al. (1998) is
not present in, and cannot be recovered from, the public PPS products of
obsid 20098-03-08-00:

- The burst is public and reaches the published **≈42 000 c/s** peak
  (FS3f burst catcher 41 975 counts/s; independently implied by the
  `E_125us_64M_0_1s` live-time geometry, 41 087 c/s).  So the observation is
  *not* missing from the archive — that earlier rationale was wrong.
- But the only public product with full-rate **125 µs, energy-resolved**
  events (`FS37`/`SE1`, mode `E_125us_64M_0_1s`) is telemetry-truncated: its
  one-second buffer caps at **16 332 events/s**, records only 0.40–0.99 s of
  each burst second, and loses **61 % of the peak-second photons**, exactly
  where the QPO lives.
- The only public product that keeps the full rate (`FS3f`, burst catcher)
  is 14 s long, all-energies, and a single collapsed `XeCnt` histogram — it
  has no energy selection and does not reproduce 813/776 Hz.
- The EDF (Experiment Data Files, raw PCA telemetry) and ODF trees are not
  public for this obsid (404); the obsid directory has no `edf/` directory.

**Product then thought needed to recover U37:** the RXTE PCA **EDF raw telemetry** for
mode `E_125us_64M_0_1s` (event telemetry, all 5 PCUs, 2–10 keV) for obsid
20098-03-08-00 — i.e. the untruncated event stream that the PPS pipeline
discarded when the 1 s buffer overflowed — or the authors' reduced event
list.  At the time this was written the public products appeared insufficient;
the 2026-11-30 re-analysis above shows they are sufficient with 64 s segments
(the peak-second photons are not needed for the persistent kHz QPO).  See
[`outputs/aql_burst/`](../outputs/aql_burst/README.md).
