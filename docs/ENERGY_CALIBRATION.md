# Energy calibration and ingestion

Timing analysis is only as good as the photon selection.  A PI column is a
channel number, not an energy; converting it with the wrong scale silently
selects the wrong photons.

## Mission adapters

`pipeline/missions.py` provides the standard channel widths:

| mission | PI scale | default band |
|---|---:|---|
| NICER | 0.01 keV/channel | 0.2–12 keV |
| XMM-Newton EPIC | 0.001 keV (PI in eV) | 0.2–15 keV |
| NuSTAR | 0.04 keV/channel | 3–79 keV |
| Swift XRT | 0.01 keV/channel | 0.2–10 keV |
| RXTE PCA | **no default** | use `EBOUNDS` or `pi_scale_kev` |
| Insight-HXMT | **no default** | use `EBOUNDS` or `pi_scale_kev` |
| Chandra | **no default** | use `EBOUNDS` or `pi_scale_kev` |

Precedence:

1. `EBOUNDS` extension, when present;
2. `ingest.pi_scale_kev` in the manifest;
3. `ingest.mission` (or top-level `mission`) adapter;
4. otherwise **raise** — unless `ingest.allow_unfiltered_energy: true`, which is
   an explicit, documented exception.

Example:

```json
"ingest": {
  "kind": "events",
  "mission": "nicer",
  "energy_min_kev": 0.5,
  "energy_max_kev": 10.0,
  "bin_time_s": 0.05
}
```

`product.json` records `pi_calibration` (`EBOUNDS`, `mission:nicer`,
`manifest:pi_scale_kev`, `ENERGY column`, or `none`) and `energy_range_kev`.

## Time units

The ingester must distinguish:

- TESS **BTJD** (days, unit string `"BJD - 2457000, days"`) → multiply by 86400;
- XMM **MET** (seconds, unit `"s"`, values ~10⁸–10⁹) → keep seconds;
- MJD/JD (days, large values) → multiply by 86400.

The current logic checks the unit first, then the header unit, then falls back
to `median > 1e5` for unlabelled days.  A manifest can force
`time_unit_days` or `time_unit_seconds`.

## Gapped light curves

X-ray light curves have SAA/orbit gaps.  `prepare_inputs` writes a `GTI`
extension (from `GTI`, `SRC_GTIS` or `STD_GTI`), and `product.json` marks
`gapped_regular`.  `pds_lorentz` and `stingray_pds` average PDS segments only
inside GTIs; they never zero-fill gaps.  `bayes_lorentz` does not yet support
gapped PDS and is excluded by the planner for those sources.

## Production rules

- Never run a PDS on a light curve with unknown time units.
- Never filter PI channels without `EBOUNDS` or a mission scale.
- Record `pi_calibration` and `energy_range_kev` in every product.
- Re-run `prepare_inputs.py --force` after changing a mission scale.

## Tests

`tests/test_missions.py` covers:

- NICER PI → 0.5–10 keV selection;
- a PI column with no scale raises;
- an explicit `pi_scale_kev` override works;
- unknown missions return `None` rather than a guessed scale.
