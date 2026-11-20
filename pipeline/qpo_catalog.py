"""Build a dated catalogue of every QPO candidate in the RXTE survey cache.

Each row is one 256 s window with a Lorentzian Delta-BIC > 5.  The observation
date comes from ``xtemaster`` (MJD) and is stored as both MJD and UTC.  The
catalogue is the input for the parallel-tracks analysis: kHz QPO frequency as a
function of date, count rate and hardness.

    python pipeline/qpo_catalog.py
"""
from __future__ import annotations

import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

KEYS = ["AQLX1", "4U1608", "4U1636", "4U1728"]


def _source_map():
    mapping = {}
    for key in KEYS:
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "event_observations.json"
        if not path.exists():
            continue
        for row in json.loads(path.read_text())["observations"]:
            mapping[row["obsid"]] = key
    return mapping


def main():
    from astropy.time import Time
    mapping = _source_map()
    rows = []
    for path in glob.glob(str(io_layout.WORK_ROOT / "archival_survey_cache" / "*.json")):
        try:
            d = json.loads(Path(path).read_text())
        except Exception:
            continue
        obsid = d.get("obsid")
        if not obsid:
            continue
        mjd = d.get("time_mjd")
        date = None
        if mjd:
            date = Time(float(mjd), format="mjd", scale="utc").isot
        for w in d.get("windows", []):
            rows.append({
                "source": mapping.get(obsid, "?"),
                "obsid": obsid,
                "date_mjd": mjd,
                "date_utc": date,
                "exposure_s": d.get("exposure_s"),
                "window_start_s": w.get("time_s"),
                "frequency_hz": w.get("frequency_hz"),
                "quality_factor": w.get("quality_factor"),
                "rms_fraction": w.get("rms_fraction"),
                "delta_bic": w.get("delta_bic"),
                "mean_rate": w.get("mean_rate"),
                "n_events": w.get("n_events"),
            })
    rows.sort(key=lambda r: (r["source"], r["date_mjd"] or 0, r["frequency_hz"] or 0))
    out = io_layout.OUTPUT_ROOT / "archival_survey"
    out.mkdir(parents=True, exist_ok=True)
    (out / "qpo_frequency_catalog.json").write_text(
        json.dumps({"n": len(rows), "rows": rows}, indent=2) + "\n")
    keys = list(rows[0]) if rows else ["source"]
    with open(out / "qpo_frequency_catalog.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader(); w.writerows(rows)
    summary = {}
    for key in KEYS:
        sub = [r for r in rows if r["source"] == key]
        if sub:
            summary[key] = {
                "n": len(sub),
                "date_min": min(str(r["date_utc"]) for r in sub),
                "date_max": max(str(r["date_utc"]) for r in sub),
                "freq_min": min(r["frequency_hz"] for r in sub),
                "freq_max": max(r["frequency_hz"] for r in sub),
            }
    (out / "qpo_frequency_catalog_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
