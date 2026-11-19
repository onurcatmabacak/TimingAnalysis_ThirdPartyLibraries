"""Enumerate RXTE observations that contain PCA event files.

Builds the archive URL from ``xtemaster`` (proposal + obsid) and checks the
``pca/`` directory in parallel.  Writes a JSON/CSV list, no downloads.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

BASE = "https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive"


def _url(row):
    prnb = str(row["prnb"]).strip()
    obsid = str(row["obsid"]).strip()
    if not prnb or not obsid:
        return None
    ao = prnb[0]
    return f"{BASE}/AO{ao}/P{prnb}/{obsid}/pca/"


def _check(item):
    row, url = item
    proc = subprocess.run(["curl", "-sfL", "--max-time", "20", url],
                          capture_output=True, text=True)
    if proc.returncode:
        return None
    files = re.findall(r'href="([^"]+\.evt\.gz)"', proc.stdout)
    if not files:
        return None
    return {"obsid": str(row["obsid"]), "prnb": str(row["prnb"]),
            "exposure_s": float(row["exposure"]) if row["exposure"] == row["exposure"] else None,
            "time_mjd": float(row["time"]) if row["time"] == row["time"] else None,
            "url": url + files[0], "n_event_files": len(files)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--name", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--min-exposure", type=float, default=500.0)
    ap.add_argument("--workers", type=int, default=24)
    args = ap.parse_args()
    from astroquery.heasarc import Heasarc
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    h = Heasarc()
    pos = SkyCoord.from_name(args.name)
    table = h.query_region(pos, catalog="xtemaster", radius=3 * u.arcmin)
    items = []
    for row in table:
        if row["exposure"] != row["exposure"] or float(row["exposure"]) < args.min_exposure:
            continue
        url = _url(row)
        if url:
            items.append((row, url))
    print(f"{args.name}: checking {len(items)} observations")
    rows = []
    with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for out in pool.map(_check, items):
            if out:
                rows.append(out)
    rows.sort(key=lambda r: -(r["exposure_s"] or 0))
    outdir = io_layout.OUTPUT_ROOT / "archival_survey" / args.key
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "event_observations.json").write_text(
        json.dumps({"source": args.name, "n": len(rows), "observations": rows}, indent=2) + "\n")
    with open(outdir / "event_observations.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["obsid"])
        w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} observations with PCA event files -> {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
