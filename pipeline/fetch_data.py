"""Fetch a public timing product into ``inputs/<source>/raw/``.

What is automated
-----------------
* ``--url``: direct download of any FITS/ASCII product, with a SHA-256 record.
* ``--list`` / ``--catalog NAME``: print the curated archive recipe, including
  the mission table and the fields to query.

What is deliberately **not** guessed
------------------------------------
Mission archives (HEASARC, XSA, MAST, FSSC) expose different product URLs per
table and per processing version.  A wrong URL is worse than an instruction, so
those providers print the exact query to run instead of inventing a link.

Examples::

    python pipeline/fetch_data.py --list
    python pipeline/fetch_data.py --catalog "MAXI J1820"
    python pipeline/fetch_data.py --source MY_SOURCE --url https://host/lc.fits
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout

CATALOG = io_layout.INPUT_ROOT / "catalog.json"


def _download(url: str, dest: Path, timeout=180) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "qpo-timing-repo"})
    with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh)
    tmp.rename(dest)
    return {"path": str(dest), "url": url,
            "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(),
            "size_bytes": dest.stat().st_size}


def fetch_url(source_key: str, url: str, name: str | None = None) -> dict:
    dest = io_layout.source_dir(source_key) / "raw" / (name or Path(url).name)
    rec = _download(url, dest)
    p = io_layout.source_dir(source_key) / "provenance.json"
    data = json.loads(p.read_text()) if p.exists() else {"files": []}
    data["files"].append(rec)
    p.write_text(json.dumps(data, indent=2) + "\n")
    return rec


def catalog() -> dict:
    return json.loads(CATALOG.read_text())


def recipe(src: dict) -> str:
    d = src.get("download") or {}
    provider = d.get("provider", "unknown")
    lines = [f"source: {src['name']}  ({src['class']}, {src['band']})",
             f"instrument: {src.get('instrument')}",
             f"archive: {src.get('archive')}",
             f"provider: {provider}"]
    if provider == "heasarc":
        lines += [f"HEASARC table: {d.get('table')}",
                  f"query name: {d.get('name')}",
                  "steps:",
                  "  1. https://heasarc.gsfc.nasa.gov/db-perl/W3Browse/w3browse.pl",
                  f"  2. table={d.get('table')}; enter the name; download the FITS product",
                  "  3. or use astroquery.heasarc.Heasarc.query_region with a SkyCoord",
                  "  4. python pipeline/prepare_inputs.py --source <KEY> --kind events|lightcurve"]
    elif provider == "mast_tess":
        lines += [f"TESS target: {d.get('target')}",
                  "steps:",
                  "  1. pip install lightkurve",
                  f"  2. lk.search_lightcurve('{d.get('target')}').download_all()",
                  "  3. save the SAP/PDCSAP light curve as FITS or CSV in inputs/<KEY>/raw/"]
    elif provider == "fssc":
        lines += [f"Fermi-LAT source: {d.get('name')}",
                  "steps:",
                  "  1. https://fermi.gsfc.nasa.gov/ssc/data/access/lat/",
                  "  2. use the weekly/monthly light-curve tool",
                  "  3. save the ASCII table as inputs/<KEY>/raw/fermi_lc.txt"]
    elif provider == "archive":
        lines += [f"archive: {d.get('archive')}", "download the monitoring table and convert to a two-column CSV/FITS"]
    else:
        lines += ["no automated recipe; download the product manually"]
    if src.get("qpo"):
        lines += [f"reported QPO: {json.dumps(src['qpo'])}"]
    lines += [f"ingest suggestion: {json.dumps(src.get('ingest', {}))}",
              f"reference: {src.get('qpo', {}).get('reference', '—')}"]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--catalog", default=None, help="substring of a catalogue source name")
    ap.add_argument("--source", default=None, help="source key to write into")
    ap.add_argument("--url", default=None)
    ap.add_argument("--name", default=None)
    args = ap.parse_args()
    cat = catalog()
    if args.list or args.catalog:
        for s in cat["sources"]:
            if args.catalog and args.catalog.lower() not in s["name"].lower():
                continue
            q = s.get("qpo") or {}
            print(f"{s['name']:22s} {s['class']:9s} {s['band']:10s} "
                  f"qpo={q.get('frequency_hz') or q.get('range_hz') or '—'} [{s['status']}]")
            if args.catalog:
                print("\n" + recipe(s) + "\n")
        return 0
    if args.url:
        if not args.source:
            ap.error("--url needs --source KEY")
        print(json.dumps(fetch_url(args.source, args.url, args.name), indent=2))
        return 0
    ap.error("pass --list, --catalog NAME, or --url URL --source KEY")


if __name__ == "__main__":
    raise SystemExit(main())
