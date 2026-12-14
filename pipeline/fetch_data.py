"""Fetch a public timing product into ``inputs/<source>/raw/``.

What is automated
-----------------
* ``--url``: direct download of any FITS/ASCII product, with a SHA-256 record.
* ``--provider mast_tess``: TESS 2-minute light curve from MAST.
* ``--provider xmm``: XMM-Newton PPS TAR -> PN light curve.
* ``--provider heasarc``: HEASARC table query and product download
  (``numaster``, ``nicermastr``, ``xmmmaster``, ``swiftmastr``) with a size cap.
* ``--list`` / ``--catalog NAME``: print the curated archive recipe, including
  the mission table and the fields to query.

What is deliberately **not** guessed
------------------------------------
Mission archives expose different product URLs per table and per processing
version.  A wrong URL is worse than an instruction, so a table or archive that
has no implemented provider prints the exact query to run instead of inventing
a link.  The RXTE PCA survey uses the cached event-file set fetched by
``pipeline/enumerate_rxte.py`` / the XRONOS survey (1,139 observations).

Examples::

    python pipeline/fetch_data.py --list
    python pipeline/fetch_data.py --catalog "MAXI J1820"
    python pipeline/fetch_data.py --source MY_SOURCE --url https://host/lc.fits
"""
from __future__ import annotations

import argparse
import hashlib
import os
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



def _write_manifest(key: str, data: dict):
    io_layout.write_source(key, data)


def _append_provenance(source_key: str, record: dict):
    p = io_layout.source_dir(source_key) / "provenance.json"
    data = json.loads(p.read_text()) if p.exists() else {"files": []}
    data["files"].append(record)
    p.write_text(json.dumps(data, indent=2) + "\n")


def fetch_mast_tess(source_key: str, target: str, cadence: str = "2min") -> dict:
    """Download one TESS light curve from MAST and write a source manifest."""
    from astroquery.mast import Observations
    obs = Observations.query_criteria(objectname=target, obs_collection="TESS")
    if len(obs) == 0:
        raise RuntimeError(f"no TESS observations for {target!r}")
    prod = Observations.get_product_list(obs)
    lc = Observations.filter_products(prod, productType="SCIENCE", extension="fits")
    token = "s_lc.fits" if cadence == "2min" else "fast-lc.fits"
    sel = [r for r in lc if token in r["productFilename"]]
    if not sel:
        raise RuntimeError(f"no {cadence} TESS light curve for {target!r}")
    row = sel[0]
    out = io_layout.source_dir(source_key) / "raw"
    out.mkdir(parents=True, exist_ok=True)
    dest = out / row["productFilename"]
    Observations.download_file(row["dataURI"], local_path=str(dest), cache=False)
    rec = {"path": str(dest.relative_to(io_layout.ROOT)), "provider": "mast_tess",
           "target": target, "uri": row["dataURI"], "size_bytes": dest.stat().st_size}
    _write_manifest(source_key, {
        "key": source_key, "name": target, "class": "agn", "band": "optical",
        "instrument": "TESS", "reference": f"MAST TESS {cadence} light curve",
        "files": {"lightcurve": str(dest.relative_to(io_layout.source_dir(source_key)))},
        "ingest": {"kind": "lightcurve", "lightcurve_hdu": "LIGHTCURVE",
                   "rate_column": "PDCSAP_FLUX", "error_column": "PDCSAP_FLUX_ERR",
                   "quality_column": "QUALITY", "quality_max": 0},
    })
    _append_provenance(source_key, rec)
    return rec


def fetch_xmm(source_key: str, target: str, obsid: str | None = None,
              max_mb: float = 800.0) -> dict:
    """Download an XMM-Newton PPS TAR, extract the first PN source light curve."""
    from astroquery.esa.xmm_newton import XMMNewton
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from astroquery.heasarc import Heasarc
    if not obsid:
        pos = SkyCoord.from_name(target)
        res = Heasarc().query_region(pos, catalog="xmmmaster", radius=2 * u.arcmin)
        if len(res) == 0:
            raise RuntimeError(f"no XMM observations for {target!r}")
        obsid = str(res["obsid"][0])
    out = io_layout.source_dir(source_key) / "raw"
    out.mkdir(parents=True, exist_ok=True)
    tar = out / f"{obsid}.tar"
    cwd = Path.cwd()
    try:
        os.chdir(out)
        XMMNewton.download_data(obsid, filename=tar.name, verbose=True)
    finally:
        os.chdir(cwd)
    if not tar.exists():
        candidates = sorted(out.glob("*.tar"))
        if not candidates:
            raise RuntimeError("XMM download produced no TAR")
        tar = candidates[-1]
    if tar.stat().st_size / 1e6 > max_mb:
        tar.unlink(missing_ok=True)
        raise RuntimeError(f"XMM TAR exceeds max_mb={max_mb}; increase --max-mb deliberately")
    extracted = XMMNewton.get_epic_lightcurve(str(tar), 1, instrument=["PN"], path=str(out))
    files = extracted.get("PN", []) if isinstance(extracted, dict) else []
    if not files:
        raise RuntimeError("no PN light curve in the XMM TAR")
    lc = Path(files[0])
    dest = out / "pn_lc.fits"
    shutil.copyfile(lc, dest)
    tar.unlink(missing_ok=True)
    for d in out.iterdir():
        if d.is_dir() and d.name.startswith(obsid):
            shutil.rmtree(d, ignore_errors=True)
    rec = {"path": str(dest.relative_to(io_layout.ROOT)), "provider": "xmm",
           "target": target, "obsid": obsid, "size_bytes": dest.stat().st_size}
    _write_manifest(source_key, {
        "key": source_key, "name": target, "class": "agn", "band": "X-ray",
        "instrument": "XMM-Newton EPIC-pn", "obs_id": obsid,
        "reference": "XMM-Newton PPS source light curve",
        "files": {"lightcurve": str(dest.relative_to(io_layout.source_dir(source_key)))},
        "ingest": {"kind": "lightcurve", "lightcurve_hdu": "RATE",
                   "rate_column": "RATE", "error_column": "ERROR",
                   "time_unit_seconds": True},
    })
    _append_provenance(source_key, rec)
    return rec



def fetch_heasarc(source_key: str, target: str, table: str, obsid: str | None = None,
                  max_mb: float = 800.0, dry_run: bool = False) -> dict:
    """Select a HEASARC observation directory and download it (best effort)."""
    from astroquery.heasarc import Heasarc
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    h = Heasarc()
    pos = SkyCoord.from_name(target)
    res = h.query_region(pos, catalog=table, radius=2 * u.arcmin)
    if len(res) == 0:
        raise RuntimeError(f"no {table} observations for {target!r}")
    links = h.locate_data(res, catalog_name=table)
    rows = []
    for r in links:
        url = str(r["access_url"])
        if obsid and obsid not in url:
            continue
        try:
            size = float(r["content_length"])
        except Exception:
            size = float("nan")
        rows.append((url, size))
    if not rows:
        raise RuntimeError(f"no matching {table} product for obsid={obsid}")
    rows.sort(key=lambda x: (not (x[1] == x[1]), x[1] if x[1] == x[1] else 1e18))
    url, size = rows[0]
    if size == size and size / 1e6 > max_mb:
        # Try the next smallest that fits.
        fits = [r for r in rows if not (r[1] == r[1]) or r[1] / 1e6 <= max_mb]
        if not fits:
            raise RuntimeError(f"all matching products exceed max_mb={max_mb}; raise --max-mb")
        url, size = fits[0]
    if dry_run:
        return {"provider": "heasarc", "table": table, "target": target,
                "url": url, "size_mb": (size / 1e6 if size == size else None)}
    raw = io_layout.source_dir(source_key) / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    h.download_data([r for r in links if str(r["access_url"]) == url][0], location=str(raw))
    candidates = sorted(list(raw.rglob("*evt*.fits*")) + list(raw.rglob("*.evt.gz")) +
                        list(raw.rglob("*evt*.fits")))
    if not candidates:
        candidates = sorted(list(raw.rglob("*.fits*")))
    if not candidates:
        raise RuntimeError("HEASARC download produced no FITS file")
    src = candidates[0]
    dest = raw / "events.fits.gz" if src.suffix == ".gz" else raw / "events.fits"
    if src.resolve() != dest.resolve():
        shutil.copyfile(src, dest)
    mission = {"numaster": "nustar", "nicermastr": "nicer",
               "xmmmaster": "xmm", "swiftmastr": "swift"}.get(table)
    rec = {"path": str(dest.relative_to(io_layout.ROOT)), "provider": "heasarc",
           "table": table, "target": target, "url": url,
           "size_bytes": dest.stat().st_size}
    _write_manifest(source_key, {
        "key": source_key, "name": target, "class": "any", "band": "X-ray",
        "instrument": table, "reference": f"HEASARC {table} product",
        "files": {"events": str(dest.relative_to(io_layout.source_dir(source_key)))},
        "ingest": {"kind": "events", "mission": mission, "bin_time_s": 0.1},
    })
    _append_provenance(source_key, rec)
    return rec

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--catalog", default=None, help="substring of a catalogue source name")
    ap.add_argument("--source", default=None, help="source key to write into")
    ap.add_argument("--url", default=None)
    ap.add_argument("--name", default=None)
    ap.add_argument("--provider", default=None, choices=("url", "mast_tess", "xmm", "heasarc"))
    ap.add_argument("--table", default=None, help="HEASARC table (numaster, nicermastr, ...)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--target", default=None)
    ap.add_argument("--obsid", default=None)
    ap.add_argument("--cadence", default="2min", choices=("2min", "20s"))
    ap.add_argument("--max-mb", type=float, default=800.0)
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
    if args.provider == "mast_tess":
        if not args.source or not args.target:
            ap.error("--provider mast_tess needs --source KEY --target NAME")
        print(json.dumps(fetch_mast_tess(args.source, args.target, args.cadence), indent=2))
        return 0
    if args.provider == "heasarc":
        if not args.source or not args.target or not args.table:
            ap.error("--provider heasarc needs --source KEY --target NAME --table TABLE")
        print(json.dumps(fetch_heasarc(args.source, args.target, args.table,
                                       args.obsid, args.max_mb, args.dry_run), indent=2))
        return 0
    if args.provider == "xmm":
        if not args.source or not (args.target or args.obsid):
            ap.error("--provider xmm needs --source KEY and --target NAME or --obsid")
        print(json.dumps(fetch_xmm(args.source, args.target, args.obsid, args.max_mb), indent=2))
        return 0
    if args.url:
        if not args.source:
            ap.error("--url needs --source KEY")
        print(json.dumps(fetch_url(args.source, args.url, args.name), indent=2))
        return 0
    ap.error("pass --list, --catalog NAME, or --url URL --source KEY")


if __name__ == "__main__":
    raise SystemExit(main())
