"""One-command analysis for a user who only has a FITS file.

    python pipeline/analyze.py --fits /path/to/product.fits

The script inspects the file, infers event-list vs light-curve, band, mission
and time scale, writes a source manifest, prepares the canonical product, lets
the planner choose the methods, runs them in Docker, compares, computes upper
limits and renders the report.

It is deliberately conservative: if a mission's PI scale is unknown, the
prepare step stops with an actionable error instead of silently selecting the
wrong photons.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from astropy.io import fits

from pipeline import (compare_qpo_tools, io_layout, make_report, plan_analysis,
                      prepare_inputs, run_tools, upper_limits)

MISSION_HINTS = {
    "nicer": ("x-ray", "nicer", "bh_lmxb"),
    "xmm": ("x-ray", "xmm", "agn"),
    "nustar": ("x-ray", "nustar", "bh_lmxb"),
    "rxte": ("x-ray", "rxte", "bh_lmxb"),
    "swift": ("x-ray", "swift", "agn"),
    "tess": ("optical", "tess", "agn"),
    "kepler": ("optical", None, "agn"),
    "fermi": ("gamma-ray", None, "agn"),
}


def _header(path: Path) -> dict:
    with fits.open(path, memmap=True) as hdul:
        h = hdul[0].header
        out = {k: h.get(k) for k in ("TELESCOP", "INSTRUME", "OBJECT", "TIMESYS", "TUNIT1")}
        for hdu in hdul:
            if hdu.data is not None and getattr(hdu.data, "columns", None) is not None:
                for k in ("TELESCOP", "INSTRUME", "OBJECT", "TIMESYS", "TUNIT1"):
                    if out.get(k) is None and hdu.header.get(k) is not None:
                        out[k] = hdu.header.get(k)
        out["_has_events"] = any(
            hdu.name.upper() in ("EVENTS", "EVENT") for hdu in hdul)
        out["_has_gti"] = any(hdu.name.upper() in ("GTI", "SRC_GTIS", "STD_GTI") for hdu in hdul)
        out["_time_span"] = None
        for hdu in hdul:
            if hdu.data is not None and getattr(hdu.data, "columns", None) is not None:
                if "TIME" in hdu.columns.names and hdu.data.shape[0] > 1:
                    t = hdu.data["TIME"]
                    out["_time_span"] = float(max(t) - min(t))
                    break
    return out


def infer(path: str | Path, *, band: str | None = None, cls: str | None = None) -> dict:
    path = Path(path)
    h = _header(path)
    text = " ".join(str(h.get(k) or "") for k in ("TELESCOP", "INSTRUME")).lower()
    mission = None
    for key in MISSION_HINTS:
        if key in text:
            mission = key
            break
    inferred_band, inferred_mission, inferred_class = MISSION_HINTS.get(
        mission, ("multi", None, "any"))
    band = band or inferred_band
    band = {"x-ray": "X-ray", "gamma-ray": "gamma-ray"}.get(band.lower(), band)
    return {
        "path": str(path.resolve()),
        "kind": "events" if h["_has_events"] else "lightcurve",
        "mission": mission or inferred_mission,
        "band": band,
        "class": cls or inferred_class,
        "object": h.get("OBJECT"),
        "time_span": h.get("_time_span"),
        "has_gti": bool(h.get("_has_gti")),
    }


def create_manifest(info: dict, key: str, *, copy=True) -> dict:
    raw = Path(info["path"])
    dest_dir = io_layout.source_dir(key) / "raw"
    dest_dir.mkdir(parents=True, exist_ok=True)
    if copy:
        dest = dest_dir / raw.name
        if raw.resolve() != dest.resolve():
            shutil.copy2(raw, dest)
        files = {info["kind"]: str(dest.relative_to(io_layout.source_dir(key)))}
    else:
        files = {info["kind"]: str(raw.resolve())}
    ingest = {"kind": info["kind"]}
    mission = (info.get("mission") or "").lower()
    if info["kind"] == "events":
        if mission:
            ingest["mission"] = mission
        span = float(info.get("time_span") or 1000.0)
        ingest["bin_time_s"] = max(0.01, span / 200_000.0)
    elif mission == "tess":
        ingest.update({"lightcurve_hdu": "LIGHTCURVE",
                       "rate_column": "PDCSAP_FLUX",
                       "error_column": "PDCSAP_FLUX_ERR",
                       "quality_column": "QUALITY", "quality_max": 0})
    elif mission == "xmm":
        ingest.update({"lightcurve_hdu": "RATE", "rate_column": "RATE",
                       "error_column": "ERROR", "time_unit_seconds": True})
    manifest = {
        "key": key,
        "name": info.get("object") or key,
        "class": info.get("class") or "any",
        "band": info.get("band") or "multi",
        "instrument": (info.get("mission") or "").upper() or None,
        "files": files,
        "ingest": ingest,
        "reference": "pipeline/analyze.py auto-generated manifest",
        "auto": True,
    }
    io_layout.write_source(key, manifest)
    return manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fits", required=True, help="raw FITS product")
    ap.add_argument("--key", default=None, help="source key (default: inferred)")
    ap.add_argument("--band", default=None, help="override band")
    ap.add_argument("--class", dest="cls", default=None, help="override object class")
    ap.add_argument("--goal", default="auto", choices=("auto", "quick", "all"))
    ap.add_argument("--tools", default=None, help="comma-separated override")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--no-copy", action="store_true", help="reference the file in place (phase/HENDRICS may not see it)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    info = infer(args.fits, band=args.band, cls=args.cls)
    key = args.key or f"{io_layout.slug(info.get('object') or Path(args.fits).stem)}_{io_layout.slug(info['band'])}"
    print(json.dumps({"inferred": info, "key": key}, indent=2))
    manifest = create_manifest(info, key, copy=not args.no_copy)
    if args.dry_run:
        print(json.dumps(manifest, indent=2))
        return 0

    prepare_inputs.prepare(key, force=True, quiet=True)
    plan = plan_analysis.plan(key, goal=args.goal)
    print("recommended:", ", ".join(c["tool"] for c in plan["recommended"]))
    tools = ([t.strip() for t in args.tools.split(",")] if args.tools
             else [c["tool"] for c in plan["recommended"]])
    records = run_tools.run_many(key, tools, jobs=args.jobs, force=True,
                                 timeout=1800, quiet=False)
    if not all(r.get("ok") for r in records):
        failed = [r["tool"] for r in records if not r.get("ok")]
        raise SystemExit(f"tools failed: {', '.join(failed)}")
    from pipeline import collect_results
    collect_results.collect()
    compare_qpo_tools.compare(key)
    upper_limits.limits_for_source(key, tools=tools)
    make_report.build(key)
    print(f"done: outputs/report/{key}/report.html")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
