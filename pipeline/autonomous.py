"""Autonomous source pipeline: fetch -> prepare -> plan -> run -> compare -> report.

Examples::

    python pipeline/autonomous.py --catalog "OJ 287" --skip-download
    python pipeline/autonomous.py --catalog "S5 0716+714"
    python pipeline/autonomous.py --provider xmm --target "RE J1034+396" --key REJ1034_X-ray
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import fetch_data, io_layout


def _run(cmd, dry=False):
    print("$ " + " ".join(str(c) for c in cmd))
    if dry:
        return 0
    return subprocess.run([str(c) for c in cmd], cwd=str(io_layout.ROOT)).returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--catalog", default=None, help="substring of a catalogue source")
    ap.add_argument("--provider", default=None, choices=("mast_tess", "xmm", "url", "heasarc"))
    ap.add_argument("--target", default=None)
    ap.add_argument("--key", default=None)
    ap.add_argument("--url", default=None)
    ap.add_argument("--obsid", default=None)
    ap.add_argument("--table", default=None, help="HEASARC table for --provider heasarc")
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--jobs", type=int, default=2)
    args = ap.parse_args()

    cat_entry = None
    if args.catalog:
        cat = fetch_data.catalog()
        matches = [s for s in cat["sources"] if args.catalog.lower() in s["name"].lower()]
        if not matches:
            raise SystemExit(f"no catalogue match for {args.catalog!r}")
        cat_entry = matches[0]
        args.target = cat_entry["name"]
        args.provider = cat_entry.get("download", {}).get("provider")
        args.url = cat_entry.get("download", {}).get("url")
        args.table = cat_entry.get("download", {}).get("table")
        args.key = args.key or f"{io_layout.slug(cat_entry['name'])}_{io_layout.slug(cat_entry['band'])}"
    if not args.key or not args.provider:
        ap.error("give --catalog NAME or --key KEY --provider ...")
    key = args.key

    if not args.skip_download:
        if args.provider == "mast_tess":
            rec = fetch_data.fetch_mast_tess(key, args.target)
        elif args.provider == "xmm":
            rec = fetch_data.fetch_xmm(key, args.target, args.obsid)
        elif args.provider == "heasarc":
            rec = fetch_data.fetch_heasarc(key, args.target, args.table, args.obsid)
        elif args.provider == "url" and args.url:
            rec = fetch_data.fetch_url(key, args.url)
        else:
            raise SystemExit(f"provider {args.provider} needs a concrete download recipe")
        print(json.dumps(rec, indent=2))
        if args.dry_run:
            return 0

    py = sys.executable
    steps = [
        [py, "pipeline/prepare_inputs.py", "--source", key, "--force"],
        [py, "pipeline/plan_analysis.py", "--source", key, "--json"],
        [py, "pipeline/run_tools.py", "--source", key, "--auto", "--jobs", str(args.jobs)],
        [py, "pipeline/collect_results.py"],
        [py, "pipeline/compare_qpo_tools.py", "--source", key],
        [py, "pipeline/make_report.py", "--source", key],
        [py, "pipeline/validate_outputs.py"],
    ]
    for cmd in steps:
        rc = _run(cmd, args.dry_run)
        if rc:
            raise SystemExit(f"step failed ({rc}): {' '.join(str(c) for c in cmd)}")
    print(f"done: outputs/report/{key}/report.html")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
