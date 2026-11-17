"""Build a SHA-256 catalogue of every committed output artefact."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build() -> dict:
    entries = []
    for p in sorted(io_layout.OUTPUT_ROOT.rglob("*")):
        if not p.is_file() or p.name in ("output_catalog.json",):
            continue
        rel = p.relative_to(io_layout.ROOT)
        entries.append({"path": str(rel), "size_bytes": p.stat().st_size, "sha256": sha256(p)})
    catalog = {
        "schema_version": "1.0",
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "n_files": len(entries),
        "total_bytes": sum(e["size_bytes"] for e in entries),
        "files": entries,
    }
    out = io_layout.OUTPUT_ROOT / "output_catalog.json"
    out.write_text(json.dumps(catalog, indent=2) + "\n")
    return catalog


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    c = build()
    if not args.quiet:
        print(f"{c['n_files']} files, {c['total_bytes'] / 1e6:.2f} MB -> outputs/output_catalog.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
