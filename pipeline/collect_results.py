"""Collect every tool envelope into one machine-readable catalogue."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout

FIELDS = ["source", "tool", "family", "status", "detected", "frequency_hz", "frequency_err_hz",
          "period_s", "quality_factor", "rms_fraction", "significance_sigma", "log10_fap",
          "delta_bic", "log_bayes_factor", "wall_time_s", "n_candidates", "warnings"]


def _row(source: str, summary: dict) -> dict:
    best = (summary.get("qpo") or {}).get("best") or {}
    return {
        "source": source,
        "tool": (summary.get("tool") or {}).get("name"),
        "family": (summary.get("tool") or {}).get("family"),
        "status": (summary.get("tool") or {}).get("status"),
        "detected": bool((summary.get("qpo") or {}).get("detected")),
        "frequency_hz": best.get("frequency_hz"),
        "frequency_err_hz": best.get("frequency_err_hz"),
        "period_s": best.get("period_s"),
        "quality_factor": best.get("quality_factor"),
        "rms_fraction": best.get("rms_fraction"),
        "significance_sigma": best.get("significance_sigma"),
        "log10_fap": best.get("log10_fap"),
        "delta_bic": best.get("delta_bic"),
        "log_bayes_factor": best.get("log_bayes_factor"),
        "wall_time_s": (summary.get("performance") or {}).get("wall_time_s"),
        "n_candidates": (summary.get("qpo") or {}).get("n_candidates"),
        "warnings": "; ".join(summary.get("warnings") or []),
    }


def collect(write=True) -> dict:
    rows, envelopes = [], []
    for tool, source, path in io_layout.iter_output_dirs():
        p = path / "qpo_summary.json"
        if not p.exists():
            continue
        try:
            summary = json.loads(p.read_text())
        except Exception as exc:
            rows.append({"source": source, "tool": tool, "status": "unreadable",
                         "warnings": str(exc)})
            continue
        envelopes.append({"tool": tool, "source": source, "summary": summary})
        rows.append(_row(source, summary))
    rows.sort(key=lambda r: (r["source"], r["tool"] or ""))
    catalog = {"schema_version": "1.0", "n_rows": len(rows), "rows": rows,
               "envelopes": envelopes}
    if write:
        out = io_layout.OUTPUT_ROOT
        out.mkdir(parents=True, exist_ok=True)
        (out / "qpo_catalog.json").write_text(json.dumps(catalog, indent=2) + "\n")
        keys = FIELDS
        with open(out / "qpo_catalog.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)
    return catalog


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    c = collect()
    if not args.quiet:
        print(f"{c['n_rows']} tool results -> outputs/qpo_catalog.json")
        for r in c["rows"]:
            print(f"  {r['source']:28s} {str(r['tool']):22s} "
                  f"det={str(r['detected']):5s} f={r['frequency_hz']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
