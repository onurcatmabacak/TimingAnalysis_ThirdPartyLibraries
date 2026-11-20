"""Summarise the RXTE archival surveys for the four NS LMXB sources."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

SOURCES = {
    "AQLX1": "Aql X-1",
    "4U1608": "4U 1608-52",
    "4U1636": "4U 1636-53",
    "4U1728": "4U 1728-34",
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="outputs/archival_survey/summary.json")
    args = ap.parse_args()
    rows = []
    for key, name in SOURCES.items():
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "survey_windows.json"
        if not path.exists():
            rows.append({"key": key, "source": name, "status": "not run"})
            continue
        data = json.loads(path.read_text())
        results = data["results"]
        good = [r for r in results if not r.get("error")]
        hits = [r for r in good if r.get("best_delta_bic", -1e9) > 5]
        rows.append({
            "key": key, "source": name, "status": "done",
            "n_observations": len(results), "n_analysed": len(good),
            "n_errors": len(results) - len(good),
            "n_candidates": len(hits),
            "max_delta_bic": max((r.get("best_delta_bic", -1e9) for r in good), default=None),
            "candidates": [{"obsid": r["obsid"], "delta_bic": r.get("best_delta_bic"),
                            "windows": r.get("windows", [])[:3]} for r in hits],
        })
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=2) + "\n")
    for r in rows:
        print(r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
