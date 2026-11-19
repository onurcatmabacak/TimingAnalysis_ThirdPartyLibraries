"""Run the archival kHz-QPO explorer on the four NS LMXB test sources.

    python pipeline/verify_archival.py

Each source must produce a valid envelope: either a kHz QPO detection in
100-1500 Hz or a 90% upper limit.  Raw event files are git-ignored; sources
without them are skipped.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

SOURCES = ["AQLX1_X-ray", "4U1608_X-ray", "4U1636_X-ray", "4U1728_X-ray"]


def main():
    report = {"sources": [], "skipped": []}
    for key in SOURCES:
        raw = io_layout.source_dir(key) / "raw"
        if not raw.exists() or not any(raw.glob("*.fits*")):
            report["skipped"].append(key)
            continue
        subprocess.run([sys.executable, "pipeline/prepare_inputs.py", "--source", key],
                       cwd=io_layout.ROOT, check=True, stdout=subprocess.DEVNULL)
        subprocess.run([sys.executable, "pipeline/run_tools.py", "--source", key,
                        "--tools", "archival_timing", "--force", "--timeout", "1800"],
                       cwd=io_layout.ROOT, check=True, stdout=subprocess.DEVNULL)
        d = json.loads((io_layout.OUTPUT_ROOT / "archival_timing" / key / "qpo_summary.json").read_text())
        if d.get("status") != "ok":
            raise SystemExit(f"{key}: tool failed: {d.get('warnings')}")
        best = (d.get("qpo") or {}).get("best") or {}
        row = {"source": key, "detected": bool(d["qpo"]["detected"]),
               "frequency_hz": best.get("frequency_hz"),
               "delta_bic": best.get("delta_bic"),
               "rms_fraction": best.get("rms_fraction"),
               "upper_limit": best.get("upper_limit")}
        if row["detected"]:
            if not (100.0 <= float(row["frequency_hz"]) <= 1500.0):
                raise SystemExit(f"{key}: detection outside the kHz band: {row}")
        elif not row["upper_limit"]:
            raise SystemExit(f"{key}: no detection and no upper limit")
        report["sources"].append(row)
    out = io_layout.OUTPUT_ROOT / "archival_timing_verification.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
