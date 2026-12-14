"""Repository audit: layout, registry wiring, docs and accidental data."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout
from pipeline.tool_registry import TOOLS
from pipeline.validate_outputs import iter_envelopes


REQUIRED = [
    "README.md", "Makefile", "requirements.txt", "schemas/qpo_summary.schema.json",
    "pipeline/io_layout.py", "pipeline/tool_registry.py", "pipeline/plan_analysis.py",
    "pipeline/run_tools.py", "pipeline/compare_qpo_tools.py", "pipeline/score_fits.py",
    "pipeline/make_report.py", "docs/TOOL_MATRIX.md", "docs/DATASETS.md",
    "docs/GETTING_STARTED.md", "docs/OUTPUT_SCHEMA.md", "docs/CAVEAT_MATRIX.md",
]

DOCS = ["GETTING_STARTED.md", "TOOL_MATRIX.md", "QPO_METHODS.md", "DATASETS.md",
        "OBJECT_CLASSES.md", "OUTPUT_SCHEMA.md", "REPO_LAYOUT.md", "CAVEAT_MATRIX.md",
        "LITERATURE_COVERAGE.md", "ROADMAP.md", "UNRESOLVED_ITEMS.md",
        "UPPER_LIMITS.md", "ENERGY_CALIBRATION.md", "PHASE_RESOLVED.md", "MULTIBAND.md",
        "LITERATURE_2021_2026.md", "BAND_METHODS.md"]


def audit() -> dict:
    problems, notes = [], []
    for rel in REQUIRED:
        if not (io_layout.ROOT / rel).exists():
            problems.append(f"missing required file: {rel}")
    for d in DOCS:
        if not (io_layout.ROOT / "docs" / d).exists():
            problems.append(f"missing doc: docs/{d}")
    for t in TOOLS:
        if t.status in ("local", "reference"):
            if not (io_layout.ROOT / "Tools" / t.name / "run.py").exists():
                problems.append(f"local tool has no runner: Tools/{t.name}/run.py")
        if t.status == "docker":
            if not (io_layout.ROOT / "Tools" / t.name / "Dockerfile").exists():
                notes.append(f"docker tool has no Dockerfile yet: {t.name}")
        if not (io_layout.ROOT / t.config).exists():
            notes.append(f"default config missing: {t.config}")
    # Raw data must never be committed.
    try:
        tracked = subprocess.run(["git", "ls-files"], capture_output=True, text=True,
                                 cwd=io_layout.ROOT, timeout=15).stdout.splitlines()
    except Exception:
        tracked = []
    raw = [f for f in tracked if f.startswith("inputs/") and "/raw/" in f]
    if raw:
        problems.append(f"{len(raw)} raw input file(s) are git-tracked; keep inputs/raw ignored")
    fits = [f for f in tracked if f.endswith((".fits", ".fit", ".evt"))]
    if fits:
        problems.append(f"{len(fits)} FITS file(s) are git-tracked")
    # Count every tool envelope, including nested survey/null/vetting/XSPEC
    # products (the old ``*/*/qpo_summary.json`` glob saw 79 of ~1,545).
    n_outputs = (len(list(iter_envelopes(io_layout.OUTPUT_ROOT)))
                 if io_layout.OUTPUT_ROOT.exists() else 0)
    return {"problems": problems, "notes": notes, "n_tools": len(TOOLS), "n_outputs": n_outputs}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    args = ap.parse_args()
    r = audit()
    print(f"tools: {r['n_tools']}  tool results: {r['n_outputs']}")
    for n in r["notes"]:
        print(f"  note  {n}")
    for p in r["problems"]:
        print(f"  ERROR {p}")
    if not r["problems"]:
        print("  layout OK")
    return 1 if r["problems"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
