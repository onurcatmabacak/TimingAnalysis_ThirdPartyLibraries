"""Validate every tool envelope against the JSON schema and basic physics."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout

SCHEMA = io_layout.SCHEMA_ROOT / "qpo_summary.schema.json"


def validate_one(path: Path, schema: dict) -> list[str]:
    import jsonschema
    errors = []
    try:
        data = json.loads(path.read_text())
    except Exception as exc:
        return [f"{path}: unreadable JSON ({exc})"]
    try:
        jsonschema.validate(data, schema)
    except Exception as exc:
        errors.append(f"{path}: schema violation: {exc.message if hasattr(exc, 'message') else exc}")
        return errors
    best = (data.get("qpo") or {}).get("best")
    if best:
        f = best.get("frequency_hz")
        if f is not None and (not math.isfinite(f) or f <= 0):
            errors.append(f"{path}: non-positive frequency {f}")
        s = best.get("significance_sigma")
        if s is not None and (not math.isfinite(s) or s < 0):
            errors.append(f"{path}: invalid significance {s}")
        q = best.get("quality_factor")
        if q is not None and (not math.isfinite(q) or q <= 0):
            errors.append(f"{path}: invalid quality factor {q}")
    perf = data.get("performance") or {}
    if perf.get("wall_time_s") is not None and perf["wall_time_s"] < 0:
        errors.append(f"{path}: negative wall time")
    for name in (data.get("artifacts") or {}).values():
        if isinstance(name, str) and not (path.parent / name).exists():
            errors.append(f"{path}: missing artifact {name}")
    if data.get("status") == "error":
        errors.append(f"{path}: tool reported an execution error")
    return errors


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    import jsonschema  # noqa: F401
    schema = json.loads(SCHEMA.read_text())
    errors, n = [], 0
    for p in sorted(io_layout.OUTPUT_ROOT.glob("*/*/qpo_summary.json")):
        if p.parts[-3] in ("comparison", "scores", "report"):
            continue
        n += 1
        errors += validate_one(p, schema)
    if not args.quiet:
        print(f"validated {n} tool results")
        for e in errors:
            print(f"  ERROR {e}")
        if not errors:
            print("  all envelopes valid")
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
