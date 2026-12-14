"""Validate every tool envelope against the JSON schema and basic physics.

Envelopes are discovered with ``rglob`` so nested products are covered as well
as the canonical ``outputs/<tool>/<source>/qpo_summary.json`` layout: the
XRONOS survey/null/vetting trees (``outputs/xronos_survey/<KEY>/<obsid>/``,
``outputs/xronos_null_calibration/<band>/<source>/<obsid>/``, ...) and the
XSPEC science products are all validated.  The aggregate ``comparison``,
``scores`` and ``report`` trees are copies/summaries rather than tool envelopes
and are excluded (``EXCLUDED_TOP``).

Two documented exceptions are handled explicitly, never silently:

* **Pruned artefacts.**  The XRONOS survey keeps only ``qpo_summary.json`` and
  records the discarded file names in ``pruned_artifacts``; an artefact listed
  there is accepted as intentionally pruned.  An artefact that is simply
  missing (and not listed as pruned) is still an error.
* **Known tool failures on short light curves.**  Five 4U 1728-34 observations
  in ``outputs/xronos_survey_256s`` are shorter than one 256 s window, so the
  adapter returned ``status = "error"`` with a ``nbint does not fit`` message.
  They are documented in ``docs/ARCHIVAL_SURVEY.md`` and
  ``docs/UNRESOLVED_ITEMS.md``; ``KNOWN_SKIPPED`` records each one with its
  reason and the validator reports them as skipped rather than as passes.  A
  ``status = "error"`` envelope that is *not* registered here is still an
  error.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout

SCHEMA = io_layout.SCHEMA_ROOT / "qpo_summary.schema.json"

#: Top-level output trees that hold aggregate copies/summaries, not envelopes.
EXCLUDED_TOP = ("comparison", "scores", "report")

#: Documented, expected short-light-curve tool failures (relative to the output
#: root).  The 256 s validation pass could not build a full 256 s window for
#: these five 4U 1728-34 observations; the 16 s survey path still covers them.
KNOWN_SKIPPED = {
    "xronos_survey_256s/4U1728/40033-06-03-00/qpo_summary.json":
        "short 4U 1728-34 light curve: nbint=262144 does not fit in 212956 bins (<256 s)",
    "xronos_survey_256s/4U1728/40033-06-02-02/qpo_summary.json":
        "short 4U 1728-34 light curve: nbint=131072 does not fit in 106494 bins (<256 s)",
    "xronos_survey_256s/4U1728/90406-01-01-00/qpo_summary.json":
        "short 4U 1728-34 light curve: nbint=262144 does not fit in 215014 bins (<256 s)",
    "xronos_survey_256s/4U1728/40027-06-01-04/qpo_summary.json":
        "short 4U 1728-34 light curve: nbint=262144 does not fit in 229327 bins (<256 s)",
    "xronos_survey_256s/4U1728/10073-01-10-00/qpo_summary.json":
        "short 4U 1728-34 light curve: nbint=262144 does not fit in 258816 bins (<256 s)",
}


def iter_envelopes(root: Path = io_layout.OUTPUT_ROOT):
    """Yield every tool envelope under ``root``, including nested trees."""
    root = Path(root)
    if not root.exists():
        return
    for path in sorted(root.rglob("qpo_summary.json")):
        rel = path.relative_to(root)
        if rel.parts and rel.parts[0] in EXCLUDED_TOP:
            continue
        yield path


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
    pruned = data.get("pruned_artifacts")
    if pruned is not None and not isinstance(pruned, list):
        errors.append(f"{path}: pruned_artifacts must be a list")
        pruned = []
    pruned_names = {str(v) for v in (pruned or [])}
    for name in (data.get("artifacts") or {}).values():
        if isinstance(name, str) and name not in pruned_names \
                and not (path.parent / name).exists():
            errors.append(f"{path}: missing artifact {name}")
    if data.get("status") == "error":
        errors.append(f"{path}: tool reported an execution error")
    return errors


def validate_tree(root: Path = io_layout.OUTPUT_ROOT, schema: dict | None = None,
                  known_skipped: dict | None = None) -> dict:
    """Validate every envelope under ``root`` and return a summary dict."""
    root = Path(root)
    if schema is None:
        schema = json.loads(SCHEMA.read_text())
    if known_skipped is None:
        known_skipped = KNOWN_SKIPPED
    errors: list[str] = []
    skipped: list[tuple[str, str]] = []
    n_envelopes = 0
    n_validated = 0
    for path in iter_envelopes(root):
        n_envelopes += 1
        rel = path.relative_to(root).as_posix()
        if rel in known_skipped:
            try:
                status = json.loads(path.read_text()).get("status")
            except Exception:  # noqa: BLE001 - unreadable still becomes an error
                status = None
            if status == "error":
                skipped.append((rel, str(known_skipped[rel])))
                continue
            # If a previously skipped envelope is now healthy, validate it.
        n_validated += 1
        errors += validate_one(path, schema)
    return {"root": str(root), "n_envelopes": n_envelopes,
            "n_validated": n_validated, "n_skipped": len(skipped),
            "skipped": skipped, "errors": errors}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=str(io_layout.OUTPUT_ROOT),
                    help="output root to validate (default: outputs)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    root = Path(args.root)
    if not root.is_absolute():
        root = io_layout.ROOT / root
    summary = validate_tree(root)
    if not args.quiet:
        print(f"validated {summary['n_validated']} tool results "
              f"({summary['n_envelopes']} envelopes, "
              f"{summary['n_skipped']} known-skipped)")
        for rel, reason in summary["skipped"]:
            print(f"  SKIP {rel} ({reason})")
        for e in summary["errors"]:
            print(f"  ERROR {e}")
        if not summary["errors"]:
            print("  all envelopes valid")
    return 1 if summary["errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
