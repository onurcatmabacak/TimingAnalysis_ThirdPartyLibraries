"""Migrate stored QPO envelopes to the one-sided significance convention.

The historical :func:`pipeline.statistics.qpo_summary_from_fits` computed

    p = 0.5 * chi2.sf(max(2*dlnL, 0), k_extra)
    sigma = norm.isf(p / 2)

i.e. it divided the one-sided boundary-corrected p by two a second time.  A
zero improvement therefore stored ``sigma = 0.674`` and a nominal "3 sigma"
was really 2.78 sigma one-sided.  The repository convention is now one-sided:

    p = 0.5 * chi2.sf(max(2*dlnL, 0), k_extra)
    sigma = norm.isf(p)                      # inverse: p = norm.sf(sigma)

and the detection rule is consistently ``sigma >= 3`` **and** ``Delta BIC > 0``.

This script walks every ``outputs/**/qpo_summary.json`` (nested survey, null,
vetting and digest envelopes included, ``comparison``/``scores``/``report``
trees excluded), recomputes ``qpo.best.significance_sigma``, ``qpo.detected``
and ``qpo.best.detected`` from the stored ``delta_loglike`` (taken from
``qpo.best.delta_loglike`` or ``model.comparison.delta_loglike``), and rewrites
the envelope only when something changed.  ``k_extra`` is the difference in
parameter counts recorded in ``model.alternative``/``model.null`` (3 for the
Lorentzian; a fixed-frequency GP fit stores 2), defaulting to 3 when the model
counts are absent.  Envelopes without a stored ``delta_loglike`` (XSPEC science
products, FAP/Bayes-factor tools, failed runs) are skipped.  The old
``significance_method`` string is replaced by the new convention string where
it made the unsupported "boundary-corrected likelihood ratio" claim.

It also normalises pruned artefact lists: when every listed artefact of an
envelope is missing (the XRONOS survey keeps only ``qpo_summary.json``), the
names are moved from ``artifacts`` to ``pruned_artifacts`` and ``artifacts`` is
emptied, so the stored envelope is valid for :mod:`pipeline.validate_outputs`.
If only *some* artefacts are missing the envelope is left untouched and the
validator reports a real error.

The migration is idempotent: a second run rewrites no file.  Run with
``--dry-run`` to inspect the counts first.

Usage::

    .venv/bin/python pipeline/recompute_significance.py --dry-run
    .venv/bin/python pipeline/recompute_significance.py
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from pipeline import io_layout, statistics  # noqa: E402

DEFAULT_ROOT = io_layout.OUTPUT_ROOT
#: Aggregate trees that are not tool envelopes (copies/reports/scores).
EXCLUDED_TOP = ("comparison", "scores", "report")
#: Prefix of the historical method string that over-claimed the correction.
LEGACY_METHOD_PREFIX = "boundary-corrected likelihood ratio"


def _k_extra(data: dict) -> int:
    """Extra parameters of the alternative model (default 3 = Lorentzian)."""
    model = data.get("model") or {}
    alt = model.get("alternative") or {}
    null = model.get("null") or {}
    try:
        k = int(alt.get("n_params")) - int(null.get("n_params"))
        if k > 0:
            return k
    except (TypeError, ValueError):
        pass
    try:
        k = len(alt.get("params")) - len(null.get("params"))
        if k > 0:
            return k
    except TypeError:
        pass
    try:
        k = int((model.get("comparison") or {}).get("k_extra"))
        if k > 0:
            return k
    except (TypeError, ValueError):
        pass
    return 3


def _new_method_text(k_extra: int) -> str:
    return statistics.significance_method(k_extra)


def _update_method_text(data: dict, k_extra: int) -> bool:
    """Replace stale 'boundary-corrected likelihood ratio' wording."""
    changed = False
    qpo = data.get("qpo") or {}
    best = qpo.get("best") if isinstance(qpo, dict) else None
    if isinstance(best, dict):
        old = best.get("significance_method")
        if isinstance(old, str) and old.startswith(LEGACY_METHOD_PREFIX):
            new = _new_method_text(k_extra)
            if old != new:
                best["significance_method"] = new
                changed = True
    method = data.get("method")
    if isinstance(method, dict):
        old = method.get("significance")
        if isinstance(old, str) and LEGACY_METHOD_PREFIX in old:
            new = ("one-sided Gaussian-equivalent LRT "
                   f"(p=0.5*chi2.sf(2*dlnL, {int(k_extra)})) + Delta BIC")
            if old != new:
                method["significance"] = new
                changed = True
    return changed


def _repair_pruned_artifacts(data: dict, out_dir: Path) -> bool:
    """Move an all-missing artefact map into ``pruned_artifacts``.

    Only applies when the envelope lists at least one artefact and *every*
    listed file is absent, which is the signature of the XRONOS survey's
    deliberate pruning (it keeps only ``qpo_summary.json``).  A partially
    missing map is left alone so validation surfaces the genuine error.
    """
    arts = data.get("artifacts")
    if not isinstance(arts, dict) or not arts:
        return False
    if not all(isinstance(v, str) and v for v in arts.values()):
        return False
    if any((out_dir / v).exists() for v in arts.values()):
        return False
    pruned = data.get("pruned_artifacts")
    names = [str(v) for v in arts.values()]
    merged = sorted(set(list(pruned or []) + names))
    data["artifacts"] = {}
    data["pruned_artifacts"] = merged
    return True


def _recompute(data: dict) -> dict:
    """Apply the significance convention to one in-memory envelope.

    Returns a dict of change flags; the envelope is modified in place.
    """
    flags = {
        "has_delta_loglike": False,
        "sigma_changed": False,
        "detected_changed": False,
        "best_detected_changed": False,
        "true_to_false": False,
        "false_to_true": False,
        "method_changed": False,
    }
    qpo = data.get("qpo")
    if not isinstance(qpo, dict):
        return flags
    best = qpo.get("best")
    if not isinstance(best, dict):
        return flags
    model = data.get("model") or {}
    comparison = model.get("comparison") or {}
    dlnl = best.get("delta_loglike")
    if dlnl is None:
        dlnl = comparison.get("delta_loglike")
    if dlnl is None:
        return flags
    flags["has_delta_loglike"] = True
    k_extra = _k_extra(data)
    new_sigma = statistics.significance_from_delta_loglike(dlnl, k_extra)
    old_sigma = best.get("significance_sigma")

    dbic = best.get("delta_bic")
    if dbic is None:
        dbic = comparison.get("delta_bic")
    new_detected = statistics.is_detected(new_sigma, dbic)

    old_qpo_detected = bool(qpo.get("detected"))
    old_best_detected = best.get("detected")
    if old_best_detected is not None:
        old_best_detected = bool(old_best_detected)

    def _differs(a, b) -> bool:
        if a is None:
            return True
        try:
            return float(a) != float(b)
        except (TypeError, ValueError):
            return True

    if _differs(old_sigma, new_sigma):
        best["significance_sigma"] = float(new_sigma)
        flags["sigma_changed"] = True
    best["detected"] = bool(new_detected)
    if old_best_detected is None or old_best_detected != bool(new_detected):
        flags["best_detected_changed"] = True
    if old_qpo_detected != bool(new_detected):
        qpo["detected"] = bool(new_detected)
        flags["detected_changed"] = True
        if old_qpo_detected:
            flags["true_to_false"] = True
        else:
            flags["false_to_true"] = True
    else:
        qpo["detected"] = bool(new_detected)
    flags["method_changed"] = _update_method_text(data, k_extra)
    return flags


def iter_envelopes(root: Path = DEFAULT_ROOT):
    """Yield every tool envelope under ``root`` (nested trees included)."""
    root = Path(root)
    for path in sorted(root.rglob("qpo_summary.json")):
        rel = path.relative_to(root)
        if rel.parts and rel.parts[0] in EXCLUDED_TOP:
            continue
        yield path


def migrate(root: Path = DEFAULT_ROOT, *, dry_run: bool = False,
            repair_artifacts: bool = True) -> dict:
    """Recompute significance (and optionally trim pruned artefacts) in place."""
    root = Path(root)
    report = {
        "root": str(root),
        "n_envelopes": 0,
        "n_with_delta_loglike": 0,
        "n_skipped_no_delta_loglike": 0,
        "n_sigma_changed": 0,
        "n_detected_changed": 0,
        "n_true_to_false": 0,
        "n_false_to_true": 0,
        "n_best_detected_changed": 0,
        "n_method_changed": 0,
        "n_artifacts_pruned": 0,
        "n_files_written": 0,
        "n_errors": 0,
        "errors": [],
    }
    for path in iter_envelopes(root):
        report["n_envelopes"] += 1
        try:
            data = json.loads(path.read_text())
        except Exception as exc:  # noqa: BLE001 - report unreadable envelopes
            report["n_errors"] += 1
            report["errors"].append(f"{path}: {type(exc).__name__}: {exc}")
            continue
        dirty = False
        flags = _recompute(data)
        if flags["has_delta_loglike"]:
            report["n_with_delta_loglike"] += 1
            report["n_sigma_changed"] += int(flags["sigma_changed"])
            report["n_detected_changed"] += int(flags["detected_changed"])
            report["n_true_to_false"] += int(flags["true_to_false"])
            report["n_false_to_true"] += int(flags["false_to_true"])
            report["n_best_detected_changed"] += int(flags["best_detected_changed"])
            report["n_method_changed"] += int(flags["method_changed"])
            dirty = dirty or flags["sigma_changed"] or flags["detected_changed"]
            dirty = dirty or flags["best_detected_changed"] or flags["method_changed"]
        else:
            report["n_skipped_no_delta_loglike"] += 1
        if repair_artifacts:
            pruned = _repair_pruned_artifacts(data, path.parent)
            if pruned:
                report["n_artifacts_pruned"] += 1
                dirty = dirty or pruned
        if dirty and not dry_run:
            tmp = path.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(data, indent=2) + "\n")
            tmp.replace(path)
            report["n_files_written"] += 1
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=str(DEFAULT_ROOT),
                    help="output root to walk (default: outputs)")
    ap.add_argument("--dry-run", action="store_true",
                    help="report counts without writing any envelope")
    ap.add_argument("--no-artifact-repair", action="store_true",
                    help="do not rewrite pruned artefacts into pruned_artifacts")
    ap.add_argument("--json", action="store_true", help="print the report as JSON")
    args = ap.parse_args(argv)
    root = Path(args.root)
    if not root.is_absolute():
        root = REPO / root
    report = migrate(root, dry_run=args.dry_run,
                     repair_artifacts=not args.no_artifact_repair)
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        mode = "DRY RUN" if args.dry_run else "migrated"
        print(f"[{mode}] {report['n_envelopes']} envelopes under {root}")
        print(f"  with delta_loglike: {report['n_with_delta_loglike']} "
              f"(skipped without: {report['n_skipped_no_delta_loglike']})")
        print(f"  sigma changed: {report['n_sigma_changed']}  "
              f"detected changed: {report['n_detected_changed']} "
              f"(True->False {report['n_true_to_false']}, "
              f"False->True {report['n_false_to_true']}); "
              f"best.detected changed: {report['n_best_detected_changed']}")
        print(f"  method text updated: {report['n_method_changed']}  "
              f"pruned-artefact envelopes: {report['n_artifacts_pruned']}  "
              f"files written: {report['n_files_written']}")
        for err in report["errors"]:
            print(f"  ERROR {err}")
    return 1 if report["n_errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
