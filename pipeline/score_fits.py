"""Score every tool against the injected truth of a synthetic source.

This is the part that turns a comparison table into a measurement: for a known
QPO frequency, which tools recover it, how close, and at what cost?
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout
from pipeline.compare_qpo_tools import _is_detected


def score_source(source_key: str, write=True) -> dict:
    product_path = io_layout.prepared_dir(source_key) / "product.json"
    if not product_path.exists():
        raise FileNotFoundError(f"no prepared product for {source_key}")
    product = json.loads(product_path.read_text())
    truth = product.get("truth")
    if not truth:
        # fall back to the manifest
        src = io_layout.load_source(source_key)
        truth = src.get("truth")
    if not truth:
        raise ValueError(f"{source_key} has no injected truth; score only synthetic sources")
    control = not bool(truth.get("injected", True))
    f_true = float(truth.get("qpo_freq_hz", float("nan")))
    rms_true = float(truth.get("qpo_rms", float("nan")))
    duration = float(product.get("duration_s") or 0)
    resolution = 1.0 / duration if duration else float("nan")
    rows = []
    for tool_dir in sorted(io_layout.OUTPUT_ROOT.iterdir()) if io_layout.OUTPUT_ROOT.exists() else []:
        if not tool_dir.is_dir():
            continue
        s = tool_dir / source_key / "qpo_summary.json"
        if not s.exists():
            continue
        try:
            summary = json.loads(s.read_text())
        except Exception:
            continue
        best = (summary.get("qpo") or {}).get("best") or {}
        f = best.get("frequency_hz")
        detected = _is_detected(summary)
        df = abs(float(f) - f_true) if (not control and f is not None and np.isfinite(float(f))) else None
        df_res = df / resolution if df is not None and np.isfinite(resolution) else None
        matched = (bool(not detected) if control else
                   bool(detected and df is not None and df <= max(3 * resolution, 0.1 * f_true)))
        if control:
            matched = bool(not detected)  # correct rejection on a pure-noise control
        rows.append({
            "source": source_key, "control": control,
            "tool": (summary.get("tool") or {}).get("name"),
            "family": (summary.get("tool") or {}).get("family"),
            "truth_hz": f_true, "frequency_hz": f, "abs_df_hz": df,
            "abs_df_resolution": df_res, "matched": matched,
            "detected": bool(detected),
            "significance_sigma": best.get("significance_sigma"),
            "delta_bic": best.get("delta_bic"),
            "log_bayes_factor": best.get("log_bayes_factor"),
            "rms_fraction": best.get("rms_fraction"),
            "abs_rms_error": (abs(float(best["rms_fraction"]) - rms_true)
                              if best.get("rms_fraction") is not None and np.isfinite(rms_true) else None),
            "wall_time_s": (summary.get("performance") or {}).get("wall_time_s"),
        })
    rows.sort(key=lambda r: (not r["matched"], r["abs_df_resolution"] if r["abs_df_resolution"] is not None else 1e9,
                             -(r["significance_sigma"] or 0), r["wall_time_s"] or 1e9))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    n_fp = sum(1 for r in rows if r["detected"])
    summary = {
        "source": source_key, "control": "noise" if control else "injected_qpo",
        "truth_hz": None if control else f_true, "truth_rms": None if control else rms_true,
        "frequency_resolution_hz": resolution,
        "n_tools": len(rows), "n_matched": sum(1 for r in rows if r["matched"]),
        "n_false_positives": n_fp if control else None,
        "false_positive_rate": (n_fp / len(rows)) if control and rows else None,
        "best_tool": None if control or not rows else rows[0]["tool"],
        "best_frequency_hz": None if control or not rows else rows[0]["frequency_hz"],
    }
    result = {"schema_version": "1.0", "summary": summary, "tools": rows}
    if write:
        out = io_layout.OUTPUT_ROOT / "scores" / source_key
        out.mkdir(parents=True, exist_ok=True)
        (out / "scores.json").write_text(json.dumps(result, indent=2, default=float) + "\n")
        with open(out / "scores.csv", "w", newline="") as fh:
            keys = ["rank", "tool", "family", "matched", "detected", "frequency_hz",
                    "abs_df_resolution", "abs_rms_error", "significance_sigma", "delta_bic",
                    "log_bayes_factor", "wall_time_s"]
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k) for k in keys})
    return result


def aggregate(write=True) -> list[dict]:
    per_tool: dict[str, list[dict]] = {}
    for p in sorted((io_layout.OUTPUT_ROOT / "scores").glob("*/scores.json")):
        data = json.loads(p.read_text())
        for r in data["tools"]:
            per_tool.setdefault(r["tool"], []).append(r)
    out = []
    for tool, rows in sorted(per_tool.items()):
        if rows[0].get("control"):
            continue
        matched = [r for r in rows if r["matched"]]
        df = [r["abs_df_resolution"] for r in rows if r["abs_df_resolution"] is not None]
        times = [r["wall_time_s"] for r in rows if r["wall_time_s"] is not None]
        out.append({
            "tool": tool, "family": rows[0]["family"],
            "n_sources": len(rows), "n_matched": len(matched),
            "match_rate": len(matched) / len(rows) if rows else 0.0,
            "median_abs_df_resolution": float(np.median(df)) if df else None,
            "median_wall_time_s": float(np.median(times)) if times else None,
            "median_significance_sigma": float(np.median([r["significance_sigma"] for r in rows
                                                          if r["significance_sigma"] is not None]))
            if any(r["significance_sigma"] is not None for r in rows) else None,
        })
    if write:
        out_dir = io_layout.OUTPUT_ROOT / "scores"
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "tool_scores.json").write_text(json.dumps(out, indent=2) + "\n")
        with open(out_dir / "tool_scores.csv", "w", newline="") as fh:
            keys = ["tool", "family", "n_sources", "n_matched", "match_rate",
                    "median_abs_df_resolution", "median_wall_time_s", "median_significance_sigma"]
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in out:
                w.writerow(r)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", action="append", default=None)
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    keys = list(args.source or [])
    if args.all:
        keys += [p.parent.name for p in (io_layout.OUTPUT_ROOT / "scores").glob("*/scores.json")]
    if not keys:
        keys = sorted({p.parent.name for p in io_layout.OUTPUT_ROOT.glob("*/*/qpo_summary.json")
                       if (io_layout.prepared_dir(p.parent.name) / "product.json").exists()
                       and json.loads((io_layout.prepared_dir(p.parent.name) / "product.json").read_text()).get("truth")})
    for k in dict.fromkeys(keys):
        try:
            r = score_source(k)
            s = r["summary"]
            print(f"{k}: {s['n_matched']}/{s['n_tools']} matched; best={s['best_tool']} "
                  f"f={s['best_frequency_hz']} (truth {s['truth_hz']})")
        except Exception as exc:
            print(f"[skip] {k}: {exc}")
    agg = aggregate()
    for r in agg:
        print(f"  {r['tool']:22s} match={r['match_rate']:.2f} "
              f"median_df/res={r['median_abs_df_resolution']} median_t={r['median_wall_time_s']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
