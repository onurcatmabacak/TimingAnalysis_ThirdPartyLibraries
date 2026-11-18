"""Cross-tool comparison and a defensible 'best fit' for one source.

The comparator does three things that a single tool cannot:

1. applies the **same** detection threshold to every tool;
2. clusters reported frequencies in units of the frequency resolution 1/T;
3. declares a consensus only when at least two *independent method families*
   agree, and records every disagreement instead of hiding it.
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

from pipeline import io_layout, statistics

SIGMA_THRESHOLD = 3.0
LOG_BF_THRESHOLD = 5.0


def _load(source_key: str) -> tuple[list[dict], dict]:
    rows, product = [], {}
    p = io_layout.prepared_dir(source_key) / "product.json"
    if p.exists():
        product = json.loads(p.read_text())
    if not product.get("truth"):
        try:
            product["truth"] = io_layout.load_source(source_key).get("truth")
        except Exception:
            pass
    for tool_dir in sorted(io_layout.OUTPUT_ROOT.iterdir()) if io_layout.OUTPUT_ROOT.exists() else []:
        if not tool_dir.is_dir():
            continue
        s = tool_dir / source_key / "qpo_summary.json"
        if s.exists():
            try:
                rows.append(json.loads(s.read_text()))
            except Exception:
                continue
    return rows, product


def _is_detected(summary: dict) -> bool:
    """The tool's own detection flag *and* a minimum evidence threshold.

    The flag already encodes each method's model comparison (Delta BIC, FAP,
    Bayes factor); the threshold prevents a 3-sigma fluctuation in a
    million-frequency periodogram from being called a detection.
    """
    if not (summary.get("qpo") or {}).get("detected"):
        return False
    best = (summary.get("qpo") or {}).get("best") or {}
    if best.get("window_contaminated"):
        return False
    sigma = best.get("significance_sigma")
    logbf = best.get("log_bayes_factor")
    if logbf is not None and np.isfinite(logbf) and logbf >= LOG_BF_THRESHOLD:
        return True
    if sigma is not None and np.isfinite(sigma) and sigma >= SIGMA_THRESHOLD:
        return True
    return False


def _evidence(summary: dict) -> float:
    """A single ranking number: log Bayes factor, else sqrt(2*Delta BIC), else sigma."""
    best = (summary.get("qpo") or {}).get("best") or {}
    if best.get("log_bayes_factor") is not None:
        return float(best["log_bayes_factor"])
    if best.get("delta_bic") is not None:
        return float(max(best["delta_bic"], 0.0)) ** 0.5
    if best.get("significance_sigma") is not None:
        return float(best["significance_sigma"])
    return 0.0


def _fmt(v, nd=4):
    if v is None:
        return None
    try:
        return round(float(v), nd)
    except Exception:
        return v


def compare(source_key: str, write=True) -> dict:
    summaries, product = _load(source_key)
    if not summaries:
        raise FileNotFoundError(f"no qpo_summary.json for {source_key}")
    duration = float(product.get("duration_s") or 0.0)
    resolution = (1.0 / duration) if duration > 0 else None
    entries = []
    for s in summaries:
        tool = (s.get("tool") or {}).get("name", "?")
        family = (s.get("tool") or {}).get("family", "?")
        if family in ("multiband", "spectral_timing", "spectral_fit", "mass", "phase", "simulation"):
            continue
        best = (s.get("qpo") or {}).get("best") or {}
        detected = _is_detected(s)
        entries.append({
            "tool": tool, "family": family,
            "status": (s.get("tool") or {}).get("status"),
            "detected": bool(detected),
            "frequency_hz": best.get("frequency_hz"),
            "frequency_err_hz": best.get("frequency_err_hz"),
            "period_s": best.get("period_s"),
            "rms_fraction": best.get("rms_fraction"),
            "quality_factor": best.get("quality_factor"),
            "significance_sigma": best.get("significance_sigma"),
            "log10_fap": best.get("log10_fap"),
            "delta_bic": best.get("delta_bic"),
            "log_bayes_factor": best.get("log_bayes_factor"),
            "evidence": _evidence(s),
            "wall_time_s": (s.get("performance") or {}).get("wall_time_s"),
            "warnings": s.get("warnings") or [],
        })

    # Cluster the detected frequencies.
    detected = [e for e in entries if e["detected"] and e["frequency_hz"] and np.isfinite(e["frequency_hz"])]
    detected.sort(key=lambda e: e["frequency_hz"])
    clusters: list[list[dict]] = []
    for e in detected:
        f = float(e["frequency_hz"])
        placed = False
        for cl in clusters:
            centre = float(np.mean([x["frequency_hz"] for x in cl]))
            tol = max(2.0 / duration if duration else 0.0, 0.05 * f)
            if abs(f - centre) <= tol:
                cl.append(e)
                placed = True
                break
        if not placed:
            clusters.append([e])

    cluster_info = []
    for cl in clusters:
        freqs = np.array([float(x["frequency_hz"]) for x in cl])
        errs = np.array([x["frequency_err_hz"] if x["frequency_err_hz"] else np.nan for x in cl], float)
        mu, mu_err = statistics.weighted_mean(freqs, errs) if np.isfinite(errs).any() else (float(np.mean(freqs)), float("nan"))
        fams = sorted({x["family"] for x in cl})
        spread = float(np.max(freqs) - np.min(freqs))
        ref = max(cl, key=lambda x: x["evidence"])
        cluster_info.append({
            "frequency_hz": float(mu),
            "reference_frequency_hz": float(ref["frequency_hz"]),
            "reference_tool": ref["tool"],
            "frequency_err_hz": float(mu_err) if np.isfinite(mu_err) else None,
            "n_members": len(cl),
            "n_families": len(fams),
            "families": fams,
            "members": [x["tool"] for x in cl],
            "spread_hz": spread,
            "spread_resolution": (spread / resolution) if resolution else None,
            "max_evidence": max(x["evidence"] for x in cl),
            "median_sigma": float(np.median([x["significance_sigma"] if x["significance_sigma"] is not None else 0 for x in cl])),
            "independent": len(fams) >= 2,
        })
    cluster_info.sort(key=lambda c: (c["independent"], c["n_families"], c["n_members"], c["max_evidence"]), reverse=True)
    consensus = next((c for c in cluster_info if c["independent"]), None)
    best_cluster = consensus or (cluster_info[0] if cluster_info else None)

    # Ranking: detected first, then evidence, then agreement with consensus.
    f_cons = best_cluster["frequency_hz"] if best_cluster else None
    for e in entries:
        if e["frequency_hz"] and f_cons:
            e["offset_resolution"] = abs(float(e["frequency_hz"]) - f_cons) / resolution if resolution else None
        else:
            e["offset_resolution"] = None
    ranked = sorted(entries, key=lambda e: (
        not e["detected"],
        -(e["evidence"] or 0.0),
        e["offset_resolution"] if e["offset_resolution"] is not None else 1e9,
        e["wall_time_s"] if e["wall_time_s"] is not None else 1e9,
    ))
    supporting = []
    if best_cluster and f_cons:
        tol = max(2.0 / duration if duration else 0.0, 0.05 * f_cons)
        for e in entries:
            if (not e["detected"]) and e["frequency_hz"] and abs(float(e["frequency_hz"]) - f_cons) <= tol:
                e["supporting"] = True
                supporting.append(e["tool"])
            else:
                e.setdefault("supporting", False)
    for i, e in enumerate(ranked, 1):
        e["rank"] = i

    n_det = sum(1 for e in entries if e["detected"])
    n_tot = len(entries)
    disagreements = []
    if len(cluster_info) > 1:
        for c in cluster_info[1:]:
            disagreements.append({
                "frequency_hz": c["frequency_hz"],
                "tools": c["members"],
                "reason": "independent frequency cluster not supported by a second method family"
                          if not c["independent"] else "secondary consensus",
            })
    result = {
        "schema_version": "1.0",
        "source": {
            "key": source_key,
            "name": product.get("name"),
            "class": product.get("class"),
            "band": product.get("band"),
            "duration_s": duration,
            "n_points": product.get("n_points"),
            "regular_sampling": product.get("regular"),
            "frequency_resolution_hz": resolution,
            "expected_qpo_hz": product.get("expected_qpo_hz"),
            "truth": product.get("truth"),
        },
        "thresholds": {"significance_sigma": SIGMA_THRESHOLD, "log_bayes_factor": LOG_BF_THRESHOLD},
        "summary": {
            "n_tools": n_tot,
            "n_detected": n_det,
            "detection_fraction": n_det / n_tot if n_tot else None,
            "n_families": len({e["family"] for e in entries}),
            "consensus": consensus is not None,
            "consensus_frequency_hz": f_cons,
            "consensus_frequency_err_hz": (max(best_cluster["frequency_err_hz"] or 0.0,
                                               (best_cluster["spread_hz"] or 0.0) / 2.0)
                                           if best_cluster else None),
            "consensus_spread_hz": best_cluster["spread_hz"] if best_cluster else None,
            "reference_frequency_hz": best_cluster["reference_frequency_hz"] if best_cluster else None,
            "reference_tool": best_cluster["reference_tool"] if best_cluster else None,
            "consensus_n_families": best_cluster["n_families"] if best_cluster else 0,
            "consensus_n_members": best_cluster["n_members"] if best_cluster else 0,
            "consensus_spread_resolution": best_cluster["spread_resolution"] if best_cluster else None,
            "supporting_tools": supporting,
        },
        "best_fit": {
            # The best fit is the highest-evidence member of the consensus
            # cluster; the weighted mean is reported separately because a broad
            # QPO lets different methods peak at different places in the line.
            "frequency_hz": best_cluster["reference_frequency_hz"] if best_cluster else None,
            "frequency_err_hz": (next((x["frequency_err_hz"] for x in detected
                                        if x["tool"] == best_cluster["reference_tool"]), None)
                                 or (resolution if resolution else None)),
            "reference_frequency_hz": best_cluster["reference_frequency_hz"] if best_cluster else None,
            "reference_tool": best_cluster["reference_tool"] if best_cluster else None,
            "frequency_spread_hz": best_cluster["spread_hz"] if best_cluster else None,
            "consensus_weighted_mean_hz": f_cons,
            "method": "highest-evidence member of the consensus cluster",
            "period_s": (1.0 / f_cons) if f_cons else None,
            "supported_by": best_cluster["members"] if best_cluster else [],
            "families": best_cluster["families"] if best_cluster else [],
            "independent_method_families": best_cluster["n_families"] if best_cluster else 0,
            "evidence": best_cluster["max_evidence"] if best_cluster else None,
            "status": "consensus" if consensus else ("single-family candidate" if best_cluster else "no detection"),
            "supporting_tools": supporting,
        },
        "clusters": cluster_info,
        "disagreements": disagreements,
        "tools": ranked,
    }
    if write:
        out = io_layout.OUTPUT_ROOT / "comparison" / source_key
        out.mkdir(parents=True, exist_ok=True)
        (out / "comparison.json").write_text(json.dumps(result, indent=2, default=float) + "\n")
        with open(out / "comparison.csv", "w", newline="") as fh:
            keys = ["rank", "tool", "family", "detected", "frequency_hz", "frequency_err_hz",
                    "offset_resolution", "significance_sigma", "log10_fap", "delta_bic",
                    "log_bayes_factor", "wall_time_s"]
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for e in ranked:
                w.writerow({k: e.get(k) for k in keys})
        (out / "comparison.md").write_text(_markdown(result))
        _figure(out, result, f_cons)
    return result


def _markdown(r: dict) -> str:
    s = r["summary"]
    lines = [f"# Cross-tool QPO comparison: {r['source']['key']}", ""]
    lines += [f"- tools: **{s['n_tools']}**, detected: **{s['n_detected']}** "
              f"({100 * (s['detection_fraction'] or 0):.0f}%)",
              f"- consensus: **{s['consensus']}** at **{_fmt(s['consensus_frequency_hz'], 5)} Hz** "
              f"({s['consensus_n_families']} families, {s['consensus_n_members']} tools)",
              f"- frequency resolution 1/T: {_fmt(r['source']['frequency_resolution_hz'], 3)} Hz"]
    if r["source"].get("truth"):
        lines.append(f"- injected truth: **{r['source']['truth'].get('qpo_freq_hz'):.5g} Hz**")
    lines += ["", "| rank | tool | family | detected | f [Hz] | sigma | dBIC | time [s] |",
              "|---:|---|---|:--:|---:|---:|---:|---:|"]
    for e in r["tools"]:
        lines.append(f"| {e['rank']} | {e['tool']} | {e['family']} | {'yes' if e['detected'] else 'no'} | "
                     f"{_fmt(e['frequency_hz'], 6) or '-'} | {_fmt(e['significance_sigma'], 2) or '-'} | "
                     f"{_fmt(e['delta_bic'], 1) or '-'} | {_fmt(e['wall_time_s'], 1) or '-'} |")
    if r["summary"].get("supporting_tools"):
        lines += ["", "Supporting (not counted as independent evidence): "
                  + ", ".join(f"`{x}`" for x in r["summary"]["supporting_tools"])]
    if r["disagreements"]:
        lines += ["", "## Disagreements", ""]
        for d in r["disagreements"]:
            lines.append(f"- {_fmt(d['frequency_hz'], 5)} Hz: {', '.join(d['tools'])} ({d['reason']})")
    return "\n".join(lines) + "\n"


def _figure(out: Path, r: dict, f_cons):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        tools = [e for e in r["tools"] if e["frequency_hz"]]
        if not tools:
            return
        fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.5, max(3.2, 0.32 * len(tools) + 1.4)),
                                      dpi=140, gridspec_kw={"width_ratios": [2.2, 1]})
        y = np.arange(len(tools))
        for i, e in enumerate(tools):
            col = "#0ea5e9" if e["detected"] else "#94a3b8"
            ax.errorbar(e["frequency_hz"], i, xerr=e["frequency_err_hz"] or 0, fmt="o",
                        color=col, ms=5, capsize=2)
        ax.set_yticks(y)
        ax.set_yticklabels([e["tool"] for e in tools], fontsize=7)
        if f_cons:
            ax.axvline(f_cons, color="#dc2626", lw=1, ls="--", alpha=0.8, label="consensus")
            ax.legend(fontsize=7)
        ax.set_xlabel("QPO frequency [Hz]")
        ax.set_xscale("log")
        ax.grid(alpha=0.2, axis="x")
        sig = [e["significance_sigma"] if e["significance_sigma"] is not None else 0 for e in tools]
        ax2.barh(y, sig, color=["#0ea5e9" if e["detected"] else "#94a3b8" for e in tools])
        ax2.axvline(3, color="#dc2626", lw=1, ls="--")
        ax2.set_yticks(y); ax2.set_yticklabels([])
        ax2.set_xlabel("significance [sigma]")
        fig.tight_layout()
        fig.savefig(out / "comparison.png")
        plt.close(fig)
    except Exception:
        pass


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", action="append", default=None)
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    keys = list(args.source or [])
    if args.all:
        keys += sorted({p.parent.name for p in io_layout.OUTPUT_ROOT.glob("*/*/qpo_summary.json")})
    if not keys:
        ap.error("pass --source KEY or --all")
    for k in dict.fromkeys(keys):
        try:
            r = compare(k)
            s = r["summary"]
            print(f"{k}: {s['n_detected']}/{s['n_tools']} detected; consensus={s['consensus']} "
                  f"f={_fmt(s['consensus_frequency_hz'], 5)} Hz")
        except Exception as exc:
            print(f"[fail] {k}: {exc}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
