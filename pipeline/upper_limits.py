"""90% upper limits on the fractional rms of a QPO line.

For a non-detection the interesting number is not the best-fit frequency but
the amplitude that the data would have detected.  This module uses the
fractional-rms PDS produced by the Fourier tools and a line template:

    I = sum (P_i - model_i) df        (integrated excess power = rms^2)
    sigma_I^2 = sum (model_i^2 / m) df^2
    rms_90 = sqrt(max(I + 1.282 sigma_I, 0))

The model is a local median in an annulus around the line; the line width is
``f0/(2Q)`` with Q from the fit (default 10) and at least one resolution
element.  This is an analytic, per-tool limit; an injection-recovery limit is
the next step (docs/UPPER_LIMITS.md).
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

PDS_TOOLS = ("pds_lorentz", "stingray_pds", "hendrics_pds")


def lsp_sinusoid_limit(source_key: str, f0: float) -> dict | None:
    """90% limit on a coherent sinusoid amplitude from the canonical LC."""
    from astropy.table import Table
    path = io_layout.prepared_dir(source_key) / "lightcurve.fits"
    if not path.exists():
        return None
    t = Table.read(path)
    time = np.asarray(t["TIME"], float)
    y = np.asarray(t["RATE"], float)
    e = np.asarray(t["ERROR"], float) if "ERROR" in t.colnames else np.full_like(y, np.nan)
    good = np.isfinite(time) & np.isfinite(y)
    time, y, e = time[good], y[good], e[good]
    e = np.where(np.isfinite(e) & (e > 0), e, np.nanstd(y) or 1.0)
    mean = float(np.mean(y))
    if mean == 0:
        return None
    X = np.column_stack([np.ones_like(time), np.cos(2 * np.pi * f0 * time),
                         np.sin(2 * np.pi * f0 * time)])
    w = 1.0 / e ** 2
    A = X.T @ (w[:, None] * X)
    try:
        cov = np.linalg.inv(A)
        coef = cov @ (X.T @ (w * y))
        amp = float(np.hypot(coef[1], coef[2]))
        amp_err = float(np.sqrt(max(cov[1, 1] + cov[2, 2], 0.0)))
    except Exception:
        return None
    rms = amp / (np.sqrt(2) * mean)
    rms_err = amp_err / (np.sqrt(2) * mean)
    return {"frequency_hz": float(f0),
            "rms_fraction_90": float(max(rms + 1.282 * rms_err, 0.0)),
            "rms_fraction_50": float(abs(rms)),
            "method": "linear sinusoid covariance at fixed frequency (90% one-sided)",
            "confidence": 0.90}


def _read_periodogram(path: Path) -> tuple[np.ndarray, np.ndarray]:
    data = np.genfromtxt(path, delimiter=",", names=True)
    return np.asarray(data["frequency_hz"], float), np.asarray(data["power"], float)


def pds_line_limit(freq, power, f0, *, q=10.0, m=1, confidence=0.90,
                   width_factor=3.0) -> dict:
    """Analytic 90% upper limit on the integrated fractional rms of a line."""
    freq = np.asarray(freq, float)
    power = np.asarray(power, float)
    good = np.isfinite(freq) & np.isfinite(power) & (freq > 0)
    freq, power = freq[good], power[good]
    if freq.size < 20:
        raise ValueError("too few PDS bins for an upper limit")
    df = float(np.median(np.diff(freq)))
    baseline = 1.0 / max(float(freq[0]), 1e-30)
    hwhm = max(float(f0) / (2.0 * max(q, 1.0)), df)
    half = width_factor * hwhm
    line = np.abs(freq - f0) <= half
    if line.sum() < 3:
        raise ValueError("line template is narrower than the frequency grid")
    annulus = ((np.abs(freq - f0) > 3 * half) & (np.abs(freq - f0) < 10 * half))
    local = float(np.median(power[annulus])) if annulus.sum() >= 5 else float(np.median(power))
    model = np.full(line.sum(), local, float)
    excess = float(np.sum((power[line] - model) * df))
    sigma = float(np.sqrt(np.sum((model ** 2 / max(m, 1)) * df ** 2)))
    z = float(__import__("scipy.stats", fromlist=["norm"]).norm.ppf(confidence))
    rms90 = math.sqrt(max(excess + z * sigma, 0.0))
    return {
        "frequency_hz": float(f0),
        "fwhm_hz": float(2 * hwhm),
        "quality_factor": float(q),
        "n_bins": int(line.sum()),
        "excess_integral": excess,
        "sigma_integral": sigma,
        "rms_fraction_90": float(rms90),
        "rms_fraction_50": float(math.sqrt(max(excess, 0.0))),
        "confidence": float(confidence),
        "model_local": local,
    }


def _default_frequencies(freq, expected, n_grid=12) -> list[float]:
    if expected:
        return [float(expected)]
    fmin, fmax = float(freq[0]), float(freq[-1])
    return [float(x) for x in np.geomspace(max(fmin, 5.0 / (1.0 / fmin)), fmax, n_grid)]


def limits_for_source(source_key: str, tools=None, frequencies=None,
                      expected=None, q=10.0) -> dict:
    if tools is None:
        tools = sorted(p.name for p in io_layout.OUTPUT_ROOT.iterdir()
                       if (p / source_key).is_dir()) if io_layout.OUTPUT_ROOT.exists() else []
    out_rows, per_tool = [], {}
    for tool in tools:
        d = io_layout.OUTPUT_ROOT / tool / source_key
        summary_p = d / "qpo_summary.json"
        if not summary_p.exists():
            continue
        summary = json.loads(summary_p.read_text())
        best = (summary.get("qpo") or {}).get("best") or {}
        detected = bool((summary.get("qpo") or {}).get("detected"))
        if tool in ("astropy_lsp", "pyastronomy_glsp") and frequencies:
            for f0 in frequencies:
                lim = lsp_sinusoid_limit(source_key, float(f0))
                if lim:
                    lim.update({"tool": tool, "detected": detected})
                    per_tool.setdefault(tool, []).append(lim)
                    out_rows.append(lim)
            continue
        upper = best.get("upper_limit")
        if upper and upper.get("rms_fraction_90") is not None:
            f0 = float(upper.get("frequency_hz") or best.get("frequency_hz") or 0)
            if frequencies and not any(abs(f0 - f) <= max(0.05 * f, 1e-12) for f in frequencies):
                continue
            row = {"tool": tool, "frequency_hz": f0,
                   "rms_fraction_90": float(upper["rms_fraction_90"]),
                   "rms_fraction_50": None, "fwhm_hz": None,
                   "quality_factor": best.get("quality_factor"),
                   "n_bins": None, "detected": detected,
                   "method": upper.get("method", "tool-reported")}
            per_tool.setdefault(tool, []).append(row)
            out_rows.append(row)
            continue

        pds_p = d / "periodogram.csv"
        normalization = (summary.get("method") or {}).get("normalization")
        if not pds_p.exists() or normalization not in ("fractional rms", "rms"):
            # No fractional-rms periodogram: every detector still gets a
            # fixed-frequency sinusoid sensitivity from the canonical light
            # curve.  It is a line limit, not the tool's own statistic.
            fgrid = ([float(x) for x in frequencies] if frequencies
                     else [best.get("frequency_hz") or expected])
            for f0 in [f for f in fgrid if f]:
                lim = lsp_sinusoid_limit(source_key, float(f0))
                if not lim:
                    continue
                lim.update({"tool": tool, "detected": detected,
                            "method": "fixed-frequency sinusoid sensitivity (fallback)"})
                per_tool.setdefault(tool, []).append(lim)
                out_rows.append(lim)
            continue
        freq, power = _read_periodogram(pds_p)
        m = int((summary.get("method") or {}).get("n_segments") or 1)
        fgrid = ([float(x) for x in frequencies] if frequencies
                 else _default_frequencies(freq, expected or best.get("frequency_hz")))
        qq = float(best.get("quality_factor") or q)
        rows = []
        for f0 in fgrid:
            if not (freq[0] <= f0 <= freq[-1]):
                continue
            try:
                lim = pds_line_limit(freq, power, f0, q=qq, m=m)
            except Exception as exc:
                rows.append({"frequency_hz": f0, "error": str(exc)})
                continue
            lim.update({"tool": tool, "detected": detected,
                        "method": "analytic integrated-excess limit"})
            rows.append(lim)
        per_tool[tool] = rows
        out_rows += rows
    result = {
        "schema_version": "1.0",
        "source": source_key,
        "method": "tool-reported limits plus analytic PDS integrated-excess limits",
        "confidence": 0.90,
        "results": out_rows,
        "by_tool": per_tool,
    }
    out = io_layout.OUTPUT_ROOT / "upper_limits" / source_key
    out.mkdir(parents=True, exist_ok=True)
    (out / "upper_limits.json").write_text(json.dumps(result, indent=2) + "\n")
    with open(out / "upper_limits.csv", "w", newline="") as fh:
        keys = ["tool", "frequency_hz", "rms_fraction_90", "rms_fraction_50",
                "fwhm_hz", "quality_factor", "n_bins", "detected", "method", "error"]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", required=True)
    ap.add_argument("--tools", default=None, help="comma-separated; default all tool outputs")
    ap.add_argument("--frequencies", default=None, help="comma-separated Hz")
    ap.add_argument("--expected", type=float, default=None)
    ap.add_argument("--q", type=float, default=10.0)
    args = ap.parse_args()
    tools = ([t.strip() for t in args.tools.split(",") if t.strip()]
             if args.tools else None)
    freqs = [float(x) for x in args.frequencies.split(",")] if args.frequencies else None
    r = limits_for_source(args.source, tools, freqs, args.expected, args.q)
    print(f"{len(r['results'])} limits -> outputs/upper_limits/{args.source}/upper_limits.json")
    for row in r["results"][:12]:
        if "error" in row:
            print(f"  {row['tool']:16s} {row['frequency_hz']:.4g} Hz: {row['error']}")
        else:
            print(f"  {row['tool']:16s} {row['frequency_hz']:.4g} Hz  "
                  f"rms90={row['rms_fraction_90']:.4g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
