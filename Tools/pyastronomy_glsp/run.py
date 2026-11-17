"""Generalized Lomb-Scargle periodogram (Zechmeister & Kuerster 2009)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import stats

from Tools import common
from pipeline import statistics


def run(lc, meta, cfg, warnings):
    from PyAstronomy.pyTiming import pyPeriod

    t, y = lc.time, lc.rate
    dy = lc.error if lc.error is not None and np.all(np.isfinite(lc.error)) else np.ones_like(y)
    # GLSP is O(N*Nf).  Keep full resolution and cap the *frequency* grid;
    # decimating would lower the Nyquist frequency and could delete the QPO.
    t, y, dy, _ = common.segment((t, y, dy), int(cfg.get("max_points", 60000)))
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    n_freq = int(cfg.get("n_frequencies", 5000))
    duration = float(t[-1] - t[0])
    ofac = float(np.clip(n_freq / max(duration * (fmax - fmin), 1e-9), 0.01, 10.0))
    ts = pyPeriod.TimeSeries(time=t, flux=y, error=dy)
    gls = pyPeriod.Gls(ts, fbeg=fmin, fend=fmax, ofac=ofac,
                       norm=cfg.get("normalization", "ZK"), fast=False)
    freq = np.asarray(gls.freq, float)
    power = np.asarray(gls.power, float)
    if freq.size < 3:
        raise ValueError("GLSP returned fewer than 3 frequencies")
    best_idx = int(np.argmax(power))
    f_best = float(freq[best_idx])
    p_best = float(power[best_idx])
    if 0 < best_idx < freq.size - 1:
        y0, y1, y2 = power[best_idx - 1], power[best_idx], power[best_idx + 1]
        den = y0 - 2 * y1 + y2
        if den != 0:
            delta = 0.5 * (y0 - y2) / den
            if abs(delta) <= 1:
                f_best = float(freq[best_idx] + delta * (freq[1] - freq[0]))

    fap = float(gls.FAP(p_best)) if hasattr(gls, "FAP") else float("nan")
    sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if np.isfinite(fap) and fap < 1 else 0.0

    n_boot = int(cfg.get("n_bootstrap", 0))
    f_err = 0.5 / lc.duration
    if n_boot > 0:
        rng = np.random.default_rng(int(cfg.get("seed", 42)))
        f_boot = []
        for _ in range(n_boot):
            yb = statistics.phase_randomize_uneven(t, y, rng)
            g = pyPeriod.Gls(pyPeriod.TimeSeries(time=t, flux=yb, error=dy),
                             fbeg=fmin, fend=fmax, ofac=max(ofac / 2, 0.01), norm="ZK", fast=True)
            f_boot.append(float(g.freq[np.argmax(g.power)]))
        if np.std(f_boot) > 0:
            f_err = float(np.std(f_boot))
        else:
            warnings.append("bootstrap frequency scatter is zero at the grid resolution")

    peaks = statistics.cluster_peaks(freq, power, n_max=int(cfg.get("n_candidates", 5)))
    candidates = []
    for f0, p0, _ in peaks:
        fap0 = float(gls.FAP(p0))
        candidates.append({
            "frequency_hz": float(f0), "power": float(p0),
            "log10_fap": float(np.log10(max(fap0, 1e-300))),
            "significance_sigma": float(stats.norm.isf(max(fap0, 1e-300) / 2.0)) if fap0 < 1 else 0.0,
        })

    detected = bool(sigma >= 3.0)
    qpo = {
        "detected": detected, "n_candidates": len(candidates),
        "best": {
            "frequency_hz": f_best, "frequency_err_hz": f_err,
            "period_s": float(1.0 / f_best), "period_err_s": float(f_err / f_best ** 2),
            "power": p_best, "significance_sigma": sigma,
            "log10_fap": float(np.log10(max(fap, 1e-300))),
            "significance_method": "analytic GLS FAP",
            "delta_bic": None, "detected": detected,
        },
        "candidates": candidates,
    }
    art = {"periodogram": common.save_series(Path(cfg["_out"]), "periodogram",
                                             {"frequency_hz": freq, "power": power})}
    if cfg.get("figure", True):
        fig = common.plot_periodogram(Path(cfg["_out"]), freq, power, f_best, ylabel="GLS power")
        if fig:
            art["figure"] = fig
    return {
        "method": {
            "name": "Generalized Lomb-Scargle (PyAstronomy)",
            "normalization": cfg.get("normalization", "ZK"),
            "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": int(freq.size),
                               "n_points_used": int(t.size)},
            "significance": "analytic GLS FAP",
        },
        "qpo": qpo,
        "model": {"null": {"name": "white noise"}, "alternative": {"name": "sinusoid"},
                  "comparison": {"fap": fap, "delta_bic": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("pyastronomy_glsp", run, description=__doc__,
             version=common.package_version("PyAstronomy"))


if __name__ == "__main__":
    main()
