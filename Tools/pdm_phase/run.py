"""Phase Dispersion Minimization (Stellingwerf 1978) for non-sinusoidal QPOs."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import stats

from Tools import common


def _theta(t, y, period, nbins=10):
    phase = (t % period) / period
    order = np.argsort(phase)
    ph, yy = phase[order], y[order]
    idx = np.clip((ph * nbins).astype(int), 0, nbins - 1)
    var = float(np.var(yy))
    if var <= 0:
        return np.inf
    total = 0.0
    for b in range(nbins):
        m = idx == b
        if m.sum() > 1:
            total += float(np.sum((yy[m] - yy[m].mean()) ** 2))
    return total / (var * max(yy.size - nbins, 1))


def run(lc, meta, cfg, warnings):
    t, y = lc.time, lc.rate
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    n_freq = int(cfg.get("n_frequencies", 2000))
    nbins = int(cfg.get("n_bins", 10))
    freqs = np.linspace(fmin, fmax, n_freq)
    # Downsample only if the grid would be prohibitively slow.
    stride = max(1, int(np.ceil(y.size / int(cfg.get("max_points", 60000)))))
    ts, ys = t[::stride], y[::stride]
    if stride > 1:
        warnings.append(f"PDM decimated by {stride} for speed")
    theta = np.array([_theta(ts, ys, 1.0 / f, nbins) for f in freqs])
    best = int(np.argmin(theta))
    f_best = float(freqs[best])
    if 0 < best < n_freq - 1:
        y0, y1, y2 = theta[best - 1], theta[best], theta[best + 1]
        den = y0 - 2 * y1 + y2
        if den != 0 and abs((y0 - y2) / (2 * den)) <= 1:
            f_best = float(freqs[best] + 0.5 * (y0 - y2) / den * (freqs[1] - freqs[0]))
    theta_best = float(np.min(theta))

    n_boot = int(cfg.get("n_bootstrap", 100))
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    minima = []
    for _ in range(n_boot):
        yb = rng.permutation(ys)
        minima.append(float(np.min([_theta(ts, yb, 1.0 / f, nbins) for f in freqs[::max(1, n_freq // 200)]])))
    fap = (1 + np.sum(np.asarray(minima) <= theta_best)) / (len(minima) + 1)
    sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if fap < 1 else 0.0
    detected = bool(sigma >= 3.0)

    out = Path(cfg["_out"])
    art = {"pdm": common.save_series(out, "pdm", {"frequency_hz": freqs, "theta": theta})}
    if cfg.get("figure", True):
        fig = common.plot_periodogram(out, freqs, -theta, f_best, ylabel="-PDM theta")
        if fig:
            art["figure"] = fig
    return {
        "method": {"name": "Phase Dispersion Minimization (Stellingwerf 1978)",
                   "n_bins": nbins,
                   "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": n_freq},
                   "significance": "bootstrap (shuffle) FAP"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f_best, "frequency_err_hz": None,
                         "period_s": float(1 / f_best), "power": -theta_best,
                         "significance_sigma": sigma,
                         "log10_fap": float(np.log10(max(fap, 1e-300))),
                         "significance_method": "shuffle bootstrap",
                         "delta_bic": None, "detected": detected,
                         "quality_factor": None, "rms_fraction": None},
                "candidates": [{"frequency_hz": f_best, "theta": theta_best}]},
        "model": {"null": {"name": "no phase coherence"}, "alternative": {"name": "periodic profile"},
                  "comparison": {"fap": fap, "delta_bic": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("pdm_phase", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
