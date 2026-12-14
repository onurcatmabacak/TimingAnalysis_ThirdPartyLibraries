"""Phase Dispersion Minimization (Stellingwerf 1978) for non-sinusoidal QPOs."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import stats

from Tools import common
from pipeline import statistics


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
    # A contiguous segment preserves the sampling and the Nyquist frequency;
    # decimation would delete a high-frequency QPO.
    ts, ys, _ = common.segment((t, y), int(cfg.get("max_points", 60000)))
    if ts.size < y.size:
        warnings.append(f"PDM used a {ts.size}-point segment of {y.size}")
    theta = np.array([_theta(ts, ys, 1.0 / f, nbins) for f in freqs])
    best = int(np.argmin(theta))
    f_best = float(freqs[best])
    if 0 < best < n_freq - 1:
        y0, y1, y2 = theta[best - 1], theta[best], theta[best + 1]
        den = y0 - 2 * y1 + y2
        if den != 0 and abs((y0 - y2) / (2 * den)) <= 1:
            f_best = float(freqs[best] + 0.5 * (y0 - y2) / den * (freqs[1] - freqs[0]))
    theta_best = float(np.min(theta))

    # Segmented PDM: a narrow QPO loses phase coherence over a long baseline.
    # If a segment length is supplied, fold short segments, take the median
    # peak frequency, and compute the best theta in those segments.
    seg_len = cfg.get("segment_length_s")
    if seg_len:
        seg_len = float(seg_len)
        n_seg = int((ts[-1] - ts[0]) // seg_len)
        seg_freqs = []
        seg_thetas = []
        max_segments = int(cfg.get("max_segments", 50))
        step = max(1, n_seg // max_segments) if max_segments else 1
        for k in range(0, max(1, n_seg), step):
            a = ts[0] + k * seg_len
            m = (ts >= a) & (ts < a + seg_len)
            if m.sum() < 50:
                continue
            th = np.array([_theta(ts[m], ys[m], 1.0 / f, nbins) for f in freqs])
            j = int(np.argmin(th))
            seg_freqs.append(float(freqs[j]))
            seg_thetas.append(float(th[j]))
        if seg_freqs:
            f_best = float(np.median(seg_freqs))
            theta_best = float(np.min(seg_thetas))
            warnings.append(f"segmented PDM: {len(seg_freqs)} segments of {seg_len:.3g} s")

    n_boot = int(cfg.get("n_bootstrap", 100))
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    minima = []
    for _ in range(n_boot):
        yb = rng.permutation(ys)
        minima.append(float(np.min([_theta(ts, yb, 1.0 / f, nbins) for f in freqs[::max(1, n_freq // 200)]])))
    fap_mc = (1 + np.sum(np.asarray(minima) <= theta_best)) / (len(minima) + 1)

    # A broad QPO makes a shallow, wide dip in Theta(f); the single-bin minimum
    # is noisy and the shuffle FAP saturates.  Fit a quadratic continuum minus a
    # Gaussian dip and use the Delta-chi2 of the three extra parameters.
    from scipy import optimize
    band = (freqs >= max(fmin, 0.33 * f_best)) & (freqs <= min(fmax, 3.0 * f_best))
    if band.sum() >= 8:
        fb, tb = freqs[band], theta[band]
        peak_i = int(np.argmin(tb))

        def model(xx, a, b, c, amp, mu, sig):
            return a + b * xx + c * xx ** 2 - amp * np.exp(-0.5 * ((xx - mu) / sig) ** 2)

        def cont(xx, a, b, c):
            return a + b * xx + c * xx ** 2

        p0 = [float(np.median(tb)), 0.0, 0.0,
              max(float(np.median(tb) - tb[peak_i]), 1e-8), float(fb[peak_i]), 0.1]
        span = max(float(fb.max() - fb.min()), 0.1)
        bounds = ([0.0, -10.0 / span, -10.0 / span ** 2, 0.0,
                   max(fb[0], fb[peak_i] - 0.5), 0.005],
                  [10.0, 10.0 / span, 10.0 / span ** 2, 10.0,
                   min(fb[-1], fb[peak_i] + 0.5), span])
        try:
            popt, _ = optimize.curve_fit(model, fb, tb, p0=p0, bounds=bounds, maxfev=40000)
            resid0 = tb - cont(fb, *popt[:3])
            resid1 = tb - model(fb, *popt)
            dchi2 = max(float(np.sum(resid0 ** 2) - np.sum(resid1 ** 2)), 0.0)
            p_line = float(stats.chi2.sf(dchi2, 3))
            sigma = statistics.sigma_from_p(p_line) if p_line < 1 else 0.0
            f_best = float(popt[4])
            theta_best = float(model(f_best, *popt))
            fap = p_line
            delta_bic = float(dchi2 - 3.0 * np.log(max(fb.size, 2)))
        except Exception as exc:
            warnings.append(f"PDM dip fit failed: {exc}")
            fap, sigma, delta_bic = fap_mc, 0.0, None
    else:
        fap, sigma, delta_bic = fap_mc, 0.0, None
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
                   "significance": "Gaussian dip in Theta(f) (Delta-chi2, 3 dof); shuffle FAP as diagnostic"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f_best, "frequency_err_hz": None,
                         "period_s": float(1 / f_best), "power": -theta_best,
                         "significance_sigma": sigma,
                         "log10_fap": float(np.log10(max(fap, 1e-300))),
                         "significance_method": "Theta(f) dip fit (Delta-chi2)",
                         "delta_bic": delta_bic, "detected": detected,
                         "quality_factor": None, "rms_fraction": None},
                "candidates": [{"frequency_hz": f_best, "theta": theta_best}]},
        "model": {"null": {"name": "no phase coherence"}, "alternative": {"name": "periodic profile"},
                  "comparison": {"fap": fap, "fap_mc": fap_mc,
                                 "delta_bic": delta_bic}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("pdm_phase", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
