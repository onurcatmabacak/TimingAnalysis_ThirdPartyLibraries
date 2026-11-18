"""Astropy Lomb-Scargle periodogram with Baluev false-alarm probability."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import signal, stats

from Tools import common
from pipeline import statistics


def _fit_sinusoid(t, y, dy, f):
    """Weighted least-squares sinusoid at fixed frequency; returns amplitude/rms."""
    w = 1.0 / dy ** 2
    X = np.column_stack([np.ones_like(t), np.cos(2 * np.pi * f * t), np.sin(2 * np.pi * f * t)])
    A = X.T @ (w[:, None] * X)
    b = X.T @ (w * y)
    try:
        coef = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        return None
    model = X @ coef
    resid = y - model
    chi2 = float(np.sum(w * resid ** 2))
    amp = float(np.hypot(coef[1], coef[2]))
    amp_err = None
    try:
        cov = np.linalg.inv(A)
        amp_err = float(np.sqrt(max(cov[1, 1] + cov[2, 2], 0.0)))
    except Exception:
        pass
    mean = float(np.mean(y))
    return {"offset": float(coef[0]), "amp": amp, "amp_err": amp_err, "chi2": chi2,
            "rms_fraction": amp / (np.sqrt(2) * mean) if mean else None,
            "rms_err": (amp_err / (np.sqrt(2) * mean)) if (amp_err is not None and mean) else None}


def run(lc, meta, cfg, warnings):
    from astropy.timeseries import LombScargle

    t, y = lc.time, lc.rate
    dy = lc.error if lc.error is not None and np.all(np.isfinite(lc.error)) else None
    if dy is None:
        dy = np.full_like(y, max(float(np.std(y)), 1e-6))
        warnings.append("no usable errors: constant error assumed")

    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    if cfg.get("max_frequency_factor"):
        fmax = min(fmax, cfg["max_frequency_factor"] / lc.duration)
    ls = LombScargle(t, y, dy)
    freq, power = ls.autopower(
        method=cfg.get("method", "fast"),
        normalization=cfg.get("normalization", "standard"),
        samples_per_peak=int(cfg.get("samples_per_peak", 10)),
        minimum_frequency=fmin, maximum_frequency=fmax,
    )
    freq = np.asarray(freq, float)
    power = np.asarray(power, float)
    best_idx = int(np.argmax(power))
    f_best = float(freq[best_idx])
    p_best = float(power[best_idx])

    # Parabolic refinement on the periodogram grid.
    if 0 < best_idx < freq.size - 1:
        y0, y1, y2 = power[best_idx - 1], power[best_idx], power[best_idx + 1]
        denom = (y0 - 2 * y1 + y2)
        if denom != 0:
            delta = 0.5 * (y0 - y2) / denom
            if abs(delta) <= 1:
                f_best = float(freq[best_idx] + delta * (freq[1] - freq[0]))

    fap = ls.false_alarm_probability(p_best, method=cfg.get("fap_method", "baluev"),
                                     minimum_frequency=fmin, maximum_frequency=fmax,
                                     samples_per_peak=int(cfg.get("samples_per_peak", 10)))
    sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if fap < 1 else 0.0

    # Spectral window: a peak that coincides with the sampling pattern is not a
    # QPO.  This is the most common failure mode in TESS/ground-based data.
    window = LombScargle(t, np.ones_like(t), fit_mean=False, center_data=False)
    wf, wp = window.autopower(normalization="psd", samples_per_peak=5,
                              minimum_frequency=fmin, maximum_frequency=fmax)
    w_at = float(np.interp(f_best, np.asarray(wf), np.asarray(wp)))
    w_med = float(np.median(wp)) or 1e-30
    window_ratio = w_at / w_med
    window_contaminated = bool(window_ratio > float(cfg.get("window_ratio_threshold", 100)))
    window_peaks = statistics.cluster_peaks(np.asarray(wf), np.asarray(wp), n_max=5)
    if window_contaminated:
        warnings.append(
            f"candidate {f_best:.6g} Hz coincides with the spectral window "
            f"(ratio {window_ratio:.3g}); treat it as sampling structure, not a QPO")

    # Bootstrap the peak frequency and the max-power null (blocks preserve noise).
    n_boot = int(cfg.get("n_bootstrap", 0))
    f_err = 0.5 / lc.duration
    p_surr = None
    if n_boot > 0:
        rng = np.random.default_rng(int(cfg.get("seed", 42)))
        f_boot, max_surr = [], []
        for _ in range(n_boot):
            idx = rng.integers(0, t.size, t.size) if cfg.get("bootstrap") == "resample" else None
            if idx is not None:
                tb, yb, db = t[idx], y[idx], dy[idx]
                o = np.argsort(tb); tb, yb, db = tb[o], yb[o], db[o]
            else:
                yb = statistics.phase_randomize_uneven(t, y, rng)
                tb, db = t, dy
            lsb = LombScargle(tb, yb, db)
            fb, pb = lsb.autopower(method="fast", normalization="psd", samples_per_peak=5,
                                   minimum_frequency=fmin, maximum_frequency=fmax)
            f_boot.append(float(fb[np.argmax(pb)]))
            max_surr.append(float(np.max(pb)))
        f_err = float(np.std(f_boot)) if np.std(f_boot) > 0 else 0.5 / lc.duration
        p_surr = np.asarray(max_surr)
        fap_boot = (1 + np.sum(p_surr >= p_best)) / (p_surr.size + 1)
        if fap_boot < fap:
            warnings.append(f"bootstrap FAP ({fap_boot:.3g}) is stronger than analytic Baluev ({fap:.3g})")
            fap = float(fap_boot)
            sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if fap < 1 else 0.0

    sin = _fit_sinusoid(t, y, dy, f_best) or {}
    peaks = statistics.cluster_peaks(freq, power, n_max=int(cfg.get("n_candidates", 5)))
    candidates = []
    for f0, p0, _ in peaks:
        fap0 = ls.false_alarm_probability(p0, method="baluev", minimum_frequency=fmin,
                                          maximum_frequency=fmax)
        candidates.append({
            "frequency_hz": float(f0), "power": float(p0),
            "log10_fap": float(np.log10(max(fap0, 1e-300))),
            "significance_sigma": float(stats.norm.isf(max(fap0, 1e-300) / 2.0)) if fap0 < 1 else 0.0,
        })

    f_lim = float(meta.get("expected_qpo_hz") or f_best)
    sin_lim = _fit_sinusoid(t, y, dy, f_lim) or {}
    upper = None
    if sin_lim.get("rms_fraction") is not None:
        rms_lim = sin_lim["rms_fraction"]
        rms_err = sin_lim.get("rms_err") or 0.0
        upper = {"frequency_hz": f_lim,
                 "rms_fraction_90": float(max(rms_lim + 1.282 * rms_err, 0.0)),
                 "method": "linear sinusoid covariance (90% one-sided)",
                 "confidence": 0.90}
    detected = bool(sigma >= 3.0 and not window_contaminated)
    qpo = {
        "detected": detected,
        "n_candidates": len(candidates),
        "best": {
            "frequency_hz": f_best,
            "frequency_err_hz": f_err,
            "period_s": float(1.0 / f_best),
            "period_err_s": float(f_err / f_best ** 2),
            "power": p_best,
            "rms_fraction": sin.get("rms_fraction"),
            "window_contaminated": window_contaminated,
            "window_ratio": window_ratio,
            "upper_limit": upper,
            "significance_sigma": 0.0 if window_contaminated else sigma,
            "log10_fap": float(np.log10(max(fap, 1e-300))),
            "significance_method": (cfg.get("fap_method", "baluev") +
                                    (" (window-contaminated)" if window_contaminated else "")),
            "delta_bic": None,
            "detected": detected,
        },
        "candidates": candidates,
    }
    null_power = float(np.median(power))
    model = {
        "null": {"name": "white noise (analytic FAP)", "median_power": null_power},
        "alternative": {"name": "single sinusoid", "amplitude": sin.get("amp")},
        "comparison": {"delta_bic": None, "fap": fap,
                       "note": "Lomb-Scargle FAP is analytic; no red-noise model is fitted"},
    }
    art = {
        "periodogram": common.save_series(Path(cfg["_out"]), "periodogram",
                                          {"frequency_hz": freq, "power": power}),
        "window": common.save_series(Path(cfg["_out"]), "window",
                                     {"frequency_hz": np.asarray(wf), "power": np.asarray(wp)}),
    }
    if cfg.get("figure", True):
        fig = common.plot_periodogram(Path(cfg["_out"]), freq, power, f_best,
                                      ylabel="LS power", model=None)
        if fig:
            art["figure"] = fig
    return {
        "method": {
            "name": "Lomb-Scargle (astropy)",
            "normalization": cfg.get("normalization", "standard"),
            "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": int(freq.size),
                               "samples_per_peak": int(cfg.get("samples_per_peak", 10))},
            "significance": "Baluev analytic FAP" + (" + bootstrap" if p_surr is not None else ""),
            "window_test": {"ratio": window_ratio, "contaminated": window_contaminated,
                            "peaks_hz": [p[0] for p in window_peaks]},
        },
        "qpo": qpo, "model": model, "artifacts": art,
        "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("astropy_lsp", run, description=__doc__, version=common.package_version("astropy"))


if __name__ == "__main__":
    main()
