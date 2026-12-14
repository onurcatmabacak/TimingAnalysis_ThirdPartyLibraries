"""Stingray averaged power spectrum with a maximum-likelihood Lorentzian fit."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from Tools import common
from pipeline import statistics


def run(lc, meta, cfg, warnings):
    from stingray import AveragedPowerspectrum, Lightcurve

    if not lc.regular and not lc.meta.get("gti"):
        raise ValueError("stingray_pds requires regular sampling or a GTI")
    counts = lc.counts()
    dt = lc.dt
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    n_segments = int(cfg.get("n_segments") or 16)
    n_seg_bins = max(16, int(counts.size // max(n_segments, 1)))
    seg_size = n_seg_bins * dt
    gti = lc.meta.get("gti")
    s_lc = Lightcurve(lc.time, counts, dt=dt,
                      gti=np.asarray(gti, float) if gti else None)
    ps = AveragedPowerspectrum(lc=s_lc, segment_size=seg_size, norm="frac")
    freq = np.asarray(ps.freq, float)
    power = np.asarray(ps.power, float)
    m = int(getattr(ps, "m", 1))
    mean_rate = float(counts.sum() / (counts.size * dt))
    floor = statistics.poisson_floor(m, mean_rate)
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    if freq.size < 8:
        raise ValueError("not enough PDS bins in the requested band")

    null_family = cfg.get("null_model", "auto")
    null_fit, qpo_fit, family = statistics.fit_qpo_psd(
        freq, power, m=m, null=null_family, n_starts=int(cfg.get("n_starts", 4)), floor=floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    q = qpo_fit.params
    model_curve = statistics.qpo_model(freq, qpo_fit, null_fit, family, float(freq[0]), floor)

    peaks = statistics.cluster_peaks(freq, power, n_max=int(cfg.get("n_candidates", 5)))
    candidates = [{"frequency_hz": float(f0), "power": float(p0)} for f0, p0, _ in peaks]
    best = dict(summary)
    best["power"] = float(power[np.argmin(np.abs(freq - q["f0"]))]) if np.isfinite(q["f0"]) else None
    art = {
        "periodogram": common.save_series(Path(cfg["_out"]), "periodogram",
                                          {"frequency_hz": freq, "power": power}),
    }
    if cfg.get("figure", True):
        fig = common.plot_periodogram(Path(cfg["_out"]), freq, power, q["f0"],
                                      ylabel="Fractional rms power", model=model_curve)
        if fig:
            art["figure"] = fig
    return {
        "method": {
            "name": "Stingray AveragedPowerspectrum + MLE Lorentzian",
            "normalization": "fractional rms",
            "n_segments": m,
            "segment_size_s": float(seg_size),
            "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": int(freq.size)},
            "likelihood": "Gamma(shape=m, scale=model/m)",
            "null_family": family, "poisson_floor": float(floor), "mean_rate": float(mean_rate),
            "significance": statistics.significance_method(3) + " + Delta BIC",
        },
        "qpo": {"detected": bool(summary["detected"]), "n_candidates": len(candidates),
                "best": best, "candidates": candidates},
        "model": {"null": {**null_fit.info(), "family": family}, "alternative": qpo_fit.info(),
                  "comparison": {"delta_bic": summary["delta_bic"], "delta_aic": summary["delta_aic"],
                                 "bayes_factor": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("stingray_pds", run, description=__doc__,
             version=common.package_version("stingray"))


if __name__ == "__main__":
    main()
