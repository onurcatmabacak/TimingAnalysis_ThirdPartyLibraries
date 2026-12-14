"""Reference FFT power spectrum with a bent power-law null and a Lorentzian QPO.

This is the baseline every other Fourier tool is checked against: the PDS is
computed directly from binned counts in fractional-rms units, the Poisson floor
is 2/mean_rate, the null is a bent power law, and the QPO is a Lorentzian
fitted by maximum likelihood with the correct Gamma sampling distribution for
an averaged periodogram.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from Tools import common
from pipeline import statistics


def _choose_segments(lc, fmin, cfg):
    if cfg.get("n_segments"):
        return int(cfg["n_segments"])
    if cfg.get("segment_length_s"):
        return max(1, int(lc.duration // float(cfg["segment_length_s"])))
    # 16 averages is the standard compromise between frequency resolution and
    # the number of independent powers entering the Gamma likelihood.
    n = int(cfg.get("target_segments", 16))
    return max(1, min(n, len(lc) // 20))


def _gapped_pds(lc, cfg):
    return statistics.gapped_fractional_pds(
        lc.time, lc.counts(), lc.dt, lc.meta.get("gti") or [(float(lc.time[0]), float(lc.time[-1]))],
        segment_length_s=cfg.get("segment_length_s"),
        expected_qpo_hz=lc.meta.get("expected_qpo_hz"))


def run(lc, meta, cfg, warnings):
    gapped = bool(lc.meta.get("gti")) and not lc.regular
    if not lc.regular and not gapped:
        raise ValueError(
            "pds_lorentz requires regular sampling or a GTI; use astropy_lsp/wwz_libwwz")
    counts = lc.counts()
    dt = lc.dt
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    if gapped:
        if meta.get("gapped_regular"):
            warnings.append("gapped light curve: PDS averaged inside GTIs; no zero filling")
        freq, power, m, mean_rate = _gapped_pds(lc, cfg)
    else:
        nseg = _choose_segments(lc, fmin, cfg)
        nseg = min(nseg, max(1, counts.size // 20))
        freq, power, m, mean_rate = statistics.averaged_fractional_pds(counts, dt, nseg)
    floor = statistics.poisson_floor(m, mean_rate)
    keep = (freq >= fmin) & (freq <= fmax)
    if keep.sum() < 8:
        raise ValueError(f"only {int(keep.sum())} PDS bins in {fmin}..{fmax} Hz")
    freq, power = freq[keep], power[keep]

    null_family = cfg.get("null_model", "auto")
    null_fit, qpo_fit, family = statistics.fit_qpo_psd(
        freq, power, m=m, null=null_family, n_starts=int(cfg.get("n_starts", 4)), floor=floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    if not qpo_fit.success or not null_fit.success:
        warnings.append("one of the PSD fits did not converge; treat the numbers as indicative")

    fref = float(freq[0])
    q = qpo_fit.params
    model_curve = statistics.qpo_model(freq, qpo_fit, null_fit, family, fref, floor)
    null_curve = statistics.null_model(freq, null_fit, family, fref, floor)

    # Local significance of each candidate peak relative to the null.
    resid = power - null_curve
    peaks = statistics.cluster_peaks(freq, resid, n_max=int(cfg.get("n_candidates", 5)))
    candidates = []
    for f0, r0, idx in peaks:
        candidates.append({
            "frequency_hz": float(f0),
            "excess_power": float(r0),
            "power": float(power[idx]),
            "significance_sigma": None,
        })

    best = dict(summary)
    best["power"] = float(power[np.argmin(np.abs(freq - q["f0"]))]) if np.isfinite(q["f0"]) else None
    qpo = {"detected": bool(summary["detected"]), "n_candidates": len(candidates),
           "best": best, "candidates": candidates}
    art = {
        "periodogram": common.save_series(Path(cfg["_out"]), "periodogram",
                                          {"frequency_hz": freq, "power": power}),
        "model": common.save_series(Path(cfg["_out"]), "psd_model",
                                    {"frequency_hz": freq, "null": null_curve, "qpo": model_curve}),
    }
    method_extra = {"null_family": family}
    if cfg.get("figure", True):
        fig = common.plot_periodogram(Path(cfg["_out"]), freq, power, q["f0"],
                                      ylabel="Fractional rms power", model=model_curve)
        if fig:
            art["figure"] = fig
    method = {
            "name": "reference multi-Lorentzian MLE (FFT PDS)",
            "normalization": "fractional rms",
            "n_segments": int(m),
            "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": int(freq.size),
                               "df_hz": float(np.median(np.diff(freq)))},
            "likelihood": "Gamma(shape=m, scale=model/m) for averaged fractional powers",
            "poisson_floor": float(floor), "mean_rate": float(mean_rate),
            "significance": statistics.significance_method(3) + " + Delta BIC",
            "null_family": family,
    }
    return {
        "method": method,
        "qpo": qpo,
        "model": {"null": {**null_fit.info(), "family": family}, "alternative": qpo_fit.info(),
                  "comparison": {"delta_bic": summary["delta_bic"], "delta_aic": summary["delta_aic"],
                                 "delta_loglike": summary["delta_loglike"],
                                 "bayes_factor": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("pds_lorentz", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
