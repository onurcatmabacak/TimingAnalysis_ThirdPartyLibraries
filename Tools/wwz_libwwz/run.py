"""Weighted Wavelet Z-transform (Foster 1996) via libwwz."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import stats

from Tools import common
from pipeline import statistics


def run(lc, meta, cfg, warnings):
    from libwwz import wwt

    t, y = lc.time, lc.rate
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    n_freq = int(cfg.get("n_frequencies", 200))
    df = (fmax - fmin) / max(n_freq - 1, 1)
    taus = int(cfg.get("time_divisions", 60))
    decay = float(cfg.get("decay_constant", 0.001))
    res = wwt(t, y, time_divisions=taus, freq_params=[fmin, fmax, df],
              decay_constant=decay, method="linear",
              parallel=bool(cfg.get("parallel", True)))
    res = np.asarray(res, float)
    if res.ndim != 3 or res.shape[0] < 6:
        raise ValueError(f"unexpected WWZ output shape {res.shape}")
    tau, freq, power, amp = res[0], res[1], res[2], res[3]   # each (n_tau, n_freq)
    freq_vec = freq[0, :] if freq.ndim == 2 else freq
    global_power = np.nanmax(power, axis=0)     # max over time -> n_freq
    target = float(cfg.get("frequency_hz") or 0)
    best = int(np.argmin(np.abs(freq_vec - target))) if target else int(np.argmax(global_power))
    f_best = float(target) if target else float(freq_vec[best])
    p_best = float(global_power[best])

    # Foster's WWZ statistic is chi-square distributed under the null; this is
    # an approximation that ignores the trial factor over time and frequency.
    p_analytic = float(stats.chi2.sf(p_best, 3))
    n_boot = int(cfg.get("n_bootstrap", 0))
    fap = p_analytic
    if n_boot > 0:
        # Coarse Monte Carlo: keep the same frequency grid but fewer taus.
        rng = np.random.default_rng(int(cfg.get("seed", 42)))
        maxima = []
        for _ in range(n_boot):
            yb = statistics.phase_randomize_uneven(t, y, rng)
            rb = wwt(t, yb, time_divisions=max(20, taus // 3),
                     freq_params=[fmin, fmax, df * 3], decay_constant=decay,
                     method="linear", parallel=False)
            maxima.append(float(np.nanmax(np.asarray(rb, float)[2])))
        p_mc, _ = statistics.fap_from_surrogates(p_best, maxima)
        fap = max(p_analytic, p_mc)
        warnings.append("WWZ Monte Carlo used a coarser grid than the reported map")
    sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if fap < 1 else 0.0

    out = Path(cfg["_out"])
    art = {
        "global_spectrum": common.save_series(out, "wwz_global",
                                              {"frequency_hz": freq_vec, "power": global_power}),
    }
    np.savez(out / "wwz_map.npz", tau=tau, freq=freq, power=power)
    art["map"] = "wwz_map.npz"
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.4, 4.4), dpi=140)
            im = ax.pcolormesh(tau[:, 0], freq_vec, power.T, shading="auto", cmap="viridis")
            ax.set_yscale("log")
            ax.axhline(f_best, color="#f97316", lw=0.8, ls="--")
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("Frequency [Hz]")
            fig.colorbar(im, ax=ax, label="WWZ power")
            fig.tight_layout()
            fig.savefig(out / "wwz_map.png")
            plt.close(fig)
            art["figure"] = "wwz_map.png"
        except Exception:
            warnings.append("WWZ figure could not be rendered")

    t_max = float(tau[np.argmax(power[:, best]), best]) if tau.ndim == 2 else float(tau[best])
    mean_rate = float(np.mean(lc.rate))
    amp_t = np.asarray(amp[:, best], float) if amp.ndim == 2 else np.asarray(amp, float)
    rms_t = np.abs(amp_t) / (np.sqrt(2) * max(mean_rate, 1e-12))
    upper = {"frequency_hz": f_best,
             "rms_fraction_90": float(np.percentile(rms_t, 90)) if rms_t.size else None,
             "method": "WWZ amplitude 90th percentile over time",
             "confidence": 0.90}
    detected = bool(sigma >= 3.0)
    return {
        "method": {"name": "Weighted Wavelet Z-transform (Foster 1996)",
                   "implementation": "libwwz", "decay_constant": decay,
                   "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": int(freq_vec.size)},
                   "time_divisions": taus,
                   "frequency_fixed_hz": target or None,
                   "significance": "chi-square tail (3 dof)" + (" + coarse Monte Carlo" if n_boot else "")},
        "qpo": {
            "detected": detected, "n_candidates": 1,
            "best": {"frequency_hz": f_best, "frequency_err_hz": float(cfg.get("frequency_error_hz", 0.0)) or None,
                     "period_s": float(1 / f_best), "power": p_best,
                     "significance_sigma": sigma, "log10_fap": float(np.log10(max(fap, 1e-300))),
                     "significance_method": "WWZ chi-square + trial factor approximation",
                     "delta_bic": None, "detected": detected, "time_of_max_s": t_max,
                     "quality_factor": None, "rms_fraction": None,
                     "upper_limit": upper},
            "candidates": [{"frequency_hz": f_best, "power": p_best, "time_s": t_max}],
        },
        "model": {"null": {"name": "white/red noise (WWZ chi-square)"},
                  "alternative": {"name": "time-localised sinusoid"},
                  "comparison": {"fap": fap, "delta_bic": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("wwz_libwwz", run, description=__doc__, version=common.package_version("libwwz"))


if __name__ == "__main__":
    main()
