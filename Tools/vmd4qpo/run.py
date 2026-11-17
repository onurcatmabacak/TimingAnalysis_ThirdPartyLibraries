"""Improved VMD (Qin et al. 2026) QPO extraction, containerised from upstream.

The upstream GPL-3.0 code is cloned into the image at a pinned commit; it is not
vendored in this BSD repository.  The adapter uses a PDS prefit to choose the
target frequency, extracts the corresponding intrinsic mode function, and
calibrates its variance with phase-randomised surrogates.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from Tools import common
from pipeline import statistics


def run(lc, meta, cfg, warnings):
    import vmd4qpo

    counts = np.asarray(lc.counts(), float)
    if counts.size % 2:
        counts = counts[:-1]
    dt = float(lc.dt)
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    nseg = min(16, max(1, counts.size // 20))
    freq, power, m, mean_rate = statistics.averaged_fractional_pds(counts, dt, nseg)
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    floor = statistics.poisson_floor(m, mean_rate)
    null_fit, qpo_fit, family = statistics.fit_qpo_psd(
        freq, power, m=m, null="auto", floor=floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    if summary["detected"]:
        f0 = float(qpo_fit.params["f0"])
        q = float(qpo_fit.params["q"])
        target = "PDS candidate"
    else:
        idx = int(np.argmax(power))
        f0 = float(freq[idx])
        q = float(cfg.get("default_q", 10.0))
        target = "strongest PDS bin (no significant candidate)"
    hwhm = max(f0 / (2 * max(q, 1.0)), float(np.median(np.diff(freq))))
    freq_imfs = np.array([0.0, f0])
    hwhm_imfs = np.array([hwhm, hwhm])
    alpha = vmd4qpo.gen_alpha(freq_imfs, hwhm_imfs,
                              pow_drop=float(cfg.get("pow_drop", 0.25)),
                              dist_pow_drop=float(cfg.get("dist_pow_drop", 3.0)))
    modes = vmd4qpo.analytical_vmd(counts, dt, freq_imfs, alpha, idx_imf_return=[1])
    mode = np.asarray(modes[0], float)
    rms = float(np.std(mode) / max(np.mean(counts), 1e-12))

    n_boot = int(cfg.get("n_bootstrap", 30))
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    # Null: a smooth PSD with the same red noise and Poisson floor but no QPO.
    # Phase-randomising the data would preserve the QPO and cannot test for it.
    fref = float(freq[0])
    null_psd = statistics.null_model(freq, null_fit, family, fref, floor)
    n = counts.size
    fft_f = np.fft.rfftfreq(n, dt)
    psd_i = np.interp(fft_f, freq, null_psd, left=floor, right=floor)
    df_i = fft_f[1] - fft_f[0]
    mean_counts = float(np.mean(counts))
    null = []
    for _ in range(n_boot):
        amp = np.sqrt(np.maximum(psd_i * df_i * n ** 2 / 2.0, 0.0))
        ph = rng.uniform(0, 2 * np.pi, amp.size)
        ph[0] = 0.0
        if n % 2 == 0:
            ph[-1] = 0.0
        signal = np.fft.irfft(amp * np.exp(1j * ph), n=n)
        yb = rng.poisson(np.maximum(mean_counts * (1.0 + signal), 0.0)).astype(float)
        modes_b = vmd4qpo.analytical_vmd(yb, dt, freq_imfs, alpha, idx_imf_return=[1])
        null.append(float(np.std(modes_b[0])))
    fap, _ = statistics.fap_from_surrogates(np.std(mode), np.asarray(null))
    sigma = float(stats_norm_isf(fap)) if fap < 1 else 0.0
    detected = bool(sigma >= 3.0 and summary["detected"])

    out = Path(cfg["_out"])
    art = {"mode": common.save_series(out, "vmd4qpo_mode",
                                      {"time_s": lc.time[:mode.size], "mode": mode})}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.2, 3.6), dpi=140)
            ax.plot(lc.time[:mode.size], mode, lw=0.7, color="#334155")
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("VMD mode (counts)")
            ax.set_title(f"vmd4qpo mode at {f0:.4g} Hz")
            fig.tight_layout()
            fig.savefig(out / "vmd4qpo_mode.png")
            plt.close(fig)
            art["figure"] = "vmd4qpo_mode.png"
        except Exception:
            warnings.append("VMD figure could not be rendered")
    return {
        "method": {"name": "vmd4qpo improved VMD (Qin et al. 2026)",
                   "implementation": "upstream GPL-3.0, pinned commit, not vendored",
                   "target_source": target, "target_frequency_hz": f0,
                   "target_quality_factor": q, "alpha": alpha.tolist(),
                   "significance": "phase-randomised Monte Carlo on the IMF variance"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f0, "frequency_err_hz": float(1.0 / lc.duration),
                         "period_s": 1.0 / f0, "rms_fraction": rms,
                         "quality_factor": q, "significance_sigma": sigma,
                         "log10_fap": float(np.log10(max(fap, 1e-300))),
                         "significance_method": "Monte Carlo (IMF variance)",
                         "delta_bic": summary["delta_bic"] if summary["detected"] else None,
                         "detected": detected},
                "candidates": [{"frequency_hz": f0, "rms_fraction": rms}]},
        "model": {"pds_prefit": {"detected": summary["detected"],
                                 "frequency_hz": qpo_fit.params.get("f0")},
                  "comparison": {"fap": fap, "delta_bic": summary["delta_bic"]}},
        "artifacts": art, "warnings": warnings,
    }


def stats_norm_isf(p):
    from scipy import stats
    return float(stats.norm.isf(max(p, 1e-300) / 2.0))


def main():
    from Tools.common import run_main
    run_main("vmd4qpo", run, description=__doc__, version="upstream b38e16f + adapter")


if __name__ == "__main__":
    main()
