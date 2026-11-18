"""Empirical Mode Decomposition + Hilbert-Huang transform for non-stationary QPOs."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import signal, stats

from Tools import common
from pipeline import statistics


def _downsample(t, y, max_points):
    """Contiguous segment: never decimate below the Nyquist of the QPO band."""
    if y.size <= max_points:
        return t, y, 1
    t2, y2, _ = common.segment((t, y), max_points)
    return t2, y2, 1


def _imf_stats(imfs, dt, fmin, fmax):
    rows = []
    for i, imf in enumerate(imfs):
        if np.allclose(imf, 0):
            continue
        analytic = signal.hilbert(imf)
        amp = np.abs(analytic)
        phase = np.unwrap(np.angle(analytic))
        ifreq = np.gradient(phase) / (2 * np.pi * dt)
        good = np.isfinite(ifreq) & (ifreq >= fmin) & (ifreq <= fmax)
        w = amp[good] ** 2
        f_med = float(np.average(ifreq[good], weights=w)) if good.sum() > 3 and w.sum() > 0 else float("nan")
        spec = np.abs(np.fft.rfft(imf - np.mean(imf))) ** 2
        concentration = float(spec.max() / max(spec.sum(), 1e-30))
        spec_freq = np.fft.rfftfreq(imf.size, dt)
        band = (spec_freq >= fmin) & (spec_freq <= fmax)
        # The mean instantaneous frequency is biased by mode mixing and noise.
        # The FFT peak of the selected IMF is the robust frequency estimate;
        # keep the Hilbert mean as a diagnostic.
        f_fft = float(spec_freq[band][np.argmax(spec[band])]) if band.any() else float("nan")
        band_power = float(spec[band].sum() / max(spec.sum(), 1e-30))
        rows.append({"imf": i, "variance": float(np.var(imf)), "freq_hz": f_fft,
                     "freq_if_mean": f_med,
                     "band_fraction": float(good.mean()),
                     "concentration": concentration,
                     "band_power": band_power})
    return rows


def run(lc, meta, cfg, warnings):
    from PyEMD import EEMD

    t, y, stride = _downsample(lc.time, lc.rate, int(cfg.get("max_points", 4000)))
    dt = float(np.median(np.diff(t)))
    if y.size < lc.rate.size:
        warnings.append(f"EEMD used a {y.size}-point segment of {lc.rate.size}")
    y = y - np.mean(y)
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    trials = int(cfg.get("trials", 20))
    seed = int(cfg.get("seed", 42))
    np.random.seed(seed)
    eemd = EEMD(trials=trials, noise_width=float(cfg.get("noise_width", 0.2)), parallel=False)
    eemd.random = np.random.RandomState(seed)
    imfs = eemd.eemd(y, max_imf=int(cfg.get("max_imf", 8)))
    rows = _imf_stats(imfs, dt, fmin, fmax)
    if not rows:
        raise ValueError("EEMD produced no usable modes")
    # Rank by power inside the searched band, not raw variance: a low-frequency
    # trend dominates the variance and is not the QPO.  If the manifest names an
    # expected frequency, prefer a mode near it (narrow-QPO follow-up).
    target = float(cfg.get("frequency_hz") or meta.get("expected_qpo_hz") or 0)
    if target:
        tol = max(0.15 * target, 2.0 / max(t[-1] - t[0], 1e-6))
        near = [r for r in rows if np.isfinite(r["freq_hz"]) and
                abs(r["freq_hz"] - target) <= tol]
        if near:
            best = max(near, key=lambda r: r["band_power"] * np.sqrt(max(r["variance"], 0.0)))
            warnings.append(f"expected-frequency mode selected near {target:.4g} Hz")
        else:
            best = max(rows, key=lambda r: (r["band_power"] * np.sqrt(max(r["variance"], 0.0))
                                            if np.isfinite(r["freq_hz"]) else -1))
    else:
        best = max(rows, key=lambda r: (r["band_power"] * np.sqrt(max(r["variance"], 0.0))
                                        if np.isfinite(r["freq_hz"]) else -1))

    # Monte Carlo null: phase-randomised surrogates, same EEMD settings.
    n_boot = int(cfg.get("n_bootstrap", 10))
    maxima = []
    rng = np.random.default_rng(seed)
    f0_guess = float(best["freq_hz"]) if np.isfinite(best["freq_hz"]) else 0.0
    n = y.size
    fft_f = np.fft.rfftfreq(n, dt)
    df = fft_f[1] - fft_f[0]
    psd_data = 2.0 * np.abs(np.fft.rfft(y - y.mean())) ** 2 / n ** 2 / df
    band_fft = (fft_f > 0.6 * f0_guess) & (fft_f < 1.6 * f0_guess) if f0_guess else np.zeros_like(fft_f, bool)
    smooth = (fft_f > 0) & (~band_fft)
    if smooth.sum() >= 8:
        coef = np.polyfit(np.log10(fft_f[smooth]), np.log10(np.maximum(psd_data[smooth], 1e-30)), 1)
    else:
        coef = np.polyfit(np.log10(fft_f[1:]), np.log10(np.maximum(psd_data[1:], 1e-30)), 1)
    psd_i = 10 ** np.polyval(coef, np.log10(np.maximum(fft_f, fft_f[1])))
    psd_i[0] = 0.0
    for i in range(n_boot):
        # Smooth-continuum surrogate: preserve the red noise but remove the QPO.
        amp = np.sqrt(np.maximum(psd_i * df * n ** 2 / 2.0, 0.0))
        ph = rng.uniform(0, 2 * np.pi, amp.size)
        ph[0] = 0.0
        if n % 2 == 0:
            ph[-1] = 0.0
        yb = np.fft.irfft(amp * np.exp(1j * ph), n=n)
        eemd_b = EEMD(trials=max(6, trials // 3), noise_width=0.2, parallel=False)
        eemd_b.random = np.random.RandomState(seed + 1 + i)
        imf_b = eemd_b.eemd(yb, max_imf=6)
        rb = _imf_stats(imf_b, dt, fmin, fmax)
        close = [r["variance"] for r in rb
                 if np.isfinite(r["freq_hz"]) and f0_guess and abs(r["freq_hz"] - f0_guess) <= 0.1 * f0_guess]
        maxima.append(max(close or [0.0]))
    fap, _ = statistics.fap_from_surrogates(best["variance"], maxima)
    sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if fap < 1 else 0.0

    f0 = best["freq_hz"] if np.isfinite(best["freq_hz"]) else float("nan")
    detected = bool(sigma >= 3.0 and np.isfinite(f0))
    out = Path(cfg["_out"])
    art = {"imf_summary": common.save_series(out, "imf_summary", {
        "imf": [r["imf"] for r in rows],
        "variance": [r["variance"] for r in rows],
        "frequency_hz": [r["freq_hz"] for r in rows],
        "band_fraction": [r["band_fraction"] for r in rows],
        "concentration": [r["concentration"] for r in rows],
        "band_power": [r["band_power"] for r in rows],
    })}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(min(len(imfs), 6), 1, figsize=(7.2, 1.4 * min(len(imfs), 6)), dpi=130, sharex=True)
            for i, ax in enumerate(np.atleast_1d(axes)):
                if i < len(imfs):
                    ax.plot(t, imfs[i], lw=0.6, color="#334155")
                    ax.set_ylabel(f"IMF {i}", fontsize=8)
            ax.set_xlabel("Time [s]")
            fig.tight_layout()
            fig.savefig(out / "imfs.png")
            plt.close(fig)
            art["figure"] = "imfs.png"
        except Exception:
            warnings.append("IMF figure could not be rendered")
    return {
        "method": {"name": "EEMD + Hilbert-Huang transform (PyEMD)",
                   "trials": trials, "n_imfs": int(len(imfs)),
                   "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax},
                   "significance": "phase-randomised Monte Carlo on IMF variance"},
        "qpo": {"detected": detected, "n_candidates": len(rows),
                "best": {"frequency_hz": float(f0), "frequency_err_hz": None,
                         "period_s": float(1 / f0) if np.isfinite(f0) and f0 else None,
                         "power": best["variance"], "significance_sigma": sigma,
                         "log10_fap": float(np.log10(max(fap, 1e-300))),
                         "significance_method": "Monte Carlo (IMF variance)",
                         "delta_bic": None, "detected": detected,
                         "quality_factor": None, "rms_fraction": None,
                         "imf_index": best["imf"]},
                "candidates": [{"frequency_hz": r["freq_hz"], "variance": r["variance"],
                                "concentration": r["concentration"],
                                "band_power": r["band_power"]} for r in rows]},
        "model": {"null": {"name": "phase-randomised surrogate"},
                  "alternative": {"name": "intrinsic mode with stable frequency"},
                  "comparison": {"fap": fap, "delta_bic": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("emd_hht", run, description=__doc__, version=common.package_version("EMD-signal"))


if __name__ == "__main__":
    main()
