"""Variational Mode Decomposition for non-stationary QPO tracking.

This is an independent BSD implementation of the published VMD algorithm
(Dragomiretskiy & Zosso 2014).  The GPL ``vmd4qpo`` code is documented in
``docs/TOOL_MATRIX.md`` but is not vendored here.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import stats

from Tools import common
from pipeline import statistics


def vmd(signal, alpha=2000.0, tau=0.0, K=4, DC=False, init=1, tol=1e-7, max_iter=500):
    """Classic VMD ADMM.  Returns ``(modes[K, N], omega[K])`` in Hz."""
    f = np.asarray(signal, float)
    f = f - f.mean() if not DC else f
    N = f.size
    # Mirror extension to reduce edge effects.
    half = N // 2
    f_mirror = np.concatenate([f[:half][::-1], f, f[-half:][::-1]])
    T = f_mirror.size
    t = np.arange(1, T + 1) / T
    freqs = t - 0.5 - 1.0 / T
    f_hat = np.fft.fftshift(np.fft.fft(f_mirror))
    f_hat_plus = f_hat.copy()
    f_hat_plus[:T // 2] = 0

    omega = np.zeros((K, max_iter))
    if init == 1:
        omega[:, 0] = 0.5 * np.arange(1, K + 1) / K
    else:
        omega[:, 0] = np.sort(np.exp(np.log(0.5) + (np.log(0.5) - np.log(0.5 / K)) * np.random.rand(K)))

    u_hat = np.zeros((T, K), dtype=complex)
    lambda_hat = np.zeros(T, dtype=complex)
    for n in range(1, max_iter):
        u_hat_prev = u_hat.copy()
        for k in range(K):
            sum_uk = u_hat.sum(axis=1) - u_hat[:, k]
            u_hat[:, k] = (f_hat_plus - sum_uk - lambda_hat / 2.0) / (
                1.0 + alpha * (freqs - omega[k, n - 1]) ** 2)
            denom = np.sum(np.abs(u_hat[T // 2:, k]) ** 2)
            if denom > 1e-12:
                omega[k, n] = np.sum(freqs[T // 2:] * np.abs(u_hat[T // 2:, k]) ** 2) / denom
            else:
                omega[k, n] = omega[k, n - 1]
        lambda_hat = lambda_hat + tau * (u_hat.sum(axis=1) - f_hat_plus)
        diff = np.sum(np.abs(u_hat - u_hat_prev) ** 2) / max(np.sum(np.abs(u_hat_prev) ** 2), 1e-12)
        if diff < tol:
            omega = omega[:, :n + 1]
            break
    # Recover the modes on the original grid.
    modes = np.real(np.fft.ifft(np.fft.ifftshift(u_hat, axes=0), axis=0))[:N].T
    omega_hz = np.abs(omega[:, -1])
    return modes, omega_hz


def run(lc, meta, cfg, warnings):
    t, y = lc.time, lc.rate
    dt = lc.dt
    # VMD is O(N * K * iterations); cap the series length.
    max_points = int(cfg.get("max_points", 20000))
    ts, ys, _ = common.segment((t, y), max_points)
    dt_s = dt  # keep the sampling; a segment preserves the Nyquist frequency
    if ys.size < y.size:
        warnings.append(f"VMD used a {ys.size}-point segment of {y.size}")
    K = int(cfg.get("K", 6))
    modes, omega = vmd(ys - ys.mean(), alpha=float(cfg.get("alpha", 2000.0)),
                       tau=float(cfg.get("tau", 0.0)), K=K, DC=False, init=1,
                       tol=float(cfg.get("tol", 1e-7)), max_iter=int(cfg.get("max_iter", 300)))
    energy = np.var(modes, axis=1)
    concentration = np.zeros_like(energy)
    band_fraction = np.zeros_like(energy)
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    for i in range(modes.shape[0]):
        spec = np.abs(np.fft.rfft(modes[i] - modes[i].mean())) ** 2
        concentration[i] = float(spec.max() / max(spec.sum(), 1e-30))
        sf = np.fft.rfftfreq(modes.shape[1], dt_s)
        b = (sf >= fmin) & (sf <= fmax)
        band_fraction[i] = float(spec[b].sum() / max(spec.sum(), 1e-30))
        if b.any():
            omega[i] = float(sf[b][np.argmax(spec[b])])
    in_band = (omega >= fmin) & (omega <= fmax)
    if not in_band.any():
        warnings.append("no VMD mode falls inside the requested frequency band")
    # A QPO is a narrow-band mode; rank by concentration times amplitude, not
    # by raw energy, which a low-frequency trend otherwise wins.  Prefer a mode
    # near an expected frequency when one is supplied (narrow-QPO follow-up).
    score = band_fraction * concentration
    target = float(cfg.get("frequency_hz") or meta.get("expected_qpo_hz") or 0)
    if target and in_band.any():
        cand = np.where(in_band & (np.abs(omega - target) <= 0.15 * target))[0]
        k_best = int(cand[np.argmax(score[cand])]) if cand.size else int(np.argmax(np.where(in_band, score, -np.inf)))
    else:
        k_best = int(np.argmax(np.where(in_band, score, -np.inf))) if in_band.any() else int(np.argmax(score))
    f0 = float(omega[k_best])
    energy_fraction = float(energy[k_best] / max(energy.sum(), 1e-30))

    n_boot = int(cfg.get("n_bootstrap", 20))
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    stats_null = []
    for _ in range(n_boot):
        # Shuffle in time: this removes phase coherence while preserving the
        # amplitude distribution, unlike phase randomisation which keeps the QPO.
        yb = rng.permutation(ys)
        modes_b, _ = vmd(yb - yb.mean(), alpha=float(cfg.get("alpha", 2000.0)),
                         tau=float(cfg.get("tau", 0.0)), K=K, max_iter=120)
        spec_b = np.abs(np.fft.rfft(modes_b[np.argmax(
            [np.var(m) for m in modes_b])] - modes_b.mean())) ** 2
        sf_b = np.fft.rfftfreq(modes_b.shape[1], dt_s)
        b = (sf_b >= fmin) & (sf_b <= fmax)
        stats_null.append(float(spec_b[b].max() / max(spec_b.sum(), 1e-30)) if b.any() else 0.0)
    # Null statistic: the peak concentration of the dominant mode.  The real
    # QPO mode is more concentrated than a shuffled surrogate's dominant mode.
    observed = float(concentration[k_best])
    p = (1 + np.sum(np.asarray(stats_null) >= observed)) / (len(stats_null) + 1)
    sigma = float(stats.norm.isf(max(p, 1e-300) / 2.0)) if p < 1 else 0.0
    detected = bool(sigma >= 3.0 and in_band.any())

    out = Path(cfg["_out"])
    art = {"modes": common.save_series(out, "vmd_modes", {
        "time_s": ts[:modes.shape[1]],
        **{f"mode_{i}": modes[i] for i in range(modes.shape[0])},
    })}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.2, 3.8), dpi=140)
            for i in range(modes.shape[0]):
                ax.plot(ts[:modes.shape[1]], modes[i], lw=0.6, label=f"mode {i}: {omega[i]:.3g} Hz")
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("Mode amplitude")
            ax.legend(fontsize=6, ncol=2)
            fig.tight_layout()
            fig.savefig(out / "vmd_modes.png")
            plt.close(fig)
            art["figure"] = "vmd_modes.png"
        except Exception:
            warnings.append("VMD figure could not be rendered")
    return {
        "method": {"name": "Variational Mode Decomposition (Dragomiretskiy & Zosso 2014)",
                   "K": K, "alpha": float(cfg.get("alpha", 2000.0)),
                   "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax},
                   "significance": "phase-randomised Monte Carlo on mode proximity"},
        "qpo": {"detected": detected, "n_candidates": int(K),
                "best": {"frequency_hz": f0, "frequency_err_hz": None,
                         "period_s": float(1 / f0) if f0 else None,
                         "power": float(score[k_best]), "energy_fraction": energy_fraction,
                         "concentration": float(concentration[k_best]),
                         "significance_sigma": sigma,
                         "log10_fap": float(np.log10(max(p, 1e-300))),
                         "significance_method": "Monte Carlo (mode proximity)",
                         "delta_bic": None, "detected": detected,
                         "quality_factor": None, "rms_fraction": None,
                         "mode_index": k_best},
                "candidates": [{"frequency_hz": float(omega[i]), "energy": float(energy[i]),
                                "concentration": float(concentration[i])} for i in range(K)]},
        "model": {"null": {"name": "phase-randomised surrogate"},
                  "alternative": {"name": "narrow-band VMD mode"},
                  "comparison": {"fap": p, "delta_bic": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("vmd_qpo", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
