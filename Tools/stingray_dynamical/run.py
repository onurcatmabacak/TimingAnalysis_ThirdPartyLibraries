"""Stingray dynamical power spectrum: a transient QPO in time and frequency."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from Tools import common
from pipeline import statistics


def cell_sigma(z: float) -> float:
    """One-sided Gaussian-equivalent sigma of a dynamical-PDS cell z-score.

    The cell statistic is an exponential tail ``p = exp(-z)`` (one-sided, no
    extra factor of two); the returned sigma is ``statistics.sigma_from_p(p)``.
    """
    z = float(z)
    if not np.isfinite(z) or z <= 0:
        return 0.0
    return statistics.sigma_from_p(np.exp(-z))


def run(lc, meta, cfg, warnings):
    from stingray import DynamicalPowerspectrum, Lightcurve

    if not lc.regular:
        raise ValueError("stingray_dynamical requires regular sampling")
    counts = lc.counts()
    dt = lc.dt
    seg = float(cfg.get("segment_size_s") or max(16 * dt, lc.duration / 12.0))
    sample = float(cfg.get("sample_time_s") or seg / 4.0)
    s_lc = Lightcurve(lc.time, counts, dt=dt)
    dp = DynamicalPowerspectrum(lc=s_lc, segment_size=seg, sample_time=sample, norm="frac")
    power = np.asarray(dp.dyn_ps, float)          # (nfreq, ntime)
    freq = np.asarray(dp.freq, float)
    times = np.asarray(dp.time, float)
    if power.ndim != 2 or power.size == 0:
        raise ValueError("empty dynamical power spectrum")

    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    i_f, i_t = np.unravel_index(np.argmax(power), power.shape)
    f_peak = float(freq[i_f])

    # Track the peak near f_peak in each time slice.
    band = np.abs(freq - f_peak) <= max(0.1 * f_peak, 2 * (freq[1] - freq[0]))
    track_f, track_p = [], []
    for j in range(power.shape[1]):
        col = power[:, j]
        sub = np.where(band)[0]
        if sub.size == 0:
            continue
        k = sub[np.argmax(col[sub])]
        if col[k] > 2 * np.median(col):
            track_f.append(freq[k])
            track_p.append(col[k])
    med = float(np.median(power))
    mad = float(np.median(np.abs(power - med))) or 1.0
    z = (float(power[i_f, i_t]) - med) / (1.4826 * mad)
    sigma = cell_sigma(z)
    coherent = float(len(track_f)) / max(power.shape[1], 1)
    f_mean = float(np.average(track_f, weights=track_p)) if track_f else f_peak
    detected = bool(sigma >= 3.0 and coherent >= 0.4)

    out = Path(cfg["_out"])
    art = {}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=140)
            im = ax.pcolormesh(times, freq, power, shading="auto", cmap="magma")
            ax.set_yscale("log")
            ax.axhline(f_peak, color="#38bdf8", lw=0.8, ls="--")
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("Frequency [Hz]")
            fig.colorbar(im, ax=ax, label="Fractional rms power")
            fig.tight_layout()
            fig.savefig(out / "dynamical.png")
            plt.close(fig)
            art["figure"] = "dynamical.png"
        except Exception:
            warnings.append("dynamical figure could not be rendered")
    np.savez(out / "dynamical.npz", freq=freq, time=times, power=power)
    art["matrix"] = "dynamical.npz"

    qpo = {
        "detected": detected, "n_candidates": 1,
        "best": {
            "frequency_hz": f_mean, "frequency_err_hz": float(cfg.get("frequency_error_hz", 0.0)) or None,
            "period_s": float(1 / f_mean) if f_mean else None,
            "significance_sigma": sigma, "log10_fap": None,
            "significance_method": "cell z-score vs median/MAD (descriptive)",
            "quality_factor": None, "rms_fraction": None, "delta_bic": None,
            "detected": detected,
            "time_of_max_s": float(times[i_t]),
            "coherent_fraction": coherent,
        },
        "candidates": [{"frequency_hz": f_peak, "power": float(power[i_f, i_t]),
                        "time_s": float(times[i_t])}],
    }
    return {
        "method": {"name": "Stingray DynamicalPowerspectrum", "normalization": "fractional rms",
                   "segment_size_s": seg, "sample_time_s": sample,
                   "n_time_bins": int(power.shape[1]), "n_freq_bins": int(power.shape[0])},
        "qpo": qpo,
        "model": {"null": {"name": "stationary red noise", "median_power": med},
                  "alternative": {"name": "transient Lorentzian"},
                  "comparison": {"delta_bic": None,
                                 "note": "dynamical PDS is a diagnostic, not a significance test"}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("stingray_dynamical", run, description=__doc__,
             version=common.package_version("stingray"))


if __name__ == "__main__":
    main()
