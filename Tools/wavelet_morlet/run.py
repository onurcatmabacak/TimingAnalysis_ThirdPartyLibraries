"""Morlet continuous wavelet transform with a red-noise Monte Carlo null."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import stats

from Tools import common
from pipeline import statistics


def _scales_for(freqs, dt, wavelet="cmor1.5-1.0"):
    import pywt
    cf = float(pywt.central_frequency(wavelet))
    return cf / (np.asarray(freqs, float) * dt)


def run(lc, meta, cfg, warnings):
    import pywt

    t, y = lc.time, lc.rate
    dt = lc.dt
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    # A wavelet wider than ~1/8 of the series is not a localised feature and is
    # also catastrophically slow in the convolution backend.
    fmin = max(fmin, 8.0 / lc.duration)
    wavelet = cfg.get("wavelet", "cmor1.5-1.0")
    n_freq = int(cfg.get("n_frequencies", 80))
    freqs = np.geomspace(fmin, fmax, n_freq)
    scales = _scales_for(freqs, dt, wavelet)
    coef, _ = pywt.cwt(y - np.mean(y), scales, wavelet, sampling_period=dt, method="fft")
    # Scale-normalised power: equalises the white-noise expectation across scales.
    power = np.abs(coef) ** 2 / scales[:, None]
    global_power = power.mean(axis=1)
    # Normalise by the median global spectrum so the statistic is scale-free.
    baseline = float(np.median(global_power)) or 1.0
    snr = global_power / baseline
    best = int(np.argmax(snr))
    f_best = float(freqs[best])
    p_best = float(snr[best])

    n_boot = int(cfg.get("n_bootstrap", 50))
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    null_model = cfg.get("null_model", "smooth_psd")

    # Null: a smooth continuum fitted to the global spectrum *excluding* the
    # peak.  Phase-randomising the data itself would preserve the QPO power and
    # therefore cannot test for the QPO.
    # Fit the continuum *outside* the line: a broad QPO contaminates a global
    # percentile cut and makes the null too strong.
    near_peak = np.abs(np.log10(freqs) - np.log10(freqs[best])) < 0.15
    mask = (global_power < np.percentile(global_power, 90)) & (~near_peak)
    if mask.sum() < 5:
        mask = ~near_peak
    if mask.sum() < 5:
        mask = np.ones_like(global_power, dtype=bool)
    cont = np.polyfit(np.log10(freqs[mask]), np.log10(np.maximum(global_power[mask], 1e-30)), 1)
    continuum = 10 ** (cont[1]) * freqs ** cont[0]

    t_ds, y_ds, _ = common.segment((t, y), int(cfg.get("max_mc_points", 40000)))
    dt_ds = float(np.median(np.diff(t_ds)))
    sc_ds = _scales_for(freqs, dt_ds, wavelet)
    n_ds = y_ds.size
    fft_f = np.fft.rfftfreq(n_ds, dt_ds)
    psd_i = np.interp(fft_f, freqs, continuum, left=continuum[0], right=continuum[-1])
    df_i = fft_f[1] - fft_f[0]
    maxima = []
    near_peak_f = np.abs(np.log10(freqs) - np.log10(f_best)) < 0.10
    for _ in range(n_boot):
        if null_model == "phase":
            yb = statistics.phase_randomize_uneven(t_ds, y_ds, rng)
        else:
            amp = np.sqrt(np.maximum(psd_i * df_i * n_ds ** 2 / 2.0, 0.0))
            ph = rng.uniform(0, 2 * np.pi, amp.size)
            ph[0] = 0.0
            if n_ds % 2 == 0:
                ph[-1] = 0.0
            yb = np.fft.irfft(amp * np.exp(1j * ph), n=n_ds)
        cb, _ = pywt.cwt(yb - yb.mean(), sc_ds, wavelet, sampling_period=dt_ds, method="fft")
        gb = (np.abs(cb) ** 2 / sc_ds[:, None]).mean(axis=1)
        gb = gb / max(np.median(gb), 1e-30)
        maxima.append(float(gb[near_peak_f].max()))
    p_local, _ = statistics.fap_from_surrogates(p_best, np.asarray(maxima))
    # Local test at the candidate frequency, then a trials penalty over the
    # independent frequency bands actually searched.
    n_eff = max(1, freqs.size // 2)
    fap = float(1.0 - (1.0 - p_local) ** n_eff) if np.isfinite(p_local) else float("nan")
    if n_boot == 0:
        fap = float("nan")
    sigma = float(stats.norm.isf(max(fap, 1e-300) / 2.0)) if fap < 1 else 0.0

    out = Path(cfg["_out"])
    art = {
        "global_spectrum": common.save_series(out, "wavelet_global",
                                              {"frequency_hz": freqs, "power": global_power,
                                               "snr": snr}),
    }
    np.savez(out / "wavelet_map.npz", freq=freqs, time=t, power=power.astype(np.float32))
    art["map"] = "wavelet_map.npz"
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.4, 4.4), dpi=140)
            im = ax.pcolormesh(t, freqs, power, shading="auto", cmap="magma")
            ax.set_yscale("log")
            ax.axhline(f_best, color="#38bdf8", lw=0.8, ls="--")
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("Frequency [Hz]")
            fig.colorbar(im, ax=ax, label="Wavelet power")
            fig.tight_layout()
            fig.savefig(out / "wavelet_map.png")
            plt.close(fig)
            art["figure"] = "wavelet_map.png"
        except Exception:
            warnings.append("wavelet figure could not be rendered")

    detected = bool(sigma >= 3.0)
    return {
        "method": {"name": "Morlet continuous wavelet transform (PyWavelets)",
                   "wavelet": wavelet,
                   "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": n_freq},
                   "null_model": null_model,
                   "significance": "local Monte Carlo against a smooth-PSD null, with a trials penalty"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f_best, "frequency_err_hz": None,
                         "period_s": float(1 / f_best), "power": p_best,
                         "significance_sigma": sigma, "log10_fap": float(np.log10(max(fap, 1e-300))),
                         "significance_method": "Monte Carlo (phase randomisation)",
                         "delta_bic": None, "detected": detected,
                         "quality_factor": None, "rms_fraction": None},
                "candidates": [{"frequency_hz": f_best, "power": p_best}]},
        "model": {"null": {"name": "stationary noise (phase-randomised)"},
                  "alternative": {"name": "wavelet-localised oscillation"},
                  "comparison": {"fap": fap, "delta_bic": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("wavelet_morlet", run, description=__doc__, version=common.package_version("PyWavelets"))


if __name__ == "__main__":
    main()
