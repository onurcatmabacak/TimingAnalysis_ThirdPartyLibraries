"""Phase-resolved QPO analysis from an event list.

Given an event list and a QPO frequency, fold the events into phase bins in two
energy bands, fit the fundamental, and measure the phase-resolved count rates,
hardness ratio and soft/hard phase lag.  This is the first spectral-timing
layer of the repository; the frequency must come from a detection or an
expectation, it is not searched here.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import stats

from Tools import common
from pipeline import missions
from pipeline import statistics


def _read_events(path: Path):
    with fits.open(path, memmap=True) as hdul:
        ev = next((h for h in hdul if h.name.upper() in ("EVENTS", "EVENT")), None)
        if ev is None or ev.data is None:
            raise ValueError(f"{path}: no EVENTS extension")
        names = ev.columns.names
        time = np.asarray(ev.data["TIME"], float)
        if "PI" not in names:
            raise ValueError(f"{path}: EVENTS has no PI column")
        pi = np.asarray(ev.data["PI"], float)
        gtis = []
        if "GTI" in [h.name for h in hdul]:
            g = hdul["GTI"].data
            gtis = [(float(a), float(b)) for a, b in zip(g["START"], g["STOP"])]
    return time, pi, gtis


def phase_bin_exposure(gtis, f0, n_bins, t0):
    """Exposure per phase bin from the GTI overlap, not ``GTI / n_bins``.

    A phase bin can be partially covered by a GTI; for short or gappy
    observations the difference biases the phase-resolved rates.
    """
    exposure = np.zeros(int(n_bins), float)
    if not gtis:
        return exposure
    period = 1.0 / float(f0)
    for a, b in gtis:
        if b <= a:
            continue
        k0 = int(np.floor((a - t0) / period))
        k1 = int(np.ceil((b - t0) / period))
        for k in range(k0, k1 + 1):
            seg_a = max(a, t0 + k * period)
            seg_b = min(b, t0 + (k + 1) * period)
            if seg_b <= seg_a:
                continue
            p_a = (seg_a - (t0 + k * period)) / period * n_bins
            p_b = (seg_b - (t0 + k * period)) / period * n_bins
            lo, hi = int(np.floor(p_a)), int(np.ceil(p_b))
            for j in range(lo, hi):
                overlap = min(p_b, j + 1.0) - max(p_a, float(j))
                if overlap > 0:
                    exposure[j % int(n_bins)] += overlap * period / n_bins
    return exposure


def _fit_phase(phase, values, errors):
    X = np.column_stack([np.ones_like(phase), np.cos(2 * np.pi * phase), np.sin(2 * np.pi * phase)])
    w = 1.0 / np.maximum(errors, 1e-12) ** 2
    A = X.T @ (w[:, None] * X)
    b = X.T @ (w * values)
    coef = np.linalg.solve(A, b)
    model = X @ coef
    chi2 = float(np.sum(w * (values - model) ** 2))
    amp = float(np.hypot(coef[1], coef[2]))
    phase_rad = float(np.arctan2(-coef[2], coef[1]))
    return {"offset": float(coef[0]), "amplitude": amp,
            "phase_rad": phase_rad, "chi2": chi2, "model": model}


def run(lc, meta, cfg, warnings):
    raw = meta.get("raw_events")
    if not raw:
        raise ValueError("phase_resolved needs an event list; this source has only a light curve")
    path = common.ROOT / raw
    if not path.exists():
        raise FileNotFoundError(f"raw event list not found: {path}")
    time, pi, gtis = _read_events(path)
    mission = cfg.get("mission") or meta.get("mission")
    scale = float(cfg.get("pi_scale_kev") or meta.get("pi_scale_kev") or missions.pi_scale_kev(mission) or 0)
    if scale <= 0:
        raise ValueError("no PI calibration: set ingest.mission or pi_scale_kev")
    energy = pi * scale
    f0 = float(cfg.get("frequency_hz") or meta.get("expected_qpo_hz") or 0)
    if f0 <= 0:
        raise ValueError("phase_resolved needs frequency_hz or expected_qpo_hz")
    t0 = float(time.min())
    if gtis:
        exposure = float(sum(b - a for a, b in gtis))
    else:
        exposure = float(time.max() - time.min())
    n_bins = int(cfg.get("n_bins", 8))
    phase = ((time - t0) * f0) % 1.0
    bin_idx = np.clip((phase * n_bins).astype(int), 0, n_bins - 1)
    centers = (np.arange(n_bins) + 0.5) / n_bins
    dt_bin = phase_bin_exposure(gtis, f0, n_bins, t0) if gtis else np.full(n_bins, exposure / n_bins)
    dt_bin = np.maximum(dt_bin, 1e-9)
    soft_lo, soft_hi = cfg.get("soft_kev", [0.5, 2.0])
    hard_lo, hard_hi = cfg.get("hard_kev", [2.0, 10.0])
    soft = (energy >= soft_lo) & (energy <= soft_hi)
    hard = (energy >= hard_lo) & (energy <= hard_hi)
    if soft.sum() < 100 or hard.sum() < 100:
        raise ValueError("too few events in the soft or hard band")

    def phase_rates(mask):
        counts = np.bincount(bin_idx[mask], minlength=n_bins).astype(float)
        rate = counts / dt_bin
        err = np.sqrt(np.maximum(counts, 1.0)) / dt_bin
        return counts, rate, err

    counts_s, soft_rate, soft_err = phase_rates(soft)
    counts_h, hard_rate, hard_err = phase_rates(hard)
    soft_fit = _fit_phase(centers, soft_rate, soft_err)
    hard_fit = _fit_phase(centers, hard_rate, hard_err)
    # constant-model chi-square for the soft band
    w = 1.0 / soft_err ** 2
    mean_rate = float(np.average(soft_rate, weights=w))
    chi2_const = float(np.sum(w * (soft_rate - mean_rate) ** 2))
    dchi2 = max(chi2_const - soft_fit["chi2"], 0.0)
    p = float(stats.chi2.sf(dchi2, 2))
    sigma = statistics.sigma_from_p(p) if p < 1 else 0.0
    soft_rms = float(soft_fit["amplitude"] / (np.sqrt(2) * max(np.mean(soft_rate), 1e-12)))
    hard_rms = float(hard_fit["amplitude"] / (np.sqrt(2) * max(np.mean(hard_rate), 1e-12)))
    # phase_rad is the negative of the peak phase (see _fit_phase), so flip it:
    # positive lag means the hard band peaks after the soft band.
    lag_rad = float(-np.angle(np.exp(1j * (hard_fit["phase_rad"] - soft_fit["phase_rad"]))))
    lag_cycles = lag_rad / (2 * np.pi)
    hardness = (hard_rate - soft_rate) / np.maximum(hard_rate + soft_rate, 1e-12)
    hardness_err = np.sqrt(
        (2 * soft_rate * hard_err) ** 2 + (2 * hard_rate * soft_err) ** 2
    ) / np.maximum(hard_rate + soft_rate, 1e-12) ** 2
    hard_fit_h = _fit_phase(centers, hardness, np.maximum(hardness_err, 1e-6))

    out = Path(cfg["_out"])
    payload = {
        "frequency_hz": f0, "n_bins": n_bins, "exposure_s": exposure,
        "soft_kev": [soft_lo, soft_hi], "hard_kev": [hard_lo, hard_hi],
        "phase": centers.tolist(), "exposure_per_bin_s": dt_bin.tolist(),
        "soft_counts": counts_s.tolist(), "soft_rate": soft_rate.tolist(),
        "soft_err": soft_err.tolist(), "hard_counts": counts_h.tolist(),
        "hard_rate": hard_rate.tolist(), "hard_err": hard_err.tolist(),
        "hardness": hardness.tolist(), "hardness_err": hardness_err.tolist(),
        "soft_rms": soft_rms, "hard_rms": hard_rms,
        "soft_phase_rad": soft_fit["phase_rad"], "hard_phase_rad": hard_fit["phase_rad"],
        "lag_cycles": lag_cycles, "lag_deg": float(np.degrees(lag_rad)),
        "soft_sigma": sigma, "soft_delta_chi2": dchi2,
        "hardness_amplitude": hard_fit_h["amplitude"],
        "hardness_phase_rad": hard_fit_h["phase_rad"],
    }
    (out / "phase_resolved.json").write_text(json.dumps(payload, indent=2) + "\n")
    art = {"phase_resolved": "phase_resolved.json"}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.0, 5.8), dpi=140, sharex=True)
            ax.errorbar(centers, soft_rate, yerr=soft_err, fmt="o", ms=3, color="#0ea5e9", label=f"soft {soft_lo}-{soft_hi} keV")
            ax.errorbar(centers, hard_rate, yerr=hard_err, fmt="s", ms=3, color="#f97316", label=f"hard {hard_lo}-{hard_hi} keV")
            ax.plot(centers, soft_fit["model"], color="#0ea5e9", lw=1)
            ax.plot(centers, hard_fit["model"], color="#f97316", lw=1)
            ax.set_ylabel("count rate [s$^{-1}$]")
            ax.legend(fontsize=7)
            ax2.errorbar(centers, hardness, yerr=hardness_err, fmt="o", ms=3, color="#334155")
            ax2.plot(centers, hard_fit_h["model"], color="#334155", lw=1)
            ax2.set_xlabel("QPO phase")
            ax2.set_ylabel("hardness")
            fig.tight_layout()
            fig.savefig(out / "phase_resolved.png")
            plt.close(fig)
            art["figure"] = "phase_resolved.png"
        except Exception:
            warnings.append("phase figure could not be rendered")
    detected = bool(sigma >= 3.0)
    return {
        "method": {
            "name": "phase-resolved event folding", "family": "phase",
            "frequency_hz": f0, "n_bins": n_bins,
            "soft_kev": [soft_lo, soft_hi], "hard_kev": [hard_lo, hard_hi],
            "significance": "chi-square sinusoid vs constant in the soft band",
        },
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f0, "frequency_err_hz": None,
                         "period_s": 1.0 / f0, "rms_fraction": soft_rms,
                         "rms_err": None, "significance_sigma": sigma,
                         "significance_method": "chi-square (2 dof)",
                         "delta_bic": None, "detected": detected},
                "candidates": [{"frequency_hz": f0, "soft_rms": soft_rms,
                                "hard_rms": hard_rms, "lag_deg": float(np.degrees(lag_rad))}]},
        "model": {"phase": payload, "comparison": {"soft_delta_chi2": dchi2,
                                                    "soft_sigma": sigma,
                                                    "hardness_amplitude": hard_fit_h["amplitude"]}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("phase_resolved", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
