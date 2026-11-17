"""Simulate light curves with a known QPO for injection/recovery tests.

The simulator is the referee of the whole repository: without a known injected
signal, "best fit" is only a popularity contest between codes.

Examples
--------
::

    # 10 ks, 0.1 s bins, 15 per cent rms QPO at 1.5 Hz, Q=8
    python pipeline/simulate.py --key SYNTH_QPO_X-ray --duration 10000 --dt 0.1 \
        --qpo-freq 1.5 --qpo-rms 0.15 --qpo-q 8 --red-rms 0.05

    # an unevenly sampled optical-like series with a 40 d period
    python pipeline/simulate.py --key SYNTH_OPTICAL --duration 4000 --n-points 800 \
        --sampling uneven --qpo-period-days 40 --qpo-rms 0.1
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
if __package__ in (None, ""):
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))

import argparse
import json
import math
from pathlib import Path

import numpy as np
from astropy.table import Table

from pipeline import io_layout


def _psd_model(freq, *, red_rms, beta, f_min, qpo_freq, qpo_rms, qpo_hwhm):
    f = np.asarray(freq, float)
    out = np.zeros_like(f)
    pos = f > 0
    if red_rms > 0 and pos.any():
        # Power law normalised so that its integral over the positive grid is rms^2.
        fp = f[pos]
        shape = (fp / f_min) ** (-beta)
        integral = np.trapz(shape, fp)
        out[pos] += (red_rms ** 2) * shape / max(integral, 1e-30)
    if qpo_rms > 0 and qpo_freq > 0:
        lor = 1.0 / (1.0 + ((f - qpo_freq) / qpo_hwhm) ** 2)
        integral = np.trapz(lor, f)
        out += (qpo_rms ** 2) * lor / max(integral, 1e-30)
    return out


def simulate(*, duration=10000.0, dt=0.1, mean_rate=100.0, red_rms=0.05, beta=1.5,
             qpo_freq=1.5, qpo_rms=0.15, qpo_q=8.0, sampling="regular", n_points=None,
             gap_fraction=0.0, seed=42, noise_seed=None, poisson=True):
    rng = np.random.default_rng(seed)
    # The signal phases use ``seed``; sampling and Poisson noise can use an
    # independent stream so two bands share a QPO but not the photon noise.
    rng_noise = rng if noise_seed is None else np.random.default_rng(noise_seed)
    n = max(64, int(round(duration / dt)))
    freq = np.fft.rfftfreq(n, d=dt)
    f_min = max(1.0 / duration, freq[1])
    qpo_hwhm = qpo_freq / (2.0 * qpo_q) if qpo_q else max(1.0 / duration, freq[1])
    psd = _psd_model(freq, red_rms=red_rms, beta=beta, f_min=f_min,
                     qpo_freq=qpo_freq, qpo_rms=qpo_rms, qpo_hwhm=qpo_hwhm)
    df = freq[1] - freq[0]
    if not np.all(np.isfinite(psd)):
        raise ValueError("PSD model is not finite; check red_rms/beta/qpo parameters")
    amp = np.sqrt(np.maximum(psd * df * n ** 2 / 2.0, 0.0))
    phase = rng.uniform(0, 2 * np.pi, amp.size)
    phase[0] = 0.0
    if n % 2 == 0:
        phase[-1] = 0.0
    signal = np.fft.irfft(amp * np.exp(1j * phase), n=n)
    rate = mean_rate * (1.0 + signal)

    t = np.arange(n) * dt
    if sampling == "uneven":
        m = int(n_points or max(64, n // 5))
        tu = np.sort(rng_noise.uniform(0, duration, m))
        rate_u = np.interp(tu, t, rate)
        t, rate = tu, rate_u
    elif gap_fraction > 0:
        keep = rng_noise.uniform(0, 1, n) > gap_fraction
        t, rate = t[keep], rate[keep]

    rate = np.clip(rate, 0.0, None)
    if poisson:
        counts = rng_noise.poisson(np.maximum(rate * dt, 0.0)).astype(float)
        rate_out = counts / dt
        error = np.sqrt(np.maximum(counts, 1.0)) / dt
    else:
        counts = rate * dt
        rate_out = rate
        error = mean_rate * np.sqrt(red_rms ** 2 + qpo_rms ** 2) * np.ones_like(rate)
    return {
        "time": np.asarray(t, float) - float(t[0]),
        "rate": np.asarray(rate_out, float),
        "error": np.asarray(error, float),
        "counts": np.asarray(counts, float),
        "truth": {
            "qpo_freq_hz": float(qpo_freq), "qpo_rms": float(qpo_rms),
            "qpo_q": float(qpo_q), "qpo_fwhm_hz": float(2 * qpo_hwhm),
            "red_rms": float(red_rms), "beta": float(beta),
            "mean_rate": float(mean_rate), "duration_s": float(duration),
            "dt_s": float(dt), "sampling": sampling, "seed": int(seed), "noise_seed": (int(noise_seed) if noise_seed is not None else int(seed)),
            "poisson": bool(poisson),
            "injected": bool(qpo_rms > 0),
        },
    }


def write_prepared(key: str, sim: dict, *, name=None, cls="bh_lmxb", band="X-ray",
                   instrument="synthetic", reference="pipeline/simulate.py",
                   overwrite=True) -> dict:
    out = io_layout.ensure_prepared(key, clean=True)
    table = Table()
    table["TIME"] = sim["time"]
    table["RATE"] = sim["rate"]
    table["ERROR"] = sim["error"]
    table["COUNTS"] = sim["counts"]
    table.meta["OBJECT"] = name or key
    table.meta["BAND"] = band
    table.meta["INSTRUME"] = instrument
    table.meta["TIMEDEL"] = sim["truth"]["dt_s"]
    table.write(out / "lightcurve.fits", overwrite=True)

    t = sim["time"]
    dt = np.diff(t)
    med = float(np.median(dt))
    baseline = float(t[-1] - t[0])
    reg = float(np.mean(np.abs(dt - med) <= 0.02 * med))
    product = {
        "key": key, "name": name or key, "class": cls, "band": band,
        "instrument": instrument, "reference": reference,
        "duration_s": baseline, "baseline_s": baseline, "n_points": int(t.size),
        "dt_median_s": med, "dt_min_s": float(dt.min()), "dt_max_s": float(dt.max()),
        "regular": bool(np.allclose(dt, med, rtol=0.02, atol=1e-9)),
        "regularity_fraction": reg, "gap_fraction": float(1 - reg),
        "f_min_hz": 1.0 / baseline, "f_max_hz": 0.5 / med,
        "time_resolution_hz": 1.0 / baseline,
        "rate_mean": float(np.mean(sim["rate"])), "rate_std": float(np.std(sim["rate"])),
        "fractional_rms": float(np.std(sim["rate"]) / np.mean(sim["rate"])),
        "counts_total": float(np.sum(sim["counts"])),
        "bin_time_s": med, "barycentric": False,
        "expected_qpo_hz": sim["truth"]["qpo_freq_hz"],
        "truth": sim["truth"],
        "prepared_fits": str((out / "lightcurve.fits").relative_to(io_layout.ROOT)),
        "synthetic": True,
        "warnings": [],
    }
    (out / "product.json").write_text(json.dumps(product, indent=2, sort_keys=True) + "\n")
    (out / "truth.json").write_text(json.dumps(sim["truth"], indent=2, sort_keys=True) + "\n")

    # A manifest keeps every downstream iterator source-aware.
    io_layout.write_source(key, {
        "key": key, "name": name or key, "class": cls, "band": band,
        "instrument": instrument, "reference": reference,
        "files": {"lightcurve": "raw/lightcurve.fits"},
        "ingest": {"kind": "lightcurve"},
        "synthetic": True,
        "truth": sim["truth"],
    })
    raw = io_layout.source_dir(key) / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    table.write(raw / "lightcurve.fits", overwrite=True)
    return product


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", required=True)
    ap.add_argument("--duration", type=float, default=10000.0)
    ap.add_argument("--dt", type=float, default=0.1)
    ap.add_argument("--mean-rate", type=float, default=100.0)
    ap.add_argument("--red-rms", type=float, default=0.05)
    ap.add_argument("--beta", type=float, default=1.5)
    ap.add_argument("--qpo-freq", type=float, default=1.5)
    ap.add_argument("--qpo-period-days", type=float, default=None)
    ap.add_argument("--qpo-rms", type=float, default=0.15)
    ap.add_argument("--qpo-q", type=float, default=8.0)
    ap.add_argument("--sampling", choices=("regular", "uneven"), default="regular")
    ap.add_argument("--n-points", type=int, default=None)
    ap.add_argument("--gap-fraction", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--noise-seed", type=int, default=None)
    ap.add_argument("--class", dest="cls", default="bh_lmxb")
    ap.add_argument("--band", default="X-ray")
    args = ap.parse_args()

    qpo_freq = args.qpo_freq
    if args.qpo_period_days:
        qpo_freq = 1.0 / (args.qpo_period_days * 86400.0)
        args.dt = max(args.dt, 60.0)
    sim = simulate(duration=args.duration, dt=args.dt, mean_rate=args.mean_rate,
                   red_rms=args.red_rms, beta=args.beta, qpo_freq=qpo_freq,
                   qpo_rms=args.qpo_rms, qpo_q=args.qpo_q, sampling=args.sampling,
                   n_points=args.n_points, gap_fraction=args.gap_fraction, seed=args.seed, noise_seed=args.noise_seed)
    p = write_prepared(args.key, sim, cls=args.cls, band=args.band)
    print(json.dumps({k: p[k] for k in ("key", "n_points", "duration_s", "dt_median_s",
                                        "regular", "expected_qpo_hz")}, indent=2))


if __name__ == "__main__":
    main()
