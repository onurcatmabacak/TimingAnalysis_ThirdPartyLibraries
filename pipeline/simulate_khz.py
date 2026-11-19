"""Simulate a high-time-resolution event list with a neutron-star kHz QPO.

    python pipeline/simulate_khz.py --key SYNTH_KHZ_X-ray --f0 600 --rms 0.10

The output is a NICER-like EVENTS+GTI FITS file with PI channels in 0.01 keV
units, a 0.5-10 keV flat spectrum and a coherent 600 Hz QPO.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from astropy.io import fits

from pipeline import io_layout


def _band_events(rng, duration, rate, rms, f0, phase0):
    n_try = int(duration * rate * 1.6)
    t = np.sort(rng.uniform(0, duration, n_try))
    env = 1.0 + rms * np.sqrt(2.0) * np.cos(2 * np.pi * f0 * t + phase0)
    keep = rng.uniform(0, 1.5, n_try) < env
    return t[keep]


def simulate(*, duration=3000.0, rate=200.0, f0=600.0, rms=0.10,
             lag_cycles=0.0, seed=17):
    rng = np.random.default_rng(seed)
    t_soft = _band_events(rng, duration, rate * 0.6, rms, f0, 0.0)
    t_hard = _band_events(rng, duration, rate * 0.4, rms * 0.8, f0,
                          -2 * np.pi * lag_cycles)
    pi_soft = rng.integers(50, 201, t_soft.size)
    pi_hard = rng.integers(200, 1001, t_hard.size)
    t = np.concatenate([t_soft, t_hard])
    pi = np.concatenate([pi_soft, pi_hard]).astype(np.int32)
    order = np.argsort(t)
    return {"time": t[order], "pi": pi[order], "duration": duration, "f0": f0,
            "rms": rms, "rate": rate, "lag_cycles": lag_cycles, "seed": seed}


def write_events(key, sim, name=None):
    out = io_layout.source_dir(key) / "raw"
    out.mkdir(parents=True, exist_ok=True)
    ev = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", array=sim["time"]),
        fits.Column(name="PI", format="J", array=sim["pi"]),
        fits.Column(name="DET_ID", format="I", array=np.zeros(sim["time"].size, dtype=np.int16)),
    ], name="EVENTS")
    gti = fits.BinTableHDU.from_columns([
        fits.Column(name="START", format="D", array=[0.0]),
        fits.Column(name="STOP", format="D", array=[float(sim["duration"])]),
    ], name="GTI")
    h = fits.PrimaryHDU().header
    h["TELESCOP"] = "NICER"; h["INSTRUME"] = "NICER"
    h["TIMESYS"] = "TT"; h["MJDREF"] = 58000.0; h["MJDREFI"] = 58000; h["MJDREFF"] = 0.0
    h["TIMEUNIT"] = "s"; h["TSTART"] = 0.0; h["TSTOP"] = float(sim["duration"])
    h["OBJECT"] = name or key
    p = out / "events.fits"
    fits.HDUList([fits.PrimaryHDU(header=h), ev, gti]).writeto(p, overwrite=True)
    io_layout.write_source(key, {
        "key": key, "name": name or key, "class": "ns_lmxb", "band": "X-ray",
        "instrument": "NICER-like synthetic", "mission": "nicer",
        "reference": "pipeline/simulate_khz.py",
        "files": {"events": "raw/events.fits"},
        "ingest": {"kind": "events", "mission": "nicer",
                   "energy_min_kev": 0.5, "energy_max_kev": 10.0,
                   "bin_time_s": 0.01},
        "expected_qpo_hz": sim["f0"], "synthetic": True,
        "analysis": {"archival_timing": {"config": "configs/archival_timing/synthetic.json"}},
        "truth": {"qpo_freq_hz": sim["f0"], "qpo_rms": sim["rms"],
                  "lag_cycles": sim["lag_cycles"],
                  "duration_s": sim["duration"], "rate": sim["rate"], "seed": sim["seed"]},
    })
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", default="SYNTH_KHZ_X-ray")
    ap.add_argument("--duration", type=float, default=3000.0)
    ap.add_argument("--rate", type=float, default=200.0)
    ap.add_argument("--f0", type=float, default=600.0)
    ap.add_argument("--rms", type=float, default=0.10)
    ap.add_argument("--lag-cycles", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=17)
    args = ap.parse_args()
    sim = simulate(duration=args.duration, rate=args.rate, f0=args.f0,
                   rms=args.rms, lag_cycles=args.lag_cycles, seed=args.seed)
    p = write_events(args.key, sim, name="SYNTH_KHZ")
    print(json.dumps({"events": int(sim["time"].size), "path": str(p),
                      "f0": sim["f0"], "rms": sim["rms"]}, indent=2))


if __name__ == "__main__":
    main()
