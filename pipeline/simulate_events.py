"""Simulate an energy-dependent QPO event list for phase-resolved tests.

Soft and hard bands have independent fractional-rms modulations and a phase lag.
The output is a NICER-like EVENTS+GTI FITS file with PI channels (0.01 keV).
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
if __package__ in (None, ""):
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))

import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from pipeline import io_layout


def _band_events(duration, rate, rms, f0, phase0, rng):
    n_try = int(duration * rate * 1.5)
    t = np.sort(rng.uniform(0, duration, n_try))
    env = 1.0 + rms * np.sqrt(2.0) * np.cos(2 * np.pi * f0 * t + phase0)
    keep = rng.uniform(0, 1.4, n_try) < env
    return t[keep]


def simulate_events(*, duration=2000.0, f0=1.5, soft_rate=140.0, hard_rate=60.0,
                    soft_rms=0.30, hard_rms=0.10, lag_cycles=0.10, seed=13):
    rng = np.random.default_rng(seed)
    t_soft = _band_events(duration, soft_rate, soft_rms, f0, 0.0, rng)
    t_hard = _band_events(duration, hard_rate, hard_rms, f0, -2 * np.pi * lag_cycles, rng)
    n_soft, n_hard = t_soft.size, t_hard.size
    t = np.concatenate([t_soft, t_hard])
    band = np.concatenate([np.zeros(n_soft, int), np.ones(n_hard, int)])
    order = np.argsort(t)
    t, band = t[order], band[order]
    # PI: soft 50-200 (0.5-2 keV), hard 200-1000 (2-10 keV)
    pi = np.where(band == 0, rng.integers(50, 201, t.size), rng.integers(200, 1001, t.size)).astype(np.int32)
    return {"time": t, "pi": pi, "band": band, "duration": duration, "f0": f0,
            "soft_rms": soft_rms, "hard_rms": hard_rms, "lag_cycles": lag_cycles,
            "n_soft": int(n_soft), "n_hard": int(n_hard), "seed": seed}


def write_events(key, sim, *, name=None):
    """Write the synthetic EVENTS FITS product under ``inputs/<key>/raw/``.

    The manifest is written only when the source has none yet: the synthetic
    event sources used by ``make phase`` carry a *tracked* ``source.json``
    (with e.g. the ``analysis`` block) that must not be rewritten by a
    simulation run.  The truth/seed provenance of each generated event list is
    recorded in ``raw/simulation.json`` (git-ignored) instead, so ``make phase``
    leaves ``git status inputs/`` clean.
    """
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
    hdu = fits.PrimaryHDU()
    h = hdu.header
    h["TELESCOP"] = "NICER"; h["INSTRUME"] = "NICER"
    h["TIMESYS"] = "TT"; h["MJDREF"] = 58000.0; h["MJDREFI"] = 58000; h["MJDREFF"] = 0.0
    h["TIMEUNIT"] = "s"; h["TSTART"] = 0.0; h["TSTOP"] = float(sim["duration"])
    h["OBJECT"] = name or key
    p = out / "events.fits"
    fits.HDUList([hdu, ev, gti]).writeto(p, overwrite=True)
    (out / "simulation.json").write_text(json.dumps({
        "key": key, "generator": "pipeline/simulate_events.py",
        "duration_s": sim["duration"], "f0_hz": sim["f0"],
        "soft_rms": sim["soft_rms"], "hard_rms": sim["hard_rms"],
        "lag_cycles": sim["lag_cycles"], "seed": sim["seed"],
        "n_soft": sim["n_soft"], "n_hard": sim["n_hard"],
        "events": "raw/events.fits",
    }, indent=2, sort_keys=True) + "\n")
    manifest = io_layout.source_dir(key) / "source.json"
    if not manifest.exists():
        io_layout.write_source(key, {
            "key": key, "name": name or key, "class": "bh_lmxb", "band": "X-ray",
            "instrument": "NICER-like synthetic", "mission": "nicer",
            "reference": "pipeline/simulate_events.py",
            "files": {"events": "raw/events.fits"},
            "ingest": {"kind": "events", "mission": "nicer",
                       "energy_min_kev": 0.5, "energy_max_kev": 10.0, "bin_time_s": 0.1},
            "expected_qpo_hz": sim["f0"], "synthetic": True,
            "truth": {"qpo_freq_hz": sim["f0"], "soft_rms": sim["soft_rms"],
                      "hard_rms": sim["hard_rms"], "lag_cycles": sim["lag_cycles"]},
        })
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", default="SYNTH_PHASE_X-ray")
    ap.add_argument("--duration", type=float, default=2000.0)
    ap.add_argument("--f0", type=float, default=1.5)
    ap.add_argument("--soft-rms", type=float, default=0.30)
    ap.add_argument("--hard-rms", type=float, default=0.10)
    ap.add_argument("--lag-cycles", type=float, default=0.10)
    ap.add_argument("--seed", type=int, default=13)
    args = ap.parse_args()
    sim = simulate_events(duration=args.duration, f0=args.f0,
                          soft_rms=args.soft_rms, hard_rms=args.hard_rms,
                          lag_cycles=args.lag_cycles, seed=args.seed)
    p = write_events(args.key, sim, name="SYNTH_PHASE")
    print(json.dumps({"events": int(sim["time"].size), "path": str(p),
                      "soft": sim["n_soft"], "hard": sim["n_hard"]}, indent=2))


if __name__ == "__main__":
    main()
