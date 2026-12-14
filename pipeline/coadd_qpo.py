"""Coadded-PDS search for weak/transient kHz QPOs in one RXTE observation.

Unlike the 256 s window survey, this averages the PDS over the whole usable
exposure with 512–1024 s segments, fits broad/twin Lorentzians and reports a
model-independent peak statistic.  The frequency band is clipped to the actual
Nyquist frequency of the event mode.

    python pipeline/coadd_qpo.py --event FILE --ra 243.1 --dec -52.4 --out out.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _find_seeds, _fit, _pds, _select
from Tools.events import barycenter_linear, gti_mask, read_events
from pipeline.statistics import sigma_from_p

BANDS = {"soft": (0, 8), "mid": (8, 18), "hard": (18, 36), "total": (0, 36)}


def _peak_stat(freq, power, fmin, fmax):
    band = (freq >= fmin) & (freq <= fmax)
    f, p = freq[band], power[band]
    if p.size < 10:
        return None
    j = int(np.argmax(p))
    median = float(np.median(p))
    ratio = float(p[j] / max(median, 1e-30))
    # Exponential tail for one bin, with a trials factor over independent bins.
    p_one = float(np.exp(-ratio))
    n_eff = max(1, p.size // 2)
    p_trial = float(1.0 - (1.0 - p_one) ** n_eff)
    sigma = sigma_from_p(p_trial) if p_trial < 1 else 0.0
    return {"frequency_hz": float(f[j]), "peak_over_median": ratio,
            "p_one_bin": p_one, "p_trials": p_trial,
            "significance_sigma": sigma, "n_bins": int(p.size)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--event", required=True)
    ap.add_argument("--ra", type=float, default=None)
    ap.add_argument("--dec", type=float, default=None)
    ap.add_argument("--dt", type=float, default=1.0 / 4096.0)
    ap.add_argument("--segment-s", type=float, default=1024.0)
    ap.add_argument("--f-min", type=float, default=100.0)
    ap.add_argument("--f-max", type=float, default=1200.0)
    ap.add_argument("--max-duration-s", type=float, default=6000.0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    ev = read_events(args.event, barycenter=False, event_bit=0)
    good = gti_mask(ev.time, ev.gtis)
    t = ev.time[good]; ch = ev.channel[good]
    if args.ra is not None:
        t, _, _ = barycenter_linear(t, ev.gtis, ra_deg=args.ra, dec_deg=args.dec,
                                    mjdref=ev.meta.get("mjdref", 49353.0),
                                    timezero=ev.meta.get("timezero", 0.0))
    timedel = float(ev.meta.get("timedel_s") or 0.0)
    dt = max(args.dt, timedel or 0.0)
    fmax = min(args.f_max, 0.45 / dt)
    fmin = max(args.f_min, 1.0 / max(t.max() - t.min(), 1.0))
    if args.max_duration_s:
        keep = t <= t.min() + args.max_duration_s
        t, ch = t[keep], ch[keep]
    out = {"event": args.event, "timedel_s": timedel, "dt_s": dt,
           "nyquist_hz": 0.5 / dt, "band_hz": [fmin, fmax],
           "duration_s": float(t.max() - t.min()), "bands": {}}
    for name, (lo, hi) in BANDS.items():
        m = (ch >= lo) & (ch <= hi)
        if m.sum() < 500:
            continue
        _, c, _ = _bin(t[m], [(t.min(), t.max())], dt)
        freq, power, mseg, mean_rate = _pds(c, dt, args.segment_s)
        band = (freq >= fmin) & (freq <= fmax)
        r0 = _fit(freq, power, mseg, fmin, fmax, 0, [])
        seeds = _find_seeds(freq, power, fmin, fmax, 3)
        best = None
        for q in (2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
            for f0, _q, rms in seeds[:3]:
                r1 = _fit(freq, power, mseg, fmin, fmax, 1, [(f0, q, rms)])
                db = _bic(r0, 0, int(band.sum())) - _bic(r1, 1, int(band.sum()))
                if best is None or db > best[0]:
                    best = (db, r1)
        peak = _peak_stat(freq, power, fmin, fmax)
        out["bands"][name] = {
            "mean_rate": mean_rate, "n_segments": int(mseg),
            "peak": peak,
            "lorentzian": ({"frequency_hz": float(best[1].x[1]),
                            "quality_factor": float(best[1].x[2]),
                            "rms_fraction": float(best[1].x[3]),
                            "delta_bic": float(best[0])} if best else None),
        }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
