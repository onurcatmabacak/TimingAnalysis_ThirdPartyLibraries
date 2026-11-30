"""Detailed QPO analysis for a set of archival windows.

Fits the stacked PDS in several energy bands, then measures the soft/hard
coherence and lag from the summed cross-spectrum.

    python pipeline/analyze_qpo_windows.py --event FILE --frequency 810 \
        --windows 242707457.24,242707969.24 --out outputs/qpo.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _fit, _pds
from Tools.events import barycenter_linear, gti_mask, read_events

BANDS = {"soft": (0, 8), "mid": (8, 18), "hard": (18, 36), "total": (0, 36)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--event", required=True)
    ap.add_argument("--frequency", type=float, required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--dt", type=float, default=1.0 / 4096.0)
    ap.add_argument("--segment-s", type=float, default=256.0)
    ap.add_argument("--half-width", type=float, default=40.0)
    ap.add_argument("--ra", type=float, default=None)
    ap.add_argument("--dec", type=float, default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    starts = [float(x) for x in args.windows.split(",")]
    # PPS SE files: bit 0 is the good-event flag (all PCUs).  Bit 1 is the
    # PCU-field MSB, i.e. PCU4 only, which biases fixed-frequency fits.
    ev = read_events(args.event, barycenter=False, event_bit=0)
    good = gti_mask(ev.time, ev.gtis)
    t = ev.time[good]
    ch = ev.channel[good]
    if args.ra is not None and args.dec is not None:
        t, _, _ = barycenter_linear(t, ev.gtis, ra_deg=args.ra, dec_deg=args.dec,
                                    mjdref=ev.meta.get("mjdref", 49353.0),
                                    timezero=ev.meta.get("timezero", 0.0))
    f0 = args.frequency
    result = {"event": args.event, "frequency_hz": f0,
              "windows": starts, "bands": {}}
    sx = sy = sxx = syy = None
    for name, (lo, hi) in BANDS.items():
        powers = []
        for w in starts:
            m = (t >= w) & (t < w + args.segment_s) & (ch >= lo) & (ch <= hi)
            if m.sum() < 100:
                continue
            _, c, _ = _bin(t[m], [(w, w + args.segment_s)], args.dt)
            f, p, mm, mr = _pds(c, args.dt, args.segment_s)
            powers.append(p)
        if not powers:
            continue
        pstack = np.mean(powers, axis=0)
        m = len(powers)
        fmin, fmax = f0 - args.half_width, f0 + args.half_width
        band = (f >= fmin) & (f <= fmax)
        r0 = _fit(f, pstack, m, fmin, fmax, 0, [])
        r1 = _fit(f, pstack, m, fmin, fmax, 1, [(f0, 100.0, 0.03)])
        dbic = _bic(r0, 0, int(band.sum())) - _bic(r1, 1, int(band.sum()))
        result["bands"][name] = {
            "delta_bic": float(dbic), "frequency_hz": float(r1.x[1]),
            "quality_factor": float(r1.x[2]), "rms_fraction": float(r1.x[3]),
            "n_windows": m, "mean_rate": float(mr),
        }
    # Coherence/lag from the same windows, soft vs hard.
    for w in starts:
        ms = (t >= w) & (t < w + args.segment_s) & (ch >= 0) & (ch <= 8)
        mh = (t >= w) & (t < w + args.segment_s) & (ch >= 18) & (ch <= 36)
        if ms.sum() < 100 or mh.sum() < 100:
            continue
        _, cs, _ = _bin(t[ms], [(w, w + args.segment_s)], args.dt)
        _, chh, _ = _bin(t[mh], [(w, w + args.segment_s)], args.dt)
        n = min(cs.size, chh.size)
        win = np.hanning(n)
        X = np.fft.rfft((cs[:n] - cs[:n].mean()) * win)
        Y = np.fft.rfft((chh[:n] - chh[:n].mean()) * win)
        if sx is None:
            sx, sy, sxx, syy = X * np.conj(Y), None, np.abs(X) ** 2, np.abs(Y) ** 2
        else:
            sx += X * np.conj(Y)
            sxx += np.abs(X) ** 2
            syy += np.abs(Y) ** 2
    if sx is not None:
        f = np.fft.rfftfreq(int(args.segment_s / args.dt), args.dt)
        j = int(np.argmin(np.abs(f - f0)))
        coh = float(abs(sx[j]) ** 2 / max(sxx[j] * syy[j], 1e-30))
        lag = float(np.degrees(np.angle(sx[j])))
        result["coherence"] = {"frequency_hz": float(f[j]), "coherence": coh,
                               "lag_deg": lag,
                               "lag_cycles": lag / 360.0}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
