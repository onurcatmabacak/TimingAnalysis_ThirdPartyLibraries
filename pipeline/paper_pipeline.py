"""Paper-style kHz-QPO pipeline: per-segment fits, shift-and-add, twin peaks.

Reproduces the method used by Mendez, Zhang and Wijnands: 64 s segments,
2-60 keV (or 2-10 keV), a Lorentzian per segment, shift each segment to a
reference frequency, average, then fit one or two Lorentzians.

    python pipeline/paper_pipeline.py --event FILE --ra 243 --dec -52 \
        --seg 64 --fmin 200 --fmax 2000 --pha-min 0 --pha-max 36 --out out.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _find_seeds, _fit, _pds
from Tools.events import barycenter_linear, gti_mask, read_events


def _segment_fit(t, ch, gtis, seg, dt, fmin, fmax, pha, ncomp=1):
    rows = []
    for a, b in gtis:
        t0 = a
        while t0 + seg <= b:
            m = (t >= t0) & (t < t0 + seg) & (ch >= pha[0]) & (ch <= pha[1])
            if m.sum() >= 200:
                _, c, _ = _bin(t[m], [(t0, t0 + seg)], dt)
                freq, power, nseg, mr = _pds(c, dt, seg)
                band = (freq >= fmin) & (freq <= fmax)
                if band.sum() >= 10:
                    r0 = _fit(freq, power, nseg, fmin, fmax, 0, [])
                    seeds = _find_seeds(freq, power, fmin, fmax, ncomp)
                    if seeds:
                        r1 = _fit(freq, power, nseg, fmin, fmax, ncomp, seeds)
                        db = _bic(r0, 0, int(band.sum())) - _bic(r1, ncomp, int(band.sum()))
                        if db > 5:
                            comps = []
                            for i in range(ncomp):
                                comps.append({"frequency_hz": float(r1.x[1 + 3 * i]),
                                              "quality_factor": float(r1.x[2 + 3 * i]),
                                              "rms_fraction": float(r1.x[3 + 3 * i])})
                            rows.append({"start_s": float(t0), "mean_rate": mr,
                                         "delta_bic": float(db), "components": comps,
                                         "freq": freq, "power": power, "m": nseg})
            t0 += seg
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--event", required=True)
    ap.add_argument("--ra", type=float, default=None)
    ap.add_argument("--dec", type=float, default=None)
    ap.add_argument("--seg", type=float, default=64.0)
    ap.add_argument("--dt", type=float, default=1.0 / 4096.0)
    ap.add_argument("--fmin", type=float, default=200.0)
    ap.add_argument("--fmax", type=float, default=2000.0)
    ap.add_argument("--pha-min", type=float, default=0.0)
    ap.add_argument("--pha-max", type=float, default=36.0)
    ap.add_argument("--ncomp", type=int, default=1)
    ap.add_argument("--min-rate", type=float, default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    import glob
    paths = []
    for token in args.event.split(","):
        paths.extend(sorted(glob.glob(token)))
    if not paths:
        raise SystemExit(f"no event files matched {args.event}")
    times, channels, gtis = [], [], []
    for path in paths:
        ev = read_events(path, barycenter=False, event_bit=0)
        # TIMEZERO differs between orbit files; convert to a common MET before
        # concatenating.  GTIs must be shifted by the same amount.
        tz = float(ev.meta.get("timezero", 0.0))
        t_abs = ev.time + tz
        g_abs = [(a + tz, b + tz) for a, b in ev.gtis]
        good = gti_mask(t_abs, g_abs)
        times.append(t_abs[good])
        channels.append(ev.channel[good])
        gtis.extend(g_abs)
    t = np.concatenate(times); ch = np.concatenate(channels)
    if args.ra is not None:
        t, gtis, _ = barycenter_linear(t, gtis, ra_deg=args.ra, dec_deg=args.dec,
                                       mjdref=49353.0, timezero=0.0)
    rows = _segment_fit(t, ch, gtis, args.seg, args.dt, args.fmin, args.fmax,
                        (args.pha_min, args.pha_max), args.ncomp)
    if args.min_rate:
        rows = [r for r in rows if r["mean_rate"] >= args.min_rate]
    report = {"event": args.event, "n_files": len(paths), "seg_s": args.seg, "n_segments": len(rows),
              "rate_min": min((r["mean_rate"] for r in rows), default=None),
              "rate_max": max((r["mean_rate"] for r in rows), default=None),
              "segments": [{k: r[k] for k in ("start_s", "mean_rate", "delta_bic", "components")}
                           for r in rows]}
    if rows:
        # Shift-and-add every segment to the strongest component of the first row.
        ref = float(np.median([r["components"][0]["frequency_hz"] for r in rows]))
        acc = None
        for r in rows:
            f0 = r["components"][0]["frequency_hz"]
            shift = ref - f0
            p = np.interp(r["freq"] + shift, r["freq"], r["power"], left=np.nan, right=np.nan)
            acc = p if acc is None else np.nanmean([acc, p], axis=0)
        freq = rows[0]["freq"]
        band = (freq >= args.fmin) & (freq <= args.fmax)
        r0 = _fit(freq, acc, len(rows), args.fmin, args.fmax, 0, [])
        seeds = _find_seeds(freq, acc, args.fmin, args.fmax, 2)
        r1 = _fit(freq, acc, len(rows), args.fmin, args.fmax, 1, seeds[:1])
        db = _bic(r0, 0, int(band.sum())) - _bic(r1, 1, int(band.sum()))
        # Integrated rms above the Poisson floor in a narrow band around the peak.
        mean_rate = float(np.mean([r["mean_rate"] for r in rows]))
        floor = 2.0 / max(mean_rate, 1e-9)
        df = float(freq[1] - freq[0])
        fpk = float(r1.x[1])
        near = np.abs(freq - fpk) <= max(8 * df, 0.01 * fpk)
        excess = float(np.sum(np.clip(acc[near] - floor, 0, None)) * df)
        report["shift_add"] = {
            "reference_hz": ref, "n_segments": len(rows), "delta_bic": float(db),
            "components": [{"frequency_hz": fpk,
                            "quality_factor": float(r1.x[2]),
                            "rms_fraction": float(np.sqrt(max(excess, 0.0)))}],
        }
        report["shift_add"]["freq"] = freq.tolist()
        report["shift_add"]["power"] = np.asarray(acc).tolist()
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ("event", "seg_s", "n_segments", "rate_min", "rate_max", "shift_add") if k in report}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
