"""Broad-line multi-seed scan over the cached archival event files.

Promotes the 4U 1636-53 impact runner to a general CLI.  For each observation
it reads the single-orbit event caches under work/multiscale/<key>/<obsid>/,
scans 256 s windows (128 s step) with pipeline.broadline.fit_broad_line, and
writes outputs/archival_survey/<key>/broadline_scan.json.

    python pipeline/broadline_scan.py --key 4U1728 --workers 1
    python pipeline/broadline_scan.py --key AQLX1 --obsids A,B --fmin 600
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bin, _pds
from Tools.events import gti_mask, read_events
from pipeline import io_layout
from pipeline.broadline import fit_broad_line


def _merge_gtis(gtis, tol=1e-3):
    if not gtis:
        return []
    g = sorted((float(a), float(b)) for a, b in gtis if b > a)
    out = [list(g[0])]
    for a, b in g[1:]:
        if a <= out[-1][1] + tol:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def _load(paths):
    times, chans, gtis = [], [], []
    mjdref = 49353.0
    for path in paths:
        ev = read_events(str(path), barycenter=False, event_bit=0)
        mjdref = float(ev.meta.get("mjdref", mjdref))
        tz = float(ev.meta.get("timezero", 0.0))
        t = ev.time + tz
        g = [(a + tz, b + tz) for a, b in ev.gtis]
        good = gti_mask(t, g)
        times.append(t[good])
        chans.append(ev.channel[good])
        gtis.extend(g)
    t = np.concatenate(times)
    ch = np.concatenate(chans)
    order = np.argsort(t, kind="stable")
    t, ch = t[order], ch[order]
    if t.size > 1:
        keep = np.ones(t.size, bool)
        keep[1:] = np.diff(t) > 0
        t, ch = t[keep], ch[keep]
    return t, ch, _merge_gtis(gtis), mjdref


def _cluster(detections, frac=0.03):
    """One row per (observation, line): cluster within ``frac``, keep the best."""
    out = []
    by_obs = {}
    for d in detections:
        by_obs.setdefault(d["obsid"], []).append(d)
    for obsid, ds in by_obs.items():
        clusters = []
        for d in sorted(ds, key=lambda x: -x["delta_bic"]):
            f = d["frequency_hz"]
            for c in clusters:
                if abs(f - c["f"]) <= frac * c["f"]:
                    c["items"].append(d)
                    c["f"] = float(np.mean([x["frequency_hz"] for x in c["items"]]))
                    break
            else:
                clusters.append({"f": f, "items": [d]})
        for c in clusters:
            best = max(c["items"], key=lambda x: x["delta_bic"])
            row = dict(best)
            row["n_windows_detected"] = len(c["items"])
            row["freq_spread_hz"] = float(max(x["frequency_hz"] for x in c["items"])
                                          - min(x["frequency_hz"] for x in c["items"]))
            out.append(row)
    out.sort(key=lambda r: (r["obsid"], -r["delta_bic"]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", required=True)
    ap.add_argument("--obsids", default=None, help="comma-separated; default all catalogued")
    ap.add_argument("--event-root", default="work/multiscale")
    ap.add_argument("--segment", type=float, default=256.0)
    ap.add_argument("--step", type=float, default=None, help="default segment/2")
    ap.add_argument("--dt", type=float, default=1.0 / 4096.0)
    ap.add_argument("--fmin", type=float, default=600.0)
    ap.add_argument("--fmax", type=float, default=1000.0)
    ap.add_argument("--min-dbic", type=float, default=10.0)
    ap.add_argument("--out", default=None)
    ap.add_argument("--cluster-frac", type=float, default=0.03,
                    help="cluster detections per observation within this fraction")
    args = ap.parse_args()
    step = args.step if args.step else 0.5 * args.segment

    survey = io_layout.OUTPUT_ROOT / "archival_survey" / args.key
    meta = {}
    if (survey / "event_observations.json").exists():
        for o in json.loads((survey / "event_observations.json").read_text())["observations"]:
            meta[o["obsid"]] = o
    if args.obsids:
        obsids = [x.strip() for x in args.obsids.split(",") if x.strip()]
    else:
        obsids = sorted(meta)

    root = Path(args.event_root) / args.key
    detections, missing = [], []
    n_windows = 0
    for obsid in obsids:
        paths = sorted((root / obsid).glob("*.evt.gz"))
        if not paths:
            missing.append(obsid)
            continue
        t, ch, gtis, mjdref = _load(paths)
        m = (ch >= 0) & (ch <= 36)
        for a, b in gtis:
            t0 = a
            while t0 + args.segment <= b:
                sel = (t >= t0) & (t < t0 + args.segment) & m
                if sel.sum() >= 200:
                    n_windows += 1
                    _, c, _ = _bin(t[sel], [(t0, t0 + args.segment)], args.dt)
                    freq, power, mseg, mr = _pds(c, args.dt, args.segment)
                    try:
                        res = fit_broad_line(freq, power, mseg, args.fmin, args.fmax)
                    except Exception:
                        res = None
                    if res and res.get("detected") and res["delta_bic"] >= args.min_dbic:
                        detections.append({
                            "obsid": obsid, "t0": float(t0),
                            "frequency_hz": float(res["frequency_hz"]),
                            "quality_factor": float(res["quality_factor"]),
                            "rms_fraction": float(res["rms_fraction"]),
                            "delta_bic": float(res["delta_bic"]),
                            "broad": bool(res.get("broad")),
                            "n_segments": int(mseg), "rate": float(mr),
                        })
                t0 += step

    n_window = len(detections)
    detections = _cluster(detections, args.cluster_frac)
    out = Path(args.out) if args.out else survey / "broadline_scan.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = {"product": "broadline_multiseed", "key": args.key,
               "fmin_hz": args.fmin, "fmax_hz": args.fmax, "dt_s": args.dt,
               "segment_s": args.segment, "n_windows": n_windows,
               "n_observations": len(obsids), "missing": missing,
               "n_window_detections": n_window,
               "n_detections": len(detections), "detections": detections}
    out.write_text(json.dumps(payload, indent=1) + "\n")
    print(json.dumps({"key": args.key, "windows": n_windows,
                      "detections": len(detections), "missing": missing,
                      "out": str(out)}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
