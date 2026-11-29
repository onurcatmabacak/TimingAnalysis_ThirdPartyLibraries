"""Paper-style kHz-QPO pipeline: per-segment fits, shift-and-add, twin peaks.

Reproduces the method used by Mendez, Zhang and Wijnands: 64 s segments,
2-60 keV (or 2-10 keV), a Lorentzian per segment, shift each segment to a
reference frequency, average, then fit one or two Lorentzians.

    python pipeline/paper_pipeline.py --event FILE --ra 243 --dec -52 \
        --seg 64 --fmin 200 --fmax 2000 --pha-min 0 --pha-max 36 --out out.json

The shift-and-add stage is **gated**: a segment is only shifted when its
centroid is measured (``sigma_f <= 0.25 * FWHM`` from the numerical Hessian)
and the segment is independently detected.  With per-segment S/N ~ 1, shifting
on each segment's argmax is self-fulfilling: it puts a line at whatever
reference is chosen.  When the gate rejects too many segments the report says
``status: gated_off`` and quotes only the unshifted survivor median.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _find_seeds, _fit, _model, _pds
from pipeline.statistics import _num_hessian, psd_loglike
from Tools.events import barycenter_linear, gti_mask, read_events


def _merge_gtis(gtis, tol=1e-3):
    """Union GTIs so overlapping orbit files are not double-counted."""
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


def _sigma_f(nll, x):
    """Per-parameter standard errors from the numerical Hessian of the NLL.

    A singular, flat or negative-curvature Hessian has no meaningful error and
    must veto the shift gate (``pinv`` + ``clip`` used to return 0, which
    passed ``sigma_f <= 0.25*FWHM``).
    """
    try:
        h = _num_hessian(nll, x)
        h = 0.5 * (h + h.T)
        if not np.all(np.isfinite(h)):
            return np.full(len(x), np.nan)
        if np.any(np.linalg.eigvalsh(h) <= 0.0):
            return np.full(len(x), np.nan)
        cov = np.linalg.inv(h)
        diag = np.diag(cov)
        if not np.all(np.isfinite(diag)) or np.any(diag <= 0.0):
            return np.full(len(x), np.nan)
        return np.sqrt(diag)
    except Exception:
        return np.full(len(x), np.nan)


def _segment_fit(t, ch, gtis, seg, dt, fmin, fmax, pha, ncomp=1, min_dbic=10.0):
    """Fit one/two Lorentzians to each segment PDS.

    Returns ``(rows, n_windows)``.  ``rows`` keeps only segments above
    ``min_dbic`` (so memory stays bounded); ``n_windows`` is the number of
    analysable segments, used to report the selection fraction.
    """
    rows = []
    n_windows = 0
    for a, b in gtis:
        t0 = a
        while t0 + seg <= b:
            m = (t >= t0) & (t < t0 + seg) & (ch >= pha[0]) & (ch <= pha[1])
            if m.sum() >= 200:
                n_windows += 1
                _, c, _ = _bin(t[m], [(t0, t0 + seg)], dt)
                freq, power, nseg, mr = _pds(c, dt, seg)
                band = (freq >= fmin) & (freq <= fmax)
                if band.sum() >= 10:
                    fb, pb = freq[band], power[band]
                    r0 = _fit(fb, pb, nseg, fmin, fmax, 0, [])
                    seeds = _find_seeds(fb, pb, fmin, fmax, ncomp)
                    if seeds:
                        r1 = _fit(fb, pb, nseg, fmin, fmax, ncomp, seeds)
                        db = (_bic(r0, 0, int(band.sum()))
                              - _bic(r1, ncomp, int(band.sum())))
                        if db > min_dbic:
                            nll = lambda q_: -psd_loglike(pb, _model(fb, q_, ncomp), nseg)
                            sig = _sigma_f(nll, r1.x)
                            comps = []
                            for i in range(ncomp):
                                f_i = float(r1.x[1 + 3 * i])
                                q_i = float(r1.x[2 + 3 * i])
                                comps.append({"frequency_hz": f_i,
                                              "quality_factor": q_i,
                                              "rms_fraction": float(r1.x[3 + 3 * i]),
                                              "fwhm_hz": float(f_i / max(q_i, 1e-9)),
                                              "sigma_f_hz": (float(sig[1 + 3 * i])
                                                             if np.isfinite(sig[1 + 3 * i]) else None)})
                            fwhm0 = comps[0]["fwhm_hz"]
                            sig0 = comps[0]["sigma_f_hz"]
                            measurable = bool(sig0 is not None and sig0 <= 0.25 * fwhm0)
                            rows.append({"start_s": float(t0), "mean_rate": mr,
                                         "delta_bic": float(db), "components": comps,
                                         "freq": freq, "power": power, "m": nseg,
                                         "ncomp": ncomp, "measurable": measurable})
            t0 += seg
    return rows, n_windows


def _align(power, f0, ref, df):
    """Shift a PDS so a line at ``f0`` lands on ``ref``.

    ``np.roll(p, k)`` gives ``new[i] = p[i-k]``, so a line at ``i0`` moves to
    ``i0+k``; the required shift is ``k = (ref-f0)/df``.  The previous code
    evaluated ``interp(f + (ref-f0))``, which moved the line to
    ``2*f0-ref`` (the 627 Hz artefact), and accumulated with
    ``np.nanmean([acc, p])``, which weights the last segment at 50 %.
    """
    k = int(round((ref - f0) / df))
    return np.roll(np.asarray(power, float), k)


def _stack_power(rows, ref):
    """Equal-weight aligned stack (no fit).  Returns ``(freq, power, n)``."""
    freq = rows[0]["freq"]
    df = float(freq[1] - freq[0])
    acc = None
    nacc = 0
    for r in rows:
        if not r.get("components"):
            continue
        f0 = float(r["components"][0]["frequency_hz"])
        p = _align(r["power"], f0, ref, df)
        nacc += 1
        acc = p if acc is None else acc + (p - acc) / nacc
    return freq, acc, nacc


def _stack(rows, ref, ncomp, fmin, fmax):
    """Equal-weight aligned stack + one/two-Lorentzian fit in the search band."""
    freq, acc, nacc = _stack_power(rows, ref)
    if nacc == 0 or acc is None:
        return None
    df = float(freq[1] - freq[0])
    band = (freq >= fmin) & (freq <= fmax)
    fb, ab = freq[band], acc[band]
    r0 = _fit(fb, ab, nacc, fmin, fmax, 0, [])
    seeds = _find_seeds(fb, ab, fmin, fmax, max(1, ncomp))
    if not seeds:
        return None
    r1 = _fit(fb, ab, nacc, fmin, fmax, ncomp, seeds[:ncomp])
    db = _bic(r0, 0, int(band.sum())) - _bic(r1, ncomp, int(band.sum()))
    comps = []
    for i in range(ncomp):
        comps.append({"frequency_hz": float(r1.x[1 + 3 * i]),
                      "quality_factor": float(r1.x[2 + 3 * i]),
                      "rms_fraction": float(r1.x[3 + 3 * i])})
    n_trials = max(int(round((fmax - fmin) / df)), 2)
    return {"reference_hz": float(ref), "n_segments": int(nacc),
            "delta_bic": float(db),
            "delta_bic_trials": float(db - 2.0 * np.log(n_trials)),
            "n_trials": n_trials, "n_bins": int(band.sum()),
            "components": comps, "freq": freq, "power": acc}


def _shiftable(rows, max_q=None, min_dbic=10.0):
    """Segments whose centroid is measured, not an unconstrained seed.

    The gate is ``sigma_f <= 0.25 * FWHM`` (per-segment line S/N >= ~2), from
    the numerical Hessian of the per-segment fit.  Q alone is not a precision
    proxy: ``Q == 100`` is the seed value, while a genuine Q=100 line is narrow
    and precisely measured.  Shifting on an unmeasured centroid is
    self-fulfilling (the stack peaks at whatever reference is chosen).
    """
    out = []
    for r in rows:
        if not r.get("components"):
            continue
        c = r["components"][0]
        sig = c.get("sigma_f_hz")
        fwhm = c.get("fwhm_hz")
        ok = (sig is not None and fwhm and np.isfinite(sig) and sig <= 0.25 * fwhm)
        if r["delta_bic"] >= min_dbic and ok:
            out.append(r)
    return out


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
    ap.add_argument("--min-dbic", type=float, default=10.0,
                    help="per-segment survival threshold (default 10)")
    ap.add_argument("--max-q", type=float, default=None,
                    help="deprecated; the gate is sigma_f/FWHM")
    ap.add_argument("--min-stack", type=int, default=3,
                    help="minimum shiftable segments before shift-add runs")
    ap.add_argument("--save-pds", action="store_true",
                    help="write the stacked freq/power arrays (large)")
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

    t = np.concatenate(times)
    ch = np.concatenate(channels)
    order = np.argsort(t, kind="stable")
    t, ch = t[order], ch[order]
    # Drop exact duplicate timestamps from overlapping orbit files.
    if t.size > 1:
        keep = np.ones(t.size, bool)
        keep[1:] = np.diff(t) > 0
        t, ch = t[keep], ch[keep]
    gtis = _merge_gtis(gtis)
    if args.ra is not None:
        t, gtis, _ = barycenter_linear(t, gtis, ra_deg=args.ra, dec_deg=args.dec,
                                       mjdref=49353.0, timezero=0.0)

    rows, n_windows = _segment_fit(t, ch, gtis, args.seg, args.dt, args.fmin,
                                   args.fmax, (args.pha_min, args.pha_max),
                                   args.ncomp, args.min_dbic)
    if args.min_rate:
        rows = [r for r in rows if r["mean_rate"] >= args.min_rate]

    report = {"event": args.event, "n_files": len(paths), "seg_s": args.seg,
              "n_windows": n_windows, "n_segments": len(rows),
              "rate_min": min((r["mean_rate"] for r in rows), default=None),
              "rate_max": max((r["mean_rate"] for r in rows), default=None),
              "segments": [{k: r[k] for k in ("start_s", "mean_rate", "delta_bic", "components")}
                           for r in rows]}

    if rows:
        shiftable = _shiftable(rows, max_q=args.max_q, min_dbic=args.min_dbic)
        median_hz = float(np.median([r["components"][0]["frequency_hz"] for r in rows]))
        if len(shiftable) < args.min_stack:
            report["shift_add"] = {
                "status": "gated_off",
                "reason": (f"{len(shiftable)}/{len(rows)} segments have "
                           f"sigma_f <= 0.25*FWHM and dBIC>={args.min_dbic:g}; "
                           f"need {args.min_stack}"),
                "n_possible": int(n_windows), "n_segments": len(rows),
                "n_shiftable": len(shiftable),
                "median_survivor_hz": median_hz,
            }
        else:
            ref = float(np.median([r["components"][0]["frequency_hz"] for r in shiftable]))
            stack = _stack(shiftable, ref, max(1, args.ncomp), args.fmin, args.fmax)
            if stack is None:
                report["shift_add"] = {"status": "fit_failed", "n_shiftable": len(shiftable)}
            else:
                stack["status"] = "ok"
                stack["n_possible"] = int(n_windows)
                stack["n_shiftable"] = len(shiftable)
                stack["n_gated_out"] = len(rows) - len(shiftable)
                if args.ncomp == 2 and len(stack["components"]) == 2:
                    sep = abs(stack["components"][1]["frequency_hz"]
                              - stack["components"][0]["frequency_hz"])
                    wid = max(stack["components"][0]["fwhm_hz"],
                              stack["components"][1]["fwhm_hz"])
                    stack["twin_resolved"] = bool(sep > wid)
                if not args.save_pds:
                    stack.pop("freq", None)
                    stack.pop("power", None)
                report["shift_add"] = stack

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ("event", "seg_s", "n_windows", "n_segments",
                                             "rate_min", "rate_max", "shift_add") if k in report},
                     indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
