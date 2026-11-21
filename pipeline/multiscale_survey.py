"""Multi-scale coadded-PDS survey for weak/transient kHz QPOs.

For each observation the PDS is computed with 512, 1024, 2048, 4096 and 8192 s
segments.  The frequency band is clipped to the event-mode Nyquist frequency
instead of skipping coarse data.  Peaks are fitted locally (decimated PDS) so a
broad or one-bin peak is not rejected by a global fit.

    python pipeline/multiscale_survey.py --key 4U1728 --limit 20 --workers 6
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _fit, _pds
from Tools.events import barycenter_linear, gti_mask, read_events
from pipeline import io_layout

SCALES = (1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 512.0, 1024.0)


def _top_peaks(freq, power, fmin, fmax, n=4):
    band = (freq >= fmin) & (freq <= fmax)
    if band.sum() < 10:
        return []
    idx = np.where(band)[0]
    order = idx[np.argsort(power[idx])[::-1]]
    out = []
    for j in order:
        f = float(freq[j])
        if all(abs(f - p) > 0.02 * f for p in out):
            out.append(f)
        if len(out) >= n:
            break
    return out


def _local_fit(freq, power, f0, fmin, fmax, m):
    half = max(8.0, 0.06 * f0)
    mask = (freq >= max(fmin, f0 - half)) & (freq <= min(fmax, f0 + half))
    f, p = freq[mask], power[mask]
    if f.size < 20:
        return None
    # Decimate by 8 for speed; summed power preserves the line.
    k = max(1, f.size // 2000)
    n = (f.size // k) * k
    f = f[:n].reshape(-1, k).mean(axis=1)
    p = p[:n].reshape(-1, k).sum(axis=1)
    local_m = m * k
    band = np.ones(f.size, bool)
    r0 = _fit(f, p, local_m, float(f[0]), float(f[-1]), 0, [])
    best = None
    for q in (2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        r1 = _fit(f, p, local_m, float(f[0]), float(f[-1]), 1,
                  [(f0, q, max(np.sqrt(max(p.max() * np.pi * f0 / (2 * q), 0.0)) * 0.1, 1e-3))])
        db = _bic(r0, 0, band.sum()) - _bic(r1, 1, band.sum())
        if best is None or db > best[0]:
            best = (db, r1)
    # Integrated excess in a narrow window around the peak: a robust rms that
    # does not depend on the (unconstrained) Lorentzian width.
    j = int(np.argmax(p))
    df = float(f[1] - f[0])
    near = np.abs(f - f[j]) <= max(8 * df, 0.01 * f[j])
    excess = float(np.sum(np.clip(p[near] - np.median(p[near]), 0, None)) * df)
    rms_int = float(np.sqrt(max(excess, 0.0)))
    peak_ratio = float(p.max() / max(np.median(p), 1e-30))
    sigma = float(stats.norm.isf(max(np.exp(-peak_ratio), 1e-300) / 2.0))
    return {"frequency_hz": float(best[1].x[1]), "quality_factor": float(best[1].x[2]),
            "rms_fraction": rms_int, "delta_bic": float(best[0]),
            "peak_over_median": peak_ratio, "peak_sigma": sigma,
            "n_segments": int(m)}


def _analyse(path, item, cfg):
    ev = read_events(path, barycenter=False, event_bit=cfg["event_bit"])
    good = gti_mask(ev.time, ev.gtis)
    t, ch = ev.time[good], ev.channel[good]
    if t.size < 5000:
        return {**item, "error": "too few events"}
    t, _, _ = barycenter_linear(t, ev.gtis, ra_deg=item["ra_deg"], dec_deg=item["dec_deg"],
                                mjdref=ev.meta.get("mjdref", 49353.0),
                                timezero=ev.meta.get("timezero", 0.0))
    timedel = float(ev.meta.get("timedel_s") or 0.0)
    dt = max(cfg["dt_s"], timedel or 0.0)
    fmax = min(cfg["f_max"], 0.45 / dt)
    fmin = cfg["f_min"]
    if fmax <= fmin + 20:
        return {**item, "error": f"Nyquist {0.5/dt:.0f} Hz too low"}
    soft = (ch >= 0) & (ch <= 8)
    mid = (ch >= 8) & (ch <= 18)
    rate = t.size / max(t.max() - t.min(), 1.0)
    hardness = mid.sum() / max(soft.sum(), 1)
    out = {**item, "timedel_s": timedel, "dt_s": dt, "nyquist_hz": 0.5 / dt,
           "fmax_used": fmax, "rate": rate, "hardness": hardness, "scales": {}}
    m = (ch >= 0) & (ch <= 36)
    _, c_all, _ = _bin(t[m], [(t.min(), t.max())], dt)
    for seg in cfg.get("scales", SCALES):
        if t.max() - t.min() < 1.5 * seg:
            continue
        freq, power, nseg, mean_rate = _pds(c_all, dt, seg)
        peaks = _top_peaks(freq, power, fmin, fmax)
        rows = []
        for f0 in peaks:
            fit = _local_fit(freq, power, f0, fmin, fmax, nseg)
            if fit:
                fit["reliable"] = bool(fit["delta_bic"] > 50)
                if fit["reliable"] or fit["delta_bic"] > 20:
                    rows.append(fit)
        out["scales"][str(int(seg))] = {"mean_rate": mean_rate, "n_segments": int(nseg),
                                         "candidates": rows}
    return out


def _download(item, key):
    dest = io_layout.WORK_ROOT / "multiscale" / key / f"{item['obsid']}.evt.gz"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    r = subprocess.run(["curl", "-sfL", "--max-time", "900", "-o", str(dest), item["url"]])
    return dest if r.returncode == 0 and dest.exists() else None


def _worker(item, cfg, key):
    path = _download(item, key)
    if path is None:
        return {**item, "error": "download failed"}
    try:
        return _analyse(path, item, cfg)
    except Exception as exc:
        return {**item, "error": f"{type(exc).__name__}: {exc}"}
    finally:
        try:
            path.unlink()
        except FileNotFoundError:
            pass


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", required=True)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--workers", type=int, default=max(1, min(6, os.cpu_count() - 2)))
    ap.add_argument("--dt", type=float, default=1.0 / 2048.0)
    ap.add_argument("--f-min", type=float, default=100.0)
    ap.add_argument("--f-max", type=float, default=1200.0)
    ap.add_argument("--event-bit", type=int, default=0)
    ap.add_argument("--obsids", default=None, help="comma-separated obsids")
    ap.add_argument("--scales", default=None, help="comma-separated segment lengths in s")
    ap.add_argument("--pha-min", type=float, default=0.0)
    ap.add_argument("--pha-max", type=float, default=36.0)
    args = ap.parse_args()
    survey = io_layout.OUTPUT_ROOT / "archival_survey" / args.key
    data = json.loads((survey / "event_observations.json").read_text())
    items = data["observations"]
    if args.obsids:
        keep = {x.strip() for x in args.obsids.split(",")}
        items = [it for it in items if it["obsid"] in keep]
    if args.limit:
        items = items[:args.limit]
    from astroquery.heasarc import Heasarc
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    pos = SkyCoord.from_name(data["source"])
    scales = tuple(float(x) for x in args.scales.split(",")) if args.scales else SCALES
    cfg = {"dt_s": args.dt, "f_min": args.f_min, "f_max": args.f_max,
           "event_bit": args.event_bit, "scales": scales,
           "pha_min": args.pha_min, "pha_max": args.pha_max}
    for item in items:
        item["ra_deg"], item["dec_deg"] = float(pos.ra.deg), float(pos.dec.deg)
    results = []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(_worker, it, cfg, args.key): it for it in items}
        for i, fut in enumerate(cf.as_completed(futs), 1):
            r = fut.result()
            results.append(r)
            n = sum(len(v["candidates"]) for v in r.get("scales", {}).values())
            print(f"[{i}/{len(items)}] {r['obsid']}: cand={n} err={r.get('error')}", flush=True)
    results.sort(key=lambda r: -sum(len(v["candidates"]) for v in r.get("scales", {}).values()))
    out = survey / "multiscale_survey.json"
    out.write_text(json.dumps({"source": data["source"], "results": results}, indent=2) + "\n")
    print("->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
