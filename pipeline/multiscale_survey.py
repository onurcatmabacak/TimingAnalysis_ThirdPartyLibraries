"""Multi-scale coadded-PDS survey for weak/transient kHz QPOs.

For each observation the PDS is computed at 1-8192 s segments.  The frequency
band is clipped to the event-mode Nyquist frequency instead of skipping coarse
data.  Peaks are fitted locally (decimated PDS) so a broad or one-bin peak is
not rejected by a global fit.

The download is cached per observation and every orbit file is fetched (the
archive stores an observation as several ``pca/*.evt.gz`` files).  Each result
is checkpointed to ``work/multiscale_parts/<key>/<obsid>.json`` and merged
atomically, so a crash or a partial rerun never destroys previous work.

    python pipeline/multiscale_survey.py --key 4U1728 --workers 4
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _fit, _pds
from Tools.events import barycenter_linear, gti_mask, read_events
from pipeline import io_layout
from pipeline.statistics import sigma_from_p

SCALES = (1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0,
          512.0, 1024.0, 2048.0, 4096.0, 8192.0)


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


def _top_peaks(freq, power, fmin, fmax, n=3):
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
    # Wider than 0.06*f0: a Q=20-30 kHz QPO has FWHM 30-40 Hz, so the old
    # +-0.06*f0 window truncated the line and biased the local continuum.
    half = max(8.0, 0.06 * f0)
    mask = (freq >= max(fmin, f0 - half)) & (freq <= min(fmax, f0 + half))
    f, p = freq[mask], power[mask]
    if f.size < 20:
        return None
    # Average (do not sum) when decimating.  Summing multiplied the power by k
    # and the quoted rms by sqrt(k); the mean keeps the fractional-rms
    # normalisation, so the fitted Lorentzian rms is the integrated rms.
    k = max(1, f.size // 2000)
    n = (f.size // k) * k
    f = f[:n].reshape(-1, k).mean(axis=1)
    p = p[:n].reshape(-1, k).mean(axis=1)
    local_m = m * k
    band = np.ones(f.size, bool)
    r0 = _fit(f, p, local_m, float(f[0]), float(f[-1]), 0, [])
    best = None
    for q in (5.0, 20.0, 50.0, 100.0):
        rms0 = max(np.sqrt(max(p.max() * np.pi * f0 / (2 * q), 0.0)) * 0.1, 1e-3)
        r1 = _fit(f, p, local_m, float(f[0]), float(f[-1]), 1, [(f0, q, rms0)])
        db = _bic(r0, 0, band.sum()) - _bic(r1, 1, band.sum())
        if best is None or db > best[0]:
            best = (db, r1)
    db, res = best
    fpk = float(res.x[1])
    qpk = float(res.x[2])
    hwhm = fpk / (2.0 * max(qpk, 1e-9))
    df = float(f[1] - f[0])
    rms_fit = float(res.x[3])
    # Diagnostic integrated excess (E1): Lorentzian band +/-3 FWHM, continuum
    # from sidebands outside the line, no positive-clipping (which biases noise
    # upward).  epsilon corrects for the part of the line outside the band.
    W = 3.0 * max(2.0 * hwhm, 2.0 * df)
    lo, hi = max(float(f[0]), fpk - W), min(float(f[-1]), fpk + W)
    inband = (f >= lo) & (f <= hi)
    side = (((f - fpk) >= 2.5 * W) | ((fpk - f) >= 2.5 * W))
    if side.sum() >= 10:
        C = float(np.mean(p[side]))
        cm = "sideband_mean"
    else:
        C = float(np.mean(p[inband]))
        cm = "window_mean"
    eps = (np.arctan((hi - fpk) / hwhm) + np.arctan((fpk - lo) / hwhm)) / np.pi
    eps = max(float(eps), 1e-3)
    excess = float(np.sum(p[inband] - C) * df)
    rms_int = float(np.sqrt(max(excess, 0.0) / eps))
    resolved = (2.0 * hwhm) > (2.0 * df)
    peak_ratio = float(p.max() / max(np.median(p), 1e-30))
    sigma = sigma_from_p(np.exp(-peak_ratio))
    return {"frequency_hz": fpk, "quality_factor": qpk,
            "rms_fraction": rms_fit if resolved else rms_int,
            "rms_fitted": rms_fit, "rms_integrated": rms_int,
            "rms_method": "lorentzian_fit" if resolved else "integrated_excess",
            "fwhm_hz": float(2.0 * hwhm), "epsilon": eps, "continuum": C,
            "continuum_method": cm, "delta_bic": float(db),
            "peak_over_median": peak_ratio, "peak_sigma": sigma,
            "n_segments": int(m)}


def _event_urls(item, single_file=False):
    """All ``pca/*.evt.gz`` URLs for an observation (fall back to ``url``)."""
    if single_file:
        return [item["url"]]
    if item.get("urls"):
        return list(item["urls"])
    url = item["url"]
    base = url.rsplit("/", 1)[0] + "/"
    try:
        html = subprocess.run(["curl", "-sfL", "--max-time", "60", base],
                              capture_output=True, text=True).stdout
        names = sorted(set(re.findall(r'href="([^"/]+\.evt\.gz)"', html)))
        if names:
            return [base + n for n in names]
    except Exception:
        pass
    return [url]


def _valid_evt(path):
    """True if the cached file is a complete FITS event table with TIME."""
    try:
        from astropy.io import fits
        with fits.open(path) as hdul:
            return any(getattr(h, "columns", None) is not None
                       and "TIME" in h.columns.names for h in hdul)
    except Exception:
        return False


def _download(item, key, single_file=False):
    """Download and cache every orbit file; returns a list of paths."""
    dest_dir = io_layout.WORK_ROOT / "multiscale" / key / str(item["obsid"])
    dest_dir.mkdir(parents=True, exist_ok=True)
    out = []
    for url in _event_urls(item, single_file):
        name = url.rsplit("/", 1)[-1]
        dest = dest_dir / name
        if dest.exists() and dest.stat().st_size > 0 and _valid_evt(dest):
            out.append(dest)
            continue
        try:
            dest.unlink()
        except FileNotFoundError:
            pass
        r = subprocess.run(["curl", "-sfL", "--max-time", "900", "-o", str(dest), url])
        if r.returncode == 0 and dest.exists() and dest.stat().st_size > 0:
            out.append(dest)
        else:
            try:
                dest.unlink()
            except FileNotFoundError:
                pass
    return out


def _analyse(paths, item, cfg):
    times, channels, gtis = [], [], []
    mjdref = 49353.0
    for path in paths:
        ev = read_events(str(path), barycenter=False, event_bit=cfg["event_bit"])
        mjdref = float(ev.meta.get("mjdref", mjdref))
        # TIMEZERO differs between orbit files; GTIs shift with the events.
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
    if t.size > 1:
        keep = np.ones(t.size, bool)
        keep[1:] = np.diff(t) > 0
        t, ch = t[keep], ch[keep]
    gtis = _merge_gtis(gtis)
    if t.size < 5000:
        return {**item, "error": "too few events"}
    # Keep the returned GTIs: barycenter_linear shifts both times and GTIs.
    # Discarding gout and binning shifted times against the original GTIs drops
    # c0 seconds of events (c0 can be hundreds of seconds) and zero-fills bins.
    t, gtis, _ = barycenter_linear(t, gtis, ra_deg=item["ra_deg"], dec_deg=item["dec_deg"],
                                   mjdref=mjdref, timezero=0.0)
    timedel = float(item.get("timedel_s") or 0.0)
    dt = max(cfg["dt_s"], timedel or 0.0)
    fmax = min(cfg["f_max"], 0.45 / dt)
    fmin = cfg["f_min"]
    if fmax <= fmin + 20:
        return {**item, "error": f"Nyquist {0.5/dt:.0f} Hz too low"}
    soft = (ch >= 0) & (ch <= 8)
    mid = (ch >= 8) & (ch <= 18)
    live = sum(b - a for a, b in gtis)
    rate = t.size / max(live, 1.0)
    hardness = mid.sum() / max(soft.sum(), 1)
    out = {**item, "timedel_s": timedel, "dt_s": dt, "nyquist_hz": 0.5 / dt,
           "fmin_hz": float(fmin), "fmax_used": float(fmax), "rate": rate,
           "hardness": hardness, "n_event_files": len(paths),
           "n_events": int(t.size), "scales": {}}
    m = (ch >= 0) & (ch <= 36)
    # GTIs are honoured: gap bins are dropped, not zero-filled.
    _, c_all, _ = _bin(t[m], gtis, dt)
    for seg in cfg.get("scales", SCALES):
        if live < 1.5 * seg:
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
        out["scales"][str(int(seg))] = {"mean_rate": mean_rate,
                                        "n_segments": int(nseg),
                                        "candidates": rows}
    return out


def _merge_result(old, new):
    """Merge one observation's result, preserving scales from earlier runs."""
    if old is None:
        return new
    if "scales" not in new:
        return old
    out = dict(old)
    out.update({k: v for k, v in new.items() if k != "scales"})
    scales = dict(old.get("scales", {}))
    scales.update(new.get("scales", {}))
    out["scales"] = scales
    return out


def _worker(item, cfg, key, parts_dir, single_file=False):
    paths = _download(item, key, single_file)
    if not paths:
        out = {**item, "error": "download failed"}
    else:
        try:
            out = _analyse(paths, item, cfg)
        except Exception as exc:
            out = {**item, "error": f"{type(exc).__name__}: {exc}"}
    tmp = parts_dir / f".{item['obsid']}.tmp"
    tmp.write_text(json.dumps(out) + "\n")
    os.replace(tmp, parts_dir / f"{item['obsid']}.json")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", required=True)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--workers", type=int, default=max(1, min(4, os.cpu_count() - 2)))
    ap.add_argument("--dt", type=float, default=1.0 / 2048.0)
    ap.add_argument("--f-min", type=float, default=100.0)
    ap.add_argument("--f-max", type=float, default=1200.0)
    ap.add_argument("--event-bit", type=int, default=0)
    ap.add_argument("--obsids", default=None, help="comma-separated obsids")
    ap.add_argument("--single-file", action="store_true",
                    help="use only item[url] (one orbit), not every pca/*.evt.gz")
    ap.add_argument("--force", action="store_true",
                    help="re-analyse observations that already have a checkpoint")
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
    parts_dir = io_layout.WORK_ROOT / "multiscale_parts" / args.key
    parts_dir.mkdir(parents=True, exist_ok=True)
    if not args.force:
        # Resume: a completed observation is never re-downloaded or re-analysed.
        items = [it for it in items if not (parts_dir / f"{it['obsid']}.json").exists()]

    results = []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(_worker, it, cfg, args.key, parts_dir, args.single_file): it
                for it in items}
        for i, fut in enumerate(cf.as_completed(futs), 1):
            r = fut.result()
            results.append(r)
            n = sum(len(v["candidates"]) for v in r.get("scales", {}).values())
            print(f"[{i}/{len(items)}] {r['obsid']}: cand={n} err={r.get('error')}",
                  flush=True)

    merged = {}
    final = survey / "multiscale_survey.json"
    if final.exists():
        try:
            for r in json.loads(final.read_text()).get("results", []):
                merged[r["obsid"]] = r
        except Exception:
            pass
    for p in parts_dir.glob("*.json"):
        try:
            r = json.loads(p.read_text())
        except Exception:
            continue
        merged[r["obsid"]] = _merge_result(merged.get(r["obsid"]), r)
    for r in results:
        merged[r["obsid"]] = _merge_result(merged.get(r["obsid"]), r)
    out_rows = sorted(
        merged.values(),
        key=lambda r: -sum(len(v.get("candidates", [])) for v in r.get("scales", {}).values()))
    tmp = final.with_suffix(".json.tmp")
    tmp.write_text(json.dumps({"source": data["source"], "results": out_rows},
                              indent=2) + "\n")
    os.replace(tmp, final)
    print("->", final, f"({len(out_rows)} observations)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
