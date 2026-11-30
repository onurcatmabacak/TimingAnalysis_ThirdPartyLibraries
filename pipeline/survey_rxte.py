"""Survey every RXTE PCA event observation of one source for kHz QPOs.

Parallel, disk-bounded: each worker downloads one event file, scans 256 s
windows, keeps significant candidates and deletes the raw file.  Results are
cached per observation under ``work/archival_survey_cache``.

    python pipeline/survey_rxte.py --key 4U1636 --workers 6 --limit 0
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _find_seeds, _fit, _pds, _select
from Tools.events import barycenter_linear, gti_mask, read_events
from pipeline import io_layout


def _scan(path, item, cfg):
    ev = read_events(path, barycenter=False, event_bit=cfg["event_bit"])
    if ev.time.size < 5000:
        return {"obsid": item["obsid"], "error": "too few events"}
    timedel = float(ev.meta.get("timedel_s") or 0.0)
    fmax_eff = min(cfg["f_max_hz"], 0.45 / timedel) if timedel else cfg["f_max_hz"]
    if fmax_eff <= cfg["f_min_hz"] + 20:
        return {"obsid": item["obsid"], "error": f"Nyquist {0.5/timedel:.0f} Hz too low"}
    time = _select(ev, bands=cfg["bands_pha"])
    time = time[gti_mask(time, ev.gtis)]
    if time.size < 5000:
        return {"obsid": item["obsid"], "error": "too few selected events"}
    time, gtis, _ = barycenter_linear(time, ev.gtis, ra_deg=cfg["ra_deg"],
                                      dec_deg=cfg["dec_deg"],
                                      mjdref=ev.meta.get("mjdref", 49353.0),
                                      timezero=ev.meta.get("timezero", 0.0))
    seg = float(cfg["segment_s"]); step = seg / 2.0
    fmin, fmax = cfg["f_min_hz"], fmax_eff
    dt = max(cfg["dt_s"], timedel or 0.0)
    windows = []
    nwin = 0
    for a, b in gtis:
        t0 = a
        while t0 + seg <= b:
            sel = (time >= t0) & (time < t0 + seg)
            nwin += 1
            if sel.sum() >= cfg["min_counts"]:
                t, c, _ = _bin(time[sel], [(t0, t0 + seg)], dt)
                freq, power, m, mean_rate = _pds(c, dt, seg)
                band = (freq >= fmin) & (freq <= fmax)
                if band.sum() >= 10:
                    r0 = _fit(freq, power, m, fmin, fmax, 0, [])
                    seeds = _find_seeds(freq, power, fmin, fmax, 1)
                    if seeds:
                        r1 = _fit(freq, power, m, fmin, fmax, 1, seeds)
                        db = _bic(r0, 0, int(band.sum())) - _bic(r1, 1, int(band.sum()))
                        if db > 5.0:
                            windows.append({"time_s": float(t0),
                                            "frequency_hz": float(r1.x[1]),
                                            "quality_factor": float(r1.x[2]),
                                            "rms_fraction": float(r1.x[3]),
                                            "delta_bic": float(db),
                                            "mean_rate": mean_rate,
                                            "n_events": int(sel.sum())})
            t0 += step
    windows.sort(key=lambda w: -w["delta_bic"])
    return {"obsid": item["obsid"], "exposure_s": item.get("exposure_s"),
            "time_mjd": item.get("time_mjd"), "timedel_s": timedel,
            "f_min_hz": float(fmin), "f_max_hz": float(fmax),
            "dt_s": float(dt), "segment_s": float(seg), "step_s": float(step),
            "event_bit": cfg.get("event_bit"),
            "n_windows": nwin, "n_candidates": len(windows),
            "best_delta_bic": windows[0]["delta_bic"] if windows else -1e9,
            "windows": windows[:40]}


def _worker(item, cfg, cache_dir, tmp_dir):
    cache = cache_dir / f"{item['obsid']}.json"
    if cache.exists():
        try:
            return json.loads(cache.read_text())
        except Exception:
            pass
    dest = tmp_dir / f"{item['obsid']}.evt.gz"
    try:
        r = subprocess.run(["curl", "-sfL", "--max-time", "900", "-o", str(dest),
                            item["url"]])
        if r.returncode or not dest.exists():
            return {"obsid": item["obsid"], "error": "download failed"}
        out = _scan(dest, item, cfg)
    except Exception as exc:
        out = {"obsid": item["obsid"], "error": f"{type(exc).__name__}: {exc}"}
    finally:
        try:
            dest.unlink()
        except FileNotFoundError:
            pass
    cache.write_text(json.dumps(out) + "\n")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--key", required=True)
    ap.add_argument("--workers", type=int, default=max(1, min(6, os.cpu_count() - 2)))
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--dt", type=float, default=1.0 / 4096.0)
    ap.add_argument("--segment-s", type=float, default=256.0)
    ap.add_argument("--f-min", type=float, default=100.0)
    ap.add_argument("--f-max", type=float, default=1200.0)
    ap.add_argument("--event-bit", type=int, default=0,
                    help="Event flag index; 0 = good-event flag (all PCUs) for PPS SE; "
                         "1 selects the PCU-field MSB (PCU4) and biases the survey")
    args = ap.parse_args()
    survey_dir = io_layout.OUTPUT_ROOT / "archival_survey" / args.key
    data = json.loads((survey_dir / "event_observations.json").read_text())
    items = data["observations"]
    if args.limit:
        items = items[:args.limit]
    cache_dir = io_layout.WORK_ROOT / "archival_survey_cache"
    tmp_dir = io_layout.WORK_ROOT / "archival_survey_tmp"
    cache_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir.mkdir(parents=True, exist_ok=True)
    cfg = {"dt_s": args.dt, "segment_s": args.segment_s,
           "f_min_hz": args.f_min, "f_max_hz": args.f_max,
           "bands_pha": [[0, 8], [8, 18], [18, 36]],
           "event_bit": args.event_bit, "min_counts": 500,
           "ra_deg": None, "dec_deg": None}
    # Coordinates are common to the source; take them from the first item.
    ra, dec = None, None
    if items:
        # The enumerator does not carry coordinates; query once.
        from astroquery.heasarc import Heasarc
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        h = Heasarc()
        pos = SkyCoord.from_name(data["source"])
        ra, dec = float(pos.ra.deg), float(pos.dec.deg)
    cfg["ra_deg"], cfg["dec_deg"] = ra, dec
    results = []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(_worker, item, cfg, cache_dir, tmp_dir): item for item in items}
        for i, fut in enumerate(cf.as_completed(futures), 1):
            out = fut.result()
            results.append(out)
            tag = out.get("error") or f"{out.get('best_delta_bic', -99):.1f}"
            print(f"[{i}/{len(items)}] {out['obsid']}: {tag}", flush=True)
    results.sort(key=lambda r: -float(r.get("best_delta_bic", -1e9)))
    out = survey_dir / "survey_windows.json"
    out.write_text(json.dumps({"source": data["source"], "n": len(results),
                                "results": results}, indent=2) + "\n")
    print(f"-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
