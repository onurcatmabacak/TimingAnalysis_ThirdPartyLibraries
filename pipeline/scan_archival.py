"""Bulk-scan archival RXTE observations for kHz QPOs.

For one source, download the longest PCA event files, analyse them in parallel
(one process per observation) and aggregate every multi-Lorentzian candidate
with its Delta-BIC, Q, rms and segment-scan evidence.

    python pipeline/scan_archival.py --name "4U 1636-53" --key 4U1636 \
        --max-obs 12 --workers 4

Results:
    outputs/archival_survey/<key>/survey.json
    outputs/archival_survey/<key>/survey.csv
    work/archival/<key>/*.evt.gz
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _bin, _find_seeds, _fit, _pds, _select
from Tools.events import barycenter_linear, gti_mask, read_events
from pipeline import fetch_rxte, io_layout


def _candidates(name, max_obs, min_exposure=1000.0):
    rows = fetch_rxte._links(name, obsid=None)
    rows = [r for r in rows if r[1] >= min_exposure]
    rows.sort(key=lambda r: -r[1])
    out = []
    for obsid, exposure, base, ra, dec in rows:
        if len(out) >= max_obs:
            break
        url = fetch_rxte._event_url(base)
        if url:
            out.append({"obsid": obsid, "exposure_s": exposure, "url": url,
                        "ra_deg": ra, "dec_deg": dec})
    return out


def _download(item, key):
    dest = io_layout.WORK_ROOT / "archival" / key / f"{item['obsid']}.evt.gz"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return {**item, "path": str(dest)}
    r = subprocess.run(["curl", "-sfL", "--max-time", "900", "-o", str(dest), item["url"]])
    if r.returncode or not dest.exists():
        return None
    return {**item, "path": str(dest)}


def _analyse(item, cfg):
    try:
        ev = read_events(item["path"], barycenter=False, event_bit=cfg.get("event_bit", 1))
        if ev.time.size < 1000:
            return {**item, "error": "too few events"}
        timedel = float(ev.meta.get("timedel_s") or 0.0)
        if timedel and 0.5 / timedel < cfg["f_max_hz"] * 0.9:
            return {**item, "error": f"TIMEDEL {timedel*1e3:.2f} ms (Nyquist {0.5/timedel:.0f} Hz)"}
        time = _select(ev, bands=cfg["bands_pha"])
        time = time[gti_mask(time, ev.gtis)]
        if time.size < 1000:
            return {**item, "error": "too few selected events"}
        time, gtis, _ = barycenter_linear(time, ev.gtis, ra_deg=item["ra_deg"],
                                          dec_deg=item["dec_deg"],
                                          mjdref=ev.meta.get("mjdref", 49353.0),
                                          timezero=ev.meta.get("timezero", 0.0))
        seg = float(cfg["segment_s"])
        step = seg / 2.0
        fmin, fmax = cfg["f_min_hz"], cfg["f_max_hz"]
        dt = max(cfg["dt_s"], timedel or 0.0)
        best = None
        nwin = 0
        for a, b in gtis:
            t0 = a
            while t0 + seg <= b:
                sel = (time >= t0) & (time < t0 + seg)
                nwin += 1
                if sel.sum() >= cfg.get("min_counts", 500):
                    t, c, _ = _bin(time[sel], [(t0, t0 + seg)], dt)
                    freq, power, m, mean_rate = _pds(c, dt, seg)
                    band = (freq >= fmin) & (freq <= fmax)
                    if band.sum() >= 10:
                        r0 = _fit(freq, power, m, fmin, fmax, 0, [])
                        seeds = _find_seeds(freq, power, fmin, fmax, 1)
                        if seeds:
                            r1 = _fit(freq, power, m, fmin, fmax, 1, seeds)
                            db = _bic(r0, 0, int(band.sum())) - _bic(r1, 1, int(band.sum()))
                            cand = {"time_s": float(t0), "frequency_hz": float(r1.x[1]),
                                    "quality_factor": float(r1.x[2]),
                                    "rms_fraction": float(r1.x[3]),
                                    "delta_bic": float(db), "n_events": int(sel.sum()),
                                    "mean_rate": mean_rate}
                            if best is None or cand["delta_bic"] > best["delta_bic"]:
                                best = cand
                t0 += step
        if best is None:
            return {**item, "error": "no analysable segment"}
        return {**item, "timedel_s": timedel, "n_windows": nwin,
                "max_delta_bic": best["delta_bic"], "segment_best": best}
    except Exception as exc:
        return {**item, "error": f"{type(exc).__name__}: {exc}"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--name", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--max-obs", type=int, default=12)
    ap.add_argument("--min-exposure", type=float, default=1000.0)
    ap.add_argument("--workers", type=int, default=max(1, min(4, os.cpu_count() - 2)))
    ap.add_argument("--dt", type=float, default=1.0 / 4096.0)
    ap.add_argument("--segment-s", type=float, default=256.0)
    ap.add_argument("--max-duration-s", type=float, default=2000.0)
    ap.add_argument("--f-min", type=float, default=100.0)
    ap.add_argument("--f-max", type=float, default=1200.0)
    ap.add_argument("--event-bit", type=int, default=1)
    args = ap.parse_args()
    cfg = {"dt_s": args.dt, "segment_s": args.segment_s,
           "max_duration_s": args.max_duration_s, "f_min_hz": args.f_min,
           "f_max_hz": args.f_max, "bands_pha": [[0, 8], [8, 18], [18, 36]],
           "event_bit": args.event_bit}
    items = _candidates(args.name, args.max_obs, args.min_exposure)
    print(f"{args.name}: {len(items)} observations with PCA event files")
    with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
        downloaded = [x for x in pool.map(lambda it: _download(it, args.key), items) if x]
    print(f"downloaded {len(downloaded)} event files")
    results = []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(_analyse, item, cfg): item for item in downloaded}
        for fut in cf.as_completed(futures):
            row = fut.result()
            results.append(row)
            tag = row.get("error") or f"max dBIC {row.get('max_delta_bic', 0):.1f} f={row.get('segment_best', {}).get('frequency_hz', 0):.2f}"
            print(f"  {row['obsid']}: {tag}")
    results.sort(key=lambda r: -float(r.get("max_delta_bic", -1e9)))
    out = io_layout.OUTPUT_ROOT / "archival_survey" / args.key
    out.mkdir(parents=True, exist_ok=True)
    (out / "survey.json").write_text(json.dumps({"source": args.name, "key": args.key,
                                                  "n_observations": len(results),
                                                  "results": results}, indent=2) + "\n")
    import csv
    keys = ["obsid", "exposure_s", "timedel_s", "n_windows", "max_delta_bic",
            "segment_best", "error", "url"]
    with open(out / "survey.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in results:
            w.writerow(r)
    print(f"-> {out / 'survey.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
