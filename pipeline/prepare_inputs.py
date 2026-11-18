"""Prepare one canonical, method-agnostic light curve per source.

Usage::

    python pipeline/prepare_inputs.py --source MAXIJ1820_X-ray
    python pipeline/prepare_inputs.py --all
    python pipeline/prepare_inputs.py --source X --raw some.fits --kind events

The prepared FITS (``work/prepared/<key>/lightcurve.fits``) is the only input
any tool sees.  ``product.json`` records the sampling, gaps, energy band and
provenance that the planner and the report need.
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
from astropy.table import Table

from pipeline import ingest, io_layout


def _stats(lc: ingest.Ingested) -> dict:
    t, r, e = lc.time, lc.rate, lc.error
    dt = np.diff(t)
    baseline = float(t[-1] - t[0]) if t.size > 1 else 0.0
    med = float(np.median(dt)) if dt.size else float("nan")
    reg = float(np.mean(np.abs(dt - med) <= 0.02 * med)) if dt.size else 0.0
    regular = bool(dt.size and np.allclose(dt, med, rtol=0.02, atol=1e-9))
    mean = float(np.mean(r))
    rms = float(np.std(r))
    m = lc.meta
    return {
        "key": m.get("key"),
        "name": m.get("name"),
        "class": m.get("class"),
        "subclass": m.get("subclass"),
        "band": m.get("band"),
        "instrument": m.get("instrument"),
        "obs_id": m.get("obs_id"),
        "ra_deg": m.get("ra_deg"),
        "dec_deg": m.get("dec_deg"),
        "redshift": m.get("redshift"),
        "reference": m.get("reference"),
        "expected_qpo_hz": m.get("expected_qpo_hz"),
        "expected_qpo_band": m.get("expected_qpo_band"),
        "duration_s": baseline,
        "baseline_s": baseline,
        "n_points": int(t.size),
        "dt_median_s": med,
        "dt_min_s": float(np.min(dt)) if dt.size else None,
        "dt_max_s": float(np.max(dt)) if dt.size else None,
        "regular": regular,
        "regularity_fraction": reg,
        "gap_fraction": float(1.0 - reg) if dt.size else None,
        "f_min_hz": 1.0 / baseline if baseline > 0 else None,
        "f_max_hz": 0.5 / med if med and med > 0 else None,
        "time_resolution_hz": 1.0 / baseline if baseline > 0 else None,
        "rate_mean": mean,
        "rate_std": rms,
        "fractional_rms": rms / mean if mean else None,
        "error_median": float(np.nanmedian(e)) if e is not None and np.isfinite(e).any() else None,
        "counts_total": float(np.sum(lc.counts)) if lc.counts is not None else None,
        "energy_range_kev": m.get("energy_range_kev"),
        "barycentric": bool(m.get("barycentric", False)),
        "bin_time_s": m.get("bin_time_s"),
        "n_gti": m.get("n_gti"),
        "gti_fraction": m.get("gti_fraction"),
        "input_file": m.get("input_file"),
        "input_kind": m.get("input_kind"),
        "input_sha256": m.get("input_sha256"),
        "warnings": m.get("warnings", []),
        "mission": m.get("mission"),
        "pi_calibration": m.get("pi_calibration"),
        "truth": m.get("truth"),
        "synthetic": bool(m.get("synthetic", False)),
    }


def prepare(key: str, *, raw: str | None = None, kind: str | None = None,
            force: bool = False, quiet: bool = False) -> dict:
    src = io_layout.load_source(key)
    out = io_layout.ensure_prepared(key, clean=force)
    lc_fits = out / "lightcurve.fits"
    product_path = out / "product.json"

    if lc_fits.exists() and product_path.exists() and not force:
        if not quiet:
            print(f"[skip] {key}: use --force to rebuild")
        return json.loads(product_path.read_text())

    cfg = dict(src.get("ingest", {}))
    if kind:
        cfg["kind"] = kind
    if raw:
        cfg["raw"] = raw
    files = src.get("files", {})
    if raw:
        raw_path = Path(raw)
        if not raw_path.is_absolute():
            raw_path = Path(src["_path"]) / raw
    elif isinstance(files, dict):
        preferred = cfg.get("kind")
        order = ([preferred] if preferred else []) + ["lightcurve", "events", "lc", "evt"]
        raw_path = None
        for role in order:
            if role in files:
                v = files[role]
                raw_path = Path(src["_path"]) / (v[0] if isinstance(v, list) else v)
                break
        if raw_path is None and files:
            v = next(iter(files.values()))
            raw_path = Path(src["_path"]) / (v[0] if isinstance(v, list) else v)
    else:
        candidates = [p for p in (Path(src["_path"]) / "raw").glob("*") if p.is_file()]
        if not candidates:
            raise FileNotFoundError(f"{key}: no raw files; run pipeline/fetch_data.py first")
        raw_path = sorted(candidates)[0]
    if raw_path is None or not raw_path.exists():
        raise FileNotFoundError(f"{key}: raw product not found ({raw_path})")

    lc = ingest.ingest(raw_path, cfg, src)
    lc.meta["key"] = key
    table = Table()
    table["TIME"] = lc.time
    table["RATE"] = lc.rate
    table["ERROR"] = lc.error if lc.error is not None else np.full(lc.time.size, np.nan)
    if lc.counts is not None:
        table["COUNTS"] = lc.counts
    table.meta["OBJECT"] = str(src.get("name", key))
    table.meta["BAND"] = str(src.get("band", ""))
    table.meta["INSTRUME"] = str(src.get("instrument", ""))
    table.meta["OBS_ID"] = str(src.get("obs_id", ""))
    table.meta["TIMEDEL"] = float(np.median(np.diff(lc.time))) if lc.time.size > 1 else 0.0
    table.meta["TSTART"] = float(lc.time[0])
    table.meta["TSTOP"] = float(lc.time[-1])
    table.meta["BARYCORR"] = bool(lc.meta.get("barycentric", False))
    table.write(lc_fits, overwrite=True)
    if lc.meta.get("gti"):
        from astropy.io import fits as _fits
        with _fits.open(lc_fits, mode="append") as hdul:
            gti = _fits.BinTableHDU.from_columns([
                _fits.Column(name="START", format="D", array=[float(a) for a, _ in lc.meta["gti"]]),
                _fits.Column(name="STOP", format="D", array=[float(b) for _, b in lc.meta["gti"]]),
            ], name="GTI")
            hdul.append(gti)

    product = _stats(lc)
    # Synthetic manifests record the injected frequency under ``truth``; tools
    # read ``expected_qpo_hz`` from the product, so propagate it here.
    truth = src.get("truth") or {}
    if not product.get("expected_qpo_hz") and truth.get("qpo_freq_hz"):
        product["expected_qpo_hz"] = float(truth["qpo_freq_hz"])
    if not product.get("expected_qpo_band") and truth.get("qpo_freq_hz"):
        product["expected_qpo_band"] = [0.5 * float(truth["qpo_freq_hz"]),
                                        1.5 * float(truth["qpo_freq_hz"])]
    product["prepared_fits"] = str(lc_fits.relative_to(io_layout.ROOT))
    product["mission"] = lc.meta.get("mission") or cfg.get("mission")
    product["n_gti"] = len(lc.meta.get("gti") or [])
    product["gapped_regular"] = bool(
        (not product.get("regular")) and product["n_gti"] > 0
        and (product.get("regularity_fraction") or 0) > 0.5)
    product["pi_calibration"] = lc.meta.get("pi_calibration")
    if str(lc.meta.get("input_kind")) == "events":
        try:
            product["raw_events"] = str(Path(raw_path).resolve().relative_to(io_layout.ROOT))
        except Exception:
            product["raw_events"] = None
    product_path.write_text(json.dumps(product, indent=2, sort_keys=True) + "\n")
    if not quiet:
        print(f"[ok] {key}: {product['n_points']} bins, {product['duration_s']:.3g} s, "
              f"dt={product['dt_median_s']:.3g} s, regular={product['regular']}")
    return product


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", action="append", default=None)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--raw", default=None)
    ap.add_argument("--kind", choices=("events", "lightcurve"), default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    keys = []
    if args.all:
        keys = [s["key"] for s in io_layout.iter_sources()]
    if args.source:
        keys += args.source
    if not keys:
        ap.error("pass --source KEY or --all")
    out = {}
    for k in dict.fromkeys(keys):
        try:
            out[k] = prepare(k, raw=args.raw, kind=args.kind, force=args.force)
        except Exception as exc:
            print(f"[fail] {k}: {exc}")
            out[k] = {"error": str(exc)}
    return 0 if all("error" not in v for v in out.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
