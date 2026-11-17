"""FITS ingestion: turn a raw timing product into one canonical light curve.

Supported inputs
----------------
* X-ray **event lists** (NICER, XMM-Newton EPIC, NuSTAR, RXTE, HXMT) with a
  ``TIME`` column, optional ``PI``/``ENERGY``, and a ``GTI`` extension.
* **Light-curve** FITS products (XMM PN, RXTE PCA/ASM/HEXTE, MAXI, Swift,
  Fermi-LAT, TESS, ground-based optical/radio tables) with time + rate/counts.

The canonical product is deliberately dumb: ``TIME`` (s), ``RATE``
(counts/s), ``ERROR``, ``COUNTS``.  Everything method-specific happens in the
tool, not here.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass

from pipeline import missions
from pathlib import Path

import numpy as np

TIME_NAMES = ("TIME", "time", "MJD", "mjd", "JD", "jd", "BMJD", "bmjd", "TDB", "tdb")
RATE_NAMES = ("RATE", "rate", "COUNTS", "counts", "COUNT", "count", "FLUX", "flux",
              "SAP_FLUX", "PDCSAP_FLUX", "sap_flux", "pdcsap_flux", "INTENSITY", "intensity")
ERROR_NAMES = ("ERROR", "error", "ERR", "err", "FLUX_ERR", "flux_err", "SAP_FLUX_ERR",
               "PDCSAP_FLUX_ERR", "sap_flux_err", "pdcsap_flux_err", "EERROR", "eerror")


@dataclass
class Ingested:
    time: np.ndarray
    rate: np.ndarray
    error: np.ndarray
    counts: np.ndarray | None
    meta: dict


def _array(table, name):
    """Return a float ndarray, converting masked columns to NaN."""
    col = table[name]
    if hasattr(col, "mask"):
        return np.asarray(np.ma.filled(np.ma.asarray(col, dtype=float), np.nan), dtype=float)
    return np.asarray(col, dtype=float)


def _find_col(table, names):
    for n in names:
        if n in table.colnames:
            return n
    lower = {c.lower(): c for c in table.colnames}
    for n in names:
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def _read_gti(path: str | Path) -> list[tuple[float, float]]:
    from astropy.table import Table
    from astropy.io import fits
    with fits.open(path, memmap=True) as hdul:
        names = [h.name for h in hdul]
        gname = next((n for n in ("GTI", "SRC_GTIS", "STD_GTI") if n in names), None)
        if gname is None:
            return []
        g = Table.read(hdul[gname])
        start = _find_col(g, ("START", "start", "TSTART"))
        stop = _find_col(g, ("STOP", "stop", "TSTOP"))
        if start is None or stop is None:
            return []
        return [(float(a), float(b)) for a, b in zip(g[start], g[stop])]


def _ebounds(path: str | Path) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    from astropy.table import Table
    from astropy.io import fits
    with fits.open(path, memmap=True) as hdul:
        if "EBOUNDS" not in [h.name for h in hdul]:
            return None
        e = Table.read(hdul["EBOUNDS"])
        ch = _find_col(e, ("CHANNEL", "channel"))
        lo = _find_col(e, ("E_MIN", "e_min", "EMIN"))
        hi = _find_col(e, ("E_MAX", "e_max", "EMAX"))
        if not all((ch, lo, hi)):
            return None
        return np.asarray(e[ch], int), np.asarray(e[lo], float), np.asarray(e[hi], float)


def _gti_mask(time, gtis):
    mask = np.zeros(time.size, dtype=bool)
    for a, b in gtis:
        mask |= (time >= a) & (time <= b)
    return mask


def _bin_events(time, gtis, bin_time, t0=None, t1=None):
    if gtis:
        t0 = float(t0 if t0 is not None else min(g[0] for g in gtis))
        t1 = float(t1 if t1 is not None else max(g[1] for g in gtis))
        exposure_mask = lambda x: _gti_mask(x, gtis)
    else:
        t0 = float(t0 if t0 is not None else time.min())
        t1 = float(t1 if t1 is not None else time.max())
        exposure_mask = None

    edges = np.arange(t0, t1 + bin_time, bin_time)
    if edges.size < 3:
        raise ValueError("observation shorter than two bins")
    counts_all, _ = np.histogram(time, bins=edges)
    counts_all = counts_all.astype(float)

    # Per-bin live time from the GTIs; no GTIs means full exposure.
    live = np.full(counts_all.size, bin_time, float)
    if gtis:
        live = np.zeros(counts_all.size, float)
        for a, b in gtis:
            lo = max(a, edges[0])
            hi = min(b, edges[-1])
            if hi <= lo:
                continue
            i0 = int(np.searchsorted(edges, lo, side="right") - 1)
            i1 = int(np.searchsorted(edges, hi, side="left"))
            for i in range(max(i0, 0), min(i1, counts_all.size)):
                live[i] += max(0.0, min(hi, edges[i + 1]) - max(lo, edges[i]))
    good = live > 0.25 * bin_time
    rate = np.where(live > 0, counts_all / np.maximum(live, 1e-9), 0.0)
    error = np.where(live > 0, np.sqrt(counts_all) / np.maximum(live, 1e-9), 0.0)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return centers[good], rate[good], error[good], counts_all[good], live[good], edges


def _maybe_barycenter(time, meta):
    """Apply a barycentric correction with astropy when coordinates exist."""
    if not meta.get("barycenter"):
        return time, False
    ra, dec = meta.get("ra_deg"), meta.get("dec_deg")
    if ra is None or dec is None:
        meta.setdefault("warnings", []).append("barycenter requested but ra_deg/dec_deg missing; skipped")
        return time, False
    try:
        from astropy.coordinates import SkyCoord
        from astropy.time import Time
        import astropy.units as u
        # The input times are seconds relative to an MJD reference.
        t = Time(meta.get("t0_mjd", 60000.0), format="mjd", scale=meta.get("time_scale", "utc"))
        t = t + (time * u.s)
        corr = t.light_travel_time(SkyCoord(ra, dec, unit="deg"), kind="barycentric")
        return time + corr.to_value(u.s), True
    except Exception as exc:
        meta.setdefault("warnings", []).append(f"barycentric correction failed: {exc}")
        return time, False


def load_events(path, cfg, meta):
    from astropy.table import Table
    from astropy.io import fits

    with fits.open(path, memmap=True) as hdul:
        names = [h.name for h in hdul]
        ev_name = cfg.get("events_hdu") or next(
            (n for n in names if n.upper() in ("EVENTS", "EVENT", "EVENTS_0")), None)
        if ev_name is None:
            # fall back to the first table with TIME and >100 rows
            for h in hdul:
                if h.data is not None and getattr(h.data, "columns", None) is not None and "TIME" in h.columns.names:
                    ev_name = h.name
                    break
        if ev_name is None:
            raise ValueError(f"{path}: no EVENTS extension")
        table = Table.read(hdul[ev_name])
        tcol = _find_col(table, ("TIME", "time"))
        if tcol is None:
            raise ValueError(f"{path}: EVENTS has no TIME column")
        time = np.asarray(table[tcol], float)
        ecol = _find_col(table, ("ENERGY", "energy", "PI", "pi"))
        energy = np.asarray(table[ecol], float) if ecol else None
        meta["event_hdu"] = ev_name
        meta["event_columns"] = list(table.colnames)

        mission = cfg.get("mission") or meta.get("mission")
        e_lo, e_hi = missions.energy_defaults(
            mission, cfg.get("energy_min_kev"), cfg.get("energy_max_kev"))
        if energy is not None and ecol.lower() == "pi":
            eb = _ebounds(path)
            if eb is not None:
                ch, lo, hi = eb
                keep = (lo >= e_lo) & (hi <= e_hi)
                channels = ch[keep]
                sel = np.isin(energy.astype(int), channels)
                time, energy = time[sel], energy[sel]
                meta["energy_range_kev"] = [e_lo, e_hi]
                meta["pi_calibration"] = "EBOUNDS"
            else:
                scale = cfg.get("pi_scale_kev") or missions.pi_scale_kev(mission)
                if scale:
                    energy = energy * float(scale)
                    sel = (energy >= e_lo) & (energy <= e_hi)
                    time = time[sel]
                    meta["energy_range_kev"] = [e_lo, e_hi]
                    meta["pi_scale_kev"] = float(scale)
                    meta["pi_calibration"] = f"mission:{mission}" if mission else "manifest:pi_scale_kev"
                elif cfg.get("allow_unfiltered_energy", False):
                    meta.setdefault("warnings", []).append(
                        "PI column without EBOUNDS or a known PI scale: energy filter NOT applied "
                        "(allow_unfiltered_energy=true)")
                    meta["pi_calibration"] = "none"
                else:
                    raise ValueError(
                        "PI column without EBOUNDS and no PI scale. "
                        "Set ingest.mission (nicer/xmm/nustar/swift) or ingest.pi_scale_kev; "
                        "use allow_unfiltered_energy=true only for a documented exception.")
        elif energy is not None:
            sel = (energy >= e_lo) & (energy <= e_hi)
            time = time[sel]
            meta["energy_range_kev"] = [e_lo, e_hi]
            meta["pi_calibration"] = "ENERGY column"

    gtis = _read_gti(path)
    meta["n_gti"] = len(gtis)
    if gtis:
        time = time[_gti_mask(time, gtis)]
        meta["gti_exposure_s"] = float(sum(b - a for a, b in gtis))

    if time.size < 16:
        raise ValueError("fewer than 16 selected events")

    bin_time = cfg.get("bin_time_s")
    if not bin_time:
        span = float(time.max() - time.min())
        bin_time = max(span / 200_000.0, 0.05)
    bin_time = float(bin_time)
    t, r, e, counts, live, edges = _bin_events(time, gtis, bin_time,
                                               t0=cfg.get("t0"), t1=cfg.get("t1"))
    meta["bin_time_s"] = bin_time
    meta["bins_total"] = int(edges.size - 1)
    meta["bins_used"] = int(t.size)
    meta["live_time_s"] = float(live.sum())
    meta["gti_fraction"] = float(live.sum() / (edges[-1] - edges[0])) if edges[-1] > edges[0] else 0.0
    meta["gti"] = [(a - edges[0], b - edges[0]) for a, b in gtis]
    return t, r, e, counts, meta


def load_lightcurve_table(path, cfg, meta):
    from astropy.table import Table
    from astropy.io import fits

    hdu = cfg.get("lightcurve_hdu")
    if hdu:
        table = Table.read(path, hdu=hdu)
    else:
        try:
            table = Table.read(path)
        except Exception:
            with fits.open(path, memmap=True) as hdul:
                cand = [h for h in hdul if h.data is not None and getattr(h.data, "columns", None) is not None]
                if not cand:
                    raise ValueError(f"{path}: no table HDU")
                table = Table.read(hdul[cand[0].name])
    tcol = cfg.get("time_column") or _find_col(table, TIME_NAMES)
    rcol = cfg.get("rate_column") or _find_col(table, RATE_NAMES)
    if tcol is None or rcol is None:
        raise ValueError(f"{path}: cannot identify time/rate columns among {table.colnames}")
    ecol = cfg.get("error_column") or _find_col(table, ERROR_NAMES)
    qcol = cfg.get("quality_column") or ("QUALITY" if "QUALITY" in table.colnames else None)
    meta["lightcurve_columns"] = list(table.colnames)

    t_raw = _array(table, tcol)
    y = _array(table, rcol)
    gti_raw = _read_gti(path)
    unit = str(getattr(table[tcol], "unit", "") or "")
    header_unit = str(table.meta.get("TUNIT1", "") or "")
    unit_l = unit.lower()
    header_l = header_unit.lower()
    if cfg.get("time_unit_days") or "day" in unit_l or "day" in header_l:
        days = True
    elif cfg.get("time_unit_seconds") or unit_l.strip() == "s" or header_l.strip() == "s":
        days = False
    else:
        # Fallback: an unlabelled large number is almost always MJD/JD days.
        days = bool(np.nanmedian(t_raw) > 1e5)
    t0_raw = float(np.nanmin(t_raw))
    if days:  # MJD/JD/BTJD -> seconds from first sample
        t = (t_raw - t0_raw) * 86400.0
        meta["time_input_scale"] = "days->s"
        meta["gti"] = [((a - t0_raw) * 86400.0, (b - t0_raw) * 86400.0) for a, b in gti_raw]
    else:
        t = t_raw - t0_raw
        meta["gti"] = [((a - t0_raw), (b - t0_raw)) for a, b in gti_raw]
    if ecol:
        err = _array(table, ecol)
    else:
        err = None

    good = np.isfinite(t) & np.isfinite(y)
    if qcol and qcol in table.colnames:
        q = _array(table, qcol)
        qmax = float(cfg.get("quality_max", 0))
        good &= np.isfinite(q) & (q <= qmax)
    t, y = t[good], y[good]
    if err is not None:
        err = err[good]
        err = np.where(np.isfinite(err) & (err >= 0), err, np.nan)
    order = np.argsort(t)
    t, y = t[order], y[order]
    if err is not None:
        err = err[order]
    if t.size < 8:
        raise ValueError("fewer than 8 finite light-curve points")

    # Counts vs rate: keep counts when present, otherwise reconstruct.
    if rcol.lower() in ("counts", "count"):
        dt = cfg.get("bin_time_s") or float(np.median(np.diff(t)))
        counts = y.astype(float)
        rate = counts / dt
        error = np.sqrt(np.maximum(counts, 0)) / dt if err is None else err / dt
        meta["bin_time_s"] = dt
    else:
        rate = y.astype(float)
        dt = cfg.get("bin_time_s") or float(np.median(np.diff(t)))
        counts = np.maximum(rate * dt, 0.0)
        if err is None:
            error = np.sqrt(np.maximum(counts, 1.0)) / dt
            meta.setdefault("warnings", []).append("no error column: Poisson errors assumed")
        else:
            error = err.astype(float)
        meta["bin_time_s"] = dt
    return t, rate, error, counts, meta


def ingest(path: str | Path, cfg: dict | None = None, manifest: dict | None = None) -> Ingested:
    """Ingest one raw product into the canonical time/rate/error/counts form."""
    cfg = dict(cfg or {})
    meta = dict(manifest or {})
    meta.setdefault("warnings", [])
    path = Path(path)
    kind = cfg.get("kind")
    if kind is None:
        kind = "events" if _looks_like_events(path) else "lightcurve"
    meta["input_file"] = path.name
    meta["input_kind"] = kind
    meta["input_sha256"] = _sha256(path)

    if kind == "events":
        t, r, e, c, meta = load_events(path, cfg, meta)
    else:
        t, r, e, c, meta = load_lightcurve_table(path, cfg, meta)

    t, bary = _maybe_barycenter(t, meta)
    meta["barycentric"] = bary
    meta["t0_mjd"] = meta.get("t0_mjd")
    return Ingested(time=t, rate=r, error=e, counts=c, meta=meta)


def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def _looks_like_events(path: Path) -> bool:
    try:
        from astropy.io import fits
        with fits.open(path, memmap=True) as hdul:
            names = [h.name.upper() for h in hdul]
            if "EVENTS" in names:
                return True
            for h in hdul:
                if h.data is not None and getattr(h.data, "columns", None) is not None:
                    cols = [c.name.upper() for c in h.columns]
                    if "TIME" in cols and ("PI" in cols or "ENERGY" in cols):
                        return True
        return False
    except Exception:
        return False


def inspect(path: str | Path) -> dict:
    """Human/machine-readable description of a FITS product."""
    from astropy.io import fits
    path = Path(path)
    out = {"path": str(path), "size_mb": round(path.stat().st_size / 1e6, 2),
           "kind": "events" if _looks_like_events(path) else "lightcurve", "hdus": []}
    with fits.open(path, memmap=True) as hdul:
        for h in hdul:
            item = {"name": h.name, "shape": list(h.data.shape) if h.data is not None else None}
            if h.data is not None and getattr(h.data, "columns", None) is not None:
                item["columns"] = list(h.columns.names)
            out["hdus"].append(item)
        out["has_gti"] = "GTI" in [x.name for x in hdul]
    return out
