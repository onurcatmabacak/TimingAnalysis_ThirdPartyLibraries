"""Read archival X-ray event lists (RXTE PCA, XMM EPIC, NICER, NuSTAR).

RXTE PCA event files use ``XTE_SE`` with ``PHA`` and an ``Event`` bitmask;
XMM/NICER use ``EVENTS``/``EVENLI`` with ``PI``.  Times are converted to the
barycentric frame with ``astropy`` when coordinates are available; the
spacecraft contribution is not modelled, only the Earth/Sun term.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

MJDREF_DEFAULT = 49353.0  # RXTE


@dataclass
class Events:
    time: np.ndarray
    energy: np.ndarray | None
    channel: np.ndarray | None
    gtis: list[tuple[float, float]] = field(default_factory=list)
    meta: dict = field(default_factory=dict)
    barycentric: bool = False


def _find_table(hdul):
    for h in hdul:
        if h.data is not None and getattr(h.data, "columns", None) is not None:
            names = list(h.columns.names)
            if "TIME" in names:
                yield h


def _header_mjdref(header):
    if "MJDREF" in header:
        return float(header["MJDREF"])
    if "MJDREFI" in header:
        return float(header["MJDREFI"]) + float(header.get("MJDREFF", 0.0))
    return MJDREF_DEFAULT


def read_events(path: str | Path, *, ra_deg=None, dec_deg=None, barycenter=True,
                event_filter=True, event_bit=1) -> Events:
    from astropy.io import fits

    path = Path(path)
    with fits.open(path, memmap=True) as hdul:
        table = None
        name = None
        table_header = None
        for h in _find_table(hdul):
            # Prefer an event extension over a light-curve-like table.
            if h.name.upper() in ("XTE_SE", "EVENTS", "EVENT", "EVENLI", "EVENTS_0"):
                table, name, table_header = h.data, h.name, h.header
                break
        if table is None:
            for h in _find_table(hdul):
                table, name, table_header = h.data, h.name, h.header
                break
        if table is None:
            raise ValueError(f"{path}: no table with a TIME column")
        names = list(table.columns.names)
        time = np.asarray(table["TIME"], float)
        channel = None
        for col in ("PI", "PHA", "CHANNEL"):
            if col in names:
                channel = np.asarray(table[col], float)
                break
        # PCA event bitmask: keep the standard good-event pattern (bit 0 set).
        if event_filter and "Event" in names:
            bits = np.asarray(table["Event"]).astype(bool)
            # PCA: bit 1 is the xenon layer, bit 0 the propane veto layer.
            # Use xenon when present; otherwise fall back to the first bit.
            if 0 <= event_bit < bits.shape[1] and bits[:, event_bit].any():
                mask = bits[:, event_bit]
            else:
                mask = bits[:, 0]
            time, channel = time[mask], (channel[mask] if channel is not None else None)
        header = hdul[0].header
        gtis = []
        for h in hdul:
            if h.name.upper() in ("GTI", "SRC_GTIS", "STD_GTI") and h.data is not None:
                cols = {c.upper(): c for c in h.columns.names}
                if "START" in cols and "STOP" in cols:
                    gtis.extend((float(a), float(b)) for a, b in
                                zip(h.data[cols["START"]], h.data[cols["STOP"]]))
        if gtis:
            gtis = sorted(set(gtis))
        meta = {"hdu": name, "columns": names,
                "mission": header.get("TELESCOP"), "instrument": header.get("INSTRUME"),
                "mjdref": _header_mjdref(header),
                "timezero": float(header.get("TIMEZERO", 0.0)),
                "timedel_s": float(table_header.get("TIMEDEL", 0.0) or 0.0)}
        # XMM/NICER PI scale: keV per channel when the header says so.
        scale = None
        if channel is not None and "PI" in names:
            for key in ("PI_SCALE", "PISCALE"):
                if key in header:
                    scale = float(header[key])
                    break
        meta["pi_scale_kev"] = scale

    bary = False
    if barycenter and ra_deg is not None and dec_deg is not None and time.size:
        try:
            from astropy.coordinates import EarthLocation, SkyCoord
            from astropy.time import Time
            import astropy.units as u

            location = EarthLocation.from_geocentric(0.0 * u.m, 0.0 * u.m, 0.0 * u.m)

            def correction(seconds):
                mjd = meta["mjdref"] + (seconds + meta["timezero"]) / 86400.0
                t = Time(mjd, format="mjd", scale="tt")
                corr = t.light_travel_time(SkyCoord(ra_deg, dec_deg, unit="deg"),
                                           kind="barycentric", location=location)
                return corr.to_value(u.s)

            time = time + correction(time)
            if gtis:
                gtis = [(a + float(correction(np.array([a]))[0]),
                         b + float(correction(np.array([b]))[0])) for a, b in gtis]
            bary = True
        except Exception as exc:
            meta["bary_error"] = str(exc)
            bary = False
    return Events(time=time, energy=None, channel=channel, gtis=gtis,
                  meta=meta, barycentric=bary)


def gti_mask(time, gtis):
    if not gtis:
        return np.ones(time.size, bool)
    mask = np.zeros(time.size, bool)
    for a, b in gtis:
        mask |= (time >= a) & (time <= b)
    return mask


def barycenter_linear(time, gtis, *, ra_deg, dec_deg, mjdref, timezero=0.0):
    """Fast linear barycentric correction over one contiguous chunk."""
    if not time.size or ra_deg is None or dec_deg is None:
        return time, gtis, False
    try:
        from astropy.coordinates import EarthLocation, SkyCoord
        from astropy.time import Time
        import astropy.units as u

        location = EarthLocation.from_geocentric(0.0 * u.m, 0.0 * u.m, 0.0 * u.m)
        coord = SkyCoord(ra_deg, dec_deg, unit="deg")

        def corr(seconds):
            mjd = mjdref + (float(seconds) + timezero) / 86400.0
            t = Time(mjd, format="mjd", scale="tt")
            return float(t.light_travel_time(coord, kind="barycentric",
                                             location=location).to_value(u.s))

        t0, t1 = float(time.min()), float(time.max())
        c0, c1 = corr(t0), corr(t1)
        if t1 <= t0:
            return time + c0, [(a + c0, b + c0) for a, b in gtis], True
        slope = (c1 - c0) / (t1 - t0)
        out = time + (c0 + slope * (time - t0))
        gout = [(a + c0 + slope * (a - t0), b + c0 + slope * (b - t0)) for a, b in gtis]
        return out, gout, True
    except Exception as exc:
        raise RuntimeError(f"barycentric correction failed: {exc}") from exc
