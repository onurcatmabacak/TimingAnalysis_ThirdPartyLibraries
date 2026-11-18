"""Build an OM fast-mode light curve from ODF ``*FAE.FIT`` event lists.

The XMM-Newton PPS does not ship an OM fast time series; the ODF does.  This
reader selects events in a circular aperture around the target, subtracts a
scaled background from the remaining window pixels, bins to ``dt`` seconds and
writes the canonical TIME/RATE/ERROR FITS product.

Time is XMM MET (seconds since 1998-01-01 TT), aligned to the exposure
``DATE-OBS`` converted to TT, so it can be compared directly with PN products.
"""
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time

MJDREF = 50814.0


def _met_start(header):
    return float((Time(header["DATE-OBS"], format="isot", scale="utc").tt.mjd - MJDREF) * 86400.0)


def build(fae_files, *, x=None, y=None, radius=6.0, background_in=8.0,
          dt=1.0, cx=None, cy=None):
    rows = []
    for path in fae_files:
        with fits.open(path) as hdul:
            data = hdul[1].data
            header = hdul[1].header
        rawx = np.asarray(data["RAWX"], float)
        rawy = np.asarray(data["RAWY"], float)
        if cx is None or cy is None:
            # The centroid of the fast window is the source for a pointed OM
            # observation; the window itself is centred on the target.
            cx = float(np.median(rawx))
            cy = float(np.median(rawy))
        frame = np.asarray(data["FTCOARSE"], float) + np.asarray(data["FTFINE"], float) / 1000.0
        frame = frame - frame.min()
        r = np.hypot(rawx - cx, rawy - cy)
        src = r <= radius
        bkg = (r > background_in) & (r < 20.0)
        edges = np.arange(0.0, frame.max() + dt, dt)
        counts, _ = np.histogram(frame[src], bins=edges)
        bcounts, _ = np.histogram(frame[bkg], bins=edges)
        area_src = np.pi * radius ** 2
        area_bkg = 21.0 * 23.0 - area_src
        scale = area_src / max(area_bkg, 1.0)
        rate = (counts - bcounts * scale) / dt
        err = np.sqrt(np.maximum(counts, 0.0) + bcounts * scale ** 2) / dt
        t0 = _met_start(header)
        time = t0 + 0.5 * (edges[:-1] + edges[1:])
        rows.append((time, rate, err, str(header.get("EXP_ID", Path(path).stem))))
    time = np.concatenate([r[0] for r in rows])
    rate = np.concatenate([r[1] for r in rows])
    err = np.concatenate([r[2] for r in rows])
    order = np.argsort(time)
    return time[order], rate[order], err[order], [r[3] for r in rows]


def write(path, time, rate, err, *, telescope="XMM", instrument="OM", filter_name="UVW1"):
    table = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", unit="s", array=time),
        fits.Column(name="RATE", format="E", unit="count/s", array=rate.astype(np.float32)),
        fits.Column(name="ERROR", format="E", unit="count/s", array=err.astype(np.float32)),
    ], name="RATE")
    h = table.header
    h["TELESCOP"] = telescope
    h["INSTRUME"] = instrument
    h["FILTER"] = filter_name
    h["HDUCLASS"] = "OGIP"
    h["HDUCLAS1"] = "LIGHTCURVE"
    h["HDUCLAS2"] = "NET"
    h["HDUCLAS3"] = "RATE"
    h["TIMESYS"] = "TT"
    h["MJDREF"] = MJDREF
    h["TIMEUNIT"] = "s"
    h["TIMEDEL"] = float(np.median(np.diff(time))) if time.size > 1 else 1.0
    h["TSTART"] = float(time.min())
    h["TSTOP"] = float(time.max())
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path, overwrite=True)
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fae-glob", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--x", type=float, default=None)
    ap.add_argument("--y", type=float, default=None)
    ap.add_argument("--radius", type=float, default=6.0)
    ap.add_argument("--dt", type=float, default=1.0)
    ap.add_argument("--filter", default="UVW1")
    args = ap.parse_args()
    files = sorted(glob.glob(args.fae_glob))
    if not files:
        raise SystemExit(f"no FAE files matched {args.fae_glob}")
    time, rate, err, ids = build(files, radius=args.radius, dt=args.dt,
                                 cx=args.x, cy=args.y)
    p = write(args.out, time, rate, err, filter_name=args.filter)
    print(f"{p}: {time.size} bins, {time.min():.1f}..{time.max():.1f} MET, {len(ids)} exposures")


if __name__ == "__main__":
    main()
